# Batch structure analysis

Use one ordered, three-dimensionally periodic CIF per file. Keep different
pressure phases, temperatures and sample preparations in separate runs.
The conditions string records supplied context. It cannot verify that context.
Only trusted inputs and local cache files should be used.

## Run offline

```sh
mkdir -p structure-runs
wvdm-sc structures examples/cifs --radius-a 4 --symprec-a 1e-5 \
  --conditions "Illustrative fixtures, sample conditions unspecified" \
  --cache structure-runs/cells.sqlite > structure-runs/first.jsonl
```

Results stream one JSON object per input in relative path order. The counts
on stderr include cache hits as a subset. Exit 1 means some inputs were
unresolved. Retain those rows. Exit 2 indicates a setup or input error.
Use a new report path for each run. SQLite commits completed geometries
individually. Rerun after interruption to reconstruct the full output.
The current implementation is serial. Very large image radii or primitive
cells can exhaust memory. No industrial throughput has been established.

## Optional Materials Project snapshot

Install `python -m pip install -e '.[mp]'` and provide MP_API_KEY through the
environment. Request only explicit IDs, one per line. The [official summary
API](https://docs.materialsproject.org/downloading-data/using-the-api/querying-data)
supplies structures and provenance. No transition labels are requested.

```sh
mkdir -p structure-runs
printf 'mp-30\nmp-149\nmp-2207\n' > structure-runs/ids.txt
python scripts/fetch_structures.py structure-runs/ids.txt structure-runs/mp
```

Use the new directory in place of examples/cifs above. Each snapshot records
the ID, update and retrieval times. Missing active IDs produce an error.
Check the source and conditions before comparing calculations with experiments.
On the initial three-record run, copper gave group 225. For silicon and
NbSe₂ the two symmetry searches disagreed (227/166 and 194/63). Both were
withheld. A relaxed geometry can be sensitive to coordinate precision.

## Numerical scope and regression

XT01–02 use the row basis in Å and fractional coordinates. The directed
edge format is `[from, to, image_a, image_b, image_c, distance_A]`, with
zero-based sites and a translated destination. Only the zero-image self
edge is excluded. Edges describe distances inside a user-supplied radius.
They assign no physical bond, conducting plane or electronic filling.
Check radius sensitivity near a shell boundary. Labels, orientation and
image indices may change under a basis transformation.

The CIF reader disables rational snapping and uses a fractional site
tolerance of 1e-7 for symmetry images of rounded coordinates. Inspect warnings.
The [spglib](https://spglib.readthedocs.io/en/stable/api.html) primitive
search disables idealization. Group number and site count must agree at
the requested tolerance and one tenth of it. This cannot certify that
all smaller distortions have been resolved. Magnetic order, partial
occupancies and defects require separate physical data.

The regression compares space groups, volume per atom and sorted directed
element-pair distances under origin shifts, axis cycles, integer shear
and three supercells. A displaced-site control must change the geometry.
These checks do not establish graph isomorphism or uniqueness. Run all
26 archived input fixtures without restoring any predictor code with

```sh
cells=$(mktemp -d)
git archive e33dd8a examples/cifs examples/blind_mode_b_cifs | tar -x -C "$cells"
SC_AUDIT_CIFS="$cells" python -m pytest -q tests/test_structures.py
```

## Theory updates

The reviewed snapshot covers tracked theory modules, research notes,
scientific scripts, inputs and results. CI runs `python scripts/sync_theory.py`
and fails on drift. After reviewing changes and staging new inputs, regenerate
with `python scripts/sync_theory.py --write`. Rebuild installed packages.
The checkout checks listed files at batch start. Wheels check bundled files
and carry hashes of external notes. Changes outside the repository require
explicit import and review. No running job is silently switched to new theory.

The geometry key uses input bytes, numerical settings, dependency versions
and geometry code. The separate theory version includes the reviewed snapshot,
requirements and adapter. Every rerun evaluates the current adapter even on
a geometry cache hit. Compare report versions before reuse. Keep temperatures
null until independently sourced evidence supports every required step.

The direct-pair vacuum tests and projected YBCO phonons leave all five
requirements in `evidence.REQUIRED` open. The former assume fixed charges
and the latter omit screened repulsion and transport. The 29.5 GPa
nickelate reference has no matched target pressure. Accordingly
`batch.assess` still reports every missing requirement on geometry cache
hits as well as new cells. No chemical formula, distance or symmetry label
selects a pairing kernel.

The [shared-mode controls](COLLECTIVE_PAIR.md) add an ionic response and
an auxiliary mobile singlet. Geometry supplies neither the normalized
hopping derivatives nor the screened interaction or internal spectrum.
The binding ratio of the auxiliary model must never filter structures.
The five requirements and the null transition in `batch.assess` remain
unchanged. The refreshed theory digest triggers review on every rerun.

The [four-oxygen scans](FOUR_OXYGEN.md) keep a negative curvature signed.
Full and weighted cluster screening lack a matched bulk force matrix.
The [finite-frequency proof](FINITE_PAIR.md) tests a specified independent
Hamiltonian. No entry meets all five requirements in `evidence.REQUIRED`.
The structure adapter cannot infer them from bond lengths, a successful
variational test or an example file name. The theory digest includes the
new evidence and derivations. Every structure rerun rechecks these gaps.

The [expanded La quantum region](LANTHANUM_CAGE.md) yields a positive
clamped curvature in a single direction. It cannot establish bulk stability
or supply a bare spring. The [slow phonon comparison](SLOW_PAIR.md) gives
a conditional two-particle energy inequality in auxiliary Hamiltonians.
It leaves charged transport and stiffness open. The [layer and spin
calculations](CORE_SHEET.md) assume internal spectral constraints or
localized moments. Review of `evidence.REQUIRED` and `batch.assess` keeps
all five requirements unchanged and the material temperature null, even if
a synthetic test succeeds. The theory digest includes these calculations,
their analysis scripts and the new archive. Geometry reuse is independent
of all three tests.

The [exchange comparison](EXCHANGE.md) distinguishes a symmetry-selected
singlet matrix element from two-hole binding. The [Y/Ba archive](YBCO_CAGE.md)
has frozen orbitals, an external embedding and clamped displacements. It
cannot certify the response or transport of a periodic charged state.
Review of `evidence.REQUIRED` and `batch.assess` leaves all five checks
open. A nonzero d projection, a positive local curvature or a favorable
synthetic energy difference grants no coverage. The theory digest tracks
the Hamiltonian, scan, checks and archive. Cached geometry is still usable,
and every assessment reruns with the new digest.

The [dual-field and spin tests](TWO_ELECTRONS.md) do not determine
a microscopic two-body current. The [dynamic bath](ENVIRONMENT.md)
assumes a conventional density coupling in an isolated two-site problem.
[Finite doping and boundary twists](DOPED.md) keep fixed parent inputs
and leave bulk stiffness unresolved. We reviewed `evidence.REQUIRED` and
`batch.assess` together. All five requirements remain open and the
temperature remains null. Neither a flip on a chosen axis nor a positive
connected weight on disjoint bonds permits promotion. Source and archive
changes invalidate the theory digest while retaining cached geometry.

The [cross-material spectrum test](BROAD_SCAN.md) uses external calculation
IDs and source hashes independent of the CIF cache. A spectrum can exclude
an isotropic pairing onset within its assumptions. Neither a positive
query nor a contradiction supplies a stable charged solution, a derived
response, binding, transport or stiffness. After joint review, both
`evidence.REQUIRED` and `batch.assess` retain the five open requirements
and null material temperature. The spectrum CLI checks the same theory
digest as the structure pipeline. The separate post-solve reference
table never enters either prediction path.

The [finite-band](SCREENED_ONSET.md) and [static-window](STATIC_WINDOW.md)
calculations address two different projections of pairing. Joint review
of `evidence.REQUIRED` and `batch.assess` retains all five requirements
and null material Tc. An energy-resolved Coulomb input is insufficient to
establish an internal WvdM vertex or thermodynamic stiffness. Trial vectors
and source files are never inferred from CIFs. The reviewed theory digest
covers the solvers, input hashes, verification scripts and assumptions.

The [phase and reference audit](../evaluation/PHASE_AUDIT.md) reads
frozen comparison results and external references after solving. Its
conflicts and structure lookups do not feed either solver or the geometry
cache. Review of `evidence.REQUIRED` and `batch.assess` keeps all five
requirements open and material Tc null. The post-solve comparison leaves
the solver inputs and theory digest unchanged.

The [virtual exchange](VIRTUAL_EXCHANGE.md) calculation tests a local
electric interaction between stationary doublets. The [sheet solver](MULTIBAND.md)
uses separate conventional material data. Both check the reviewed revision.
Our joint review of `evidence.REQUIRED` and `batch.assess` leaves all five
requirements open. A singlet ordering in a synthetic tensor, an onset
bracket and a row bound do not establish a microscopic WvdM current,
charge transport or phase stiffness. The new input fields and solver
sources invalidate the theory snapshot. Cached geometry is reusable.
Post-solve pressures and labels stay outside the inference path.
WE18–20 use synthetic transition spectra to check identifiability.
They provide no measured input or evidence for any of the five requirements.

The [guided field](CHIRAL_RESPONSE.md) assumes a charge map and fails
the isotropic spin test. The [gas controls](DENSITY_CONTROL.md) assume
statistics and an electronic band. The [spectrum test](SOURCE_SPECTRUM.md)
uses independently calculated phonons. Reviewing `evidence.REQUIRED`
and `batch.assess` leaves all five requirements open. A source record,
a sign bracket and a change of orbital geometry cannot certify them.
Recheck the digest, then replay geometry and material controls. Only
the separate evaluation step may use historical labels.

The [spinor extension](ORIENTATION_EXCHANGE.md) requires extra orientation
degrees of freedom and fails the flow-only angular momentum check.
The [Cu and Au tests](NOBLE_CONTROLS.md) use independent cumulative curves.
Reviewing `batch.assess` and `evidence.REQUIRED` again leaves all five
requirements unmet. Keep the fixed-temperature operator diagnostic and
all labels outside batch inference. The snapshot changes for both new
calculations. Replay the structure checks under the new digest.

The [extended field](EXTENDED_FIELDS.md) permits energy modulation without
deriving a static electric charge. The [profile comparison](EXPANDED_SCREENING.md)
changes the static repulsion under extra assumptions. The rigid-band
estimate is reference-only. The review of `evidence.REQUIRED` and
`batch.assess` leaves all five requirements unmet. Reuse geometry only
and replay the assessment under the new snapshot. Keep the spectral
bounds at measured temperatures in evaluation, outside inference.
