"""Run independent controls without material ranking."""
import argparse
import json
from pathlib import Path
import sys
import sqlite3

from .evidence import inventory
from .field_response import evaluate
from .physics import evaluate_physics


def unique_fields(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"Duplicate field {key}")
        obj[key] = value
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description="Conditional controls. No material Tc predictions.")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("materials", help="Inspect input coverage and missing evidence")
    sub.add_parser("exchange", help="Compare finite-cluster spin correlations and singlet removal spectra")
    scan = sub.add_parser("spectrum-scan", help="Bound pairing scales in the pinned JARVIS spectra")
    scan.add_argument("--bulk", required=True, type=Path)
    scan.add_argument("--sheet", required=True, type=Path)
    scan.add_argument("--width-k", type=float, default=0.1)
    scan.add_argument("--max-n", type=int, default=256)
    scan.add_argument("--temperature-k", type=float, nargs="+", default=())
    onset = sub.add_parser("screened-onset", help="Compare finite-band phonon and screened pairing")
    onset.add_argument("folder", type=Path, help="Reviewed IsoME and Mantel inputs")
    onset.add_argument("--bulk", required=True, type=Path, help="JARVIS 3D ZIP")
    onset.add_argument("--modes", type=int, default=256)
    onset.add_argument("--subdivisions", type=int, default=2)
    onset.add_argument("--breadth", action="store_true", help="Check quadrature and all 20 Nb columns")
    spin = sub.add_parser("two-electrons", help="Separate magnetic flips from isotropic exchange")
    spin.add_argument("--distance-a", type=float, required=True)
    virtual = sub.add_parser("virtual-exchange", help="Check electric transitions and a midpoint bridge")
    virtual.add_argument("--distance-a", type=float, required=True)
    extended = sub.add_parser("extended-fields", help="Test slow field envelopes and pair scattering")
    extended.add_argument("--period-a", type=float, required=True)
    envelope = sub.add_parser("expanded-screening", help="Compare extended orbital screening")
    envelope.add_argument("--elemental-pdf", type=Path, help="Optional pinned Giri et al. source")
    orientation = sub.add_parser("orientation-exchange", help="Test a covariant spinor orientation")
    orientation.add_argument("--distance-a", type=float, required=True)
    chiral = sub.add_parser("chiral-response", help="Probe electromagnetic modes and directional coupling")
    chiral.add_argument("--distance-a", type=float, required=True)
    noble = sub.add_parser("noble-control", help="Replay two elemental cumulative spectra")
    noble.add_argument("pdf", type=Path, help="Giri et al., Materials Today Physics 12, 100175")
    source = sub.add_parser("source-spectrum", help="Check the reviewed RPA and spectral inputs")
    source.add_argument("pdf", type=Path, help="Pellegrini et al., arXiv:2304.14682, pinned PDF")
    sub.add_parser("density-control", help="Compare nominal valence gases with identical phonons")
    sub.add_parser("multiband", help="Compare screened finite-band pairing across the system registry")
    sub.add_parser("loop-check", help="Compare conventional and hypothetical loop-filtered phonon kernels")
    for command, description in (("finite-pair", "Test a three-state phonon variational bound"),
                                 ("slow-pair", "Test an untruncated coherent phonon trial state")):
        pair = sub.add_parser(command, help=description)
        for key in ("t", "coupling", "phonon", "onsite", "neighbor"):
            pair.add_argument("--"+key, type=float, required=True)
        if command == "slow-pair":
            pair.add_argument("--lattice", choices=["star", "bond"], required=True)
    collective = sub.add_parser("collective-pair", help="Test shared oxygen motion and a square-lattice pair")
    collective.add_argument("--a-angstrom", required=True, type=float)
    collective.add_argument("--b-angstrom", required=True, type=float)
    collective.add_argument("--height-angstrom", required=True, type=float)
    direct = sub.add_parser("direct-pair", help="Test two fixed charges and neutral exchange in vacuum")
    direct.add_argument("--distance-a", required=True, type=float)
    direct.add_argument("--temperature-k", required=True, type=float)
    pairing = sub.add_parser("pair-scale", help="Conditional phonon instability and alpha sensitivity")
    pairing.add_argument("--registry", type=Path)
    batch = sub.add_parser("structures", help="Stream CIF geometry and evidence gaps as JSON Lines")
    batch.add_argument("folder", type=Path)
    batch.add_argument("--cache", type=Path, required=True)
    batch.add_argument("--radius-a", type=float, required=True)
    batch.add_argument("--symprec-a", type=float, required=True)
    batch.add_argument("--conditions", required=True)
    for name, function in (("physics-constrained", evaluate_physics), ("field-response", evaluate)):
        job = sub.add_parser(name, help=function.__doc__)
        job.add_argument("input", type=Path)
        job.set_defaults(run=function)
    args = parser.parse_args(argv)
    try:
        if args.command == "structures":
            from .batch import run
            counts = run(args.folder, args.cache, args.radius_a, args.symprec_a, args.conditions,
                         lambda row: print(json.dumps(row, allow_nan=False, sort_keys=True), flush=True))
            print(json.dumps(counts), file=sys.stderr)
            return 1 if counts.get("unresolved") else 0
        if args.command == "screened-onset":
            from .onset_inputs import run
            result = run(args.folder, args.bulk, args.modes, args.subdivisions, breadth=args.breadth)
        elif args.command == "spectrum-scan":
            from .jarvis import scan
            result = scan(args.bulk, args.sheet, args.width_k, args.max_n, args.temperature_k)
        elif args.command == "loop-check":
            from .loop_kernel import report
            result = report()
        elif args.command == "extended-fields":
            from .extended_fields import report
            result = report(args.period_a)
        elif args.command == "expanded-screening":
            from .expanded_screening import report
            result = report(args.elemental_pdf)
        elif args.command == "orientation-exchange":
            from .orientation import report
            result = report(args.distance_a)
        elif args.command == "chiral-response":
            from .chiral import report
            result = report(args.distance_a)
        elif args.command == "noble-control":
            from .noble import report
            result = report(args.pdf)
        elif args.command == "source-spectrum":
            from .source_spectrum import report
            result = report(args.pdf)
        elif args.command == "density-control":
            from .density import report
            result = report()
        elif args.command == "multiband":
            from .sheet_inputs import report
            result = report()
        elif args.command == "virtual-exchange":
            from .virtual_exchange import report
            from .batch import theory_version
            result = dict(theory_version=theory_version(), **report(args.distance_a))
        elif args.command == "two-electrons":
            from .two_electrons import report
            result = report(args.distance_a)
        elif args.command == "exchange":
            from .exchange import report
            result = report()
        elif args.command == "slow-pair":
            from .slow_pair import slow_pair
            result = slow_pair(args.t, args.coupling, args.phonon, args.onsite, args.neighbor,
                               lattice=args.lattice)
        elif args.command == "finite-pair":
            from .retarded_pair import finite_pair
            result = finite_pair(args.t, args.coupling, args.phonon, args.onsite, args.neighbor)
        elif args.command == "collective-pair":
            from .collective import report
            result = report(args.a_angstrom, args.b_angstrom, args.height_angstrom)
        elif args.command == "direct-pair":
            from .direct_pair import report
            result = report(args.distance_a, args.temperature_k)
        elif args.command == "pair-scale":
            from .pair_scale import report
            data = (json.loads(args.registry.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
                    if args.registry else None)
            result = report(data)
        elif args.command == "materials":
            result = inventory()
        else:
            data = json.loads(args.input.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
            result = args.run(data)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, ArithmeticError, sqlite3.Error) as exc:
        print(f"Unavailable: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
