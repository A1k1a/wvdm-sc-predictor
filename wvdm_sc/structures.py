"""XT01–02. Ordered, nonmagnetic geometry only. All lengths in angstrom."""
from io import StringIO
import warnings

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifParser
import spglib


class AmbiguousSymmetry(ValueError):
    def __init__(self, checks):
        self.checks = checks
        super().__init__("Symmetry sensitive to tolerance")


def parse_cif(raw):
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("always", UserWarning)
        parser = CifParser(StringIO(raw.decode("utf-8-sig")), frac_tolerance=0, site_tolerance=1e-7)
        cells = parser.parse_structures(primitive=False, on_error="raise")
    if len(cells) != 1:
        raise ValueError("Expected one structure per CIF")
    notes = sorted({str(w.message) for w in messages if issubclass(w.category, UserWarning)})
    if any("stoichiometry" in message.lower() or "missing elements" in message.lower()
           for message in notes):
        raise ValueError("CIF composition inconsistent with expanded sites")
    return cells[0], notes


def _primitive(s, tol):
    cell = (s.lattice.matrix, s.frac_coords, s.atomic_numbers)
    dataset = spglib.get_symmetry_dataset(cell, symprec=tol)
    result = spglib.standardize_cell(cell, to_primitive=True, no_idealize=True, symprec=tol)
    if dataset is None or result is None:
        raise ValueError("Unresolved symmetry")
    lattice, positions, numbers = result
    primitive = Structure(lattice, numbers, positions, to_unit_cell=True)
    if primitive.composition.fractional_composition != s.composition.fractional_composition:
        raise ValueError("Primitive composition mismatch")
    return primitive, int(dataset.number)


def analyze(s, radius, tolerance):
    if not s.is_ordered or any(sum(site.species.values()) != 1 for site in s):
        raise ValueError("Partial or disordered sites require explicit configurations")
    if not all(np.isfinite(v) and v > 0 for v in (radius, tolerance, s.volume)):
        raise ValueError("Expected positive finite radius, tolerance and volume")
    if not np.isfinite(s.frac_coords).all() or not all(s.lattice.pbc):
        raise ValueError("Expected finite three-dimensional periodic coordinates")
    p, group = _primitive(s, tolerance)
    other, second = _primitive(s, tolerance / 10)
    checks = [dict(symprec_a=tol, primitive_sites=len(cell), space_group=number)
              for tol, cell, number in ((tolerance, p, group), (tolerance/10, other, second))]
    if (len(p), group) != (len(other), second):
        raise AmbiguousSymmetry(checks)
    # Directed edges. Keep nonzero translations even for a one-site primitive.
    src, dst, images, distances = p.get_neighbor_list(radius, numerical_tol=0)
    edges = sorted([int(i), int(j), *map(int, shift), float(d)]
                   for i, j, shift, d in zip(src, dst, images, distances, strict=True)
                   if d <= radius and (i != j or shift.any()))
    species = [site.specie.symbol for site in p]
    return dict(formula=p.composition.reduced_formula, space_group=group, symmetry_checks=checks,
                volume_per_atom_a3=p.volume / len(p), elements=species,
                lattice_a=p.lattice.matrix.tolist(), fractional=p.frac_coords.tolist(),
                edges=edges)
