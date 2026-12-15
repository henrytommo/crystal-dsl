"""pymatgen Structure -> canonical DSL string, via pyxtal's Wyckoff analysis.

One crystal can be written as many different DSL strings, all of which decode
to the same structure:

1. origin / axis choice: e.g. NaCl is "Na 4a ; Cl 4b" or "Na 4b ; Cl 4a".
   pyxtal lists these alternatives (the space group's Wyckoff sets).
2. polar groups (P1, P6_3mc, Cm, ...): the origin can slide freely along some
   axes, so there are infinitely many alternatives.
3. which atom of a Wyckoff orbit is written down: every atom of an 8d
   orbit fits the (x, y, z) form, so there are 8 valid coordinate triples.
4. the order of the sites.

encode() writes out every alternative (pinning an atom to 0 along any sliding
axis) and returns the alphabetically first string, so different descriptions
of the same crystal give the same string.
"""

from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.core.operations import SymmOp
from pyxtal import pyxtal

from crystal_dsl.decode import LATTICE_PARAMS, SETTING, full_lattice

_PARAM_INDEX = {"a": 0, "b": 1, "c": 2, "alpha": 3, "beta": 4, "gamma": 5}
_FIT_TOL = 1e-4  # fractional-coordinate tolerance when matching a Wyckoff form


def encode(structure, tol=1e-3, decimals=3):
    """Symmetrize a crystal and write it as a canonical DSL string.

    `structure` is a pymatgen Structure, or a path to any file pymatgen reads
    (CIF, POSCAR, ...).
    """
    if isinstance(structure, (str, Path)):
        structure = Structure.from_file(structure)
    if not structure.is_ordered:
        # e.g. a site that is 50% Fe / 50% Co: the DSL has one element per site
        raise ValueError("disordered structures (partial occupancies) are not supported")

    xtal = pyxtal()
    xtal.from_seed(structure, tol=tol, style=SETTING)
    group = xtal.group

    sites = [
        (s.specie, s.wp, np.array(s.wp.apply_ops(s.position)) % 1.0)
        for s in xtal.atom_sites
    ]
    floating = _floating_axes(group)

    candidates = []
    for lattice, moved in _alternatives(xtal, sites):
        lattice_str = _lattice_str(lattice, group.lattice_type, decimals)
        if lattice_str is None:
            continue
        for shift in _origin_shifts(moved, floating):
            sites_str = " ; ".join(sorted(_site_strs(moved, shift, decimals)))
            candidates.append(f"SG {group.number} | {lattice_str} | {sites_str}")
    if not candidates:
        raise RuntimeError(f"no valid description found for SG {group.number}")
    return min(candidates)


def _alternatives(xtal, sites):
    """Yield (lattice, sites) for each equivalent setting of the space group.

    Each alternative maps the fractional coords by an operation `op` and
    relabels the Wyckoff positions. The lattice changes too when op swaps axes.
    """
    group = xtal.group
    by_letter = {wp.letter: wp for wp in group.Wyckoff_positions}
    table = group.get_alternatives()
    for rep, letters in zip(table["Coset Representative"], table["Transformed WP"]):
        op = SymmOp.from_xyz_str(rep).inverse  # same direction as pyxtal
        letters = letters.split()
        R = op.rotation_matrix
        # x' = R x, so the rows of the cell must change as inv(R)^T to keep
        # the Cartesian positions the same.
        lattice = Lattice(np.linalg.inv(R).T @ xtal.lattice.matrix)
        moved = []
        for element, wp, orbit in sites:
            new_wp = by_letter[letters[len(group) - wp.index - 1]]
            moved.append((element, new_wp, op.operate_multi(orbit) % 1.0))
        yield lattice, moved


def _floating_axes(group):
    """Axes along which the origin can slide (every rotation leaves them fixed)."""
    rotations = [op.rotation_matrix for op in group[0].ops]
    return [
        i for i in range(3)
        if all(np.allclose(R[:, i], np.eye(3)[i]) for R in rotations)
    ]


def _origin_shifts(sites, floating):
    """Candidate shifts along the floating axes.

    For polar groups, put an atom at 0 on each floating axis. Every atom of
    the first site type (by element, then Wyckoff letter) is tried, so the
    choice doesn't depend on which atom the input happened to list first.
    """
    if not floating:
        yield np.zeros(3)
        return
    anchor = min((element, wp.letter) for element, wp, _ in sites)
    for element, wp, orbit in sites:
        if (element, wp.letter) != anchor:
            continue
        for point in orbit:
            shift = np.zeros(3)
            shift[floating] = -point[floating]
            yield shift


def _lattice_str(lattice, lattice_type, decimals):
    """'a=... b=...' with only the free params, or None if the lattice no
    longer fits the crystal system's form (e.g. a monoclinic alternative made
    alpha != 90)."""
    para = lattice.parameters
    free = {n: para[_PARAM_INDEX[n]] for n in LATTICE_PARAMS[lattice_type]}
    if not np.allclose(full_lattice(free, lattice_type).parameters, para, atol=1e-3):
        return None
    return " ".join(f"{n}={v:.{decimals}f}" for n, v in free.items())


def _site_strs(sites, shift, decimals):
    """One 'El label x y z' string per site. Each orbit is written using the
    atom whose free coords give the alphabetically first string."""
    for element, wp, orbit in sites:
        points = (orbit + shift) % 1.0
        gen = wp.ops[0]  # the Wyckoff form, e.g. x,1/4,z
        diff = gen.operate_multi(points) - points
        fits = np.all(np.abs(diff - np.round(diff)) < _FIT_TOL, axis=1)
        if not fits.any():
            raise RuntimeError(f"no atom of {element} {wp.get_label()} fits its Wyckoff form")
        frozen = wp.get_frozen_axis()
        # round before wrapping, so 0.9996 becomes 0.000, not 1.000
        coords = min(
            "".join(f" {round(x, decimals) % 1.0:.{decimals}f}" for x in np.delete(p, frozen))
            for p in points[fits]
        )
        yield f"{element} {wp.get_label()}{coords}"
