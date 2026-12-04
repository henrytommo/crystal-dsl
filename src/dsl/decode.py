"""DSL string -> Lark parse -> validation -> pymatgen Structure."""

from pathlib import Path

from lark import Lark, Transformer
from lark.exceptions import LarkError
from pymatgen.core import Element, Lattice, Structure
from pyxtal.symmetry import Group

# Space group setting (axes/origin choice) behind the Wyckoff letters.
# encode and decode must use the same one, dsl doesn't record it
SETTING = "pyxtal"

# Free lattice parameters per crystal system (pyxtal default settings:
# monoclinic unique axis b, trigonal in the hexagonal setting).
LATTICE_PARAMS = {
    "triclinic": ("a", "b", "c", "alpha", "beta", "gamma"),
    "monoclinic": ("a", "b", "c", "beta"),
    "orthorhombic": ("a", "b", "c"),
    "tetragonal": ("a", "c"),
    "trigonal": ("a", "c"),
    "hexagonal": ("a", "c"),
    "cubic": ("a",),
}

# Atoms closer than this (in Angstrom, including periodic images) are
# overlapping: no real bond is this short (H-H is 0.74).
MIN_DISTANCE = 0.5

_PARSER = Lark(Path(__file__).with_name("crystal.lark").read_text(), parser="lalr")


class DSLError(ValueError):
    """Raised when a DSL string does not parse or is not a valid crystal."""


class _ToDict(Transformer):
    def start(self, items):
        return {"sg": int(items[0]), "lattice": items[1], "sites": items[2:]}

    def lattice(self, items):
        # kept as a list, not a dict, so validate() can see repeated names
        return items

    def param(self, items):
        return str(items[0]), float(items[1])

    def site(self, items):
        return str(items[0]), str(items[1]), [float(x) for x in items[2:]]


def parse(text):
    """DSL string -> {"sg": int, "lattice": [(name, value)], "sites": [(el, label, free)]}."""
    try:
        return _ToDict().transform(_PARSER.parse(text))
    except LarkError as err:
        raise DSLError(f"cannot parse: {err}") from err


def validate(crystal):
    """Check the parsed crystal against its space group. Returns (group, wyckoffs)."""
    sg = crystal["sg"]
    if not 1 <= sg <= 230:
        raise DSLError(f"space group {sg} out of range 1-230")
    group = Group(sg, style=SETTING)

    # comparing sorted lists (not sets) also rejects a repeated name, e.g. a=5 a=6
    names = [name for name, _ in crystal["lattice"]]
    expected = LATTICE_PARAMS[group.lattice_type]
    if sorted(names) != sorted(expected):
        raise DSLError(
            f"SG {sg} ({group.lattice_type}) needs lattice params {expected}, "
            f"got {tuple(names)}"
        )

    wyckoffs = {wp.get_label(): wp for wp in group.Wyckoff_positions}
    for element, label, free in crystal["sites"]:
        if not Element.is_valid_symbol(element):
            raise DSLError(f"{element} is not an element")
        wp = wyckoffs.get(label)
        if wp is None:
            raise DSLError(f"SG {sg} has no Wyckoff position {label}")
        n_free = 3 - len(wp.get_frozen_axis())
        if len(free) != n_free:
            raise DSLError(f"{element} {label} needs {n_free} free coords, got {len(free)}")
    return group, wyckoffs


def full_lattice(params, lattice_type):
    """Free lattice params ({"a": ..., ...}) -> full pymatgen Lattice, filling
    in the rest from the crystal system (e.g. cubic: b = c = a, all angles 90)."""
    a = params["a"]
    gamma_default = 120.0 if lattice_type in ("trigonal", "hexagonal") else 90.0
    return Lattice.from_parameters(
        a,
        params.get("b", a),
        params.get("c", a),
        params.get("alpha", 90.0),
        params.get("beta", 90.0),
        params.get("gamma", gamma_default),
    )


def decode(text):
    """DSL string -> pymatgen Structure (raises DSLError if invalid)."""
    crystal = parse(text)
    group, wyckoffs = validate(crystal)

    species, coords = [], []
    for element, label, free in crystal["sites"]:
        wp = wyckoffs[label]
        rep = wp.get_position_from_free_xyzs(free)
        for pos in wp.apply_ops(rep):
            species.append(element)
            coords.append(pos % 1.0)

    lattice = full_lattice(dict(crystal["lattice"]), group.lattice_type)
    structure = Structure(lattice, species, coords)
    # catches two sites on the same positions, and a free coord that puts
    # a site's atoms on top of each other (e.g. 8c x,x,x with x=0)
    if not structure.is_valid(tol=MIN_DISTANCE):
        raise DSLError(f"atoms closer than {MIN_DISTANCE} A")
    return structure
