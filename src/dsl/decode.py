"""DSL string -> Lark parse -> validation -> pymatgen Structure."""

from pathlib import Path

from lark import Lark, Transformer
from lark.exceptions import LarkError
from pymatgen.core import Lattice, Structure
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

_PARSER = Lark(Path(__file__).with_name("crystal.lark").read_text(), parser="lalr")


class DSLError(ValueError):
    """Raised when a DSL string does not parse or is not a valid crystal."""


class _ToDict(Transformer):
    def start(self, items):
        return {"sg": int(items[0]), "lattice": items[1], "sites": items[2:]}

    def lattice(self, items):
        return dict(items)

    def param(self, items):
        return str(items[0]), float(items[1])

    def site(self, items):
        return str(items[0]), str(items[1]), [float(x) for x in items[2:]]


def parse(text):
    """DSL string -> {"sg": int, "lattice": {name: value}, "sites": [(el, label, free)]}."""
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

    expected = LATTICE_PARAMS[group.lattice_type]
    if sorted(crystal["lattice"]) != sorted(expected):
        raise DSLError(
            f"SG {sg} ({group.lattice_type}) needs lattice params {expected}, "
            f"got {tuple(crystal['lattice'])}"
        )

    wyckoffs = {wp.get_label(): wp for wp in group.Wyckoff_positions}
    for element, label, free in crystal["sites"]:
        wp = wyckoffs.get(label)
        if wp is None:
            raise DSLError(f"SG {sg} has no Wyckoff position {label}")
        n_free = 3 - len(wp.get_frozen_axis())
        if len(free) != n_free:
            raise DSLError(f"{element} {label} needs {n_free} free coords, got {len(free)}")
    return group, wyckoffs


def _full_lattice(params, lattice_type):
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

    lattice = _full_lattice(crystal["lattice"], group.lattice_type)
    return Structure(lattice, species, coords)
