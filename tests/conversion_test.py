"""Structure -> DSL -> Structure must give back the same crystal."""

import numpy as np
import pytest
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Lattice, Structure

from crystal_dsl import DSLError, decode, encode, parse

# scale=False so wrong lattice lengths count as a mismatch.
MATCHER = StructureMatcher(scale=False)


def nacl():
    return Structure.from_spacegroup(
        "Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]]
    )


# --- grammar / validator -------------------------------------------------

def test_parse():
    crystal = parse("SG 225 | a=5.64 | Na 4a ; Cl 4b")
    assert crystal == {
        "sg": 225,
        "lattice": [("a", 5.64)],
        "sites": [("Na", "4a", []), ("Cl", "4b", [])],
    }


@pytest.mark.parametrize(
    "text",
    [
        "SG 225 a=5.64 | Na 4a",              # syntax: missing "|"
        "SG 231 | a=5.64 | Na 4a",            # space group out of range
        "SG 225 | a=5.64 c=6.0 | Na 4a",      # cubic takes only a
        "SG 225 | a=5.64 | Na 4z",            # no such Wyckoff position
        "SG 225 | a=5.64 | Na 4a 0.1",        # 4a has no free coords
        "SG 225 | a=5.0 a=6.0 | Na 4a",       # repeated lattice param
        "SG 225 | a=5.64 | Xx 4a",            # not an element
        "SG 225 | a=5.64 | Na 4a ; Cl 4a",    # two sites on the same positions
        "SG 225 | a=5.64 | Na 32f 0.0",       # x=0 puts all of 32f on 4a
    ],
)
def test_invalid_rejected(text):
    with pytest.raises(DSLError):
        decode(text)


# --- round trip ----------------------------------------------------------

def test_nacl_decode():
    assert MATCHER.fit(nacl(), decode("SG 225 | a=5.64 | Na 4a ; Cl 4b"))


def test_nacl_roundtrip():
    assert MATCHER.fit(nacl(), decode(encode(nacl())))


def test_nacl_encoding():
    assert encode(nacl()) == "SG 225 | a=5.640 | Cl 4a ; Na 4b"


# --- file input ----------------------------------------------------------

def test_cif_input(tmp_path):
    path = tmp_path / "NaCl.cif"
    nacl().to(filename=str(path))
    assert encode(path) == encode(str(path)) == encode(nacl())


def test_disordered_rejected():
    s = nacl()
    s.replace(0, {"Na": 0.5, "K": 0.5})  # one site half Na, half K
    with pytest.raises(ValueError, match="disordered"):
        encode(s)


# --- canonical encoding: same crystal, same string -----------------------

def shifted(structure, vector):
    out = structure.copy()
    out.translate_sites(range(len(out)), vector)
    return out


def test_origin_choice_ignored():
    # shifting by (1/2, 1/2, 1/2) swaps Na and Cl between 4a and 4b
    assert encode(shifted(nacl(), [0.5, 0.5, 0.5])) == encode(nacl())


def test_polar_origin_ignored():
    # P6_3mc: the origin can slide freely along c
    zno = Structure.from_spacegroup(
        "P6_3mc", Lattice.hexagonal(3.25, 5.2), ["Zn", "O"],
        [[1 / 3, 2 / 3, 0], [1 / 3, 2 / 3, 0.38]],
    )
    assert encode(shifted(zno, [0, 0, 0.137])) == encode(zno)


def test_axis_order_ignored():
    # P222: any labelling of the axes is valid, so (a, b, c) -> (c, a, b)
    # must not change the string
    coords = [[0.11, 0.23, 0.37], [0.5, 0.5, 0.5]]
    s = Structure.from_spacegroup("P222", Lattice.orthorhombic(3, 4, 5), ["Si", "O"], coords)
    permuted = Structure(
        Lattice.orthorhombic(5, 3, 4), s.species, [[z, x, y] for x, y, z in s.frac_coords]
    )
    assert encode(permuted) == encode(s)


def test_site_order_ignored():
    s = nacl()
    assert encode(Structure(s.lattice, s.species[::-1], s.frac_coords[::-1])) == encode(s)


def test_jarvis_translation_invariant(jarvis_rows, min_pass=0.98, seed=0):
    # a random rigid shift doesn't change the crystal, so it shouldn't change
    # the string. A few can still differ in the last digit, when a coordinate
    # sits on a rounding boundary.
    rng = np.random.default_rng(seed)
    rows = jarvis_rows
    changed = []
    for row in rows:
        before = encode(row["structure"])
        after = encode(shifted(row["structure"], rng.random(3)))
        if before != after:
            changed.append((row["jid"], before, after))

    pass_rate = 1 - len(changed) / len(rows)
    report = "\n".join(map(str, changed[:10]))
    assert pass_rate >= min_pass, f"pass rate {pass_rate:.1%}; first changes:\n{report}"


def test_jarvis_roundtrip(jarvis_rows, min_pass=0.95):
    rows = jarvis_rows
    failures = []
    for row in rows:
        try:
            text = encode(row["structure"])
            ok = MATCHER.fit(row["structure"], decode(text))
            reason = "structure mismatch"
        except Exception as err:
            text, ok, reason = None, False, f"{type(err).__name__}: {err}"
        if not ok:
            failures.append((row["jid"], row["formula"], reason, text))

    pass_rate = 1 - len(failures) / len(rows)
    report = "\n".join(map(str, failures[:20]))
    assert pass_rate >= min_pass, f"pass rate {pass_rate:.1%}; first failures:\n{report}"
