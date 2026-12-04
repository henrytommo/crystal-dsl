"""Structure -> DSL -> Structure must give back the same crystal."""

import pytest
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Lattice, Structure

from dsl.data import load_jarvis
from dsl.decode import DSLError, decode, parse
from dsl.encode import encode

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
        "lattice": {"a": 5.64},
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


def test_jarvis_roundtrip(limit=500, min_pass=0.95):
    rows = load_jarvis(limit=limit)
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
