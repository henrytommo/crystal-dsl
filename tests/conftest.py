"""Shared test data: a filtered slice of JARVIS dft_3d as pymatgen Structures."""

from pathlib import Path

import pytest
from jarvis.core.atoms import Atoms
from jarvis.db.figshare import data as jarvis_data

DATA_DIR = Path(__file__).resolve().parents[1] / "data" / "inputs" / "jarvis"


def load_jarvis(max_atoms=8, max_ehull=0.1, limit=None):
    """Return a list of dicts: jid, formula, structure.

    Keeps small, near-stable cells. The dataset is downloaded into DATA_DIR on
    first use and read from there afterwards.
    """
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for entry in jarvis_data("dft_3d", store_dir=str(DATA_DIR)):
        ehull = entry.get("ehull", "na")  # JARVIS marks missing values as "na"
        if ehull == "na" or ehull > max_ehull:
            continue
        if len(entry["atoms"]["elements"]) > max_atoms:
            continue
        rows.append(
            {
                "jid": entry["jid"],
                "formula": entry["formula"],
                "structure": Atoms.from_dict(entry["atoms"]).pymatgen_converter(),
            }
        )
        if limit is not None and len(rows) >= limit:
            break
    return rows


@pytest.fixture(scope="session")
def jarvis_rows():
    """The first 500 crystals, loaded once per test run."""
    return load_jarvis(limit=500)
