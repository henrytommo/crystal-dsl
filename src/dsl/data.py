"""Load and filter JARVIS dft_3d into pymatgen Structures plus a few properties."""

from pathlib import Path

from jarvis.core.atoms import Atoms
from jarvis.db.figshare import data as jarvis_data

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "inputs" / "jarvis"


def _value(entry, key):
    """JARVIS marks missing values as "na"; return None instead."""
    value = entry.get(key, "na")
    return None if value == "na" else value


def load_jarvis(max_atoms=8, max_ehull=0.1, limit=None):
    """Return a list of dicts: jid, formula, structure, bandgap_optb88vdw,
    bandgap_mbj, e_form. Missing properties are None.

    Keeps small, near-stable cells. The dataset is downloaded into DATA_DIR on
    first use and read from there afterwards.
    """
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for entry in jarvis_data("dft_3d", store_dir=str(DATA_DIR)):
        ehull = _value(entry, "ehull")
        if ehull is None or ehull > max_ehull:
            continue
        if len(entry["atoms"]["elements"]) > max_atoms:
            continue
        rows.append(
            {
                "jid": entry["jid"],
                "formula": entry["formula"],
                "structure": Atoms.from_dict(entry["atoms"]).pymatgen_converter(),
                "bandgap_optb88vdw": _value(entry, "optb88vdw_bandgap"),
                "bandgap_mbj": _value(entry, "mbj_bandgap"),
                "e_form": _value(entry, "formation_energy_peratom"),
            }
        )
        if limit is not None and len(rows) >= limit:
            break
    return rows
