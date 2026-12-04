"""pymatgen Structure -> DSL string, via pyxtal's Wyckoff analysis."""

from pyxtal import pyxtal

from dsl.decode import LATTICE_PARAMS, SETTING

_PARAM_INDEX = {"a": 0, "b": 1, "c": 2, "alpha": 3, "beta": 4, "gamma": 5}


def encode(structure, tol=1e-3, decimals=4):
    """Symmetrize `structure` and write it as a DSL string."""
    xtal = pyxtal()
    xtal.from_seed(structure, tol=tol, style=SETTING)

    para = xtal.lattice.get_para(degree=True)
    names = LATTICE_PARAMS[xtal.group.lattice_type]
    lattice = " ".join(f"{n}={para[_PARAM_INDEX[n]]:.{decimals}f}" for n in names)

    sites = []
    for site in xtal.atom_sites:
        free = site.wp.get_free_xyzs(site.position)
        coords = "".join(f" {x:.{decimals}f}" for x in free)
        sites.append(f"{site.specie} {site.wp.get_label()}{coords}")

    return f"SG {xtal.group.number} | {lattice} | " + " ; ".join(sites)
