"""A compact text format for crystal structures: space group, free lattice
params, and Wyckoff sites.

    >>> from crystal_dsl import encode, decode
    >>> text = encode("NaCl.cif")      # 'SG 225 | a=5.640 | Cl 4a ; Na 4b'
    >>> structure = decode(text)       # pymatgen Structure
"""

from crystal_dsl.decode import DSLError, decode, parse, validate
from crystal_dsl.encode import encode

__all__ = ["DSLError", "decode", "encode", "parse", "validate"]
