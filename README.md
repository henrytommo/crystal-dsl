# crystal-dsl

A compact dsl for crystal structures. A crystal is written
as its space group, only the free lattice parameters, and its Wyckoff sites:

```
SG 62 | a=5.470 b=7.650 c=5.380 | Ca 4c 0.030 0.980 ; O 8d 0.300 0.050 0.700
```

The same crystal always gives the same string, whatever the input used.

## Install

```bash
pip install -e .
pip install -e ".[test]"    # tests
```

## Use

```python
from crystal_dsl import encode, decode, DSLError

text = encode("NaCl.cif")    # or a pymatgen Structure; any file pymatgen reads
structure = decode(text)     # pymatgen Structure; raises DSLError if invalid
structure.to(filename="out.cif")
```

Disordered structures (partial occupancies) are not supported (yet!)

## Test

```bash
pytest
```

The first run downloads the JARVIS dft_3d dataset into `data/inputs/jarvis/`.
