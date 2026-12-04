# notes

# sources
grammar prompting for dsl: https://arxiv.org/pdf/2305.19234

# aims
create a dsl to simplify .cif crystal structures. embed this to embeddings space, and use this embeddings space to estimate properties (e.g. band gap). use a small llm to write the dsl.
to start with: create a dsl, convert real crystal structures to this, parse, and confirm that the same crystal is created.

# dataset
using jarvis (dft_3d). bear in mind estimated properties and 0 K, start with this and expand later. more structures have bandgap_optb88vdw, but looks like this is often far from actual bandgap (lower than usual). including also bandgap_mbj, but fewer structures have this.

# encode
- this is the module that converts the raw structures from jarvis to the dsl. starting with a simple dsl then can tweak if necessary.
- input is a pymatge structure (data type). pyxtal finds the space group (tol is the tolerance within which atoms may be slightly off position)
- xtal = pyxtal(), xtal.from_seed(structure):
    - the structure is symmetrised, putting atoms on exact positions
    - converts to the standard cell i pyxtal's default setting (jarvis stores stuff as primitve cell, but to get wyckoff coords need to convert to conventional)
    - additionally, the dsl (atm) only includes the space group number nd wyckoff label, not the axis origins/settings etc. so need to make sure both encode and decode use the same setting (using pyxtal default, but explicitly stored as SETTING just for clarity)
    - groups atoms into orbits: each set of symmetry equiv atoms becoms an atom site, with type, wyckoff pos, and pos
- tol: weigh up between being too large (snapping distorted structures to simpler ones), and too small (slight variations in the dft calcs lead). would be interesting to look at disorder later on and see how that affects things. an alternative dsl that deals with disorder? (the dataset so far is all ordered strcutres, so this will come in a later iteration)
- encode then reads from the structure to get the lattice params
    - to keep the dsl as simple as possible, only record the free params. e.g. for a cubic crystal, only one lattice param (as all are equal lengths). in decode, the rest are inferred by symmetry
    - 2 benefits: shorter, and the llm model (when we get to that) won't generate an implausible structure, such as a cubic cell with a != b
- sites
    - move sites to standard form and wraps coords into 0, 1
- then outputs the encoding. this is the conventional cell (so output may be larger than input cell).
    - important to note: the encoding isn't unique, as depending on the origin, the same crystal can several strings. using pyxtal defaults so that encode and decode match, but we don't want this for the embeddings (i.e. same crystal could have more than one embedding)
- decimal = 4, or 0.0001. can probs use less resolution to make things simpler as this is very small compared to the coords within a cell ** changed this to decimal = 3


# decode
- turns dsl string into pymatgen structure
- e.g.: "SG 62 | a=5.47 b=7.65 c=5.38 | Ca 4c 0.03 0.98 ; O 8d 0.30 0.05 0.70"
- there is setup: LATTICE_PARAMS gives rules on which params are present (e.g. cubic only has a). follows pyxtal conventions
- lark parses by removing the meaningless tokens (like "|"), then makes a tree - print(_PARSER.parse(dsl_str).pretty())
start
  62
  lattice
    param
      a
      5.47
    param
      b
      7.65
    param
      c
      5.38
  site
    Ca
    4c
    0.03
    0.98
  site
    O
    8d
    0.30
    0.05
    0.70

    printing at each step of the parser:
[Token('LATNAME', 'a'), Token('NUMBER', '5.47')]
[Token('LATNAME', 'b'), Token('NUMBER', '7.65')]
[Token('LATNAME', 'c'), Token('NUMBER', '5.38')]
[('a', 5.47), ('b', 7.65), ('c', 5.38)]
[Token('ELEMENT', 'Ca'), Token('WYCKOFF', '4c'), Token('NUMBER', '0.03'), Token('NUMBER', '0.98')]
[Token('ELEMENT', 'O'), Token('WYCKOFF', '8d'), Token('NUMBER', '0.30'), Token('NUMBER', '0.05'), Token('NUMBER', '0.70')]
[Token('INT', '62'), {'a': 5.47, 'b': 7.65, 'c': 5.38}, ('Ca', '4c', [0.03, 0.98]), ('O', '8d', [0.3, 0.05, 0.7])]
- validate() then checks that the content makes sense:
    - checks space group (i.e. between 1 and 230)
    - the lattice params match the crystal system, i.e. if orthorhombic contains a, b, c (no missing/extra params)
    - for each site, the wyckoff label must exist in the space group (using pyxtal), and num of free coords match
- _full_lattice then fills in the params that the dsl skips.
- in decode(), there is also a final %1 so that all coords are within 0,1 in case symmetry operations put them outside

# one-to-many
currently, a crystal input doesn't have jsut one unique output. if atoms are in a different starting position, they may end up with a valid, but different, encoded output. this means that when we get to the embeddings part, the same crystal can be embedded several ways, so the same crystal might be predicted a different property depending on its input type, which we don't want. now, instead, encode lists out all strings and just picks the first one alphabetically, so the same each time.



todo
- make the same crystal give same encoded output regardless of origin site
- extend validate in decode so that atoms on the same position, atoms too close together, physically impossible structures and non-valid elements raise an error
- possible bug in the grammar: could set more than one param, e.g. if a=5.0, a=6.0, when parsing it would be overwritten. can check this in the validate step in decode
