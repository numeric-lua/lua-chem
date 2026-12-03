# lua-chem API

Version `0.1.0`. Everything is 1-based: atom indices, residue indices, frame
indices, chains, and selections. Coordinates are `{x, y, z}` tables in
Angstrom; angles are radians unless a function says otherwise.

## Loading

```lua
local chem = require("chem")
local system = chem.load("file.pdb")          -- dispatch on the extension
local system = chem.load("file.pdb", { format = "pdb" })
local system = chem.parse(text, "pdb")        -- from a string
```

Supported formats in 0.1.0: `pdb`, `ent`, `xyz`, `cif`, `mmcif`,
`mol2`, `mol`, `sdf`, `gro`. Unknown extensions raise
`chem.load: no reader for ...`.

`chem.io.sdf.read_all(path)` returns every record of an SDF file as a list
of Systems; `chem.load` on an SDF returns the first record.

Writing is available for PDB:

```lua
chem.save("out.pdb", system)          -- one MODEL per frame
```

## System

A `System` is a `Topology` plus zero or more coordinate frames.

```lua
system:n_atoms()
system:n_frames()
system:frame(i)                -- array of {x, y, z}
system:xyz(i)                  -- flat {x1, y1, z1, x2, ...}
system:position(frame, atom)   -- x, y, z
system:subset(indices)         -- new System, frames included
system:summary()               -- "N atoms, R residues, ..."
system:mass(), system:charge()
```

### Selections

```lua
system:select("protein and name CA")   -- array of 1-based atom indices
system:selected("hetero")              -- new System
```

Grammar:

```
all | none | protein | nucleic | water | ion | hetero | polymer
backbone | sidechain | hydrogen
name <list> | resname <list> | resseq <ranges> | resindex <ranges>
index <ranges> | chain <list> | element <list> | segid <list>
within <distance> of (<selection>)
<selection> and <selection> | <selection> or <selection> | not <selection>
( <selection> )
```

Lists are comma- or space-separated. Ranges are `1-10` or `1-10,15`; a
descending range is accepted and normalised. Keyword matching is
case-insensitive; atom names are exact.

`within` needs coordinates, so `system:select` uses the first frame.

### Measurements

```lua
system:distance(i, j [, frame])
system:angle(i, j, k [, frame])
system:dihedral(i, j, k, l [, frame])
system:centroid([frame [, indices]])
system:center_of_mass([frame [, indices]])
system:radius_of_gyration([frame [, indices]])
system:rmsd(other [, frame [, other_frame [, indices]]])
system:superpose_to(other [, frame [, other_frame [, indices]]])
```

`dihedral` follows the IUPAC sign convention. `rmsd` does **not** superpose;
use `superpose_to` for a fitted RMSD. `superpose_to` returns:

```lua
{ rotation = {{...}, {...}, {...}}, translation = {x, y, z},
  rmsd = number, quaternion = {w, x, y, z} }
```

`chem.measure.transform(points, fit)` applies a returned fit.

## Topology

```lua
system.topology:atom(i)              -- name, element, symbol, mass, residue_*
system.topology:atom_by_name("CA" [, residue_index])
system.topology:residue(i)           -- name, chain, resseq, atoms
system.topology:chains()             -- {id, residues, n_atoms}
system.topology:add_atom{...}
system.topology:add_bond(i, j [, order])
system.topology:subset(indices)
system.topology:summary()
system.topology.unit_cell             -- {a, b, c, alpha, beta, gamma}
system.topology.title
```

## Elements

```lua
local element = chem.element.get("Fe")     -- or chem.element.get(26)
element.symbol, element.name, element.number, element.mass
element.covalent_radius, element.vdw_radius, element.color, element.color_hex
chem.element.from_atom_name("CA", "C", " CA ")   -- PDB columns 13-16 aware
```

## Measure

```lua
local m = chem.measure
m.distance(a, b)
m.angle(a, b, c)
m.dihedral(a, b, c, d)
m.centroid(points [, indices])
m.center_of_mass(points, masses [, indices])
m.radius_of_gyration(points, masses [, indices])
m.rmsd(a, b [, indices])
m.superpose(mobile, reference [, indices])
m.transform(points, fit)
m.degrees(radians)
```

## Errors

Every parser and measurement validates its input and raises a Lua error with
a `chem.<area>:` prefix, for example `chem.io.pdb: no ATOM or HETATM records
found` or `chem: bond (5, 99) refers to a missing atom`.
