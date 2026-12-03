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
`mol2`, `mol`, `sdf`, `gro`, `dcd`, `inpcrd` (with a topology), `prmtop`
and `psf` (topology only). Unknown extensions raise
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

## Topologies

```lua
local topology = chem.load_topology("system.prmtop")     -- Amber prmtop
local topology = chem.load_topology("system.psf")        -- CHARMM PSF
local system = chem.load_complex("system.prmtop", "system.inpcrd")
```

`load_topology` returns a Topology without coordinates.  `load_complex` reads
an Amber prmtop plus its inpcrd.  Both formats carry charges; Amber stores
them in units of 18.2223 e and they are converted on read.

## Trajectories

```lua
local traj = chem.load("run.dcd", { topology = "system.pdb" })
traj:n_frames()
traj:frame(2)
traj:rmsd(traj, 2, 1)          -- frame 2 against frame 1
```

DCD carries coordinates only; `opts.topology` may be a System or a path.  The
reader walks the Fortran records, so fixed atoms and unit-cell blocks are
handled.  Coordinates are float32 little-endian; big-endian files are
rejected.

## Analysis

```lua
chem.analysis.rmsf(system, {
  reference = 1,             -- frame used as the reference
  selection = "name CA",     -- atoms reported
  fit_indices = { 1, 2, 3 }, -- atoms used for the fit
  align = true,              -- false to skip superposition
})

chem.analysis.distance_matrix(system, frame, "name CA", "name CA")
chem.analysis.contact_pairs(system, 4.0, {
  selection1 = "protein",
  selection2 = "resname LIG",
  exclude_self = true,
})
chem.analysis.minimum_image_distance(a, b, { a = 20, b = 20, c = 20 })
chem.analysis.sasa(system, { probe = 1.4, points = 92, selection = "protein" })
```

`sasa` is Shrake-Rupley; it returns per-atom areas in A^2 plus `total` and
the reported indices, and every atom occludes even when it is not reported.

`rmsf` returns an array of per-atom values plus `mean` and the reported
indices.  `contact_pairs` returns `{i, j, min, max, frames}` entries, one per
unordered pair.

## Errors

Every parser and measurement validates its input and raises a Lua error with
a `chem.<area>:` prefix, for example `chem.io.pdb: no ATOM or HETATM records
found` or `chem: bond (5, 99) refers to a missing atom`.
