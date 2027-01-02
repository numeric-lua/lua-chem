# lua-chem API

Version `1.0.0`. Everything is 1-based: atom indices, residue indices, frame
indices, chains, and selections. Coordinates are `{x, y, z}` tables in
Angstrom; angles are radians unless a function says otherwise.

## Compatibility

The `1.0.0` release freezes the public surface documented here: the `chem`
table, the module tables (`element`, `selection`, `measure`, `analysis`,
`molecule`, `smiles`, `fingerprint`, `descriptors`, `smarts`, `substructure`,
`layout`, `depict`, `scene`, `ss`, `ff`, `surface`, `io.*`), the `System` and
`Topology` methods, and the documented fields of the returned tables.

Within the 1.x line, additions (new options, fields, formats and modules) are
non-breaking; existing names keep their meaning and argument order.  A change
that removes or reinterprets a documented name requires a major version.
Errors keep the `chem.<area>:` prefix, so callers can distinguish validation
failures from Lua runtime errors.  Names starting with `_` (such as
`chem._VERSION`) and undocumented internals are not part of the contract.

## Loading

```lua
local chem = require("chem")
local system = chem.load("file.pdb")          -- dispatch on the extension
local system = chem.load("file.pdb", { format = "pdb" })
local system = chem.parse(text, "pdb")        -- from a string
local system = chem.system(atoms, coordinates)
```

`chem.load` reads `pdb`/`ent`, `xyz`, `cif`/`mmcif`, `mol2`, `mol`/`sdf`,
`gro`, `dcd`, `inpcrd` (with a topology), `nc`/`ncdf`/`netcdf`, `xtc` and
`trr`.  Unknown extensions raise `chem.load: no reader for ...` and list the
supported names.  `opts.format` overrides the extension.  PDB and mmCIF
readers keep blank-altloc atoms and the conformer named by `opts.altloc`
(default `"A"`; one character, validated with `chem.io.pdb:` /
`chem.io.mmcif:` errors).

Topology-only formats go through `chem.load_topology`: `prmtop`/`parm7`,
`psf` and `top`/`itp`.  `chem.parse(text, format)` covers the text formats
`pdb`/`ent`, `xyz`, `cif`/`mmcif`, `mol2`, `mol`/`sdf`, `gro`, `inpcrd`
(with `opts.topology`), `prmtop`, `psf` and `top`; binary trajectories have
to be loaded from disk.

`chem.system(atoms, coordinates)` builds a small System from `{name=...,
element=...}` atom tables and a coordinate frame, mainly for tests and
examples.

Every reader is also available as `chem.io.<format>.read(path[, opts])`; text
readers additionally expose `.parse(text[, opts])`.  `chem.io.sdf.read_all(path)`
returns every record of an SDF file as a list of Systems; `chem.load` on an
SDF returns the first record.  SDF property blocks (`> <NAME>` / value) are
stored in `topology.properties`.  `chem.io.sdf.read_molecule`/
`read_molecules` convert SDF records into `Molecule` objects via
`Molecule.from_system`, including their property maps.

Writing is available for PDB/ENT, XYZ, GRO, mmCIF, MOL2, SDF, inpcrd and PSF:

```lua
chem.save("out.pdb", system)          -- one MODEL per frame
chem.save("out.xyz", system, { title = "trajectory" })
chem.save("out.gro", system)          -- one GRO frame block per frame
chem.save("out.cif", system)          -- one atom_site model per frame
chem.save("out.mol2", system)         -- one MOLECULE block per frame
chem.save("out.sdf", system)          -- one V2000 record per frame
chem.save("coords.inpcrd", system)    -- one Amber coordinate frame
chem.save("out.psf", system)          -- topology only
chem.save("out.top", topology)        -- minimal GROMACS topology
chem.save("trajectory", system, { format = "xyz" })
```

The PDB writer keeps atoms, bonds, the unit cell, the title, `HEADER` text and
`REMARK` lines, preserves insertion code, altloc, occupancy, B-factor, segid,
element and formal charge columns, emits `TER` records between chains and
rejects systems without atoms or frames.  Integer bond orders 2 and 3 are
written as repeated `CONECT` records and read back by counting the larger
directed multiplicity of the pair (so a single bond written in both directions
still reads as order 1).  `opts.title`, `opts.header` and
`opts.remarks` override the topology metadata for that write; non-list
`opts.remarks` raises a `chem.io.pdb:` error.  Long titles are wrapped across
multiple `TITLE` records at word boundaries (70-column text width), so they
round-trip through the reader instead of being truncated.
`chem.io.pdb.read_molecule(path [, opts])` converts the first frame to a
`Molecule`; `chem.io.pdb.write_molecule(path, molecule [, coords, opts])`
writes a single frame with `CONECT` bonds, default layout coordinates and
implicit hydrogens unmaterialized.  The XYZ writer keeps only element
symbols, per-frame comments and coordinates, one count/comment block per
frame; it prefers `opts.title` over `system.frame_comments[frame]` and the
topology title, and raises `chem.io.xyz: system has no frames`
or `... no atoms` instead of writing a file the reader cannot load.
`chem.io.xyz.read_molecule(path [, opts])` converts the first frame to a
`Molecule`; `chem.io.xyz.write_molecule(path, molecule [, coords, opts])`
writes one block from the molecule's elements (implicit hydrogens are not
materialized) using layout coordinates by default.
`chem.io.xyz.parse_all(text [, opts])`/`read_all(path [, opts])` return one
single-frame `System` per block even when atom counts differ,
`read_molecules` converts each block to a `Molecule`, and
`write_molecules(path, records [, opts])` appends multiple
`Molecule`/`{ molecule, coords, title }` blocks; non-numeric XYZ coordinates
raise `chem.io.xyz:` errors.  The GRO writer emits
per-frame title (preferring `opts.title`, then `system.frame_comments[frame]`,
then the topology title), count, fixed-width atom and box lines per frame,
converts Angstrom to nm, and uses each frame's box or the topology unit cell;
rectangular cells use the three-value box line and triclinic cells use the
nine-value GROMACS vector order.  The reader converts both forms into
`{a, b, c, alpha, beta, gamma}` boxes, exposes the first box as
`topology.unit_cell`, keeps every box in `system.boxes`, and stores each
frame's title in `system.frame_comments`.  `chem.io.gro.read_molecule` and
`chem.io.gro.write_molecule(path, molecule [, coords, opts])` convert the
first frame; writing uses layout coordinates by default, optional `opts.box`,
and GRO carries no bond information.  `parse_all`/`read_all` return one
single-frame System per block even with differing atom counts,
`read_molecules` converts each block, and
`write_molecules(path, records [, opts])` appends multiple
`Molecule`/`{ molecule, coords, title, box }` blocks.  `opts.box` also overrides the written
cell for all GRO frames and the PDB/mmCIF system writers; a non-table box
raises `chem.io.<format>:` validation errors.
The mmCIF writer emits `_struct.title`, `_cell`, an `_atom_site` loop with
author and label identifiers, formal charges (`_atom_site.pdbx_formal_charge`)
and `_struct_conn` covalent links with `pdbx_value_order` (`sing`, `doub`,
`trip`, `arom`) and `conn_type_id` (`covale`/`disulf`, exposed as
`bond.conn_type`), so models, unit cell, title, charges, bond orders and
connection kinds round-trip through the reader.  `chem.io.mmcif.read_molecule` and
`write_molecule(path, molecule [, coords, opts])` convert the first frame and
preserve charges/bond orders, using layout coordinates by default.
`chem.io.mmcif.parse_all`/`read_all` parse independent `data_` blocks into
separate Systems, `read_molecules` converts each block, and
`write_molecules(path, records [, opts])` writes multiple
`Molecule`/`{ molecule, coords, title, box }` data blocks.  The MOL2 writer
emits one complete `MOLECULE`/`ATOM`/`BOND` block per frame with SYBYL atom
and bond types (including `.ar`/`ar` for aromatic bonds), charges and
residue names; MOL2 has no chain or insertion column, so `residue_index` is
written as `subst_id`.  Each `MOLECULE` block title is stored in
`system.frame_comments`, and the writer prefers `opts.title`, then the frame
comment, then the topology title.  `chem.io.mol2.read_molecule(path [, opts])`
converts the first MOL2 frame into a `Molecule`, preserving SYBYL `atom.type`
values; `chem.io.mol2.write_molecule(path, molecule [, coords, opts])`
serializes a `Molecule` as one MOL2 block, defaulting to `chem.layout.compute`
coordinates and preserving charges, aromatic bonds and `atom.type`.
`chem.io.mol2.write_molecules(path, records [, opts])` appends multiple
blocks from `Molecule` or `{ molecule, coords, title }` entries.
`parse_all(text [, opts])`/`read_all(path [, opts])` return one single-frame
`System` per `MOLECULE` block regardless of atom count, and
`read_molecules(path [, opts])` converts each block to a `Molecule`.  The SDF System writer emits one V2000 record per
frame with 3-D coordinates, bond order 4 for aromatic/order-1.5 bonds and
`M  CHG` lines; the reader maps SDF bond order 4 back to order 1.5.  Writers
also emit `opts.properties`, `topology.properties` or (for molecules)
`molecule.properties` as SDF property blocks after `M  END`, sorted by key.
The existing `chem.io.sdf.write_molecule` keeps its 2-D Molecule signature;
`chem.io.sdf.write_molecules(path, records [, opts])` appends multiple
records, where each item is a `Molecule` or
`{ molecule, coords, title, properties }`.  The
inpcrd writer emits a title, NATOM (plus optional time from
`system.times[frame]`/`opts.time`), 6F12.7 coordinates and an optional 3- or
6-value box; it stores a single frame and requires `opts.frame` when the
system has more than one frame.  `chem.io.inpcrd.write_molecule` writes one
molecule frame with layout coordinates/optional `opts.box`, and
`read_molecule` requires `opts.topology` just like the system reader because
inpcrd stores no atom names or bonds.  The PSF writer (`chem.io.psf.write`, also
via `chem.save`) accepts a `Topology` or a `System` and writes `!NTITLE`,
`!NATOM` and `!NBOND` sections with 4-character segid/residue/name/type
fields, charge/mass columns and empty angle/dihedral sections; coordinates are
not stored.  `chem.io.psf.read_molecule` and `write_molecule(path, molecule
[, opts])` convert between PSF topology and a `Molecule`, preserving atom
types, charges and bonds (PSF has no bond orders).  Unknown writer formats raise `chem.save: no writer for ...` with
the supported list.

## System

A `System` is a `Topology` plus zero or more coordinate frames.

```lua
system.topology, system.frames, system.times, system.boxes, system.frame_comments
system:n_atoms()
system:n_frames()
system:frame(i)                -- array of {x, y, z}
system:coordinates(i)          -- alias for frame(i)
system:xyz(i)                  -- flat {x1, y1, z1, x2, ...}
system:position(frame, atom)   -- x, y, z
system:add_frame(coordinates [, { time = t, box = cell, comment = text }])
system:subset(indices)         -- new System, frames included
system:transformed(fit)        -- new System with fit applied to all frames
system:summary()               -- "N atoms, R residues, ..."
system:mass(), system:charge()
```

`add_frame` accepts either an array of `{x, y, z}` points or a flat
`{x1, y1, z1, ...}` table, and records the optional time, box and per-frame
comment alongside the frame in `system.times`, `system.boxes` and
`system.frame_comments`.  `transformed(fit)` validates
a 3x3 numeric rotation and 3-value translation from `Measure.superpose`,
clones the topology, transforms every frame with `Measure.transform`, keeps
times, boxes and comments attached to their frames and leaves the source
System unchanged.  `subset` also carries those per-frame fields.

### Selections

```lua
system:select("protein and name CA")   -- array of 1-based atom indices
system:select("within 5 of (index 1)", { frame = 2 })
system:selected("hetero")              -- new System
system:selected("within 5 of (index 1)", { frame = 2 })
```

Grammar:

```
all | none | protein | nucleic | water | ion | hetero | polymer
backbone | sidechain | hydrogen
name <list> | resname <list> | resseq <ranges> | resindex <ranges>
index <ranges> | chain <list> | element <list> | segid <list>
insertion <list> | altloc <list>
within [image] <distance> of (<selection>)
byres (<selection>) | bychain (<selection>)
bonded to (<selection>)
<selection> and <selection> | <selection> or <selection> | not <selection>
( <selection> )
```

Lists are comma- or space-separated. Ranges are `1-10` or `1-10,15`; a
descending range is accepted and normalised. Keyword matching is
case-insensitive; atom names, insertion codes and altloc values are exact.

`within` needs coordinates, so `system:select(expr, opts)` uses the first
frame by default or `opts.frame` when given; `system:selected` forwards the
same options.  The optional `image` keyword wraps orthorhombic distances
through the selected frame's box, falling back to `topology.unit_cell` and
then raw distances.  `chem.selection.select(topology, expr, coords [, box])`
accepts the same optional box override explicitly.
`byres <selection>` expands the matched atoms to every atom with the same
`residue_index`; `bychain <selection>` expands to every atom of the matched
chains.  `bonded to <selection>` selects atoms directly connected by a
topology bond to any atom matching the inner selection.  All three accept
any nested selection (parentheses are optional around a single term), can be
combined with boolean operators, and `bonded` raises `chem.selection:` errors
when no topology bonds are available.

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
use `superpose_to` for a fitted RMSD. Both need systems with the same atom
count and raise `chem: ... same atom count` otherwise; `indices` narrows
which atoms enter the calculation. `superpose_to` returns:

```lua
{ rotation = {{...}, {...}, {...}}, translation = {x, y, z},
  rmsd = number, quaternion = {w, x, y, z} }
```

`chem.measure.transform(points, fit)` applies a returned fit.

## Topology

```lua
system.topology:atom(i)              -- name, element, symbol, mass, type, residue_*
system.topology:atom_by_name("CA" [, residue_index])
system.topology:residue(i)           -- name, chain, resseq, atoms
system.topology:residue_of(atom)     -- residue record containing atom
system.topology:residue_atoms(i)     -- copy of residue atom indices
system.topology:residue_by_id(chain, resseq [, insertion])
system.topology:chain_ids()          -- ordered chain identifiers
system.topology:chains()             -- {id, residues, n_atoms}
system.topology:add_atom{...}
system.topology:add_bond(i, j [, order])
system.topology:bond(i, j)           -- bond entry or nil
system.topology:is_bonded(i, j)      -- boolean
system.topology:bonds_of(atom)       -- incident bond entries
system.topology:neighbors(atom)      -- sorted unique bonded atom indices
system.topology:subset(indices)
system.topology:clone()
system.topology:summary()
system.topology.n_atoms
system.topology.unit_cell             -- {a, b, c, alpha, beta, gamma}
system.topology.title
system.topology.header                -- optional PDB HEADER text
system.topology.remarks               -- optional list of PDB REMARK texts
system.topology.properties            -- optional string map from SDF
```

The bond helpers validate atom indices with `chem.topology:` errors.  `bond`
is orientation-insensitive, `is_bonded` returns a boolean (false for an atom
paired with itself), `bonds_of` preserves `topology.bonds` order and
`neighbors` deduplicates and sorts bonded atom indices ascending.
`residue_of` returns the residue table for a validated atom index,
`residue_atoms` returns a copy of the residue's atom indices and validates the
residue index, and `residue_by_id` resolves chain/resseq/insertion through
the residue map (returning nil when absent).

## Elements

```lua
local element = chem.element.get("Fe")     -- or chem.element.get(26)
element.symbol, element.name, element.number, element.mass
element.covalent_radius, element.vdw_radius, element.color, element.color_hex
chem.element.from_atom_name("CA", "C", " CA ")   -- PDB columns 13-16 aware
chem.element.from_md_name("CA", "ALA")           -- GRO/PSF names without a column
chem.element.count()                             -- 118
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
m.inertia_tensor(points [, masses [, indices]])
m.principal_moments(points [, masses [, indices]])
m.bounding_box(points [, indices])
m.rmsd(a, b [, indices [, weights]])
m.superpose(mobile, reference [, indices])
m.plane(points [, indices])
m.transform(points, fit)
m.degrees(radians)
```

`inertia_tensor` returns `{ tensor, center, total_mass }` about the center of
mass (unit masses when `masses` is omitted) with non-negative mass validation;
`principal_moments` diagonalizes it and returns ascending `moments`,
deterministic unit `axes`, and the same tensor/center/mass fields.
`bounding_box` returns `{ min, max, center, size }` for all or selected
points, validating non-empty selections and numeric coordinates.

`plane` fits a least-squares plane through at least three points and returns
`{ centroid, normal, rmsd, max_deviation }`; the normal is a unit vector with
a deterministic sign, `rmsd` and `max_deviation` are distances in Angstrom,
and invalid/empty selections raise `chem.measure:` errors.  `rmsd` accepts an
optional 1-based `weights` table (missing entries default to 1), requires
non-negative numeric weights and positive total weight, and raises
`chem.measure:` errors for invalid weights.

## Chemistry

```lua
local mol = chem.from_smiles("c1ccccc1")
mol = chem.smiles.parse("CCO")
local text = chem.smiles.write(mol)   -- deterministic, non-canonical SMILES
local same = mol:to_smiles()          -- same serialization
local from_pdb = chem.from_system(system)  -- topology -> Molecule
local selected = chem.from_system(system, { selection = "protein" })
local from_top = chem.from_topology(topology) -- Topology -> Molecule
```

The parser understands the organic subset, aromatic lowercase atoms, branches,
ring closures (`1`-`9`, `%nn`), `- = # : /`, `.` components, `*`, and bracket
atoms with isotope, chirality, explicit hydrogens, charge and atom map class
(`[13CH3-]`, `[nH]`, `[NH4+]`, `[Fe+2]`, `[CH3:1]`; repeated signs such as
`++` are also accepted).  Stereochemistry is stored on the atom but not
interpreted; atom map classes are stored as `atom.map` (integer).  The writer
walks the graph deterministically from the lowest unvisited atom, emits ring
closures with `%nn` digits past nine, preserves isotopes, charges, explicit
hydrogens, chirality, atom maps and disconnected components, and raises
`chem.smiles:` errors for an empty or non-molecule input.

Molecule:

```lua
mol:formula()                  -- Hill order, hydrogens included
mol:molecular_weight()
mol:rings()                    -- smallest set of rings, each a list of atoms
mol:ring_count()
mol:ring_sizes()               -- sorted ring sizes
mol:ring_atoms()               -- sorted unique atoms belonging to rings
mol:atom_rings(atom)           -- rings containing atom
mol:aromatic_rings(), mol:aromatic_ring_sizes(), mol:aromatic_atoms()
mol:is_in_ring(atom)
mol:ring_bonds()               -- unique bond entries belonging to rings
mol:is_bond_in_ring(i, j)      -- boolean; validates atom indices
mol:neighbors(atom), mol:degree(atom)
mol:shortest_path(from, to)    -- inclusive 1-based atom indices, or nil
mol:topological_distance(from, to) -- bond count, or nil when disconnected
mol:bond(i, j)                 -- bond between i and j, or nil
mol:remove_bond(i, j)          -- new Molecule without that bond
mol:set_bond_order(i, j, order [, aromatic]) -- new Molecule, edited bond
mol:subset(indices)            -- new Molecule, atoms reindexed 1..n
mol:remove_atoms(indices)      -- new Molecule without the given atoms
mol:clone()                    -- independent copy
mol:fragments()                -- connected components as Molecules
mol:merge(other)               -- new Molecule: self followed by other
mol:hydrogen_count(atom)
mol:add_hydrogens()            -- copy with explicit H atoms
mol:remove_hydrogens()         -- copy without explicit H atoms
mol:rotatable_bonds()
mol:hydrogen_bond_donors(), mol:hydrogen_bond_acceptors()
mol:hydrogen_bond_donor_atoms(), mol:hydrogen_bond_acceptor_atoms()
mol:components(), mol:charge(), mol:heavy_atoms()
mol:to_smiles()
```

`shortest_path` returns a new list of atom indices from `from` to `to`
(inclusive), or nil when disconnected; `topological_distance` returns the
number of bonds on that path (`0` for the same atom) or nil when disconnected.
Both validate 1-based atom indices with `chem.molecule:` errors.

`subset` keeps bond order and aromaticity, remaps kept bonds to the new
1-based atom order, and preserves charge, isotope, explicit hydrogens,
chirality, atom map, format atom type (`atom.type`) and wildcard state; bonds
survive only when both endpoints are kept.  `remove_bond` and `set_bond_order`
leave the original molecule unchanged and return edited copies; both validate
atom indices and require an existing bond.  `set_bond_order` validates a
positive order and boolean `aromatic`, defaulting to order 1.5 when
`aromatic = true` and to `aromatic = true` for order 1.5.

`remove_atoms` returns a copy without the listed 1-based atoms, preserving
the relative order and attributes of the survivors and remapping bonds via
`subset`; it validates the list, range and repeated indices with
`chem.molecule:` errors.  `subset`, `clone` and `merge` preserve atom map
classes along with the other atom attributes.

`fragments` returns one independent `Molecule` per connected component,
ordered by the component's lowest atom index, preserving atom attributes and
internal bonds.  `merge` returns a new molecule with both graphs concatenated
(self first, then the other's atoms reindexed after `self.n_atoms`), leaving
both inputs unchanged and preserving atom/bond attributes.  `ring_sizes`
returns ascending ring sizes, `ring_atoms` sorted unique ring-membership atom
indices, and `atom_rings(atom)` the ring lists containing a validated 1-based
atom (raising `chem.molecule:` errors for out-of-range atoms).  `ring_bonds`
returns unique bond entries belonging to at least one ring ordered by atom
pair, and `is_bond_in_ring(i, j)` checks an existing bond through validated
atom indices.

`chem.from_system(system, [opts])` (also `chem.molecule.from_system`) builds
a `Molecule` from a `System` topology, optionally restricted by
`opts.selection`; `chem.from_topology(topology, [opts])` (also
`chem.molecule.from_topology`) does the same directly from a `Topology`
without coordinates.  Both preserve formal charges and bond orders, infer
aromatic atoms from aromatic/order-1.5 bonds, copies `topology.properties`
onto `molecule.properties`, uses `opts.name` or the topology title as the
molecule name, and validates the system/selection with `chem.molecule:`
errors.  Coordinates stay on the System.  `Molecule.new({ properties = ... })`,
`subset`, `clone` and `merge` keep independent property maps (merge overlays
the other molecule's keys).

`add_hydrogens` returns a new molecule where every implicit or bracket
hydrogen is materialised as an explicit H atom single-bonded to its parent;
the parent atoms get `explicit_hydrogens = 0` so `formula` and
`molecular_weight` match the input, and the operation is idempotent.
`remove_hydrogens` returns a copy with explicit H atoms and their bonds
removed; parent hydrogen counts are restored so formula, molecular weight,
charge and isotopes match the input, including charged bracket atoms.
`hydrogen_bond_donor_atoms()` and `hydrogen_bond_acceptor_atoms()` return
sorted 1-based atom-index lists using the same Lipinski N/O rules as the count
helpers.

Fingerprints and descriptors:

```lua
local fingerprint = chem.fingerprint.morgan(mol, { radius = 2 })
local paths = chem.fingerprint.path(mol, { max_length = 5 })
chem.fingerprint.tanimoto(a, b)
chem.fingerprint.dice(a, b)
chem.fingerprint.tversky(a, b, alpha, beta)
chem.fingerprint.symmetric_difference(a, b)
chem.fingerprint.size(fingerprint)
chem.fingerprint.from_smiles("CCO")

local d = chem.descriptors.calculate(mol)
-- formula, molecular_weight, heavy_atoms, hydrogens, charge, rings,
-- ring_sizes, aromatic_rings, aromatic_ring_sizes, aromatic_atoms,
-- rotatable_bonds, hbd, hba,
-- components, element_counts, heteroatoms, ring_atom_fraction,
-- aromatic_atom_fraction, heteroatom_fraction, ring_bond_fraction,
-- aromatic_bond_fraction, bond_counts
chem.descriptors.element_counts(mol)  -- symbol -> count (includes implicit H)
chem.descriptors.ring_sizes(mol)      -- sorted ring sizes
chem.descriptors.aromatic_ring_sizes(mol) -- sorted aromatic ring sizes
chem.descriptors.bond_counts(mol)     -- single/double/triple/aromatic/total
chem.descriptors.ring_atom_fraction(mol)
chem.descriptors.aromatic_atom_fraction(mol)
chem.descriptors.heteroatom_fraction(mol)
chem.descriptors.ring_bond_fraction(mol)
chem.descriptors.aromatic_bond_fraction(mol)
chem.descriptors.lipinski(mol)  -- MW/HBD/HBA rule, `pass`, `descriptors`,
                                -- `violations`
```

`ring_atom_fraction`, `aromatic_atom_fraction` and `heteroatom_fraction`
return heavy-atom fractions (0 when there are no heavy atoms) and validate
their molecule with `chem.descriptors:` errors; `ring_bond_fraction` and
`aromatic_bond_fraction` use total bonds as denominator (0 when bondless).
`calculate` includes all five fields.

`morgan` accepts a non-negative integer `radius` (default 2) and validates the
molecule/options with `chem.fingerprint:` errors.  `path` returns a hashed set
of atom invariants and simple bond paths up to
`max_length` edges (default 5), canonicalised against reversal; it raises
`chem.fingerprint:` errors for non-table options, a non-molecule, an empty
molecule or a non-positive-integer `max_length`.  `symmetric_difference` counts hashes
present in exactly one of two fingerprint sets.  `tanimoto` and `dice` accept
any two fingerprint sets and return 0 for two empty sets.  `tversky` accepts
optional non-negative `alpha`/`beta` weights (both default 1, matching
Tanimoto), returns 0 for zero denominator and validates fingerprint tables and
weights with `chem.fingerprint:` errors.

## Substructure search

```lua
chem.smarts.parse("c1ccccc1")          -- compiled pattern
chem.substructure.compile("C(=O)O")    -- same, named entry point
chem.substructure.match(mol, "C(=O)O") -- list of mappings
chem.substructure.match(mol, pattern, { limit = 100 })
chem.substructure.count(mol, pattern, { limit = 100 })
chem.substructure.contains(mol, "n1ccccc1")
chem.substructure.atoms(mol, "[R]")    -- matched target atoms, sorted
chem.match(mol, "C(=O)O")              -- boolean convenience
```

SMARTS support: element symbols (`C`) and aromatic symbols (`c`), broad
aromatic/aliphatic primitives (`a`, `A`), `*`, `#n`, `Dn`, `Xn` (total
connectivity), `xn` (ring-bond connectivity), `vn` (total valence including
implicit hydrogens), `Hn`, `Rn`, `rn` (with
`R0`/`r0` matching non-ring atoms), `+`/`-`/`+n`/`-n`, `!`
negation, `;` AND, `,` OR, combined expressions such as `[NH4+]` or `[CH2]`,
and the bond operators `- = # : ~`.  Branches, ring closures and `.` behave as
in SMILES.

Matching is a non-induced subgraph isomorphism: every pattern bond must exist
in the target, extra target bonds are allowed, and each target atom is used
once.  Symmetric patterns return one mapping per symmetry operation, so
benzene against benzene yields 12 matches.  `opts.limit` defaults to 1000 and
must be a positive integer; non-table options or invalid limits raise
`chem.substructure:` errors.  `count` returns the number of matches respecting
that limit, and `contains` validates options without mutating the caller's
table.

## Force-field energy

```lua
local ff = chem.ff.load("system.prmtop")      -- topology + all sections
local energy = chem.ff.energy(system, ff)    -- kcal/mol, frame 1 by default
local same = chem.energy(system, ff)         -- shorthand for chem.ff.energy
local series = chem.ff.energy_series(system, ff) -- one energy table per frame
energy.bonds, energy.angles, energy.dihedrals, energy.vdw,
energy.electrostatic, energy.total
```

Bonds use `k (r-r0)^2`, angles `k (theta-theta0)^2`, dihedrals
`(Vn/2)(1+cos(n phi-phase))`, Lennard-Jones `A/r^12 - B/r^6` and Coulomb
`332.0716 qi qj / r`.  `EXCLUDED_ATOMS_LIST` removes 1-2 and 1-3 pairs; 1-4
pairs come from the dihedrals and are divided by `SCEE_SCALE_FACTOR` and
`SCNB_SCALE_FACTOR` (or use the `LENNARD_JONES_14_*` coefficients when
present).  `opts.cutoff` skips non-bonded pairs beyond a distance and must be a
non-negative number; `opts.frame` defaults to 1 and must be an in-range frame,
`opts.details` must be boolean when present, `opts.minimum_image = true`
wraps non-bonded Amber/GROMACS pair distances through the frame box or
topology unit cell, and non-table options raise `chem.ff:` errors.
`chem.ff.energy_series` (also `chem.energy_series`) evaluates every frame,
forwarding non-frame options such as `cutoff`, and returns an array of energy
tables plus `means` (per numeric term) and `n_frames` metadata; it raises
`chem.ff:` errors for systems without frames.  Passing `opts.details = true`
adds `energy.details` with per-interaction lists `bonds`, `angles`,
`dihedrals` (atom indices plus `energy`) and `nonbonded` (`i`, `j`,
`distance`, `vdw`, `electrostatic`) for both Amber and GROMACS parameters;
the entries sum to the corresponding aggregate energy terms.

GROMACS topologies use the same interface:

```lua
local ff = chem.ff.load_top("system.top")
local energy = chem.ff.energy(system, ff)
```

Bonds and angles are harmonic with the 1/2 factor, proper dihedrals are
periodic (`funct 1`: phase degrees, k kJ/mol, multiplicity) and impropers are
harmonic (`funct 2`).  `nrexcl` excludes pairs within that many bonds; `[pairs]`
re-add the 1-4 interactions with `fudgeQQ`.  Lennard-Jones uses the atomtype
sigma/epsilon with the `[defaults]` combination rule.  Units are converted to
kcal/mol and Angstrom.  Interaction functions that are not implemented are
counted in `energy.unsupported` instead of being silently dropped.

## Molecular surface

```lua
local surface = chem.surface.sas(system, { frame = 1, step = 1.0,
  probe = 1.4, selection = "protein" })
surface.triangles   -- flat nine-number triangles
surface.area        -- A^2
surface.cells       -- grid dimensions
surface.reported    -- selected 1-based atom indices
surface.frame       -- frame evaluated
local series = chem.surface.sas_series(system, { step = 1.0 })
-- series[frame] = { frame, area, triangle_count, cells, reported }
```

The solvent-accessible surface inflates each atom by the probe radius (1.4 A
by default) and extracts the zero isosurface of the distance field with
marching tetrahedra on a regular grid.  Smaller `step` values give a more
accurate area and more triangles (default 1.0 A); the grid is capped at four
million cells.  Options, non-negative probe, positive step, frame and
non-empty selection are validated with `chem.surface:` errors.
`chem.surface.sas_series(system, opts)` evaluates every frame and returns
`{ frame, area, triangle_count, cells, reported }` entries plus `frames`,
`mean_area`, `probe`, `step`, `selection` and `reported` metadata without
retaining meshes.  For large proteins prefer `step` 1.5-2.0 A: the 5,547-atom
1U19 structure gives 54k triangles at 1.5 A and 30k at 2.0 A.  In a scene,
`{ kind = "surface", step = 0.8 }` attaches the mesh as `triangles` plus
`area` and a default colour.

## Secondary structure

```lua
local assignment = chem.ss.assign(system)        -- Kabsch-Sander H bonds
assignment.string        -- "CHHHHHHHHC..."
assignment.residues      -- residue index -> "H" | "E" | "B" | "C"
assignment.segments      -- {structure, start, finish}
assignment.bonds         -- donor residue -> acceptor residue -> energy
chem.ss.assign_series(system, { threshold = -0.5 }) -- one per frame
chem.ss.summary(assignment)   -- counts/fractions of H/E/B/C and segments
chem.ss.summary_series(series) -- per-frame summaries plus mean fractions
chem.ss.of(assignment, 12)                       -- letter, "C" when unassigned
chem.ss.hbond_energy(system, frame, residues, donor, acceptor)
```

Hydrogen positions are taken from the structure when present, otherwise
placed from the sp2 geometry of the nitrogen: opposite the bisector of the
N-C(previous) and N-CA bonds.  `opts.threshold` sets the hydrogen-bond energy
cutoff in kcal/mol (default -0.5; non-numeric values raise `chem.ss:`
errors).  `assign_series` evaluates every frame with the same threshold and
returns an array of assignments with `n_frames`/`threshold` metadata.
`summary(assignment)` returns `counts`/`fractions` per H/E/B/C class,
`total` residues and `segments` count; `summary_series(series)` returns one
summary per frame plus `mean_fractions`, `n_frames` and `threshold` metadata.
i -> i+4 bonds mark an alpha helix; mutual or
parallel non-local bridges form ladders (`E`) or isolated bridges (`B`);
everything else is coil.  On the real 1U19 structure this gives 57% helix and
eight isolated bridges; 1CRN gives helices 7-18 and 23-30 plus four bridges.

## Viewer scene

```lua
local scene = chem.scene.build(system, {
  frame = 1,
  selection = "all",              -- atoms included in the scene
  color_by = "element",           -- element, chain, residue
  representations = {
    { kind = "ball-and-stick", selection = "protein" },
    { kind = "licorice", selection = "hetero", radius = 0.12 },
  },
  title = "my system",
})
chem.scene.cell(system)           -- { scene = ... } for a notebook cell
```

Scene fields: `type = "molecule"`, `version`, `title` (`opts.title`, then
`system.frame_comments[frame]`, then `topology.title`), `frame`, `time`
(frame timestamp when present), `n_frames`, `n_atoms`, `atoms` (`x y z
element name residue residue_index chain radius color`), `bonds` (`i j
order`, only when both atoms are selected), `representations` (`kind`,
`radius`, `bond_radius`, `atoms`), `center`, `radius` and `cell` (the frame's
`system.boxes[frame]`, falling back to `topology.unit_cell`).  Selections
(including representation selections and `within` filters) are evaluated on
`opts.frame`; invalid option tables, frames or representation lists raise
`chem.scene:` errors.

Representation kinds and their defaults: `ball-and-stick` (0.28 / 0.10),
`licorice` (0.12 / 0.12), `spacefill` (1.0 / 0), `line` (0 / 0.03), and
`cartoon` (no sphere/bond radii).  A cartoon representation replaces `atoms`
with the CA indices and adds `segments`: one strip per contiguous secondary
structure, each with `structure`, `color`, `points` (cross-section vertices in
left/right pairs) and `quads`.  The CA trace is smoothed with a Catmull-Rom
spline (three samples per residue interval) and the ribbon half-width follows
the class: 1.1 A for helices, 0.9 A for strands and bridges, 0.7 A for coil,
interpolated across boundaries.

A `surface` representation runs `chem.surface.sas` on its own selection and
replaces `atoms` with the mesh, carrying `triangles`, `area` and a translucent
default colour.  An unknown representation kind raises
`chem.scene: unknown representation ...`; an unknown `color_by` raises
`chem.scene: unknown color_by ...` rather than silently using element colours.

Every value is JSON-serialisable: no functions, metatables or userdata.

## 2-D layout and depiction

```lua
local coords = chem.layout.compute(mol)          -- {x, y} per atom
chem.depict.svg(mol, coords, { title = "aspirin", scale = 40 })
chem.depict.write("aspirin.svg", mol, coords)
chem.io.sdf.write_molecule("aspirin.sdf", mol, coords)
```

`layout.compute` seeds rings as regular polygons, extends the rest from placed
neighbours, relaxes with Fruchterman-Reingold and normalises the mean bond
length to 1.  Disconnected fragments are placed side by side with a 1.5-unit
gap and the overall bounding box is centred; the result is deterministic.
It validates the molecule, option table and non-negative integer `iterations`
(default 300) with `chem.layout:` errors.  `chem.io.sdf.write_molecule` writes the
third coordinate when present (2-D layout tables keep z = 0), and
`chem.io.sdf.read_molecule`/`read_molecules` parse records back as
`Molecule`s preserving charges, bond orders and aromaticity.  `depict.svg` draws labelled heteroatoms,
double bonds as parallel lines, aromatic bonds with an inner dashed line, and
escapes the title; it needs no external assets.  `opts.show_carbons = true`
also labels neutral carbon atoms, and `opts.show_hydrogens = false` omits H
atoms and all bonds incident to them (including from the bounding box).
`opts.labels` maps 1-based atom indices to custom label text (escaped and
drawn even for carbon), validating the table and index range with
`chem.depict:` errors.  `depict.svg` also validates the molecule, coordinate
list (every atom needs numeric x/y coordinates), option table, positive
`scale` and non-negative `margin` with `chem.depict:` errors.

## Topologies

```lua
local topology = chem.load_topology("system.prmtop")     -- Amber prmtop
local topology = chem.load_topology("system.parm7")      -- same, Amber alias
local topology = chem.load_topology("system.psf")        -- CHARMM PSF
local topology = chem.load_topology("system.top")        -- GROMACS .top
local system = chem.load_complex("system.prmtop", "system.inpcrd")
```

The GROMACS reader follows `#include` files relative to the including file,
skips `#define`/`#ifdef` directives, instantiates every `[ molecules ]` entry
(with atom and residue offsets), and falls back to one instance of each
`[ moleculetype ]` when there is no `[ molecules ]` section.  `top`/`itp`
topologies share the `.top` reader.  For any other supported extension,
`load_topology` loads the file and returns its `.topology`.
`chem.io.prmtop.read_molecule(path [, opts])` and
`chem.io.top.read_molecule(path [, opts])` convert those topology-only
readers directly into `Molecule` objects via `Molecule.from_topology`.
`chem.io.top.write(path, topology_or_system [, opts])` (also through
`chem.save` with `top`/`itp`) writes a minimal topology-only GROMACS file with
atomtypes, one moleculetype, atoms, single bonds and one molecule entry;
`write_molecule(path, molecule [, opts])` converts a Molecule the same way.
Coordinates, force-field parameters and bond orders are not stored by the top
writer.

`load_topology` returns a Topology without coordinates.  `load_complex` reads
an Amber prmtop plus its inpcrd.  Both formats carry charges; Amber stores
them in units of 18.2223 e and they are converted on read.  MOL2 SYBYL types,
PSF atom types and Amber atom types are kept on `atom.type`, preserved by
`Topology:subset`/`clone`, and reused by the MOL2 and PSF writers when
present.  The inpcrd
writer keeps only coordinates/title/box (pass a topology to the reader), and
inpcrd `opts.topology` paths accept topology-only formats such as prmtop as
well as systems and structure files.

## Trajectories

```lua
local traj = chem.load("run.dcd", { topology = "system.pdb" })
traj:n_frames()
traj:frame(2)
traj:rmsd(traj, 2, 1)          -- frame 2 against frame 1
```

DCD, XTC, TRR and NetCDF are binary and need a topology (a System or a path);
`opts.format` overrides the extension.  XTC and TRR (GROMACS) also need a
topology; the XTC decoder implements the 3dfcoord compression (precision,
min/max integers, small-integer runs and the water-pair swap), and TRR reads
the uncompressed frames:

```lua
local traj = chem.load("run.xtc", { topology = "system.tpr" })
local traj = chem.load("run.trr", { topology = "system.psf" })
```

NetCDF (Amber) trajectories work the same way and carry times and cell
lengths when present:

```lua
local traj = chem.load("traj.nc", { topology = "system.prmtop" })
chem.io.netcdf.open("traj.nc")      -- header: dimensions, variables, attributes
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
chem.analysis.rmsf_by_residue(system, { selection = "name CA" })

chem.analysis.distance_matrix(system, frame, "name CA", "name CA",
  { minimum_image = true })
chem.analysis.distance_series(system, 1, 2,      -- Angstrom per frame
  { minimum_image = true })
chem.analysis.angle_series(system, 1, 2, 3)      -- radians per frame
chem.analysis.dihedral_series(system, 1, 2, 3, 4) -- radians per frame
chem.analysis.contact_pairs(system, 4.0, {
  selection1 = "protein",
  selection2 = "resname LIG",
  exclude_self = true,
  minimum_image = true,
})
chem.analysis.contact_series(system, 4.0, {
  selection1 = "protein", selection2 = "resname LIG",
})
chem.analysis.contact_map(system, 4.0, {
  selection1 = "protein",
  selection2 = "resname LIG",
  minimum_image = true,
})
chem.analysis.residue_contact_map(system, 4.0, {
  selection1 = "protein",
  selection2 = "resname LIG",
  minimum_image = true,
})
chem.analysis.residue_distance_matrix(system, {
  frame = 1, minimum_image = false,
  selection1 = "protein",
})
chem.analysis.distance_histogram(system, {
  cutoff = 10, bins = 50,
  selection1 = "protein", selection2 = "resname LIG",
})
chem.analysis.hbond_pairs(system, {
  frame = 1, cutoff = 2.5, min_angle_degrees = 120,
  selection = "protein",
})
chem.analysis.hbond_occupancy(system, { cutoff = 2.5 })
chem.analysis.minimum_image_distance(a, b, { a = 20, b = 20, c = 20 })
chem.analysis.sasa(system, { probe = 1.4, points = 92, selection = "protein" })
chem.analysis.sasa_by_residue(system, { points = 92, selection = "protein" })
chem.analysis.sasa_series(system, { points = 92, selection = "protein" })
chem.analysis.sasa_series_by_residue(system, { points = 92 })
chem.analysis.rmsd_matrix(system, {
  selection = "name CA",
  fit_indices = { 1, 2, 3 },
  align = true,
})
chem.analysis.rmsd_series(system, {
  reference = 1,             -- frame the series is measured against
  selection = "name CA",     -- atoms reported in the RMSD
  fit_indices = { 1, 2, 3 }, -- optional separate superposition atoms
  align = true,              -- false for raw coordinate RMSD
})
chem.analysis.radius_of_gyration(system, {
  selection = "protein",     -- atoms included
  mass_weighted = true,      -- false uses unit masses
})
chem.analysis.pca(system, {
  selection = "name CA",
  fit_indices = { 1, 2, 3 }, -- optional separate superposition atoms
  reference = 1,             -- reference frame for alignment
  align = true,              -- false uses raw coordinates
  components = 3,            -- capped to F-1 and 3*N
})
chem.analysis.pca_project(system, pca, { components = 2 })
chem.analysis.pca_reconstruct(pca, { frame = 1, components = 2 })
chem.analysis.cluster(system, 2.0, {
  selection = "name CA",
  fit_indices = { 1, 2, 3 }, -- optional separate superposition atoms
  align = true,              -- superpose each pair before RMSD
  linkage = "average",       -- average, single or complete
})
```

`sasa` is Shrake-Rupley; it returns per-atom areas in A^2 plus `total`,
`reported`, `probe`, `points` and `frame` metadata, and every atom occludes
even when it is not reported.
It validates its options table, non-negative `probe`, positive-integer
`points`, valid frame and non-empty selection with `chem.analysis:` errors.
`sasa_by_residue` groups the reported per-atom areas by `residue_index` into
`{ index, name, atoms, total, mean, max }` entries ordered by residue, plus
`total`, `reported`, `probe`, `points` and `frame` metadata; all atoms still
occlude.
`sasa_series` evaluates the same Shrake-Rupley calculation on every frame and
returns total areas per frame with `mean`, `reported`, `probe` and `points`
metadata, validating options, frames, selection, probe and point count.
With `opts.per_atom = true`, `values.atoms[frame]` holds the reported atom
areas keyed by 1-based atom index plus `total`, and `values.per_atom` is
true.  `sasa_series_by_residue` groups those frame areas by `residue_index`
into `{ index, name, atoms, values, mean, max }` entries ordered by residue,
with `frames`, `mean` (mean total area per frame), `reported`, `probe` and
`points` metadata.

`rmsf` returns an array of per-atom values plus `mean` and the reported
indices; it validates options, reference range, non-empty selection,
`fit_indices` list/range and boolean `align`, needing at least three fit atoms
for alignment.  `rmsf_by_residue` groups those reported atoms by `residue_index`
into `{ index, name, atoms, mean, max }` entries ordered by residue, plus
`reported` atom indices and the mean of residue means; empty selections raise
`chem.analysis:` errors.  `contact_pairs` returns `{i, j, min, max, frames}`
entries, one per unordered pair.  `contact_series` returns the number of
unique contacting pairs per frame with `mean`, `frames`, `cutoff`, `first`,
`second`, `exclude_self` and `minimum_image` metadata.  `contact_map` returns a rows x columns matrix of fractions
of frames in which each selected pair is within `cutoff` Angstrom, with
`first`, `second`, `frames`, `cutoff`, `exclude_self` and `minimum_image`
metadata; both contact helpers accept `opts.minimum_image = true` to wrap
orthorhombic distances through the frame box or topology unit cell and
validate cutoff/options.  `contact_map` also validates frame count and
non-empty selections.  `residue_contact_map` uses the same options but groups
atoms by `residue_index`, counting a contact when any atom pair between two
residues is within cutoff; metadata `residues1`/`residues2` hold
`{index, name, chain, atoms}` entries and `exclude_self` skips same-residue
diagonal cells.  `distance_histogram` accumulates all selected pair distances
up to `cutoff` (default 10 A) into `bins` equal intervals (default 20), with
`edges`, `pairs`, `frames`, `first`, `second`, `exclude_self`,
`minimum_image` and `normalize` metadata; options, cutoff, bins and selection
are validated.  With `normalize = true`, `probability` (counts divided by
`pairs`) and `density` (probability divided by bin width) arrays are added.
`residue_distance_matrix` returns minimum atom-pair distances in Angstrom
between residue groups in one frame, with `residues1`/`residues2`, `frame`
and `minimum_image` metadata and validation of options, frame and selections.
`hbond_pairs` detects explicit-hydrogen hydrogen bonds in
one frame from topology bonds: donors are N/O/S bonded to H, acceptors are
N/O/F/S, the H...acceptor distance must be at most `cutoff` (default 2.5 A),
the D-H...A angle at least `min_angle_degrees` (default 120), and covalent
donor/acceptor or hydrogen/acceptor pairs are excluded.  `opts.selection`
restricts donor parent atoms and acceptors (the hydrogen follows its donor)
and must be non-empty; `hbond_occupancy` forwards it.  It returns
`{donor, hydrogen, acceptor, distance, angle}` entries (angle radians) with
`frame`, `cutoff` and `min_angle_degrees` metadata.  `hbond_occupancy`
evaluates every frame with the same geometry options and aggregates each
donor-hydrogen-acceptor triple into `{ donor, hydrogen, acceptor, frames,
frequency, first_frame, min_distance, max_distance, mean_distance,
min_angle, max_angle, mean_angle }`
entries ordered by first appearance, plus `frames`, `cutoff` and
`min_angle_degrees` metadata.
`distance_series`, `angle_series` and `dihedral_series`
return one value per frame with `mean` and the participating `atoms` indices;
angles and dihedrals use radians and the IUPAC dihedral convention, and atom
indices are validated against the topology (1-based, integer, in range).
`distance_matrix` and `distance_series` accept an optional options table with
`minimum_image = true`, wrapping orthorhombic distances through the frame box
or topology unit cell; non-table options raise `chem.analysis:` errors.

`rmsd_matrix` returns the symmetric frame-by-frame RMSD matrix (diagonal 0)
with `reported`, `fit_indices` and `align` fields; with `align = false` it
uses raw coordinate RMSD instead of pairwise Horn superposition.  Alignment
needs at least three selected or fit atoms when there is more than one frame.
`opts.fit_indices` selects separate superposition atoms for each pair.
`rmsd_matrix`, `rmsd_series`, `pca` and `cluster` validate their options
tables and boolean `align` values with `chem.analysis:` errors.

`rmsd_series` returns one RMSD value per frame relative to `opts.reference`
(default frame 1, where the value is 0), with `mean`, `reference`, `reported`,
`fit_indices` and `align` fields.  `opts.fit_indices` selects separate atoms
for superposition before evaluating the RMSD over `opts.selection`; it
defaults to the reported atoms and is validated for non-empty in-range lists.
`radius_of_gyration` returns one radius of gyration per
frame in Angstrom, with `mean`, `reported` and `mass_weighted` fields; masses
come from the topology unless `mass_weighted = false` (unit masses).
`radius_of_gyration_by_residue` groups the reported atoms by `residue_index`
into `{ index, name, atoms, values, mean, max }` entries ordered by residue,
with `frames`, `reported` and `mass_weighted` metadata.  `rmsd_by_residue`
uses the same grouping for per-residue RMSD against `opts.reference` after
global `opts.fit_indices` superposition (unless `align = false`), returning
`frames`, `reference`, `reported`, `fit_indices` and `align` metadata.  These functions
validate options, frame count, non-empty selection, boolean `mass_weighted`
and reference range with `chem.analysis:` errors.

`pca` aligns selected frames to `opts.reference` (unless `align = false`),
building the frame Gram matrix `D D^T/(F-1)` instead of the 3N x 3N covariance,
and eigensolves it with Jacobi; it needs at least two frames and, when
aligning, at least three selected or fit atoms.  `opts.fit_indices` selects
separate superposition atoms, defaulting to the reported atoms.  It returns
descending `eigenvalues` (variance in A^2), `eigenvectors` as flat 3*N
displacement arrays, `projections[frame][component]` scores, flat `mean`
coordinates, `variance_ratio` and `cumulative_variance_ratio` for the returned
components, `total_variance` (trace of the frame Gram matrix), `n_components`,
`reported`, `fit_indices`, `fit_reference` (flat fit-atom coordinates in the
reference frame), `align` and `reference`; `opts.components`
(default 3) is capped to `F-1` and `3*N`.  This Gram formulation is intended
for modest frame counts.  `pca_project(system, pca [, opts])` projects frames
onto the stored basis (aligning to `fit_reference` when the PCA was aligned)
and returns `projections[frame][component]` plus `frames`, `n_components`,
`reported`, `fit_indices` and `align`; `pca_reconstruct(pca [, opts])`
returns `{x, y, z}` points for `opts.frame` (default 1) using at most
`opts.components` modes, plus `frame`, `components` and `reported` metadata.

`cluster` builds the same pairwise frame RMSD matrix (after Horn superposition
unless `align = false`) and merges frames with hierarchical clustering while
the linkage distance is at most `cutoff` (in Angstrom).  `opts.linkage` is
`"average"` (UPGMA, default), `"single"` (minimum inter-cluster distance) or
`"complete"` (maximum inter-cluster distance); unknown values raise
`chem.analysis:` errors.  It returns `clusters` (sorted lists of 1-based frame
indices ordered by first frame), `assignment` (frame -> 1-based cluster
index), `representatives` (cluster -> medoid frame with lowest mean
intra-cluster RMSD, ties broken by lowest frame index), `n_clusters`, `cutoff`,
`linkage`, `reported` (selected atom indices), `fit_indices` (superposition
atoms), `rmsd` (symmetric frame-by-frame matrix) and `merges` (accepted
merges in order, each `{ left, right, distance, size }` with sorted frame
lists).  Alignment needs at least
three selected or `opts.fit_indices` atoms when there is more than one frame.
`chem.analysis.cluster_silhouette(cluster_result)` returns per-frame silhouette
scores in [-1, 1] (singleton or single-cluster cases score 0) plus `mean`,
`n_frames` and `n_clusters` metadata.

## Errors

Every parser, writer and measurement validates its input and raises a Lua
error with a `chem.<area>:` prefix, for example
`chem.io.pdb: no ATOM or HETATM records found`,
`chem: bond (5, 99) refers to a missing atom`,
`chem: superpose_to needs systems with the same atom count`,
`chem.measure: rmsd needs points with the same count (3 and 4)`,
`chem.scene: unknown color_by 'element_name' ...`, or
`chem.io.xyz: system has no frames`.
