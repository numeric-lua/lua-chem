# lua-chem

[![LuaRocks](https://img.shields.io/luarocks/v/mateus-m-reis/lua-chem)](https://luarocks.org/modules/mateus-m-reis/lua-chem)

Molecular structures, trajectories and cheminformatics for LuaJIT.

`lua-chem` is the chemistry surface of the numeric-lua stack. It reads and
writes molecular files, keeps topology and coordinates together, and computes
the measurements that MD analysis and structure viewers need. It is pure Lua
on top of LuaJIT: no C++ engine, no external rocks, and no second tensor
library.

```lua
local chem = require("chem")

local system = chem.load("protein.pdb")
print(system:summary())            -- 3207 atoms, 412 residues, 2 chains, ... [C2024 N540 O612 S8]

local ca = system:selected("name CA and protein")
print(#ca:select("all"), ca:distance(1, 2))   -- 412, 3.8

local fit = system:superpose_to(chem.load("reference.pdb"))
print(string.format("RMSD %.3f A", fit.rmsd))
```

Structures round-trip through PDB, XYZ, GRO, mmCIF, MOL2, SDF and Amber
inpcrd, with topology-only PSF output (`chem.save("out.pdb", system)`,
`chem.save("out.gro", system)`, `chem.save("out.cif", system)`,
`chem.save("out.mol2", system)`, `chem.save("out.sdf", system)`,
`chem.save("out.inpcrd", system)`, `chem.save("out.psf", system)`,
`chem.save("out.xyz", system, { title = "trajectory" })`); the writers emit
one frame block per frame (inpcrd stores one selected frame, PSF stores no
coordinates).

## Status

`1.0.0`. The core is in place and the documented API is stable:

| area | state |
| --- | --- |
| periodic table (118 elements, masses, radii, colours) | done |
| PDB reader and writer: ATOM/HETATM, CONECT, MODEL/ENDMDL, CRYST1 | done |
| mmCIF atom_site, models, covalent links, unit cell | done |
| mol2 (Tripos), SDF/molfile V2000, GRO | done |
| XYZ reader and multi-frame writer | done |
| topology model: atoms, residues, chains, bonds | done |
| NGL-style selection language | done |
| geometry: distance, angle, dihedral, centroid, COM, Rg | done |
| superposition (Horn quaternion) and RMSD | done |
| DCD, NetCDF, XTC and TRR trajectory readers (need a topology) | done |
| Amber prmtop + inpcrd, CHARMM PSF, GROMACS .top/.itp | done |
| SMILES parser/writer and molecular graph | done |
| Morgan/path fingerprints + Tanimoto/Dice | done |
| descriptors: formula, MW, HBD/HBA, rings, rotatable | done |
| SMARTS parser and substructure search | done |
| 2-D layout and SVG depiction | done |
| viewer scene (atoms, bonds, representations, camera) | done |
| secondary structure and spline-smoothed cartoon ribbons | done |
| force-field energy from prmtop and GROMACS top (bonds, angles, dihedrals, LJ, Coulomb) | done |
| solvent-accessible surface (marching tetrahedra) | done |
| lua-notebooks molecule renderer | next |
| viewer widget for lua-notebooks | planned |

## Stability

The `1.0.0` release freezes the public surface documented in
[docs/api.md](docs/api.md). Within the 1.x line, new options, fields, formats
and modules are additive; existing names keep their meaning and argument
order. Deprecations are announced one minor release ahead, and a breaking
change requires 2.0. Every parser, writer and measurement reports validation
failures with a `chem.<area>:` prefix.

## Install

From a checkout:

```sh
luajit -e 'package.path="./?.lua;./?/init.lua;"..package.path; print(require("chem")._VERSION)'
```

With LuaRocks:

```sh
luarocks --lua-version=5.1 make lua-chem-1.0.0-1.rockspec
```

## Tests

```sh
./scripts/test.sh            # 264 dependency-free tests
```

The suite needs only LuaJIT; fixtures are small hand-built PDB and XYZ files.
It also checks that the version, rockspec, changelog and docs name the same
release.

## Viewer

```lua
local scene = chem.scene.build(system, {
  frame = 1,
  representations = {
    { kind = "ball-and-stick", selection = "protein" },
    { kind = "licorice", selection = "hetero" },
  },
  color_by = "element",          -- or "chain", "residue"
})
-- notebook cell: return chem.scene.cell(system)
```

The scene is a plain table (numbers, strings, tables) ready for JSON: atoms
with coordinates, element, radius and colour, filtered bonds, per-
representation atom lists, a camera centre/radius and the frame's unit cell.

## Analysis

```lua
local rmsf = chem.analysis.rmsf(system)              -- aligned per-atom RMSF
local pairs = chem.analysis.contact_pairs(system, 4.0,
  { selection1 = "protein", selection2 = "resname LIG" })
local contacts = chem.analysis.contact_map(system, 4.0,
  { selection1 = "protein", selection2 = "resname LIG" })
local hbonds = chem.analysis.hbond_pairs(system, { cutoff = 2.5 })
local occupancy = chem.analysis.hbond_occupancy(system, { cutoff = 2.5 })
local matrix = chem.analysis.distance_matrix(system, 1, "name CA", "name CA")
local distance = chem.analysis.distance_series(system, 1, 2)
local angle = chem.analysis.angle_series(system, 1, 2, 3)
local dihedral = chem.analysis.dihedral_series(system, 1, 2, 3, 4)
local rmsd = chem.analysis.rmsd_matrix(system, { selection = "name CA" })
local series = chem.analysis.rmsd_series(system, { selection = "name CA" })
local rg = chem.analysis.radius_of_gyration(system, { selection = "protein" })
local pca = chem.analysis.pca(system, { selection = "name CA" })
local clusters = chem.analysis.cluster(system, 2.0, { selection = "name CA" })
local sasa = chem.analysis.sasa(system)             -- A^2 per atom + .total
```

DCD has no topology: pass one when loading.  The same options accept a PDB,
PSF, or prmtop, so the usual Amber and CHARMM pairs work directly.

```lua
local traj = chem.load("run.dcd", { topology = "system.psf" })
local system = chem.load_complex("system.prmtop", "system.inpcrd")
local topology = chem.load_topology("system.prmtop")
```

## Selection language

```
protein, nucleic, water, ion, hetero, polymer, backbone, sidechain
name CA,CA2      resname ALA,GLY     resseq 1-10,15
resindex 1-3     index 2,7           chain A,B
element C,N,O    segid PROA          within 5 of (protein)
byres (selection) bychain (selection) bonded to (selection)
and / or / not / parentheses
```

Indices are 1-based. `within` uses the first frame and needs coordinates;
`byres` and `bychain` expand a match to whole residues or chains, and
`bonded to` follows topology bonds.

## Roadmap

1. **Formats** — mmCIF, mol2, SDF, GRO, DCD/XTC/TRR/NetCDF.
2. **Analysis** — RMSF, contacts, hydrogen bonds, SASA, PCA, clustering, DSSP.
3. **Force fields** — Amber prmtop/inpcrd, GROMACS top/itp, CHARMM psf.
4. **Cheminformatics** — SMILES/SMARTS, rings and aromaticity, fingerprints,
   substructure search, descriptors, 2-D layout.
5. **Viewer** — scene export and a lua-notebooks molecule widget.

## License

BSD-3-Clause. See [LICENSE](LICENSE).
