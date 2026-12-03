# lua-chem 0.1.0

Molecular structures, trajectories and cheminformatics for LuaJIT.

This is the first release: a dependency-free chemistry layer for the
numeric-lua stack, built on plain Lua tables and LuaJIT only.

## Structure and trajectories

- `chem.load` / `chem.parse` / `chem.save` with format inference;
- PDB and mmCIF readers (altlocs, models as frames, CONECT/_struct_conn,
  unit cells) and a PDB writer;
- XYZ, Tripos MOL2, MDL SDF (multi-record), GROMACS GRO readers;
- DCD, NetCDF classic (Amber), XTC and TRR trajectories, all attached to a
  topology.  XTC implements the GROMACS 3dfcoord decompression and TRR the
  uncompressed frame layout; both are validated against a real 5,547-atom
  GROMACS run, including a cross-check of the two decoders against each
  other;
- Amber prmtop + inpcrd and CHARMM PSF topologies, GROMACS .top/.itp with
  `#include` resolution and `[ molecules ]` instantiation;
- an NGL-style selection language: keywords, names, residue ranges, chains,
  elements, `within`, boolean operators and parentheses.

## Analysis

- distance, angle, IUPAC dihedral, centroid, centre of mass, radius of
  gyration, raw RMSD and Horn quaternion superposition;
- aligned RMSF around the mean position, distance matrices, cross-frame
  contact pairs with min/max/count, minimum-image distances for orthorhombic
  boxes, and Shrake-Rupley SASA.

## Chemistry

- SMILES parser (organic subset, aromatic atoms, branches, ring closures,
  components, wildcards, bracket isotopes/charges/hydrogens);
- molecular graph with implicit hydrogens, Hill formula, molecular weight,
  approximate SSSR rings, aromatic ring counts, rotatable bonds and Lipinski
  donors/acceptors;
- Morgan-style circular fingerprints with Tanimoto similarity, descriptors
  and a Lipinski rule helper;
- SMARTS parser and backtracking substructure search;
- deterministic 2-D layout, standalone SVG depiction and SDF output.

## Viewer

`chem.scene.build(system)` returns a JSON-ready scene with atoms, bonds,
representations and a camera. `lua-notebooks` renders it through its built-in
`molecule` extension, which draws spheres and cylinders in the 3-D viewport.

## Verification

- 134 dependency-free tests (`./scripts/test.sh`);
- every parser is tested against a committed fixture; the NetCDF fixture is
  produced by an independent encoder, and the XTC/TRR fixtures are the first
  frame of nglview's MIT-licensed `md_1u19` trajectories;
- CI runs the suite on Ubuntu with LuaJIT.

## Limits

- SASA and minimum-image distances assume orthorhombic boxes.
- TRR support covers the GROMACS title-header layout; older runs without that
  header are rejected explicitly rather than misread.
- No force-field energy evaluation or parameter editing.
- 2-D layout is force-directed, not a full conformer generator.

## Install

```sh
luarocks --lua-version=5.1 make lua-chem-0.1.0-1.rockspec
```
