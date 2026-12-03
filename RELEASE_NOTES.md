# lua-chem 0.3.0

Secondary-structure and cartoon fidelity for LuaJIT.

## Structure assignment

- the amide hydrogen is now placed from the sp2 geometry of the nitrogen:
  opposite the bisector of the N-C(previous) and N-CA bonds, instead of a
  linear C->N estimate.  Real sheet contacts in 1CRN (O1...N35, O3...N33) went
  from weakly positive to about -2.9 kcal/mol, and the 1CRN helices now match
  the literature segments 7-18 and 23-30;
- isolated beta bridges are assigned `B`, as DSSP does, while `E` still
  requires a ladder of consecutive bridges;
- validation on real structures: 1U19 (5,547 atoms) gives 57% helix and eight
  isolated bridges; 1CRN gives two helices and four bridges.

## Viewer

- `chem.scene` cartoon segments are unchanged, so the scene format stays
  compatible;
- the `lua-notebooks` molecule extension now draws each segment as a
  double-sided triangle mesh with per-face normals (`lovr.graphics.newMesh` +
  `Pass:draw`), falling back to the older cylinder rails when the Mesh API is
  unavailable.

## Carried over from 0.2.0

- Kabsch-Sander secondary structure, cartoon ribbons, and force-field energy
  from Amber prmtop and GROMACS `.top`;
- PDB/mmCIF/XYZ/MOL2/SDF/GRO, DCD/NetCDF/XTC/TRR, prmtop/PSF/GROMACS top;
- RMSD, RMSF, contacts, SASA, SMILES/SMARTS, fingerprints, descriptors, 2-D
  layout and SVG.

## Verification

- 151 dependency-free tests (`./scripts/test.sh`);
- synthetic helix, strand-ladder and isolated-bridge geometries for secondary
  structure, plus a JSON-safety walk over cartoon scenes;
- the lua-notebooks suite and `LUANB_SMOKE_MOLECULE=1` cover both the mesh and
  the cylinder fallback paths;
- CI runs the suite on Ubuntu with LuaJIT.

## Limits

- Strand assignment is conservative: `E` needs a ladder, so short or bulged
  sheets may only produce `B`.
- No long-range electrostatics, constraints or rigid-water algorithms.
- GROMACS energies cover funct 1 and 2; other functions are counted, not
  evaluated.
- SASA and minimum-image distances assume orthorhombic boxes.
- 2-D layout is force-directed, not a conformer generator.

## Install

```sh
luarocks --lua-version=5.1 make lua-chem-0.3.0-1.rockspec
```
