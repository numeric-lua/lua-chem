# lua-chem 0.2.0

Molecular structures, trajectories, force-field energies and cheminformatics
for LuaJIT.  This release adds secondary structure, cartoon ribbons and
force-field energy evaluation on top of 0.1.0.

## Secondary structure and cartoon

- `chem.ss.assign` assigns alpha helices and extended strands from
  Kabsch-Sander hydrogen bonds: donor hydrogens come from the structure when
  present and are otherwise estimated along the previous residue's C->N
  direction.  The result carries per-residue letters, contiguous segments and
  the bond map with energies.
- `chem.scene` gained a `cartoon` representation: ribbon cross-sections are
  built from the CA trace with frames taken from the carbonyl oxygen, split
  per secondary-structure segment, coloured by class and exported as
  JSON-ready points and quad counts.
- The `lua-notebooks` molecule extension draws those strips as two cylinder
  rails plus a rung per cross-section.

## Force-field energies

- `chem.ff.load` + `chem.ff.energy` evaluate Amber prmtop parameters: bonds
  `k(r-r0)^2`, angles `k(theta-theta0)^2`, periodic dihedrals, Lennard-Jones
  `A/r^12 - B/r^6` and Coulomb `332.0716 qi qj / r`, with
  `EXCLUDED_ATOMS_LIST`, 1-4 `SCEE`/`SCNB` scaling (or the 1-4 LJ
  coefficients) and an optional cutoff.
- `chem.ff.load_top` + `chem.ff.energy` evaluate GROMACS `.top` files:
  harmonic bonds and angles, periodic proper dihedrals (phase, k,
  multiplicity), harmonic impropers, `[ pairs ]` 1-4 terms with `fudgeQQ`,
  atomtype combination rules and `nrexcl` exclusions derived from the bond
  graph.  Interaction functions that are not implemented are counted in
  `energy.unsupported` instead of being dropped silently.
- Energies are reported in kcal/mol with distances in Angstrom.

## Still in place from 0.1.0

- structure model and selections, PDB/mmCIF/XYZ/MOL2/SDF/GRO, PDB and SDF
  writers;
- DCD, NetCDF, XTC and TRR trajectories with a required topology;
- Amber prmtop/inpcrd, CHARMM PSF and GROMACS top/itp topologies;
- RMSD, Horn superposition, RMSF, contacts, distance matrices,
  minimum-image distances and Shrake-Rupley SASA;
- SMILES, SMARTS, molecular graphs, rings, Morgan fingerprints, descriptors,
  Lipinski rules, 2-D layout, SVG depiction and SDF output.

## Verification

- 150 dependency-free tests (`./scripts/test.sh`);
- synthetic helix and antiparallel strand geometries for secondary structure,
  and a JSON-safety walk over cartoon scenes;
- prmtop fixtures with known bond, angle, dihedral, 1-4 and exclusion terms,
  plus a GROMACS top fixture with known bond, angle, dihedral, pair and
  exclusion terms;
- XTC and TRR were validated against a real 5,547-atom GROMACS run (51 frames,
  worst per-atom disagreement 0.04 A between the two decoders);
- CI runs the suite on Ubuntu with LuaJIT.

## Limits

- No long-range electrostatics (PME/Ewald), constraints or rigid-water
  algorithms: energies are plain pair sums with an optional cutoff.
- GROMACS energies cover funct 1 bonds/angles/proper dihedrals and funct 2
  impropers; other functions are counted, not evaluated.
- Strand assignment requires laddered bridges and is deliberately
  conservative; helices are the primary validated signal (the real 1U19
  structure gives 57% helix and no isolated strands).
- SASA and minimum-image distances assume orthorhombic boxes.
- TRR support covers the GROMACS title-header layout; older runs without that
  header are rejected explicitly.
- 2-D layout is force-directed, not a conformer generator.

## Install

```sh
luarocks --lua-version=5.1 make lua-chem-0.2.0-1.rockspec
```
