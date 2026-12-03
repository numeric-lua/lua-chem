# lua-chem agent notes

Local rules for this repository; the organization-wide `../AGENTS.md` still
wins.

## Scope

`lua-chem` is the chemistry surface of the numeric-lua stack:

- molecular structure and trajectory I/O (PDB, mmCIF, XYZ, mol2, SDF, GRO,
  DCD, XTC/TRR, NetCDF);
- topology and coordinate models with 1-based indices;
- analysis over those models (RMSD, distances, angles, dihedrals, RMSF,
  contacts, SASA, clustering);
- force-field and topology formats (Amber prmtop/inpcrd, GROMACS top/itp,
  CHARMM psf);
- cheminformatics (SMILES/SMARTS, rings, fingerprints, descriptors);
- a viewer scene for `lua-notebooks`.

It is not a second tensor engine and must not grow one. Numerical work that
needs arrays belongs in `numlua`/`luatorch`; this package works on plain Lua
tables and only gains an optional `numlua` adapter for large arrays.

## Rules

- LuaJIT-compatible Lua 5.1 syntax, standard library only. No C, no FFI except
  for binary trajectory decoding (DCD/XTC/TRR), which stays isolated in
  `chem/io/`.
- Keep the Lua surface 1-based for atoms, residues, frames, chains, and
  selections, matching the numeric-lua convention.
- File formats stay byte-compatible with their specifications; document where
  a Lua convention (1-based) differs from the file format.
- Every parser and every measurement needs tests, including malformed input
  and the error path.
- Fixtures are small, hand-built, and committed; never commit real PDB
  downloads or generated trajectories larger than a few kilobytes.
- Do not modify sibling repositories. A shared lower layer requires the
  coordinator's decision.
- No releases, tags, version bumps, or package publishes without the
  coordinator.

## Checks

```sh
./scripts/test.sh
```

The suite must pass without network access, luarocks, or external rocks.

## Style

Match the existing modules: one concern per file, explicit validation with
`chem.<area>:` error prefixes, no globals except the test harness, comments
that explain format quirks rather than restating code.
