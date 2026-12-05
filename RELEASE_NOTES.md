# lua-chem 1.0.0

The first stable release.  The API in [docs/api.md](docs/api.md) is now a
compatibility contract for the 1.x line.

## Added

- `chem.io.xyz.write` and `chem.save("out.xyz", system)`: one
  count/comment block per frame, preserving element symbols and coordinates,
  with a clear error when the System has no frames or no atoms;
- `chem.save` now accepts `opts.format`, matching `chem.load`, and its
  unknown-writer error lists the supported formats;
- a full public-API audit in `docs/api.md`: the compatibility promise, the
  real load/parse/write format lists, System frame/time/box access,
  `Topology:chain_ids`/`clone`, and the smaller helpers that were already
  public but undocumented.

## Changed

- `chem.scene.build` now validates `color_by` (`element`, `chain`,
  `residue`) and raises `chem.scene: unknown color_by ...` instead of
  silently falling back to element colours.

## Fixed

- `Measure.rmsd` and `Measure.superpose` reject point tables with different
  lengths instead of failing on a nil index, and `System:superpose_to`
  reports the same-atom-count error that `System:rmsd` already had;
- the README status table no longer calls finished trajectory readers and
  force-field energies next/planned, and its test count is current.

## Verification

- 163 dependency-free tests pass under LuaJIT (`./scripts/test.sh`);
- `luarocks lint lua-chem-1.0.0-1.rockspec` is clean;
- the LuaRocks install smoke test (`luarocks make --tree=... --deps-mode=none`)
  installs every module and loads `chem` from the tree;
- CI runs the suite on Ubuntu with LuaJIT, and the tag workflow verifies the
  tag, version, changelog and rockspec before creating the GitHub release.

## API stability

Within 1.x, new options, fields, formats and modules are additive; existing
documented names keep their meaning and argument order.  Deprecations are
announced one minor release ahead, and a breaking change requires 2.0.
Errors keep the `chem.<area>:` prefix.

## Carried over from 0.5.0

- solvent-accessible surface via marching tetrahedra, with the `surface`
  scene representation;
- Catmull-Rom cartoon ribbons, sp2 amide hydrogens and the DSSP-style
  secondary-structure assignment;
- prmtop and GROMACS `.top` force-field energies;
- the full structure, trajectory, analysis and cheminformatics surface.

## Limits

- XYZ stores no topology: bonds, residues and charges need a PDB or the
  original topology file.
- PDB is still the only writer that preserves topology and bonds.
- CHARMM PSF is supported as a topology; PSF force-field energy is not.
- SAS only (no SES), and SASA/minimum-image distances assume orthorhombic
  boxes.

## Install

```sh
luarocks --lua-version=5.1 make lua-chem-1.0.0-1.rockspec
```

# lua-chem 0.5.0

Solvent-accessible surfaces for LuaJIT.

## Molecular surface

- `chem.surface.sas(system, { step, probe, selection, frame })` inflates each
  atom by the probe radius (1.4 A by default) and extracts the zero isosurface
  of the distance field with **marching tetrahedra** — six tetrahedra per
  cell, no 256-case marching-cubes table;
- the field is stamped atom by atom into a regular grid (default 1.0 A),
  capped at four million cells with an error that asks for a larger `step`;
- the result carries flat nine-number triangles, the total area and the grid
  dimensions, all JSON-friendly;
- `chem.scene` exposes it as `{ kind = "surface", step = 0.8, probe = 1.4 }`:
  the representation gains `triangles`, `area` and a default colour.

## Viewer

- the `lua-notebooks` molecule extension builds a double-sided mesh with
  per-face normals from the triangle list and draws it with a translucent
  colour; the demo cell and `LUANB_SMOKE_MOLECULE` exercise the path.

## Verification

- 158 dependency-free tests (`./scripts/test.sh`);
- a single carbon matches the analytic 4 pi r^2 area within 7% at step 0.5 A;
- two overlapping atoms expose more than one but less than two spheres;
- the water shell is closed (every vertex is shared) and the grid limit has
  an error path;
- on the real 1U19 structure, step 1.5 A gives **54,336 triangles and
  13,292 A^2 in 0.86 s**; step 2.0 A gives 29,596 triangles, and the
  lua-notebooks viewer builds that mesh in 0.52 s and draws it as a single
  mesh in a real LÖVR window;
- CI runs the suite on Ubuntu with LuaJIT, and the lua-notebooks suite plus
  the LÖVR smoke stay green.

## Carried over from 0.4.0

- Catmull-Rom cartoon ribbons with class-dependent widths and continuous
  normals, plus the 26x faster hydrogen-bond prefilter;
- sp2 amide hydrogens, `E` ladders and `B` bridges validated on 1CRN/1U19;
- prmtop and GROMACS `.top` force-field energies;
- the full structure, trajectory, analysis and cheminformatics surface.

## Limits

- SAS only: no solvent-excluded surface (SES) and no smoothing/refinement pass,
  so coarse grids look faceted.
- Triangle count grows quickly with resolution: 54k triangles at 1.5 A for a
  5,547-atom protein.
- No long-range electrostatics, constraints or rigid-water algorithms.
- SASA and minimum-image distances assume orthorhombic boxes.

## Install

```sh
luarocks --lua-version=5.1 make lua-chem-0.5.0-1.rockspec
```
