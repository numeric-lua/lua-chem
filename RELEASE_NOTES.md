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
