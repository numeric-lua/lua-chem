# lua-chem 0.4.0

Smoother, more informative cartoon ribbons.

## Cartoon geometry

- the CA trace is sampled with a **Catmull-Rom spline** (three samples per
  residue interval) instead of straight segments, and the carbonyl-derived
  ribbon normal is re-orthogonalised against the spline tangent at every
  sample;
- the ribbon **half-width follows the secondary-structure class**: 1.1 A for
  helices, 0.9 A for strands and bridges, 0.7 A for coil, interpolated across
  class boundaries so the transition is gradual;
- the scene schema is unchanged: `segments` still carry `structure`, `color`,
  `points` (left/right pairs) and `quads`, so the `lua-notebooks` mesh
  renderer consumes the new geometry without modification.

## Verification

- 151 dependency-free tests (`./scripts/test.sh`), including the spline
  resampling count, the helix and coil widths, and the JSON-safety walk;
- on the real 1U19 structure the cartoon resamples 345 CAs into **1,032 quads
  across 39 strips** (344 quads before), and the LÖVR mesh path draws all 39
  without errors;
- the lua-notebooks suite and `LUANB_SMOKE_MOLECULE=1` remain green.

## Carried over from 0.3.0

- sp2 amide hydrogens, `E` ladders and `B` isolated bridges, validated on
  1CRN and 1U19;
- triangle-mesh cartoon rendering with cylinder fallback;
- prmtop and GROMACS `.top` force-field energies;
- the full structure, trajectory, analysis and cheminformatics surface.

## Limits

- The spline is interpolating, not curvature-limited; very sharp turns may
  still crease.
- Strand assignment stays conservative (`E` needs a ladder).
- No long-range electrostatics, constraints or rigid-water algorithms.
- SASA and minimum-image distances assume orthorhombic boxes.

## Install

```sh
luarocks --lua-version=5.1 make lua-chem-0.4.0-1.rockspec
```
