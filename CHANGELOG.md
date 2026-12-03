# Changelog

All notable changes to `lua-chem` are recorded here.

## 0.5.0 — 2026-12-03

### Added

- solvent-accessible surface: `chem.surface.sas` inflates atoms by the probe
  radius and extracts the zero isosurface with marching tetrahedra on a
  regular grid, returning flat triangles, area and grid size; the `surface`
  scene representation carries the mesh for the viewer, and the grid is capped
  with a clear error asking for a larger step.

## 0.4.0 — 2026-12-03

### Added

- cartoon ribbons now follow a Catmull-Rom spline through the CA trace (three
  samples per residue interval) instead of straight segments, and their width
  follows the secondary-structure class (1.1 A helix, 0.9 A strand/bridge,
  0.7 A coil) with smooth transitions at class boundaries;

### Fixed

- consecutive carbonyl-derived ribbon normals are flipped when their dot
  product is negative, so the strip cannot twist between residues; the 1CRN
  and 1U19 cartoons report zero twisted quads;

### Performance

- hydrogen-bond assignment pre-filters residue pairs by the O...N distance
  (only pairs within 5 A can reach the -0.5 kcal/mol threshold); assignment on
  the 1U19 structure drops from 0.24 s to 0.009 s with identical letters, and
  cartoon scene construction drops to 0.04 s;

## 0.3.0 — 2026-12-03

### Fixed

- secondary-structure hydrogen positions now use the sp2 geometry of the
  nitrogen (opposite the N-C and N-CA bisector) instead of a linear
  C->N estimate; real sheet bonds in 1CRN went from weak positives to
  -2.9 kcal/mol, and the 1CRN helices now match 7-18 and 23-30;
- isolated beta bridges are assigned `B` (as in DSSP) instead of being
  reported as strands or dropped; `E` still requires a ladder.

## 0.2.0 — 2026-12-03

### Added

- force-field energy from Amber prmtop parameters: bonds, angles, periodic
  dihedrals, Lennard-Jones and Coulomb with `EXCLUDED_ATOMS_LIST`, 1-4
  scaling from `SCEE`/`SCNB` (or the 1-4 LJ coefficients) and an optional
  cutoff;
- GROMACS `.top` energy evaluation: harmonic bonds and angles, periodic and
  harmonic impropers, 1-4 `[ pairs ]` with `fudgeQQ`, atomtype combination
  rules, `nrexcl` exclusions derived from the bond graph, and an explicit
  `unsupported` count for interaction functions that are not implemented;
- secondary-structure assignment with Kabsch-Sander hydrogen bonds: donor
  hydrogens from the structure or estimated along C->N, i -> i+4 helix
  detection, mutual/parallel strand bridges, per-residue letters and
  contiguous segments;
- `cartoon` scene representation: CA trace frames from the carbonyl oxygen,
  ribbon cross-sections split per secondary-structure segment, structure
  colours, and JSON-ready strip points/quads.

## 0.1.0 — 2026-12-03

### Added

- periodic table with 118 elements: IUPAC masses, Cordero covalent radii,
  Bondi/Alvarez van der Waals radii, and CPK colours;
- PDB reader: `ATOM`/`HETATM` fixed columns, `CONECT` bonds, `MODEL`/`ENDMDL`
  frames, `CRYST1` unit cell, `TITLE`, altloc filtering, charge parsing, and a
  whitespace fallback for unpadded files;
- XYZ reader with multi-frame support;
- mmCIF/PDBx reader: `_atom_site` loop with author/label identifiers, altloc
  filtering, per-model frames, `_struct_conn` covalent links, and `_cell`;
- Tripos MOL2 reader with SYBYL-type element mapping, partial charges, and
  substructure residues;
- MDL SDF/molfile V2000 reader with `M  CHG` charges and multi-record
  `read_all`;
- GROMACS GRO reader with nm-to-Angstrom conversion, multi-frame files, and
  ion/protein element heuristics;
- topology model (`Topology`) with atoms, residues, chains, bonds, subsets,
  mass and charge sums, and a one-line summary;
- `System` model tying a topology to one or more coordinate frames, with
  subsetting, geometry helpers, and trajectory-wide RMSD and superposition;
- NGL-style selection language: keyword, value, boolean, parenthesised, and
  `within` selections;
- geometry primitives: distance, angle, IUPAC dihedral, centroid,
  mass-weighted centre of mass, radius of gyration, raw RMSD, and Horn
  quaternion superposition;
- PDB writer with `MODEL` frames, `CONECT`, `CRYST1` and a read/write round
  trip;
- DCD trajectory reader over FFI: Fortran record walking, float32 X/Y/Z
  blocks, unit cells, and a required topology because DCD stores no atoms;
- Amber prmtop reader: %FLAG/%FORMAT decoding, POINTERS, atom names, masses,
  Amber charges converted from 18.2223 e units, residue pointers, both bond
  sections, and BOX_DIMENSIONS;
- Amber inpcrd reader with optional box and a required topology;
- CHARMM PSF reader with !NATOM and !NBOND and segid chains;
- GROMACS .top/.itp reader: atomtypes, moleculetypes, atoms, bonds, #include
  resolution, and [ molecules ] instantiation with atom/residue offsets;
- `chem.load_topology` and `chem.load_complex`, and DCD/inpcrd can pair with
  prmtop or PSF topology files;
- SMILES parser (organic subset, aromatic atoms, branches, ring closures,
  components, wildcards, and bracket isotopes/charges/hydrogens);
- molecular graph with implicit hydrogens, Hill formula, molecular weight,
  smallest ring set, aromatic ring counting, rotatable bonds, and Lipinski
  donor/acceptor counts;
- SMARTS parser with atom primitives (#n, Dn, Hn, Rn, rn, charge, negation,
  AND/OR lists, combined [NH4+]-style expressions) and bond operators;
- substructure search by backtracking subgraph isomorphism, with `contains`,
  `match`, `atoms` and a `chem.match` convenience;
- deterministic 2-D layout: ring polygons, neighbour seeding and a
  Fruchterman-Reingold relaxation normalised to unit bond length;
- viewer scene builder: atoms with element radii and colours, filtered bonds,
  per-representation selections (ball-and-stick, licorice, spacefill, line),
  camera centre/radius and unit cell, all JSON-serialisable for lua-notebooks;
- SVG depiction with element colours, double/aromatic bond rendering, charge
  labels and escaped titles;
- SDF writer for molecules with 2-D coordinates and `M  CHG` charges;
- Morgan-style circular fingerprints with Tanimoto similarity;
- descriptors and a Lipinski rule helper;
- NetCDF classic reader (CDF-1/CDF-2, big-endian): header dimensions,
  attributes and variables, fixed and record variables with the interleaved
  record stride, plus an Amber trajectory adapter that reads `coordinates`,
  `time`, `cell_lengths` and `cell_angles`;
- XTC reader with the GROMACS 3dfcoord decoder (precision, min/max integers,
  small-integer runs, the water-pair swap, <=9-atom raw frames), validated
  against a real 5,547-atom trajectory;
- TRR reader for the uncompressed GROMACS layout (title header, prologue,
  natoms/step/time/lambda, box, float32 coordinates), cross-checked against
  XTC on the same run;
- shared big-endian binary helpers (`chem.io.binary`) used by NetCDF, XTC and
  TRR;
- `chem.analysis` with aligned RMSF, distance matrices, contact pairs across
  frames, minimum-image distances for orthorhombic boxes, and Shrake-Rupley
  SASA;
- dependency-free test harness with 134 tests over every reader, selection,
  geometry, and trajectory behaviour.
