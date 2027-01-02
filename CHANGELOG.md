# Changelog

All notable changes to `lua-chem` are recorded here.

## Unreleased

### Added

- `chem.io.gro.write` and `chem.save("out.gro", system)`: multi-frame GRO
  output with GROMACS fixed-width atom columns, Angstrom-to-nm conversion,
  title sanitisation, per-frame box lines (falling back to the topology unit
  cell) and validation errors for empty systems; the GRO reader now parses
  box lines into `system.boxes` and exposes the first box as
  `topology.unit_cell`;
- `chem.io.mmcif.write` and `chem.save("out.cif", system)`: mmCIF output
  with `_struct.title`, `_cell`, an `_atom_site` loop carrying author and
  label identifiers per model, and `_struct_conn` covalent links; the mmCIF
  reader now also reads `_struct.title`;
- `chem.io.mol2.write` and `chem.save("out.mol2", system)`: one complete
  Tripos MOLECULE/ATOM/BOND block per frame with SYBYL element types,
  aromatic `ar` bonds, partial charges, residue ids and names, plus empty
  system validation;
- `chem.analysis.cluster(system, cutoff, opts)`: pairwise frame RMSD matrix
  (optionally superposed with `align = true`, the default), average-linkage
  clustering with selection support, and `clusters`/`assignment`/
  `n_clusters`/`cutoff`/`reported`/`rmsd` results;
- `chem.smiles.write(mol)` and `Molecule:to_smiles()`: deterministic,
  non-canonical SMILES serialization covering branches, aromatic and
  disconnected atoms, ring closures (including `%nn`), isotopes, charges,
  explicit hydrogens and chirality;
- PDB writer fidelity: atom lines now round-trip insertion code, altloc,
  occupancy, B-factor, segid, element and formal charge columns, `TER`
  records separate chains, the reader keeps the selected altloc, and empty
  systems are rejected with `chem.io.pdb:` errors;
- `chem.io.sdf.write` and `chem.save("out.sdf", system)`: one complete V2000
  record per frame with 3-D coordinates, aromatic bond order 4, formal
  charges and title, plus empty system validation; the SDF reader now maps
  aromatic bond order 4 to `1.5`;
- selection language `byres (<selection>)` and `bychain (<selection>)`:
  expand matched atoms to their full residues or chains, work inside boolean
  expressions and `within`, and raise `chem.selection:` errors when topology
  context is unavailable or the inner selection is empty;
- `Molecule:subset(indices)`, `Molecule:clone()` and `Molecule:bond(i, j)`:
  subgraph extraction with reindexed bonds and preserved atom attributes,
  independent copies, orientation-insensitive bond lookup, and explicit
  validation for bad index lists, out-of-range or repeated atoms;
- `chem.analysis.rmsd_matrix(system, opts)`: symmetric frame-by-frame RMSD
  matrix with `selection` and `align` options, `reported`/`align` metadata,
  explicit empty-selection and frame-count errors, and shared implementation
  with `chem.analysis.cluster`;
- GRO triclinic box support: the reader converts nine-value GROMACS box
  vectors into `{a, b, c, alpha, beta, gamma}` (rectangular three-value boxes
  also carry 90-degree angles), and the writer emits nine vectors for
  triclinic cells and three lengths for rectangular cells;
- `chem.from_system(system [, opts])` and `Molecule.from_system`: build a
  `Molecule` from a `System` topology with optional selection, preserving
  charges and bond orders and inferring aromatic atoms from order-1.5 bonds;
- `Molecule:fragments()` and `Molecule:merge(other)`: split connected
  components into independent Molecules and concatenate molecular graphs with
  reindexed bonds, preserving charges, isotopes, aromaticity and explicit
  hydrogens;
- `chem.analysis.rmsd_series(system, opts)` and
  `chem.analysis.radius_of_gyration(system, opts)`: per-frame RMSD against a
  chosen reference frame (aligned or raw) and per-frame mass-weighted or unit
  radius of gyration, both with selections, means and explicit validation;
- `chem.fingerprint.path(mol, opts)` and `chem.fingerprint.dice(a, b)`:
  hashed atom/path fingerprints up to `max_length` bonds with reversal
  canonicalisation, plus Dice similarity for any fingerprint sets;
- `chem.io.inpcrd.write`, `chem.save("out.inpcrd", system)` and
  `chem.parse(text, "inpcrd", { topology = ... })`: Amber coordinate output
  with title, optional time, 6F12.7 coordinates, 3/6-value box and
  `opts.frame` selection for single-frame output; the reader now keeps the
  optional time and accepts topology-only file paths for `opts.topology`;
- selection language `bonded to (<selection>)`: selects atoms directly
  connected by topology bonds to the inner selection, propagates topology
  context through boolean/`byres`/`bychain`/`within` nesting, and raises
  `chem.selection:` errors when bond context is unavailable;
- `chem.analysis.distance_series`, `angle_series` and `dihedral_series`:
  per-frame geometry series with `mean` and participating `atoms` metadata,
  IUPAC dihedral radians, and 1-based atom-index validation;
- `Molecule:add_hydrogens()`: returns an independent copy with implicit and
  bracket hydrogens materialised as explicit single-bonded H atoms, preserving
  formula, molecular weight, charges, isotopes and being idempotent;
- `Topology:bond(i, j)`, `Topology:is_bonded(i, j)`, `Topology:bonds_of(atom)`
  and `Topology:neighbors(atom)`: topology bond adjacency helpers with
  orientation-insensitive lookup, sorted unique neighbor indices and
  `chem.topology:` out-of-range validation;
- `chem.io.psf.write` and `chem.save("out.psf", system)`: CHARMM/X-PLOR PSF
  topology output with title, atom charge/mass/segid/residue columns and bond
  pairs, accepting a `Topology` or `System`, rejecting empty topologies and
  round-tripping through the PSF reader;
- `chem.analysis.hbond_pairs(system, opts)`: explicit-hydrogen hydrogen-bond
  geometry for one frame with donor/acceptor element rules, H...acceptor
  cutoff, D-H...A minimum angle, covalent-pair exclusion and metadata;
- `Molecule:ring_sizes()`, `Molecule:ring_atoms()` and
  `Molecule:atom_rings(atom)`: ring-size reports, sorted unique ring atom
  indices and per-atom ring membership with 1-based validation;
- PDB reader `opts.altloc` (default `"A"`): selects which single-character
  conformer is kept alongside blank altlocs, validates the option with
  `chem.io.pdb:` errors, and avoids creating empty frames when all atoms are
  filtered out;
- `chem.depict.svg` options `show_carbons` and `show_hydrogens`: label
  neutral carbons, or hide explicit H atoms and their bonds and bounding-box
  contribution, while keeping default depiction unchanged;
- `chem.analysis.pca(system, opts)`: essential-dynamics PCA using the frame
  Gram matrix, with selection/reference/alignment/component options,
  eigenvalues, flat eigenvectors, frame projections and mean coordinates;
- `chem.ff.energy_series(system, ff, opts)` and `chem.energy_series`:
  per-frame force-field energy tables with option forwarding, per-term
  `means` and `n_frames` metadata, for both Amber and GROMACS parameters;
- mmCIF reader `opts.altloc` (default `"A"`): keeps blank altlocs plus the
  selected single-character conformer, stores the chosen altloc on atoms,
  validates `chem.io.mmcif:` option errors and rejects files with no atoms
  left after filtering;
- `Molecule:remove_hydrogens()`: returns a copy without explicit H atoms and
  their bonds, restoring parent explicit/implicit hydrogen counts so formula,
  molecular weight, charges and isotopes match the input and reversing
  `add_hydrogens` while preserving SMILES for normal molecules;
- `System:transformed(fit)`: returns a new System with cloned topology and a
  superposition fit applied to every frame, preserving times/boxes and
  validating the 3x3 rotation and 3-value translation;
- `chem.analysis.cluster` linkage option: `average` (default UPGMA), `single`
  and `complete` inter-cluster distances, validation of unknown linkage names
  and a `linkage` field in the result;
- `Molecule:remove_atoms(indices)`: returns a copy without the listed 1-based
  atoms, preserving survivor order/attributes and remapping bonds, with list,
  range and duplicate validation;
- `chem.io.sdf.read_molecule`/`read_molecules` and 3-D `write_molecule`:
  convert SDF records to Molecules (preserving charges, bond orders and
  aromaticity) and write the third coordinate when coordinates provide it;
- `Topology:residue_of(atom)`, `Topology:residue_atoms(index)` and
  `Topology:residue_by_id(chain, resseq [, insertion])`: residue navigation
  with atom/residue validation, copied atom-index lists and insertion-aware
  lookup;
- `chem.analysis.contact_map(system, cutoff, opts)`: per-pair frame contact
  occupancy matrix with selections, optional self-pairs, metadata fields and
  cutoff/frame/selection validation;
- `chem.measure.plane(points [, indices])`: least-squares plane fit returning
  centroid, deterministic unit normal, RMSD and maximum deviation with
  minimum-point and index validation;
- `chem.analysis.sasa_series(system, opts)`: per-frame Shrake-Rupley total
  SASA series with mean, reported atoms, probe/points metadata and option
  validation;
- topology atom type metadata: MOL2, PSF and Amber prmtop readers store their
  format atom types on `atom.type`, topology subset/clone preserve them, and
  MOL2/PSF writers reuse stored types when present;
- SDF property blocks: readers store `> <NAME>` blocks in
  `topology.properties` (including multiline values), `Topology:subset`/`clone`
  copy them, and System/Molecule writers emit `topology.properties` or
  `opts.properties` sorted by key;
- SMILES atom map classes: bracket `:n` classes parse into `atom.map`, survive
  `Molecule:subset`/`clone`/`merge`, and the SMILES writer emits them back in
  brackets;
- `chem.ff.energy` `opts.details = true`: per-interaction bond, angle,
  dihedral and nonbonded contribution tables for Amber and GROMACS
  parameters, with energies summing to the aggregate terms;
- `chem.layout.compute` disconnected fragments: components are placed side by
  side with a fixed 1.5-unit gap and the combined bounding box is centred;
- expanded descriptor report: `element_counts`/`ring_sizes`/`heteroatoms`
  fields in `chem.descriptors.calculate`, standalone
  `chem.descriptors.element_counts` and `ring_sizes` helpers, and Lipinski
  `violations` names;
- `chem.analysis.rmsf_by_residue(system, opts)`: groups per-atom RMSF into
  residue entries with `index`, `name`, `atoms`, `mean` and `max`, plus
  reported atoms and overall residue-mean metadata;
- viewer scene frame metadata: `scene.time` from `system.times[frame]` and
  `scene.cell` now prefers the frame's own `system.boxes[frame]` before the
  topology unit cell;
- `chem.analysis.hbond_occupancy(system, opts)`: multi-frame explicit-hydrogen
  hydrogen-bond occupancy with per-triple frame counts, frequencies, first
  appearance and min/max distance/angle metadata;
- PDB metadata `HEADER` and `REMARK`: reader stores header/remark texts on the
  topology, writer emits them back, and `Topology:subset`/`clone` copy them
  independently;
- `Molecule.properties`: property maps are copied by `Molecule.new`/`subset`/
  `clone`, merged by `merge`, populated by `from_system`/SDF molecule readers,
  and used as the default SDF `write_molecule` property blocks;
- minimum-image options for `chem.analysis.distance_matrix` and
  `distance_series`: `opts.minimum_image = true` wraps orthorhombic distances
  through the frame box or topology unit cell, with options validation;
- `chem.ss.assign` `opts.threshold`: configurable hydrogen-bond energy cutoff
  (default -0.5 kcal/mol) with numeric validation;
- minimum-image options for `chem.analysis.contact_pairs` and `contact_map`:
  `opts.minimum_image = true` wraps orthorhombic contact distances, with
  cutoff/options validation and `minimum_image` matrix metadata;
- per-frame XYZ comments: reader stores comments in `system.frame_comments`
  (and `System:add_frame` accepts `opts.comment`), the writer emits each
  comment unless `opts.title` overrides them, and `subset`/`transformed`
  preserve the comments;
- `chem.fingerprint.tversky(a, b [, alpha, beta])`: asymmetric Tversky
  fingerprint similarity with non-negative weight validation;
- `chem.analysis.cluster` result `representatives`: medoid frame per cluster
  (lowest mean intra-cluster RMSD, ties by lowest frame index);
- `chem.depict.svg` `opts.labels`: custom escaped atom labels by 1-based atom
  index, with table/index validation;
- Molecule format atom types: `atom.type` is preserved by
  `Molecule:subset`/`clone`/`merge` and `from_system`, and
  `chem.io.mol2.read_molecule` converts the first MOL2 frame including SYBYL
  types;
- per-frame GRO titles: the reader stores each frame's title in
  `system.frame_comments`, and the writer prefers `opts.title`, then the
  frame comment, then the topology title;
- `chem.analysis.pca` variance metadata: `total_variance`, `variance_ratio`
  and `cumulative_variance_ratio` for the returned components;
- `chem.substructure.count` plus option/limit validation across substructure
  helpers, and `contains` no longer mutates the caller's options table;
- `chem.analysis.rmsd_series` `opts.fit_indices`: separate superposition atoms
  from the reported RMSD set, with list/range validation and `fit_indices`
  metadata;
- per-frame MOL2 titles: the reader stores each `MOLECULE` block title in
  `system.frame_comments`, and the writer prefers `opts.title`, then the
  frame comment, then the topology title;
- `chem.analysis.rmsd_matrix` and `cluster` `opts.fit_indices`: separate
  superposition atoms from the reported RMSD set, with validation and
  `fit_indices` metadata;
- SMARTS broad primitives `a`/`A` (any aromatic/aliphatic atom) and
  `R0`/`r0` for atoms outside rings;
- SASA option validation: `chem.analysis.sasa` and `chem.surface.sas` reject
  non-table options, negative probe, invalid step/points and empty selections;
  `surface.sas` reports the selected atom indices in `reported`;
- PDB writer metadata overrides: `opts.title`, `opts.header` and
  `opts.remarks` override topology metadata, with list validation for
  remarks;
- `chem.io.mol2.write_molecule(path, molecule [, coords, opts])`: serialize a
  `Molecule` as one MOL2 block with optional layout coordinates, charges,
  aromatic bonds and SYBYL atom types;
- selection keywords `insertion` and `altloc`: filter atoms by PDB insertion
  code and alternate-location identifier;
- force-field option validation: `chem.ff.energy` and `energy_series` reject
  non-table options, invalid frames/cutoffs and non-boolean `details` with
  `chem.ff:` errors;
- PDB long titles wrap across multiple `TITLE` records at word boundaries
  instead of being truncated at 70 characters;
- `chem.analysis.sasa_series` `opts.per_atom = true`: retains per-frame
  per-atom areas in `values.atoms` (with atom-index keys and `total`) alongside
  total series values and metadata;
- `chem.fingerprint.morgan` molecule/options/radius validation and
  `chem.fingerprint.symmetric_difference(a, b)` hash-set distance helper;
- `chem.layout.compute` validates molecule, option table and non-negative
  integer `iterations`;
- `chem.depict.svg` validates molecule, coordinate list, option table,
  positive `scale` and non-negative `margin`;
- `chem.analysis.rmsf` validates options, reference frame, selection,
  `fit_indices` list/range, boolean `align` and minimum fit atoms with
  `chem.analysis:` errors;
- viewer scene title now prefers `opts.title`, then the frame's
  `system.frame_comments[frame]`, then the topology title;
- MOL2 multi-block helpers `chem.io.mol2.parse_all`, `read_all` and
  `read_molecules`: every `MOLECULE` block becomes an independent
  single-frame System or Molecule, including blocks with different atom
  counts;
- `Molecule:remove_bond` and `Molecule:set_bond_order`: copy-on-write bond
  editing helpers with atom, bond, order and aromatic-flag validation;
- `chem.analysis.pca` `opts.fit_indices`: separate superposition atoms from
  the PCA selection, with validation and `fit_indices` metadata;
- `chem.analysis.hbond_pairs`/`hbond_occupancy` `opts.selection`: restrict
  donor parent atoms and acceptors with non-empty selection validation;
- SASA metadata: `chem.analysis.sasa` adds `probe`, `points` and `frame`
  fields, and `chem.surface.sas` reports `frame`;
- force-field `opts.minimum_image = true`: Amber and GROMACS non-bonded
  interactions wrap pair distances through the frame box or topology unit
  cell, with boolean option validation;
- weighted RMSD: `Measure.rmsd(a, b, indices, weights)` accepts per-point
  non-negative weights with validation and positive total-weight checks;
- XYZ molecule helpers: `chem.io.xyz.read_molecule` and `write_molecule`
  convert between the first XYZ frame and a `Molecule` with layout-default
  coordinates;
- mmCIF formal charges: writer emits `_atom_site.pdbx_formal_charge` and
  reader restores atom charges when present;
- `chem.analysis.sasa_by_residue(system, opts)`: groups reported per-atom
  Shrake-Rupley areas into residue entries with `index`, `name`, `atoms`,
  `total`, `mean` and `max`, plus SASA metadata;
- mmCIF bond orders: `_struct_conn.pdbx_value_order` (`sing`/`doub`/`trip`/
  `arom`) is written and read back into topology bond orders;
- PDB molecule helpers: `chem.io.pdb.read_molecule` and `write_molecule`
  convert atoms/bonds/charges between the first frame and a `Molecule`;
- GRO molecule helpers: `chem.io.gro.read_molecule` and `write_molecule`
  convert the first frame with layout coordinates and optional `opts.box`;
- `chem.analysis.radius_of_gyration_by_residue(system, opts)`: per-residue
  Rg series/mean/max entries, plus option/selection validation for both
  radius-of-gyration helpers;
- selection syntax `within image <distance> of (<selection>)`: minimum-image
  distance selection through `topology.unit_cell` when available;
- mmCIF molecule helpers: `chem.io.mmcif.read_molecule` and `write_molecule`
  convert the first frame, preserving charges and bond orders;
- descriptor bond counts: `chem.descriptors.bond_counts(mol)` classifies
  single/double/triple/aromatic bonds and is included in `calculate`;
- `Molecule:shortest_path(from, to)` and `Molecule:topological_distance`
  expose validated graph path queries with nil for disconnected atoms;
- analysis option validation: `rmsd_matrix`, `rmsd_series`, `pca` and
  `cluster` reject non-table options and non-boolean `align` with
  `chem.analysis:` errors;
- `chem.analysis.residue_contact_map(system, cutoff, opts)`: residue-level
  frame contact occupancy matrix with selection, self-exclusion and
  minimum-image options;
- `chem.from_topology(topology, opts)`/`chem.molecule.from_topology`: convert
  a Topology directly to a Molecule with optional selection;
- PSF molecule helpers: `chem.io.psf.read_molecule` and `write_molecule`
  convert topology-only PSF data, preserving types, charges and bonds;
- inpcrd molecule helpers: `chem.io.inpcrd.write_molecule` and `read_molecule`
  write/read single-frame coordinates, requiring `opts.topology` on read;
- writer box overrides: `opts.box` overrides the unit cell in PDB/mmCIF
  writers and all frame boxes in GRO, with table validation;
- `chem.analysis.distance_histogram(system, opts)`: pair-distance histogram
  across frames with selection, bin/cutoff, self-exclusion and minimum-image
  options;
- topology reader molecule helpers: `chem.io.prmtop.read_molecule` and
  `chem.io.top.read_molecule` convert topology-only files into `Molecule`s,
  accepting `opts.selection`;
- selection box context: `System:select` passes the first frame's box to
  `within image`, and `chem.selection.select` accepts an optional box argument;
- `chem.io.sdf.write_molecules(path, records [, opts])`: multi-record SDF
  writer for molecules or `{ molecule, coords, title, properties }` entries;
- `chem.analysis.rmsd_by_residue(system, opts)`: per-residue RMSD series,
  mean/max entries and reference/fit metadata;
- SMARTS `xn` ring-bond connectivity primitive (distinct from total degree
  `Xn`), counting unique ring neighbors per atom;
- `System:select`/`selected` `opts.frame`: choose the coordinate/box frame
  used by `within` predicates and `within image`;
- `Measure.inertia_tensor` and `Measure.principal_moments`: center-of-mass
  inertia tensor and deterministic principal moments/axes with mass and
  selection validation;
- `chem.io.mol2.write_molecules(path, records [, opts])`: multi-block MOL2
  writer for molecules or `{ molecule, coords, title }` entries;
- `chem.ss.assign_series(system, opts)`: per-frame secondary-structure
  assignments with shared threshold and `n_frames` metadata;
- `Measure.bounding_box(points [, indices])`: axis-aligned extents with
  `min`, `max`, `center` and `size` fields plus input/selection validation;
- XYZ multi-block helpers: `parse_all`/`read_all`, `read_molecules` and
  `write_molecules`, independent of differing atom counts, plus numeric
  coordinate validation;
- GRO multi-block helpers: `parse_all`/`read_all`, `read_molecules` and
  `write_molecules` for independent blocks with per-block boxes/titles;
- `chem.analysis.residue_distance_matrix(system, opts)`: minimum
  residue-to-residue distances in one frame with selection and minimum-image
  support;
- `chem.analysis.contact_series(system, cutoff, opts)`: per-frame count of
  unique contacting atom pairs with mean/metadata and validated flags;
- `chem.analysis.distance_histogram` `opts.normalize = true`: adds
  `probability` and `density` arrays;
- `chem.surface.sas_series(system, opts)`: per-frame SAS areas/triangle
  counts with mean and metadata without retaining meshes;
- mmCIF multi-block helpers: `parse_all`/`read_all`, `read_molecules` and
  `write_molecules` for independent `data_` blocks;
- `chem.analysis.sasa_series_by_residue(system, opts)`: per-residue per-frame
  SASA totals, means and maxima;
- SMARTS `vn` total-valence primitive including implicit hydrogens;
- descriptor graph fractions: `ring_atom_fraction`,
  `aromatic_atom_fraction` and `heteroatom_fraction`, included in
  `chem.descriptors.calculate`;
- `chem.analysis.pca_project(system, pca, opts)` and
  `chem.analysis.pca_reconstruct(pca, opts)`: project/reconstruct coordinates
  from a stored PCA basis, with `fit_reference` metadata on `pca` results;
- PDB `CONECT` repeated records encode/read integer bond orders 2 and 3,
  counting the larger directed multiplicity per pair;
- `Molecule:ring_bonds()` and `Molecule:is_bond_in_ring(i, j)` expose unique
  ring-edge queries;
- `chem.analysis.cluster_silhouette(result)`: per-frame silhouette scores
  with mean/frame/cluster metadata;
- `chem.ss.summary(assignment)`: H/E/B/C counts, fractions, total residues
  and segment count;
- `chem.analysis.hbond_occupancy`: entries now include `mean_distance` and
  `mean_angle` over observed frames;
- `chem.ss.summary_series(series)`: per-frame summaries with mean fractions
  and `n_frames`/`threshold` metadata;
- descriptor bond fractions: `ring_bond_fraction` and
  `aromatic_bond_fraction`, included in `chem.descriptors.calculate`;
- mmCIF `_struct_conn.conn_type_id` is preserved on bonds as `bond.conn_type`
  (`covale`/`disulf`) and copied by topology subset/clone;
- `Molecule:hydrogen_bond_donor_atoms()` and
  `hydrogen_bond_acceptor_atoms()` return sorted atom-index lists matching the
  donor/acceptor counts;
- `chem.scene.build`: selections and representations use `opts.frame`, with
  explicit validation of options, frame range and representation lists;
- GROMACS top writer: `chem.io.top.write` (also `chem.save` for `top`/`itp`)
  and `chem.io.top.write_molecule`; topology atoms preserve `atom.type` on
  read;
- `Molecule:aromatic_ring_sizes()` and
  `chem.descriptors.aromatic_ring_sizes`, also included in `calculate`;
- `Fingerprint.path` rejects non-table options with a `chem.fingerprint:`
  error instead of silently treating them as defaults;
- `chem.analysis.cluster` returns `merges` with accepted merge left/right
  members, linkage distance and merged size.

### Fixed

- SMILES bracket atoms now parse charge magnitudes as documented (`[Fe+2]`,
  `[O-2]`) in addition to repeated signs (`[Fe++]`), and reject mixed signs
  such as `[Fe+-]` with a `chem.smiles:` error.

## [1.0.0] — 2026-12-05

First stable release.  The API documented in `docs/api.md` is frozen for the
1.x line.

### Added

- `chem.io.xyz.write` and `chem.save("out.xyz", system)`: multi-frame XYZ
  output with one atom-count/comment block per frame, preserving element
  symbols and coordinates; the writer rejects systems without atoms or
  frames instead of producing a file the reader cannot load;
- `chem.save` now honours `opts.format` as `chem.load` already did, and its
  unknown-writer error lists the supported formats;
- the public API reference documents the compatibility contract, the actual
  load/parse/write format lists, and previously undocumented helpers
  (`chem.energy`, `chem.system`, `Topology:chain_ids`/`clone`,
  `System:coordinates`/`add_frame`, `chem.ss.of`, and the element helpers).

### Changed

- `chem.scene.build` validates `color_by` (`element`, `chain`, `residue`) and
  raises `chem.scene: unknown color_by ...` instead of silently falling back
  to element colours;
- README status table no longer reports finished trajectory readers and
  force-field energies as next/planned, and the test count is current.

### Fixed

- `Measure.rmsd` and `Measure.superpose` reject point tables with different
  lengths with a `chem.measure:` error instead of failing later on a nil
  index; `System:superpose_to` now checks the atom count like `System:rmsd`.

### API stability

- the documented `chem` modules, `System`/`Topology` methods and returned
  fields are the 1.x contract; additions are non-breaking, existing names
  keep their meaning, and errors keep the `chem.<area>:` prefix;
- `chem._VERSION` is `1.0.0` and the rockspec is `lua-chem-1.0.0-1`.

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
