# Changelog

All notable changes to `lua-chem` are recorded here.

## Unreleased

## 0.1.0

### Added

- periodic table with 118 elements: IUPAC masses, Cordero covalent radii,
  Bondi/Alvarez van der Waals radii, and CPK colours;
- PDB reader: `ATOM`/`HETATM` fixed columns, `CONECT` bonds, `MODEL`/`ENDMDL`
  frames, `CRYST1` unit cell, `TITLE`, altloc filtering, charge parsing, and a
  whitespace fallback for unpadded files;
- XYZ reader with multi-frame support;
- topology model (`Topology`) with atoms, residues, chains, bonds, subsets,
  mass and charge sums, and a one-line summary;
- `System` model tying a topology to one or more coordinate frames, with
  subsetting, geometry helpers, and trajectory-wide RMSD and superposition;
- NGL-style selection language: keyword, value, boolean, parenthesised, and
  `within` selections;
- geometry primitives: distance, angle, IUPAC dihedral, centroid,
  mass-weighted centre of mass, radius of gyration, raw RMSD, and Horn
  quaternion superposition;
- dependency-free test harness with 31 tests over PDB, XYZ, selection,
  geometry, and trajectory behaviour.
