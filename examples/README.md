# Examples

Run them with LuaJIT from the repository root:

```sh
luajit examples/basic.lua        # PDB parsing, selections, geometry
luajit examples/trajectory.lua   # RMSD, RMSF, contacts, SASA
luajit examples/chemistry.lua    # SMILES, descriptors, SMARTS, SVG and SDF
luajit examples/topology.lua     # Amber prmtop/inpcrd and a viewer scene
```

`chemistry.lua` writes `examples/output/aspirin.svg` and `.sdf`; that directory
is ignored by Git.
