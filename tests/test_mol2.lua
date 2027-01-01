local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/methanol.mol2")

test("MOL2 atoms, bonds and types", function()
  assert_equal(system:n_atoms(), 6)
  assert_equal(#system.topology.bonds, 5)
  assert_equal(system.topology:atom(1).symbol, "C")
  assert_equal(system.topology:atom(2).symbol, "O")
  assert_equal(system.topology:atom(3).symbol, "H")
  assert_equal(system.topology:atom(1).residue_name, "MOL")
  assert_equal(system.topology:atom(1).resseq, 1)
  assert_equal(system.topology:atom(1).type, "C.3")
  assert_equal(system.topology:atom(2).type, "O.3")
  assert_equal(system.topology:atom(3).type, "H")
end)

test("MOL2 coordinates and charges", function()
  assert_near(system:distance(1, 2), 1.4, 1e-9)
  assert_near(system:charge(), 0, 1e-6)
  assert_near(system.topology:atom(2).charge, -0.54, 1e-9)
end)

test("MOL2 read_molecule preserves SYBYL atom types", function()
  local molecule = chem.io.mol2.read_molecule(
    ROOT .. "/tests/fixtures/methanol.mol2")
  assert_equal(molecule:formula(), "CH4O")
  assert_equal(molecule:atom(1).type, "C.3")
  assert_equal(molecule:atom(2).type, "O.3")
  local clone = molecule:clone()
  assert_equal(clone:atom(1).type, "C.3")
  assert_equal(clone:formula(), "CH4O")
  local subset = molecule:subset({ 1, 2 })
  assert_equal(subset:atom(2).type, "O.3")
end)

test("MOL2 parse_all and read_molecules handle multiple blocks", function()
  local text = table.concat({
    "@<TRIPOS>MOLECULE",
    "first",
    "1 0 1 0 0",
    "SMALL",
    "USER_CHARGES",
    "",
    "@<TRIPOS>ATOM",
    "1 C1 0.0 0.0 0.0 C.3 1 MOL 0.0",
    "@<TRIPOS>MOLECULE",
    "second",
    "2 1 1 0 0",
    "SMALL",
    "USER_CHARGES",
    "",
    "@<TRIPOS>ATOM",
    "1 C1 0.0 0.0 0.0 C.3 1 MOL 0.0",
    "2 O1 1.4 0.0 0.0 O.3 1 MOL 0.0",
    "@<TRIPOS>BOND",
    "1 1 2 1",
  }, "\n")
  local systems = chem.io.mol2.parse_all(text)
  assert_equal(#systems, 2)
  assert_equal(systems[1]:n_atoms(), 1)
  assert_equal(systems[1]:n_frames(), 1)
  assert_equal(systems[1].frame_comments[1], "first")
  assert_equal(systems[2]:n_atoms(), 2)
  assert_equal(systems[2]:n_frames(), 1)
  assert_equal(systems[2].frame_comments[1], "second")
  assert_equal(#systems[2].topology.bonds, 1)

  local path = os.tmpname() .. ".mol2"
  local handle = assert(io.open(path, "wb"))
  handle:write(text)
  handle:close()
  local all = chem.io.mol2.read_all(path)
  local molecules = chem.io.mol2.read_molecules(path)
  os.remove(path)
  assert_equal(#all, 2)
  assert_equal(#molecules, 2)
  assert_equal(molecules[1]:formula(), "CH4")
  assert_equal(molecules[2]:formula(), "CH4O")
  assert_equal(molecules[2]:atom(2).type, "O.3")

  assert_error(function() chem.io.mol2.parse_all("") end, "no MOLECULE")
  assert_error(function()
    chem.io.mol2.parse_all("@<TRIPOS>MOLECULE\nempty\n0 0\n")
  end, "no ATOM")
end)

test("MOL2 errors", function()
  assert_error(function() chem.parse("", "mol2") end, "no MOLECULE")
  assert_error(function()
    chem.parse("@<TRIPOS>MOLECULE\nx\n1 0\n@<TRIPOS>ATOM\n1 A ? ? ? C.3\n", "mol2")
  end, "no coordinates")
end)

test("MOL2 writer round-trips atoms, charges and bonds", function()
  local path = os.tmpname() .. ".mol2"
  local returned = chem.save(path, system)
  assert_equal(returned, path)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy.topology.title, "methanol")
  assert_equal(copy:n_atoms(), system:n_atoms())
  assert_equal(copy:n_frames(), 1)
  assert_equal(#copy.topology.bonds, #system.topology.bonds)
  assert_equal(copy.topology:atom(1).symbol, "C")
  assert_equal(copy.topology:atom(2).symbol, "O")
  assert_equal(copy.topology:atom(1).type, "C.3")
  assert_equal(copy.topology:atom(2).type, "O.3")
  assert_equal(copy.topology:atom(1).residue_name, "MOL")
  assert_near(copy.topology:atom(2).charge, -0.54, 1e-6)
  assert_near(copy:distance(1, 2), 1.4, 1e-4)
end)

test("MOL2 writer emits one block per frame and aromatic bonds", function()
  local trajectory = chem.load(ROOT .. "/tests/fixtures/alanine_traj.pdb")
  local path = os.tmpname() .. ".mol2"
  chem.save(path, trajectory)
  local copy = chem.load(path)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()
  os.remove(path)
  assert_equal(copy:n_frames(), trajectory:n_frames())
  assert_equal(copy:n_atoms(), trajectory:n_atoms())
  assert_equal(#copy.topology.bonds, #trajectory.topology.bonds)
  assert_equal(copy.topology:atom(15).residue_name, "HOH")
  assert_equal(select(2, text:gsub("@<TRIPOS>MOLECULE", "")), 2)

  local aromatic = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1.4, 0, 0 } })
  aromatic.topology:add_bond(1, 2, 1.5)
  local aromatic_path = os.tmpname() .. ".mol2"
  chem.io.mol2.write(aromatic_path, aromatic)
  local handle2 = assert(io.open(aromatic_path, "rb"))
  local text2 = handle2:read("*a")
  handle2:close()
  os.remove(aromatic_path)
  assert_true(text2:find("C.ar", 1, true) ~= nil)
  assert_true(text2:find("ar\n", 1, true) ~= nil)
end)

test("MOL2 preserves per-frame titles", function()
  local custom = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } },
    { title = "first mol2" })
  custom:add_frame({ { 1, 0, 0 } }, { comment = "second mol2" })
  local path = os.tmpname() .. ".mol2"
  chem.save(path, custom)
  local copy = chem.load(path)
  assert_equal(copy.topology.title, "first mol2")
  assert_equal(copy.frame_comments[1], "first mol2")
  assert_equal(copy.frame_comments[2], "second mol2")
  chem.save(path, custom, { title = "override" })
  local overridden = chem.load(path)
  os.remove(path)
  assert_equal(overridden.frame_comments[1], "override")
  assert_equal(overridden.frame_comments[2], "override")
end)

test("MOL2 write_molecule round-trips molecule attributes", function()
  local benzene = chem.from_smiles("c1ccccc1")
  benzene:atom(1).type = "C.ar"
  local path = os.tmpname() .. ".mol2"
  local returned = chem.io.mol2.write_molecule(path, benzene, nil,
    { title = "benzene" })
  assert_equal(returned, path)
  local copy = chem.io.mol2.read_molecule(path)
  os.remove(path)
  assert_equal(copy.name, "benzene")
  assert_equal(copy:formula(), "C6H6")
  assert_equal(copy:aromatic_atoms(), 6)
  assert_near(copy:bond(1, 2).order, 1.5, 1e-9)
  assert_equal(copy:atom(1).type, "C.ar")

  local iron = chem.from_smiles("[Fe+2]")
  local ion_path = os.tmpname() .. ".mol2"
  chem.io.mol2.write_molecule(ion_path, iron, { { 0, 0, 0 } })
  local ion = chem.io.mol2.read_molecule(ion_path)
  os.remove(ion_path)
  assert_equal(ion:charge(), 2)
  assert_equal(ion:atom(1).symbol, "Fe")

  assert_error(function()
    chem.io.mol2.write_molecule(path, chem.molecule.new())
  end, "no atoms")
  assert_error(function()
    chem.io.mol2.write_molecule(path, benzene, "bad")
  end, "coordinates must be a list")
  assert_error(function()
    chem.io.mol2.write_molecule(path, benzene, {})
  end, "missing atom 1")
end)

test("MOL2 write_molecules writes multiple blocks with titles", function()
  local benzene = chem.from_smiles("c1ccccc1")
  local ethanol = chem.from_smiles("CCO")
  local path = os.tmpname() .. ".mol2"
  local returned = chem.io.mol2.write_molecules(path, {
    { molecule = benzene, title = "benzene" },
    ethanol,
  })
  assert_equal(returned, path)
  local systems = chem.io.mol2.read_all(path)
  local molecules = chem.io.mol2.read_molecules(path)
  os.remove(path)
  assert_equal(#systems, 2)
  assert_equal(systems[1].frame_comments[1], "benzene")
  assert_equal(#molecules, 2)
  assert_equal(molecules[1]:formula(), "C6H6")
  assert_equal(molecules[2]:formula(), "C2H6O")

  assert_error(function()
    chem.io.mol2.write_molecules(path, {})
  end, "non%-empty")
  assert_error(function()
    chem.io.mol2.write_molecules(path, "bad")
  end, "list")
  assert_error(function()
    chem.io.mol2.write_molecules(path, { benzene, {} })
  end, "record 2")
end)

test("MOL2 writer rejects empty systems", function()
  local path = os.tmpname() .. ".mol2"
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty) end, "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty) end, "no atoms")
end)
