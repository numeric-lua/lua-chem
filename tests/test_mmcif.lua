local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/mini.cif")

test("mmCIF atom_site loop becomes topology and frames", function()
  assert_equal(system:n_atoms(), 4)
  assert_equal(#system.topology.residues, 2)
  assert_equal(#system.topology:chains(), 2)
  assert_equal(system:n_frames(), 2)
  assert_true(#system.topology.bonds >= 1)
end)

test("mmCIF author identifiers win over label identifiers", function()
  local first = system.topology:atom(1)
  assert_equal(first.name, "N")
  assert_equal(first.symbol, "N")
  assert_equal(first.residue_name, "ALA")
  assert_equal(first.resseq, 1)
  assert_equal(first.chain, "A")
  local water = system.topology:atom(4)
  assert_equal(water.residue_name, "HOH")
  assert_equal(water.chain, "W")
  assert_equal(water.hetero, true)
end)

test("mmCIF coordinates and unit cell", function()
  assert_near(system:distance(1, 2), math.sqrt(1.6), 1e-9)
  assert_near(system.topology.unit_cell.a, 20, 1e-9)
  assert_near(system:position(2, 1), -0.2, 1e-9)
end)

test("mmCIF covalent links become bonds", function()
  local bond = system.topology.bonds[1]
  assert_equal(bond.i, 1)
  assert_equal(bond.j, 2)
end)

test("mmCIF without atom_site raises", function()
  assert_error(function() chem.parse("data_x\n_cell.length_a 1\n", "mmcif") end,
    "no _atom_site")
end)

test("mmCIF writer round-trips models, cell and covalent links", function()
  local path = os.tmpname() .. ".cif"
  local returned = chem.save(path, system)
  assert_equal(returned, path)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy:n_atoms(), system:n_atoms())
  assert_equal(copy:n_frames(), system:n_frames())
  assert_equal(#copy.topology.residues, #system.topology.residues)
  assert_equal(#copy.topology:chains(), #system.topology:chains())
  assert_equal(#copy.topology.bonds, #system.topology.bonds)
  assert_equal(copy.topology.bonds[1].i, 1)
  assert_equal(copy.topology.bonds[1].j, 2)
  assert_near(copy.topology.unit_cell.a, 20, 1e-9)
  assert_near(copy:position(2, 1), -0.2, 1e-3)
  assert_equal(copy.topology:atom(4).residue_name, "HOH")
  assert_equal(copy.topology:atom(4).hetero, true)
end)

test("mmCIF writer keeps title and quotes values", function()
  local path = os.tmpname() .. ".cif"
  local source = chem.load(ROOT .. "/tests/fixtures/alanine.pdb")
  source.topology.title = "O'Brien test"
  chem.save(path, source, {
    format = "mmcif",
    box = { a = 30, b = 31, c = 32, alpha = 90, beta = 90, gamma = 90 },
  })
  local copy = chem.load(path, { format = "mmcif" })
  assert_error(function()
    chem.io.mmcif.write(path, source, { format = "mmcif", box = "bad" })
  end, "box")
  os.remove(path)
  assert_equal(copy.topology.title, "O'Brien test")
  assert_equal(copy:n_atoms(), source:n_atoms())
  assert_equal(#copy.topology.bonds, #source.topology.bonds)
  assert_equal(copy.topology:atom(15).chain, "W")
  assert_near(copy:position(1, 2), 0, 1e-6)
  assert_near(copy.topology.unit_cell.a, 30, 1e-9)
  assert_near(copy.topology.unit_cell.c, 32, 1e-9)
end)

test("mmCIF writer and reader preserve bond orders", function()
  local custom = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 } })
  custom.topology:add_bond(1, 2, 2)
  custom.topology:add_bond(2, 3, 1.5)
  local path = os.tmpname() .. ".cif"
  chem.save(path, custom)
  local copy = chem.load(path)
  os.remove(path)
  assert_near(copy.topology:bond(1, 2).order, 2, 1e-9)
  assert_near(copy.topology:bond(2, 3).order, 1.5, 1e-9)
  local molecule = chem.from_system(copy)
  assert_true(molecule:bond(2, 3).aromatic)
end)

test("mmCIF writer and reader preserve formal charges", function()
  local custom = chem.system({
    { name = "Fe", element = "Fe", residue_name = "FE", chain = "A",
      resseq = 1, charge = 2 },
    { name = "Cl", element = "Cl", residue_name = "CL", chain = "A",
      resseq = 2, charge = -1 },
  }, { { 0, 0, 0 }, { 2, 0, 0 } })
  local path = os.tmpname() .. ".cif"
  chem.save(path, custom)
  local copy = chem.load(path)
  os.remove(path)
  assert_near(copy.topology:atom(1).charge, 2, 1e-9)
  assert_near(copy.topology:atom(2).charge, -1, 1e-9)
  assert_near(copy:charge(), 1, 1e-9)
end)

test("mmCIF molecule helpers round-trip atoms, bonds and charges", function()
  local molecule = chem.from_smiles("c1ccccc1")
  molecule:atom(1).charge = 1
  local path = os.tmpname() .. ".cif"
  local returned = chem.io.mmcif.write_molecule(path, molecule, nil,
    { title = "benzene" })
  assert_equal(returned, path)
  local copy = chem.io.mmcif.read_molecule(path)
  local system = chem.load(path)
  os.remove(path)
  assert_equal(copy.n_atoms, 6)
  assert_equal(copy.name, "benzene")
  assert_equal(copy:formula(), "C6H6")
  assert_equal(#copy.bonds, 6)
  assert_near(copy:bond(1, 2).order, 1.5, 1e-9)
  assert_near(copy:charge(), 1, 1e-9)
  assert_equal(system:n_frames(), 1)

  assert_error(function()
    chem.io.mmcif.write_molecule(path, chem.molecule.new())
  end, "no atoms")
  assert_error(function()
    chem.io.mmcif.write_molecule(path, molecule, "bad")
  end, "coordinates must be a list")
  assert_error(function()
    chem.io.mmcif.write_molecule(path, molecule, {})
  end, "missing atom 1")
end)

test("mmCIF writer rejects empty systems", function()
  local path = os.tmpname() .. ".cif"
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty) end, "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty) end, "no atoms")
end)

test("mmCIF multi-block helpers preserve independent molecules", function()
  local path = os.tmpname() .. ".cif"
  local returned = chem.io.mmcif.write_molecules(path, {
    { molecule = chem.from_smiles("c1ccccc1"), title = "benzene" },
    chem.from_smiles("CCO"),
  })
  assert_equal(returned, path)
  local all = chem.io.mmcif.read_all(path)
  local molecules = chem.io.mmcif.read_molecules(path)
  os.remove(path)
  assert_equal(#all, 2)
  assert_equal(all[1]:n_atoms(), 6)
  assert_equal(all[2]:n_atoms(), 3)
  assert_equal(all[1].topology.title, "benzene")
  assert_equal(#all[1].topology.bonds, 6)
  assert_equal(molecules[1]:formula(), "C6H6")
  assert_equal(molecules[1]:aromatic_atoms(), 6)
  assert_equal(molecules[2]:formula(), "C2H6O")

  assert_error(function() chem.io.mmcif.parse_all("") end, "no _atom_site")
  assert_error(function()
    chem.io.mmcif.write_molecules(path, {})
  end, "non%-empty")
  assert_error(function()
    chem.io.mmcif.write_molecules(path, { chem.from_smiles("C"), {} })
  end, "record 2")
end)

test("mmCIF preserves _struct_conn conn_type_id", function()
  local source = chem.system({
    { name = "SG1", element = "S", residue_name = "CYS", chain = "A",
      resseq = 1 },
    { name = "SG2", element = "S", residue_name = "CYS", chain = "A",
      resseq = 2 },
  }, { { 0, 0, 0 }, { 2, 0, 0 } })
  local bond = source.topology:add_bond(1, 2)
  bond.conn_type = "disulf"
  local path = os.tmpname() .. ".cif"
  chem.save(path, source)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy.topology.bonds[1].conn_type, "disulf")
  assert_true(text:find("disulf", 1, true) ~= nil)
  assert_near(copy.topology.bonds[1].order, 1, 1e-9)
  assert_equal(source.topology:clone().bonds[1].conn_type, "disulf")
end)

test("mmCIF altloc option selects the kept conformer", function()
  local custom = chem.system({
    { name = "N", element = "N", residue_name = "ALA", chain = "A",
      resseq = 1, altloc = "A" },
    { name = "N", element = "N", residue_name = "ALA", chain = "A",
      resseq = 1, altloc = "B" },
  }, { { 0, 0, 0 }, { 5, 0, 0 } })
  local path = os.tmpname() .. ".cif"
  chem.save(path, custom)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()

  local default = chem.load(path)
  local second = chem.load(path, { altloc = "B" })
  os.remove(path)
  assert_equal(default:n_atoms(), 1)
  assert_equal(default.topology:atom(1).altloc, "A")
  assert_near(default:position(1, 1), 0, 1e-3)
  assert_equal(second:n_atoms(), 1)
  assert_equal(second.topology:atom(1).altloc, "B")
  assert_near(second:position(1, 1), 5, 1e-3)

  assert_error(function()
    chem.parse(text, "mmcif", { altloc = "C" })
  end, "no _atom_site records")
  assert_error(function()
    chem.parse(text, "mmcif", { altloc = "AB" })
  end, "single character")
  assert_error(function()
    chem.parse(text, "mmcif", { altloc = 1 })
  end, "single character")
end)
