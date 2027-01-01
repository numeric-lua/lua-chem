local chem = require("chem")

local systems = chem.io.sdf.read_all(ROOT .. "/tests/fixtures/molecules.sdf")
local methanol = systems[1]
local water = systems[2]

test("SDF records become separate systems", function()
  assert_equal(#systems, 2)
  assert_equal(methanol:n_atoms(), 6)
  assert_equal(water:n_atoms(), 3)
  assert_equal(methanol.topology.title, "methanol")
  assert_equal(water.topology.title, "water")
end)

test("SDF bonds and coordinates", function()
  assert_equal(#methanol.topology.bonds, 5)
  assert_equal(#water.topology.bonds, 2)
  assert_near(methanol:distance(1, 2), 1.4, 1e-9)
  assert_near(water:distance(1, 2), 0.9572, 1e-9)
end)

test("SDF formal charges", function()
  assert_near(methanol.topology:atom(2).charge, -1, 1e-9)
  assert_near(methanol:charge(), -1, 1e-9)
end)

test("chem.load on SDF returns the first record", function()
  local first = chem.load(ROOT .. "/tests/fixtures/molecules.sdf")
  assert_equal(first.topology.title, "methanol")
end)

test("SDF malformed input raises", function()
  assert_error(function()
    chem.parse("bad\nbad\nbad\nbad\n", "sdf")
  end, "malformed counts")
end)

test("SDF writes molecules with 2-D coordinates", function()
  local molecule = chem.from_smiles("CCO")
  local coords = chem.layout.compute(molecule)
  local path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(path, molecule, coords, { name = "ethanol" })
  local back = chem.load(path)
  os.remove(path)
  assert_equal(back:n_atoms(), 3)
  assert_equal(#back.topology.bonds, 2)
  assert_equal(back.topology:atom(3).symbol, "O")
  local x, y = back:position(1, 1)
  assert_near(x, coords[1][1], 1e-3)
  assert_near(y, coords[1][2], 1e-3)
end)

test("SDF writer records formal charges", function()
  local ion = chem.from_smiles("[Na+]")
  local path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(path, ion, chem.layout.compute(ion))
  local back = chem.load(path)
  os.remove(path)
  assert_equal(back:n_atoms(), 1)
  assert_equal(back.topology:atom(1).symbol, "Na")
  assert_near(back:charge(), 1, 1e-9)
end)

test("SDF System writer round-trips frames, bonds and charges", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "O1", element = "O" },
  }, { { 0, 0, 0 }, { 1.4, 0, 0 }, { 2.0, 0, 0 } })
  source.topology.title = "two frames"
  source:add_frame({ { 1, 0, 0 }, { 2.4, 0, 0 }, { 3.0, 0, 0 } })
  source.topology:add_bond(1, 2, 1)
  source.topology:add_bond(2, 3, 1.5)
  source.topology:atom(1).charge = 1
  source.topology:atom(3).charge = -1

  local path = os.tmpname() .. ".sdf"
  local returned = chem.save(path, source)
  local records = chem.io.sdf.read_all(path)
  local first = chem.load(path)
  os.remove(path)

  assert_equal(returned, path)
  assert_equal(#records, 2)
  assert_equal(first.topology.title, "two frames")
  assert_equal(first:n_atoms(), 3)
  assert_equal(#first.topology.bonds, 2)
  assert_near(first.topology.bonds[1].order, 1, 1e-9)
  assert_near(first.topology.bonds[2].order, 1.5, 1e-9)
  assert_near(first.topology:atom(1).charge, 1, 1e-9)
  assert_near(first.topology:atom(3).charge, -1, 1e-9)
  assert_near(first:charge(), 0, 1e-9)
  assert_near(first:position(1, 1), 0, 1e-4)
  assert_near(records[2]:position(1, 1), 1, 1e-4)
  assert_near(records[2]:distance(1, 2), 1.4, 1e-4)
end)

test("SDF writer rejects empty systems and supports explicit format", function()
  local path = os.tmpname()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty, { format = "sdf" }) end,
    "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty, { format = "sdf" }) end,
    "no atoms")
  local source = chem.load(ROOT .. "/tests/fixtures/molecules.sdf")
  chem.save(path, source, { format = "sdf", title = "explicit" })
  local copy = chem.load(path, { format = "sdf" })
  os.remove(path)
  assert_equal(copy.topology.title, "explicit")
  assert_equal(copy:n_atoms(), source:n_atoms())
end)

test("SDF property blocks round-trip on Systems and Molecules", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 0, 0, 0 }, { 1.4, 0, 0 } })
  source.topology.title = "props"
  source.topology:add_bond(1, 2)
  source.topology.properties = {
    NAME = "ethanol", NOTE = "line one\nline two", EMPTY = "",
  }
  local path = os.tmpname() .. ".sdf"
  chem.save(path, source)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy.topology.title, "props")
  assert_equal(copy.topology.properties.NAME, "ethanol")
  assert_equal(copy.topology.properties.NOTE, "line one\nline two")
  assert_equal(copy.topology.properties.EMPTY, "")
  local clone = source.topology:clone()
  assert_equal(clone.properties.NAME, "ethanol")
  clone.properties.NAME = "changed"
  assert_equal(source.topology.properties.NAME, "ethanol")

  local molecule = chem.from_smiles("CCO")
  local molecule_path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(molecule_path, molecule, nil,
    { name = "ethanol", properties = { ID = "1", TAG = "a" } })
  local back = chem.load(molecule_path)
  local molecule_back = chem.io.sdf.read_molecule(molecule_path)
  os.remove(molecule_path)
  assert_equal(back.topology.properties.ID, "1")
  assert_equal(back.topology.properties.TAG, "a")
  assert_equal(molecule_back.properties.ID, "1")
  assert_equal(molecule_back.properties.TAG, "a")

  local carrying = chem.from_smiles("CCO")
  carrying.properties = { NAME = "ethanol" }
  local carrying_path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(carrying_path, carrying)
  local carrying_back = chem.io.sdf.read_molecule(carrying_path)
  os.remove(carrying_path)
  assert_equal(carrying_back.properties.NAME, "ethanol")
end)

test("SDF write_molecules writes multiple records with metadata", function()
  local benzene = chem.from_smiles("c1ccccc1")
  local ethanol = chem.from_smiles("CCO")
  local path = os.tmpname() .. ".sdf"
  local returned = chem.io.sdf.write_molecules(path, {
    { molecule = benzene, title = "benzene", properties = { ID = "1" } },
    ethanol,
  })
  assert_equal(returned, path)
  local all = chem.io.sdf.read_molecules(path)
  os.remove(path)
  assert_equal(#all, 2)
  assert_equal(all[1].name, "benzene")
  assert_equal(all[1]:formula(), "C6H6")
  assert_equal(all[1].properties.ID, "1")
  assert_equal(all[2]:formula(), "C2H6O")

  assert_error(function()
    chem.io.sdf.write_molecules(path, {})
  end, "non%-empty")
  assert_error(function()
    chem.io.sdf.write_molecules(path, "bad")
  end, "list")
  assert_error(function()
    chem.io.sdf.write_molecules(path, { benzene, {} })
  end, "record 2")
end)

test("SDF molecule helpers preserve 3-D coordinates and aromaticity", function()
  local benzene = chem.from_smiles("c1ccccc1")
  local coords = {}
  for index = 1, benzene.n_atoms do
    coords[index] = { index * 0.5, 0, 1.5 }
  end
  local path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(path, benzene, coords, { name = "benzene 3d" })
  local system = chem.load(path)
  local molecule = chem.io.sdf.read_molecule(path)
  local all = chem.io.sdf.read_molecules(path)
  os.remove(path)

  local x, y, z = system:position(1, 1)
  assert_near(x, 0.5, 1e-4)
  assert_near(y, 0, 1e-4)
  assert_near(z, 1.5, 1e-4)
  assert_equal(system.topology.title, "benzene 3d")
  assert_equal(molecule.n_atoms, 6)
  assert_equal(molecule.name, "benzene 3d")
  assert_equal(molecule:formula(), "C6H6")
  assert_equal(molecule:aromatic_atoms(), 6)
  assert_near(molecule:bond(1, 2).order, 1.5, 1e-9)
  assert_equal(#all, 1)
  assert_equal(all[1]:formula(), "C6H6")

  local fixture = chem.io.sdf.read_molecules(
    ROOT .. "/tests/fixtures/molecules.sdf")
  assert_equal(#fixture, 2)
  assert_equal(fixture[1]:formula(), "CH4O")
  assert_near(fixture[1]:charge(), -1, 1e-9)
  assert_equal(fixture[2]:formula(), "H2O")
end)
