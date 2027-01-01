local chem = require("chem")

local topology = chem.load_topology(ROOT .. "/tests/fixtures/complex.prmtop")
local system = chem.load_complex(ROOT .. "/tests/fixtures/complex.prmtop",
  ROOT .. "/tests/fixtures/complex.inpcrd")

test("prmtop builds atoms, masses and charges", function()
  assert_equal(topology.n_atoms, 3)
  assert_equal(topology:atom(1).name, "N")
  assert_equal(topology:atom(1).symbol, "N")
  assert_equal(topology:atom(2).name, "CA")
  assert_equal(topology:atom(2).symbol, "C")
  assert_equal(topology:atom(3).name, "O")
  assert_equal(topology:atom(3).symbol, "O")
  assert_equal(topology:atom(1).type, "N3")
  assert_equal(topology:atom(2).type, "CT")
  assert_equal(topology:atom(3).type, "OW")
  assert_near(topology:atom(1).mass, 14.007, 1e-6)
  -- Amber charges are stored in units of 18.2223 e.
  assert_near(topology:atom(1).charge, -0.4157, 1e-4)
  assert_near(topology:atom(2).charge, 0.0337, 1e-4)
end)

test("prmtop residues and bonds", function()
  assert_equal(#topology.residues, 2)
  assert_equal(topology.residues[1].name, "ALA")
  assert_equal(topology.residues[2].name, "WAT")
  assert_equal(topology:atom(1).residue_index, 1)
  assert_equal(topology:atom(3).residue_index, 2)
  assert_equal(#topology.bonds, 1)
  assert_equal(topology.bonds[1].i, 1)
  assert_equal(topology.bonds[1].j, 2)
  assert_near(topology.unit_cell.a, 20, 1e-9)
  local subset = topology:subset({ 1, 2 })
  assert_equal(subset:atom(1).type, "N3")
  assert_equal(subset:atom(2).type, "CT")
  assert_equal(topology:clone():atom(3).type, "OW")
end)

test("prmtop read_molecule converts topology", function()
  local molecule = chem.io.prmtop.read_molecule(
    ROOT .. "/tests/fixtures/complex.prmtop")
  assert_equal(molecule.n_atoms, 3)
  assert_equal(#molecule.bonds, 1)
  assert_equal(molecule:atom(1).symbol, "N")
  assert_equal(molecule:atom(1).type, "N3")
  assert_near(molecule:atom(1).charge, -0.4157, 1e-4)
  local subset = chem.io.prmtop.read_molecule(
    ROOT .. "/tests/fixtures/complex.prmtop", { selection = "index 1-2" })
  assert_equal(subset.n_atoms, 2)
  assert_equal(#subset.bonds, 1)
end)

test("inpcrd attaches coordinates to the topology", function()
  assert_equal(system:n_atoms(), 3)
  assert_equal(system:n_frames(), 1)
  assert_near(system:distance(1, 2), math.sqrt(1.6), 1e-6)
  assert_near(system.topology:atom(1).charge, -0.4157, 1e-4)
  assert_near(system.boxes[1].a, 20, 1e-9)
end)

test("inpcrd and prmtop must agree on atom count", function()
  local ok, err = pcall(function()
    chem.load(ROOT .. "/tests/fixtures/complex.inpcrd",
      { topology = ROOT .. "/tests/fixtures/alanine.pdb" })
  end)
  assert_true(not ok)
  assert_true(tostring(err):find("topology with 15 atoms") ~= nil)
end)

test("inpcrd requires a topology", function()
  assert_error(function()
    chem.load(ROOT .. "/tests/fixtures/complex.inpcrd")
  end, "no atom names")
end)

test("DCD can pair with a prmtop topology", function()
  local trajectory = chem.load(ROOT .. "/tests/fixtures/water.dcd",
    { topology = ROOT .. "/tests/fixtures/complex.prmtop" })
  assert_equal(trajectory:n_frames(), 2)
  assert_equal(trajectory.topology:atom(1).name, "N")
  assert_near(trajectory:rmsd(trajectory, 2, 1), 1.0, 1e-6)
end)

test("prmtop without POINTERS raises", function()
  assert_error(function() chem.parse("%FLAG TITLE\n", "prmtop") end,
    "missing POINTERS")
end)

test("inpcrd writer round-trips coordinates, box and title", function()
  local path = os.tmpname() .. ".inpcrd"
  local returned = chem.save(path, system)
  local copy = chem.load(path,
    { topology = ROOT .. "/tests/fixtures/complex.prmtop" })
  os.remove(path)
  assert_equal(returned, path)
  assert_equal(copy:n_atoms(), 3)
  assert_equal(copy.topology.title, system.topology.title)
  assert_near(copy:distance(1, 2), system:distance(1, 2), 1e-6)
  assert_near(copy:position(1, 1), -1.2, 1e-6)
  assert_near(copy.boxes[1].a, 20, 1e-6)
  assert_near(copy.boxes[1].alpha, 90, 1e-6)
end)

test("inpcrd writer handles triclinic boxes, time and frame selection", function()
  local source = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1.5, 0, 0 } })
  source.topology.title = "triclinic"
  source.topology.unit_cell = {
    a = 20, b = 22, c = 24, alpha = 80, beta = 75, gamma = 70,
  }
  source.times[1] = 1.25
  local path = os.tmpname() .. ".inpcrd"
  chem.save(path, source)
  local copy = chem.load(path, { topology = source.topology })
  os.remove(path)
  local cell = copy.topology.unit_cell
  assert_near(copy.times[1], 1.25, 1e-6)
  assert_near(cell.a, 20, 1e-6)
  assert_near(cell.b, 22, 1e-6)
  assert_near(cell.c, 24, 1e-6)
  assert_near(cell.alpha, 80, 1e-6)
  assert_near(cell.beta, 75, 1e-6)
  assert_near(cell.gamma, 70, 1e-6)

  source:add_frame({ { 2, 0, 0 }, { 3.5, 0, 0 } })
  local second_path = os.tmpname() .. ".inpcrd"
  assert_error(function() chem.save(second_path, source) end, "single frame")
  chem.save(second_path, source, { frame = 2 })
  local second = chem.load(second_path, { topology = source.topology })
  os.remove(second_path)
  assert_near(second:position(1, 1), 2, 1e-6)

  local one = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  local parsed = chem.parse(
    "title\n    1\n   1.0000000   2.0000000   3.0000000\n", "inpcrd",
    { topology = one.topology })
  assert_equal(parsed:n_atoms(), 1)
  assert_near(parsed:position(1, 1), 1, 1e-7)
end)

test("inpcrd molecule helpers write and read with a topology", function()
  local molecule = chem.from_smiles("CCO")
  local path = os.tmpname() .. ".inpcrd"
  local returned = chem.io.inpcrd.write_molecule(path, molecule, nil, {
    title = "ethanol", box = { a = 20, b = 20, c = 20 },
  })
  assert_equal(returned, path)
  local topology = chem.Topology.new({ title = "ethanol" })
  topology:add_atom({ name = "C1", element = "C" })
  topology:add_atom({ name = "C2", element = "C" })
  topology:add_atom({ name = "O3", element = "O" })
  local system = chem.load(path, { topology = topology })
  assert_near(system.boxes[1].a, 20, 1e-6)
  assert_error(function()
    chem.io.inpcrd.read_molecule(path, {})
  end, "pass opts.topology")
  local copy = chem.io.inpcrd.read_molecule(path, { topology = topology })
  os.remove(path)
  assert_equal(copy.n_atoms, 3)
  assert_equal(copy.name, "ethanol")
  assert_equal(copy:atom(1).symbol, "C")
  assert_equal(copy:atom(3).symbol, "O")

  assert_error(function()
    chem.io.inpcrd.write_molecule(path, chem.molecule.new())
  end, "no atoms")
  assert_error(function()
    chem.io.inpcrd.write_molecule(path, molecule, "bad")
  end, "coordinates must be a list")
  assert_error(function()
    chem.io.inpcrd.write_molecule(path, molecule, {})
  end, "missing atom 1")
end)

test("inpcrd writer rejects empty systems", function()
  local path = os.tmpname() .. ".inpcrd"
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty) end, "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty) end, "no atoms")
end)
