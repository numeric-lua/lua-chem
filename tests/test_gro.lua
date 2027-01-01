local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/water.gro")

test("GRO parses atoms and units", function()
  assert_equal(system:n_atoms(), 3)
  assert_equal(system:n_frames(), 2)
  assert_equal(system.topology:atom(1).symbol, "O")
  assert_equal(system.topology:atom(2).symbol, "H")
  assert_equal(system.topology:atom(3).symbol, "H")
  assert_equal(system.topology:atom(1).residue_name, "WAT")
  -- 0.096 nm in the file is 0.96 A in the model.
  assert_near(system:distance(1, 2), 0.96, 1e-9)
end)

test("GRO frames are independent", function()
  assert_near(system:rmsd(system, 2, 1), 1.0, 1e-9)
  assert_near(system:position(2, 1), 1.0, 1e-9)
end)

test("GRO boxes are converted from nm and kept per frame", function()
  assert_near(system.boxes[1].a, 20, 1e-9)
  assert_near(system.boxes[2].c, 20, 1e-9)
  assert_near(system.topology.unit_cell.b, 20, 1e-9)
end)

test("GRO malformed input raises", function()
  assert_error(function() chem.parse("water\nnot-a-number\n", "gro") end,
    "atom count")
end)

test("GRO writer round-trips a multi-frame system with boxes", function()
  local path = os.tmpname() .. ".gro"
  local returned = chem.save(path, system, { title = "copied water" })
  assert_equal(returned, path)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy:n_atoms(), system:n_atoms())
  assert_equal(copy:n_frames(), system:n_frames())
  assert_equal(copy.topology.title, "copied water")
  assert_equal(copy.topology:atom(1).symbol, "O")
  assert_equal(copy.topology:atom(2).name, "HW1")
  assert_equal(copy.topology:atom(1).residue_name, "WAT")
  assert_near(copy:position(2, 1), 1.0, 1e-2)
  assert_near(copy:rmsd(system, 2, 1), 1.0, 1e-2)
  assert_near(copy.boxes[1].a, 20, 1e-4)
  assert_near(copy.boxes[2].c, 20, 1e-4)
end)

test("GRO preserves per-frame title comments", function()
  local custom = chem.system(
    { { name = "OW", element = "O", residue_name = "WAT" } },
    { { 0, 0, 0 } }, { title = "first title" })
  custom:add_frame({ { 1, 0, 0 } },
    { comment = "second title", box = { a = 20, b = 20, c = 20 } })
  local path = os.tmpname() .. ".gro"
  chem.save(path, custom)
  local copy = chem.load(path)
  assert_equal(copy.topology.title, "first title")
  assert_equal(copy.frame_comments[1], "first title")
  assert_equal(copy.frame_comments[2], "second title")
  chem.save(path, custom, { title = "override" })
  local overridden = chem.load(path)
  os.remove(path)
  assert_equal(overridden.frame_comments[1], "override")
  assert_equal(overridden.frame_comments[2], "override")
end)

test("GRO molecule helpers round-trip elements and coordinates", function()
  local molecule = chem.from_smiles("CCO")
  local path = os.tmpname() .. ".gro"
  local returned = chem.io.gro.write_molecule(path, molecule, nil, {
    title = "ethanol", box = { a = 20, b = 20, c = 20 },
  })
  assert_equal(returned, path)
  local copy = chem.io.gro.read_molecule(path)
  local system = chem.load(path)
  os.remove(path)
  assert_equal(copy.n_atoms, 3)
  assert_equal(copy.name, "ethanol")
  assert_equal(copy:atom(1).symbol, "C")
  assert_equal(copy:atom(3).symbol, "O")
  assert_equal(system:n_frames(), 1)
  assert_equal(system.frame_comments[1], "ethanol")
  assert_near(system.boxes[1].a, 20, 1e-4)

  assert_error(function()
    chem.io.gro.write_molecule(path, chem.molecule.new())
  end, "no atoms")
  assert_error(function()
    chem.io.gro.write_molecule(path, molecule, "bad")
  end, "coordinates must be a list")
  assert_error(function()
    chem.io.gro.write_molecule(path, molecule, {})
  end, "missing atom 1")
end)

test("GRO multi-block helpers handle differing atom counts", function()
  local path = os.tmpname() .. ".gro"
  local returned = chem.io.gro.write_molecules(path, {
    { molecule = chem.from_smiles("CCO"), title = "ethanol",
      box = { a = 20, b = 20, c = 20 } },
    chem.from_smiles("c1ccccc1"),
  })
  assert_equal(returned, path)
  local systems = chem.io.gro.read_all(path)
  local molecules = chem.io.gro.read_molecules(path)
  os.remove(path)
  assert_equal(#systems, 2)
  assert_equal(systems[1]:n_atoms(), 3)
  assert_equal(systems[2]:n_atoms(), 6)
  assert_equal(systems[1].frame_comments[1], "ethanol")
  assert_near(systems[1].boxes[1].a, 20, 1e-4)
  assert_equal(molecules[1].n_atoms, 3)
  assert_equal(molecules[2].n_atoms, 6)

  assert_error(function() chem.io.gro.parse_all("") end, "no atoms")
  assert_error(function()
    chem.io.gro.write_molecules(path, {})
  end, "non%-empty")
  assert_error(function()
    chem.io.gro.write_molecules(path, { chem.from_smiles("C"), {} })
  end, "record 2")
end)

test("GRO writer rejects empty systems and supports explicit format", function()
  local path = os.tmpname()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty, { format = "gro" }) end,
    "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty, { format = "gro" }) end,
    "no atoms")
  chem.save(path, system, {
    format = "gro", box = { a = 30, b = 30, c = 30 },
  })
  local copy = chem.load(path, { format = "gro" })
  os.remove(path)
  assert_equal(copy:n_frames(), 2)
  assert_near(copy.boxes[1].a, 30, 1e-4)
  assert_near(copy.boxes[2].c, 30, 1e-4)
  assert_error(function()
    chem.io.gro.write(path, system, { box = "bad" })
  end, "box")
end)

test("GRO parses nine-value triclinic boxes into cell angles", function()
  local text = "triclinic\n    1\n" ..
    "    1WAT  OW       1   0.000   0.000   0.000\n" ..
    string.format("%10.5f%10.5f%10.5f%10.5f%10.5f%10.5f%10.5f%10.5f%10.5f\n",
      2.0, 2.59808, 4.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0)
  local parsed = chem.parse(text, "gro")
  local cell = parsed.topology.unit_cell
  assert_near(cell.a, 20, 1e-4)
  assert_near(cell.b, 30, 1e-4)
  assert_near(cell.c, 40, 1e-4)
  assert_near(cell.alpha, 90, 1e-3)
  assert_near(cell.beta, 90, 1e-3)
  assert_near(cell.gamma, 60, 1e-2)
end)

test("GRO writer round-trips a triclinic unit cell", function()
  local source = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  source.topology.unit_cell = {
    a = 20, b = 22, c = 24, alpha = 80, beta = 75, gamma = 70,
  }
  local path = os.tmpname() .. ".gro"
  chem.save(path, source)
  local copy = chem.load(path)
  os.remove(path)
  local cell = copy.topology.unit_cell
  assert_near(cell.a, 20, 1e-3)
  assert_near(cell.b, 22, 1e-3)
  assert_near(cell.c, 24, 1e-3)
  assert_near(cell.alpha, 80, 0.01)
  assert_near(cell.beta, 75, 0.01)
  assert_near(cell.gamma, 70, 0.01)
end)
