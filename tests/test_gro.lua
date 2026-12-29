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

test("GRO writer rejects empty systems and supports explicit format", function()
  local path = os.tmpname()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty, { format = "gro" }) end,
    "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty, { format = "gro" }) end,
    "no atoms")
  chem.save(path, system, { format = "gro" })
  local copy = chem.load(path, { format = "gro" })
  os.remove(path)
  assert_equal(copy:n_frames(), 2)
end)
