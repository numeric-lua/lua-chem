local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/water.dcd",
  { topology = ROOT .. "/tests/fixtures/water.gro" })

test("DCD frames attach to a topology", function()
  assert_equal(system:n_atoms(), 3)
  assert_equal(system:n_frames(), 2)
  assert_equal(system.topology:atom(1).symbol, "O")
  assert_equal(system.topology:atom(2).symbol, "H")
end)

test("DCD coordinates and unit cell", function()
  assert_near(system:distance(1, 2, 1), 0.957, 1e-6)
  assert_near(system:position(1, 2), 0.957, 1e-6)
  assert_near(system:position(2, 2), 1.957, 1e-6)
  local box = system.boxes[1]
  assert_near(box.a, 20, 1e-9)
  assert_near(box.c, 20, 1e-9)
end)

test("DCD rigid shift shows up as rmsd", function()
  assert_near(system:rmsd(system, 2, 1), 1.0, 1e-6)
  local fit = chem.measure.superpose(system:frame(2), system:frame(1))
  assert_near(fit.rmsd, 0, 1e-6)
end)

test("DCD requires a topology and a matching atom count", function()
  assert_error(function() chem.load(ROOT .. "/tests/fixtures/water.dcd") end,
    "no topology")
  assert_error(function()
    chem.load(ROOT .. "/tests/fixtures/water.dcd",
      { topology = ROOT .. "/tests/fixtures/alanine.pdb" })
  end, "topology has")
end)

test("DCD rejects non-DCD data", function()
  assert_error(function() chem.io.dcd.parse("too short", {}) end, "too short")
  assert_error(function() chem.io.dcd.parse(string.rep("x", 200), {}) end,
    "no CORD")
end)
