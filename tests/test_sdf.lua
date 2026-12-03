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
