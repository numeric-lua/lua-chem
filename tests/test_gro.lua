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

test("GRO malformed input raises", function()
  assert_error(function() chem.parse("water\nnot-a-number\n", "gro") end,
    "atom count")
end)
