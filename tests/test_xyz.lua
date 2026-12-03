local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/water.xyz")

test("XYZ parses atoms and elements", function()
  assert_equal(system:n_atoms(), 3)
  assert_equal(system:n_frames(), 2)
  assert_equal(system.topology:atom(1).symbol, "O")
  assert_equal(system.topology:atom(2).symbol, "H")
  assert_equal(system.topology.title, "water")
end)

test("XYZ geometry", function()
  assert_near(system:distance(1, 2), 0.957, 1e-9)
  local angle = chem.measure.degrees(system:angle(2, 1, 3))
  assert_near(angle, 104.5, 1.0)
end)

test("XYZ frames stay independent", function()
  local x = system:position(2, 1)
  assert_near(x, 1.0, 1e-9)
  assert_near(system:rmsd(system, 2, 1), 1.0, 1e-9)
end)

test("unknown formats and malformed input raise", function()
  assert_error(function() chem.load("molecule.mol2") end, "no reader")
  assert_error(function() chem.parse("5\nonly one\nH 0 0 0\n", "xyz") end, "truncated")
  assert_error(function() chem.parse("0\n", "xyz") end, "no atoms")
end)

test("in-memory PDB parsing works", function()
  local text = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
  local parsed = chem.parse(text, "pdb")
  assert_equal(parsed:n_atoms(), 1)
  assert_equal(parsed.topology:atom(1).residue_name, "ALA")
end)
