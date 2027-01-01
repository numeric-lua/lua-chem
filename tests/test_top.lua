local chem = require("chem")

local topology = chem.load_topology(ROOT .. "/tests/fixtures/complex.top")

test("GROMACS top instantiates molecules", function()
  assert_equal(topology.n_atoms, 9)
  assert_equal(#topology.bonds, 6)
  assert_equal(#topology.residues, 3)
  assert_near(topology:charge(), 0.4, 1e-9)
  assert_equal(topology:atom(1).name, "N")
  assert_equal(topology:atom(1).symbol, "N")
  assert_equal(topology:atom(1).residue_name, "ALA")
  assert_near(topology:atom(1).charge, -0.3, 1e-9)
  assert_near(topology:atom(1).mass, 14.007, 1e-6)
end)

test("molecule numbering offsets residues and bonds", function()
  -- ALA residue 1, then the two SOL molecules become residues 2 and 3.
  local residues = {}
  for index = 1, topology.n_atoms do
    residues[topology:atom(index).resseq] = true
  end
  assert_true(residues[1] and residues[2] and residues[3])
  local bonds = {}
  for _, bond in ipairs(topology.bonds) do
    bonds[bond.i .. "-" .. bond.j] = true
  end
  assert_true(bonds["1-2"] and bonds["2-3"])
  assert_true(bonds["4-5"] and bonds["4-6"])
  assert_true(bonds["7-8"] and bonds["7-9"])
end)

test("top follows #include files", function()
  local included = chem.load_topology(ROOT .. "/tests/fixtures/includes.top")
  assert_equal(included.n_atoms, 2)
  assert_equal(included:atom(1).symbol, "Na")
  assert_near(included:charge(), 2.0, 1e-9)
end)

test("top without [ molecules ] instantiates every moleculetype", function()
  local text = [[
[ atomtypes ]
CT 6 12.011 0.0 A 0.3 0.4
[ moleculetype ]
ONE 1
[ atoms ]
1 CT 1 MOL C 1 0.0 12.011
]]
  local parsed = chem.parse(text, "top")
  assert_equal(parsed.n_atoms, 1)
end)

test("top read_molecule converts instantiated topology", function()
  local molecule = chem.io.top.read_molecule(
    ROOT .. "/tests/fixtures/complex.top")
  assert_equal(molecule.n_atoms, 9)
  assert_equal(#molecule.bonds, 6)
  assert_near(molecule:charge(), 0.4, 1e-9)
  assert_equal(molecule:components(), 3)
end)

test("top errors name the missing moleculetype", function()
  local text = [[
[ moleculetype ]
ONE 1
[ atoms ]
1 CT 1 MOL C 1 0.0 12.011
[ molecules ]
TWO 1
]]
  assert_error(function() chem.parse(text, "top") end, "unknown moleculetype")
end)
