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
