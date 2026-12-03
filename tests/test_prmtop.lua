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
