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

test("top writer round-trips topology atoms, charges, types and bonds", function()
  local path = os.tmpname() .. ".top"
  local returned = chem.io.top.write(path, topology)
  assert_equal(returned, path)
  local copy = chem.load_topology(path)
  os.remove(path)
  assert_equal(copy.n_atoms, topology.n_atoms)
  assert_equal(#copy.bonds, #topology.bonds)
  assert_equal(#copy.residues, #topology.residues)
  assert_equal(copy:atom(1).name, topology:atom(1).name)
  assert_equal(copy:atom(1).residue_name, topology:atom(1).residue_name)
  assert_near(copy:atom(1).charge, topology:atom(1).charge, 1e-5)
  assert_near(copy:atom(1).mass, topology:atom(1).mass, 1e-3)
  assert_equal(copy:atom(1).type, topology:atom(1).type)

  local saved = os.tmpname() .. ".top"
  chem.save(saved, topology, { format = "top" })
  local loaded = chem.load_topology(saved)
  os.remove(saved)
  assert_equal(loaded.n_atoms, topology.n_atoms)
  assert_error(function() chem.io.top.write(path, nil) end,
    "Topology or System")
  assert_error(function()
    chem.io.top.write(path, chem.Topology.new())
  end, "no atoms")
  assert_error(function()
    chem.io.top.write(path, topology, { box = "bad" })
  end, "box")
end)

test("top write_molecule round-trips molecule atoms", function()
  local molecule = chem.from_smiles("CCO")
  molecule:atom(3).charge = -1
  local path = os.tmpname() .. ".top"
  chem.io.top.write_molecule(path, molecule, { title = "ethanol" })
  local copy = chem.io.top.read_molecule(path)
  os.remove(path)
  assert_equal(copy.n_atoms, 3)
  assert_equal(copy:atom(3).symbol, "O")
  assert_near(copy:charge(), -1, 1e-6)
  assert_equal(#copy.bonds, 2)
  assert_error(function()
    chem.io.top.write_molecule(path, chem.molecule.new())
  end, "no atoms")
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
