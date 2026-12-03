local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/alanine.pdb")

test("PDB topology counts and metadata", function()
  assert_equal(system:n_atoms(), 15)
  assert_equal(#system.topology.residues, 4)
  assert_equal(#system.topology:chains(), 2)
  assert_equal(#system.topology.bonds, 2)
  assert_equal(system.topology.title, "ALA GLY SER PEPTIDE")
  assert_near(system.topology.unit_cell.a, 20, 1e-9)
  assert_equal(system:n_frames(), 1)
end)

test("PDB atoms keep names, elements and residue identity", function()
  local ca = system.topology:atom(2)
  assert_equal(ca.name, "CA")
  assert_equal(ca.symbol, "C")
  assert_equal(ca.residue_name, "ALA")
  assert_equal(ca.chain, "A")
  assert_equal(ca.resseq, 1)
  assert_equal(ca.residue_index, 1)
  local water = system.topology:atom(15)
  assert_equal(water.residue_name, "HOH")
  assert_equal(water.symbol, "O")
  assert_equal(water.hetero, true)
end)

test("PDB CONECT records become bonds", function()
  local pairs_seen = {}
  for _, bond in ipairs(system.topology.bonds) do
    pairs_seen[bond.i .. "-" .. bond.j] = true
  end
  assert_true(pairs_seen["2-6"] or pairs_seen["6-2"])
  assert_true(pairs_seen["7-10"] or pairs_seen["10-7"])
end)

test("geometry from parsed coordinates", function()
  assert_near(system:distance(2, 7), 3.786819, 1e-5)
  assert_near(chem.measure.degrees(system:angle(1, 2, 3)), 133.264295, 1e-4)
  assert_near(math.abs(chem.measure.degrees(system:dihedral(1, 2, 3, 6))),
    180, 1e-6)
  assert_near(chem.measure.degrees(system:dihedral(1, 2, 3, 4)),
    -5.659123, 1e-4)
end)

test("mass and charge come from the element table", function()
  assert_true(system:mass() > 100 and system:mass() < 250)
  assert_near(system:charge(), 0, 1e-12)
  assert_true(system:summary():find("15 atoms", 1, true) ~= nil)
end)

test("out-of-range access raises", function()
  assert_error(function() return system:position(1, 99) end, "out of range")
  assert_error(function() return system:frame(2) end, "out of range")
end)

test("PDB write and read round-trip", function()
  local path = os.tmpname() .. ".pdb"
  local source = chem.load(ROOT .. "/tests/fixtures/alanine_traj.pdb")
  chem.save(path, source)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy:n_atoms(), source:n_atoms())
  assert_equal(copy:n_frames(), source:n_frames())
  assert_equal(#copy.topology.bonds, #source.topology.bonds)
  assert_equal(copy.topology.title, source.topology.title)
  assert_near(copy:distance(2, 7), source:distance(2, 7), 1e-3)
  assert_equal(copy.topology:atom(2).symbol, "C")
end)
