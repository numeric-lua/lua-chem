local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/alanine.pdb")

test("PDB topology counts and metadata", function()
  assert_equal(system:n_atoms(), 15)
  assert_equal(#system.topology.residues, 4)
  assert_equal(#system.topology:chains(), 2)
  assert_equal(#system.topology.bonds, 2)
  assert_equal(system.topology.title, "ALA GLY SER PEPTIDE")
  assert_equal(system.topology.header, "TEST STRUCTURE")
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

test("PDB CONECT repetitions preserve integer bond orders", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 2, 0, 0 } })
  source.topology:add_bond(1, 2, 2)
  source.topology:add_bond(2, 3, 3)
  local path = os.tmpname() .. ".pdb"
  chem.save(path, source)
  local copy = chem.load(path)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()
  os.remove(path)
  assert_equal(#copy.topology.bonds, 2)
  assert_near(copy.topology.bonds[1].order, 2, 1e-9)
  assert_near(copy.topology.bonds[2].order, 3, 1e-9)
  assert_equal(select(2, text:gsub("CONECT", "")), 5)

  local bidirectional = chem.parse(
    "ATOM      1  C1  MOL A   1       0.000   0.000   0.000  1.00  0.00           C  \n" ..
    "ATOM      2  C2  MOL A   1       1.000   0.000   0.000  1.00  0.00           C  \n" ..
    "CONECT    1    2\nCONECT    2    1\nEND\n", "pdb")
  assert_equal(#bidirectional.topology.bonds, 1)
  assert_near(bidirectional.topology.bonds[1].order, 1, 1e-9)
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

test("PDB writer preserves atom columns and separates chains with TER", function()
  local custom = chem.system({
    { name = "CA", element = "C", residue_name = "ALA", chain = "A",
      resseq = 10, insertion = "A", altloc = "A", occupancy = 0.50,
      bfactor = 12.34, segid = "PROA", hetero = false, charge = 1 },
    { name = "O", element = "O", residue_name = "HOH", chain = "W",
      resseq = 1, occupancy = 1.00, bfactor = 20.00, segid = "SOLV",
      hetero = true, charge = -1 },
  }, { { 1, 2, 3 }, { 4, 5, 6 } })
  custom:add_frame({ { 1.5, 2.5, 3.5 }, { 4.5, 5.5, 6.5 } })
  custom.topology:add_bond(1, 2)

  local path = os.tmpname() .. ".pdb"
  chem.save(path, custom)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()
  local copy = chem.load(path)
  os.remove(path)

  local ters = 0
  for line in text:gmatch("[^\n]+") do
    if line:match("^TER") then ters = ters + 1 end
  end
  assert_equal(ters, 4)
  assert_equal(copy:n_frames(), 2)
  assert_equal(#copy.topology.bonds, 1)
  local first = copy.topology:atom(1)
  assert_equal(first.name, "CA")
  assert_equal(first.residue_name, "ALA")
  assert_equal(first.chain, "A")
  assert_equal(first.resseq, 10)
  assert_equal(first.insertion, "A")
  assert_equal(first.altloc, "A")
  assert_near(first.occupancy, 0.50, 1e-9)
  assert_near(first.bfactor, 12.34, 1e-9)
  assert_equal(first.segid, "PROA")
  assert_equal(first.hetero, false)
  assert_near(first.charge, 1, 1e-9)
  local second = copy.topology:atom(2)
  assert_equal(second.hetero, true)
  assert_equal(second.chain, "W")
  assert_equal(second.segid, "SOLV")
  assert_near(second.charge, -1, 1e-9)
  assert_near(copy:position(2, 1), 1.5, 1e-3)
end)

test("PDB writer rejects empty systems", function()
  local path = os.tmpname() .. ".pdb"
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty) end, "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty) end, "no atoms")
end)

test("PDB altloc option selects the kept conformer", function()
  local custom = chem.system({
    { name = "N", element = "N", residue_name = "ALA", chain = "A",
      resseq = 1, altloc = "A" },
    { name = "N", element = "N", residue_name = "ALA", chain = "A",
      resseq = 1, altloc = "B" },
  }, { { 0, 0, 0 }, { 5, 0, 0 } })
  local path = os.tmpname() .. ".pdb"
  chem.save(path, custom)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()

  local default = chem.parse(text, "pdb")
  assert_equal(default:n_atoms(), 1)
  assert_equal(default.topology:atom(1).altloc, "A")
  assert_near(default:position(1, 1), 0, 1e-9)

  local second = chem.load(path, { altloc = "B" })
  os.remove(path)
  assert_equal(second:n_atoms(), 1)
  assert_equal(second.topology:atom(1).altloc, "B")
  assert_near(second:position(1, 1), 5, 1e-9)

  assert_error(function() chem.parse(text, "pdb", { altloc = "C" }) end,
    "no ATOM")
  assert_error(function() chem.parse(text, "pdb", { altloc = "AB" }) end,
    "single character")
  assert_error(function() chem.parse(text, "pdb", { altloc = 1 }) end,
    "single character")
end)

test("Topology residue navigation helpers", function()
  local topology = system.topology
  local first = topology:residue_of(1)
  assert_equal(first.index, 1)
  assert_equal(first.name, "ALA")
  assert_equal(first.chain, "A")
  assert_equal(topology:residue_of(15).name, "HOH")

  local atoms = topology:residue_atoms(1)
  assert_equal(#atoms, 5)
  assert_equal(atoms[1], 1)
  assert_equal(atoms[5], 5)
  atoms[1] = 99
  assert_equal(topology:residue_atoms(1)[1], 1)
  assert_equal(#topology:residue_atoms(4), 1)

  assert_equal(topology:residue_by_id("A", 2).name, "GLY")
  assert_equal(topology:residue_by_id("W", 1).name, "HOH")
  assert_equal(topology:residue_by_id("A", 99), nil)

  local inserted = chem.Topology.new()
  inserted:add_atom({ name = "N", element = "N", residue_name = "ALA",
    chain = "A", resseq = 5, insertion = "B" })
  inserted:add_atom({ name = "CA", element = "C", residue_name = "ALA",
    chain = "A", resseq = 5, insertion = "B" })
  local residue = inserted:residue_by_id("A", 5, "B")
  assert_equal(residue.index, 1)
  assert_equal(#inserted:residue_atoms(1), 2)

  assert_error(function() topology:residue_of(99) end, "out of range")
  assert_error(function() topology:residue_atoms(99) end, "out of range")
  assert_error(function() topology:residue_atoms(0) end, "out of range")
end)

test("PDB header and remarks round-trip and clone independently", function()
  local custom = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  custom.topology.header = "MY STRUCTURE"
  custom.topology.remarks = { "1 first note", "2 second note" }
  local path = os.tmpname() .. ".pdb"
  chem.save(path, custom)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy.topology.header, "MY STRUCTURE")
  assert_equal(#copy.topology.remarks, 2)
  assert_equal(copy.topology.remarks[1], "1 first note")
  assert_equal(copy.topology.remarks[2], "2 second note")

  local clone = custom.topology:clone()
  assert_equal(clone.header, "MY STRUCTURE")
  assert_equal(clone.remarks[2], "2 second note")
  clone.remarks[1] = "changed"
  assert_equal(custom.topology.remarks[1], "1 first note")
  local subset = custom.topology:subset({ 1 })
  assert_equal(subset.header, "MY STRUCTURE")
  assert_equal(#subset.remarks, 2)
end)

test("PDB writer accepts title, header and remark overrides", function()
  local custom = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  custom.topology.header = "OLD HEADER"
  custom.topology.title = "OLD TITLE"
  custom.topology.remarks = { "old remark" }
  local path = os.tmpname() .. ".pdb"
  chem.save(path, custom, {
    title = "NEW TITLE",
    header = "NEW HEADER",
    remarks = { "1 first", "2 second" },
    box = { a = 25, b = 26, c = 27, alpha = 90, beta = 90, gamma = 90 },
  })
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy.topology.title, "NEW TITLE")
  assert_equal(copy.topology.header, "NEW HEADER")
  assert_equal(#copy.topology.remarks, 2)
  assert_equal(copy.topology.remarks[1], "1 first")
  assert_equal(copy.topology.remarks[2], "2 second")
  assert_near(copy.topology.unit_cell.a, 25, 1e-9)
  assert_near(copy.topology.unit_cell.c, 27, 1e-9)
  assert_error(function()
    chem.io.pdb.write(path, custom, { remarks = "bad" })
  end, "remarks")
  assert_error(function()
    chem.io.pdb.write(path, custom, { box = "bad" })
  end, "box")
end)

test("PDB writer wraps long titles across TITLE records", function()
  local custom = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  local long = string.rep("ABCDEFGHIJ ", 8):gsub("%s+$", "")
  custom.topology.title = long
  local path = os.tmpname() .. ".pdb"
  chem.save(path, custom)
  local handle = assert(io.open(path, "rb"))
  local text = handle:read("*a")
  handle:close()
  local copy = chem.load(path)
  os.remove(path)
  assert_true(select(2, text:gsub("TITLE", "")) >= 2)
  assert_equal(copy.topology.title, long)
end)

test("PDB molecule helpers round-trip atoms, bonds and charges", function()
  local molecule = chem.from_smiles("CCO")
  molecule:atom(3).charge = -1
  local path = os.tmpname() .. ".pdb"
  local returned = chem.io.pdb.write_molecule(path, molecule, nil,
    { title = "ethanol" })
  assert_equal(returned, path)
  local copy = chem.io.pdb.read_molecule(path)
  local system = chem.load(path)
  os.remove(path)
  assert_equal(copy.n_atoms, 3)
  assert_equal(copy.name, "ethanol")
  assert_equal(copy:atom(1).symbol, "C")
  assert_equal(copy:atom(3).symbol, "O")
  assert_equal(#copy.bonds, 2)
  assert_near(copy:charge(), -1, 1e-9)
  assert_equal(system:n_frames(), 1)
  assert_true(system:distance(1, 2) > 0)

  assert_error(function()
    chem.io.pdb.write_molecule(path, chem.molecule.new())
  end, "no atoms")
  assert_error(function()
    chem.io.pdb.write_molecule(path, molecule, "bad")
  end, "coordinates must be a list")
  assert_error(function()
    chem.io.pdb.write_molecule(path, molecule, {})
  end, "missing atom 1")
end)

test("Topology bond adjacency helpers", function()
  local topology = chem.Topology.new()
  for index = 1, 4 do
    topology:add_atom({ name = "C" .. index, element = "C" })
  end
  topology:add_bond(1, 3)
  topology:add_bond(1, 2)
  topology:add_bond(2, 3)

  local bond = topology:bond(3, 1)
  assert_true(bond ~= nil)
  assert_equal(bond, topology.bonds[1])
  assert_equal(topology:bond(1, 4), nil)
  assert_equal(topology:bond(1, 1), nil)
  assert_true(topology:is_bonded(1, 2))
  assert_true(topology:is_bonded(2, 1))
  assert_true(not topology:is_bonded(1, 4))
  assert_true(not topology:is_bonded(4, 4))

  local neighbors = topology:neighbors(1)
  assert_equal(#neighbors, 2)
  assert_equal(neighbors[1], 2)
  assert_equal(neighbors[2], 3)
  assert_equal(#topology:neighbors(4), 0)
  local bonds = topology:bonds_of(1)
  assert_equal(#bonds, 2)
  assert_equal(bonds[1], topology.bonds[1])
  assert_equal(bonds[2], topology.bonds[2])
  assert_equal(#topology:bonds_of(4), 0)

  assert_error(function() topology:neighbors(99) end, "out of range")
  assert_error(function() topology:bonds_of(0) end, "out of range")
  assert_error(function() topology:bond(1, 99) end, "out of range")
  assert_error(function() topology:is_bonded(99, 1) end, "out of range")
end)
