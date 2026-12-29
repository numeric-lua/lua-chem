local chem = require("chem")

local function molecule(text)
  return chem.from_smiles(text)
end

test("SMILES parses small molecules", function()
  local water = molecule("O")
  assert_near(water:molecular_weight(), 18.015, 1e-3)
  assert_equal(water:formula(), "H2O")

  local ethanol = molecule("CCO")
  assert_equal(ethanol.n_atoms, 3)
  assert_equal(ethanol:formula(), "C2H6O")
  assert_near(ethanol:molecular_weight(), 46.069, 1e-3)
  assert_equal(ethanol:degree(2), 2)
  assert_equal(ethanol:hydrogen_count(1), 3)
end)

test("SMILES rings and aromaticity", function()
  local benzene = molecule("c1ccccc1")
  assert_equal(benzene:formula(), "C6H6")
  assert_near(benzene:molecular_weight(), 78.114, 1e-3)
  assert_equal(benzene:ring_count(), 1)
  assert_equal(#benzene:rings()[1], 6)
  assert_equal(benzene:aromatic_atoms(), 6)
  assert_equal(benzene:aromatic_rings(), 1)
  assert_true(benzene:is_in_ring(1))

  local pyridine = molecule("n1ccccc1")
  assert_equal(pyridine:formula(), "C5H5N")
  assert_near(pyridine:molecular_weight(), 79.102, 1e-3)
end)

test("SMILES handles branches and fused rings", function()
  local aspirin = molecule("CC(=O)Oc1ccccc1C(=O)O")
  assert_equal(aspirin:formula(), "C9H8O4")
  assert_near(aspirin:molecular_weight(), 180.159, 1e-3)
  assert_equal(aspirin:ring_count(), 1)
  assert_equal(aspirin:hydrogen_bond_donors(), 1)
  assert_equal(aspirin:hydrogen_bond_acceptors(), 4)

  local caffeine = molecule("Cn1c(=O)c2c(ncn2C)n(C)c1=O")
  assert_equal(caffeine:formula(), "C8H10N4O2")
  assert_near(caffeine:molecular_weight(), 194.194, 1e-3)
  assert_equal(caffeine:ring_count(), 2)
  assert_equal(caffeine:hydrogen_bond_acceptors(), 6)
  assert_equal(caffeine:hydrogen_bond_donors(), 0)
end)

test("SMILES bracket atoms carry charge and isotopes", function()
  local ammonium = molecule("[NH4+]")
  assert_equal(ammonium:formula(), "H4N")
  assert_equal(ammonium:charge(), 1)
  assert_equal(ammonium:hydrogen_count(1), 4)

  local labelled = molecule("[13CH4]")
  assert_equal(labelled:atom(1).isotope, 13)
  assert_equal(labelled:formula(), "CH4")
end)

test("SMILES handles disconnected components and wildcards", function()
  local salts = molecule("C.C")
  assert_equal(salts.n_atoms, 2)
  assert_equal(salts:components(), 2)
  assert_equal(salts:formula(), "C2H8")
  local wildcard = molecule("*C")
  assert_equal(wildcard.n_atoms, 2)
  assert_equal(wildcard:atom(1).symbol, "*")
end)

test("rotatable bonds follow the acyclic rule", function()
  assert_equal(molecule("CCCC"):rotatable_bonds(), 1)
  assert_equal(molecule("c1ccccc1"):rotatable_bonds(), 0)
  assert_equal(molecule("CC(=O)Oc1ccccc1C(=O)O"):rotatable_bonds(), 3)
end)

test("SMILES bracket charges accept repeated signs and magnitudes", function()
  local iron = molecule("[Fe+2]")
  assert_equal(iron:charge(), 2)
  assert_equal(iron:atom(1).symbol, "Fe")
  assert_equal(molecule("[O-2]"):charge(), -2)
  assert_equal(molecule("[Fe++]"):charge(), 2)
  assert_error(function() molecule("[Fe+-]") end, "charge signs")
end)

test("SMILES errors are explicit", function()
  assert_error(function() molecule("") end, "must be a non")
  assert_error(function() molecule("C1CC") end, "unclosed ring")
  assert_error(function() molecule("C(C") end, "unbalanced")
  assert_error(function() molecule("Q") end, "brackets")
end)

local function assert_smiles_roundtrip(text)
  local original = molecule(text)
  local serialized = chem.smiles.write(original)
  assert_equal(original:to_smiles(), serialized)
  local copy = molecule(serialized)
  assert_equal(copy.n_atoms, original.n_atoms)
  assert_equal(#copy.bonds, #original.bonds)
  assert_equal(copy:formula(), original:formula())
  assert_equal(copy:charge(), original:charge())
  assert_equal(copy:ring_count(), original:ring_count())
  assert_equal(copy:aromatic_atoms(), original:aromatic_atoms())
  assert_equal(copy:components(), original:components())
  assert_near(copy:molecular_weight(), original:molecular_weight(), 1e-9)
  assert_equal(chem.fingerprint.size(chem.fingerprint.morgan(copy)),
    chem.fingerprint.size(chem.fingerprint.morgan(original)))
  assert_equal(chem.smiles.write(copy), serialized)
  return serialized, original, copy
end

test("SMILES writer serializes organic molecules deterministically", function()
  assert_equal(chem.smiles.write(molecule("CCO")), "CCO")
  assert_equal(chem.smiles.write(molecule("c1ccccc1")), "c1ccccc1")
  local aspirin = assert_smiles_roundtrip("CC(=O)Oc1ccccc1C(=O)O")
  assert_true(aspirin:find("c1ccccc1", 1, true) ~= nil)
  assert_smiles_roundtrip("Cn1c(=O)c2c(ncn2C)n(C)c1=O")
  assert_smiles_roundtrip("C1CCCCC=1")
end)

test("SMILES writer keeps bracket atoms, components and chirality", function()
  local labelled = assert_smiles_roundtrip("[13CH3-]")
  assert_true(labelled:find("13", 1, true) ~= nil)
  assert_smiles_roundtrip("[nH]")
  assert_smiles_roundtrip("[NH4+]")
  assert_smiles_roundtrip("[Fe+2]")
  assert_smiles_roundtrip("[Na+].[Cl-]")
  assert_smiles_roundtrip("*C")
  assert_smiles_roundtrip("[C@@H](O)(N)S")
end)

test("SMILES writer uses percent ring digits after nine", function()
  local graph = chem.molecule.new()
  for _ = 1, 12 do graph:add_atom({ symbol = "C" }) end
  for index = 1, 11 do graph:add_bond(index, index + 1) end
  for index = 3, 12 do graph:add_bond(1, index) end
  local text = chem.smiles.write(graph)
  assert_true(text:find("%10", 1, true) ~= nil)
  local copy = molecule(text)
  assert_equal(copy.n_atoms, 12)
  assert_equal(#copy.bonds, 21)
end)

test("SMILES writer validates its molecule", function()
  assert_error(function() chem.smiles.write(nil) end, "needs a Molecule")
  assert_error(function() chem.smiles.write(chem.molecule.new()) end,
    "no atoms")
end)

test("Molecule subset reindexes atoms and preserves attributes", function()
  local fragment = molecule("CCO"):subset({ 2, 3 })
  assert_equal(fragment.n_atoms, 2)
  assert_equal(#fragment.bonds, 1)
  assert_equal(fragment:atom(1).symbol, "C")
  assert_equal(fragment:atom(2).symbol, "O")
  assert_equal(fragment:atom(1).index, 1)
  assert_equal(fragment:atom(2).index, 2)
  assert_equal(fragment.bonds[1].i, 1)
  assert_equal(fragment.bonds[1].j, 2)
  assert_equal(fragment:formula(), "CH4O")

  local labelled = molecule("[13CH3-]"):subset({ 1 })
  assert_equal(labelled:atom(1).isotope, 13)
  assert_equal(labelled:atom(1).charge, -1)
  assert_equal(labelled:atom(1).explicit_hydrogens, 3)

  local wildcard = molecule("*C"):subset({ 1 })
  assert_true(wildcard:atom(1).wildcard)
  assert_equal(wildcard:atom(1).symbol, "*")

  local aromatic = molecule("c1ccccc1"):subset({ 1, 2, 3 })
  assert_equal(#aromatic.bonds, 2)
  assert_near(aromatic.bonds[1].order, 1.5, 1e-9)
  assert_true(aromatic.bonds[1].aromatic)
end)

test("Molecule clone is independent", function()
  local original = molecule("CCO")
  local copy = original:clone()
  assert_equal(copy:formula(), original:formula())
  assert_equal(copy:to_smiles(), original:to_smiles())
  copy.atoms[1].charge = 1
  copy:add_atom({ symbol = "N" })
  assert_equal(original.n_atoms, 3)
  assert_equal(original:charge(), 0)
  assert_equal(copy:charge(), 1)
  assert_true(copy:atom(1) ~= original:atom(1))
  assert_true(copy.bonds[1] ~= original.bonds[1])
end)

test("Molecule bond lookup and subset errors", function()
  local ethanol = molecule("CCO")
  local bond = ethanol:bond(1, 2)
  assert_true(bond ~= nil)
  assert_equal(bond.order, 1)
  assert_true(ethanol:bond(2, 1) == bond)
  assert_equal(ethanol:bond(1, 3), nil)
  assert_error(function() ethanol:bond(1, 99) end, "missing atom")
  assert_error(function() ethanol:subset("all") end, "list")
  assert_error(function() ethanol:subset({ 4 }) end, "out of range")
  assert_error(function() ethanol:subset({ 1, 1 }) end, "repeated")
  local empty = ethanol:subset({})
  assert_equal(empty.n_atoms, 0)
  assert_equal(#empty.bonds, 0)
end)

test("Molecule fragments split connected components", function()
  local salt = molecule("[Na+].[Cl-]")
  local fragments = salt:fragments()
  assert_equal(#fragments, 2)
  assert_equal(fragments[1].n_atoms, 1)
  assert_equal(fragments[1]:atom(1).symbol, "Na")
  assert_near(fragments[1]:charge(), 1, 1e-9)
  assert_equal(fragments[2]:atom(1).symbol, "Cl")
  assert_near(fragments[2]:charge(), -1, 1e-9)

  local ring = molecule("c1ccccc1"):fragments()
  assert_equal(#ring, 1)
  assert_equal(ring[1].n_atoms, 6)
  assert_equal(#ring[1].bonds, 6)
  assert_equal(ring[1]:aromatic_atoms(), 6)
  assert_equal(#chem.molecule.new():fragments(), 0)
end)

test("Molecule merge concatenates atoms and bonds", function()
  local ethanol = molecule("CCO")
  local water = molecule("O")
  local merged = ethanol:merge(water)
  assert_equal(merged.n_atoms, 4)
  assert_equal(#merged.bonds, 2)
  assert_equal(merged:components(), 2)
  assert_equal(merged:formula(), "C2H8O2")
  assert_equal(merged.bonds[1].i, 1)
  assert_equal(merged.bonds[2].j, 3)
  assert_equal(merged:to_smiles(), "CCO.O")
  assert_equal(ethanol.n_atoms, 3)
  assert_equal(water.n_atoms, 1)

  local labelled = molecule("[13CH3-]"):merge(molecule("c1ccccc1"))
  assert_equal(labelled.n_atoms, 7)
  assert_equal(#labelled.bonds, 6)
  assert_equal(labelled:atom(1).isotope, 13)
  assert_equal(labelled:atom(1).charge, -1)
  assert_equal(labelled:atom(1).explicit_hydrogens, 3)
  assert_equal(labelled:aromatic_atoms(), 6)
  assert_error(function() ethanol:merge(nil) end, "another Molecule")
  assert_error(function() ethanol:merge({}) end, "another Molecule")
end)

test("from_system converts topology atoms, bonds and charges", function()
  local source = chem.system({
    { name = "C1", element = "C", charge = 1 },
    { name = "C2", element = "C" },
    { name = "O1", element = "O", charge = -1 },
  }, { { 0, 0, 0 }, { 1.4, 0, 0 }, { 2.0, 0, 0 } })
  source.topology.title = "bridge"
  source.topology:add_bond(1, 2, 1)
  source.topology:add_bond(2, 3, 2)

  local mol = chem.from_system(source)
  assert_equal(mol.n_atoms, 3)
  assert_equal(#mol.bonds, 2)
  assert_equal(mol.name, "bridge")
  assert_equal(mol:atom(1).symbol, "C")
  assert_equal(mol:atom(3).symbol, "O")
  assert_near(mol:charge(), 0, 1e-9)
  assert_near(mol:bond(2, 3).order, 2, 1e-9)
  assert_equal(mol:formula(), "C2H4O")

  local selected = chem.from_system(source, { selection = "index 2-3" })
  assert_equal(selected.n_atoms, 2)
  assert_equal(#selected.bonds, 1)
  assert_near(selected:bond(1, 2).order, 2, 1e-9)
  assert_near(selected:charge(), -1, 1e-9)
end)

test("from_system infers aromatic atoms and reads SDF systems", function()
  local ring = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
  }, { { 0, 0, 0 }, { 1.4, 0, 0 }, { 0.7, 1.2, 0 } })
  ring.topology:add_bond(1, 2, 1.5)
  ring.topology:add_bond(2, 3, 1.5)
  ring.topology:add_bond(3, 1, 1.5)
  local aromatic = chem.from_system(ring)
  assert_equal(aromatic:aromatic_atoms(), 3)
  assert_true(aromatic:bond(1, 2).aromatic)

  local sdf = chem.load(ROOT .. "/tests/fixtures/molecules.sdf")
  local methanol = chem.from_system(sdf)
  assert_equal(methanol.n_atoms, 6)
  assert_equal(#methanol.bonds, 5)
  assert_equal(methanol:formula(), "CH4O")
  assert_near(methanol:charge(), -1, 1e-9)
end)

test("from_system validates input and selections", function()
  assert_error(function() chem.from_system(nil) end, "needs a System")
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.from_system(empty) end, "no atoms")
  local source = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  assert_error(function()
    chem.from_system(source, { selection = "name ZZ" })
  end, "selection is empty")
end)

test("Molecule add_hydrogens materialises implicit hydrogens", function()
  local ethanol = molecule("CCO")
  local explicit = ethanol:add_hydrogens()
  assert_equal(ethanol.n_atoms, 3)
  assert_equal(explicit.n_atoms, 9)
  assert_equal(#explicit.bonds, 8)
  assert_equal(explicit:formula(), "C2H6O")
  assert_near(explicit:molecular_weight(), ethanol:molecular_weight(), 1e-9)
  assert_equal(explicit:heavy_atoms(), 3)
  assert_equal(explicit:total_hydrogens(), 0)
  assert_equal(explicit.atoms[1].explicit_hydrogens, 0)
  local function hydrogen_neighbors(index)
    local total = 0
    for _, neighbor in ipairs(explicit:neighbors(index)) do
      if explicit:atom(neighbor.index).symbol == "H" then total = total + 1 end
    end
    return total
  end
  assert_equal(hydrogen_neighbors(1), 3)
  assert_equal(hydrogen_neighbors(2), 2)
  assert_equal(hydrogen_neighbors(3), 1)
  assert_equal(ethanol:atom(1).explicit_hydrogens, nil)

  local ammonium = molecule("[NH4+]"):add_hydrogens()
  assert_equal(ammonium.n_atoms, 5)
  assert_equal(#ammonium.bonds, 4)
  assert_equal(ammonium:formula(), "H4N")
  assert_near(ammonium:charge(), 1, 1e-9)
  local labelled = molecule("[13CH3-]"):add_hydrogens()
  assert_equal(labelled.n_atoms, 4)
  assert_equal(labelled:atom(1).isotope, 13)
  assert_near(labelled:charge(), -1, 1e-9)
  assert_equal(labelled:formula(), "CH3")

  local pyrrole = molecule("c1cc[nH]c1"):add_hydrogens()
  assert_equal(pyrrole:formula(), "C4H5N")
  local again = explicit:add_hydrogens()
  assert_equal(again.n_atoms, explicit.n_atoms)
  assert_equal(again:formula(), explicit:formula())
end)

test("fingerprints are reflexive and discriminate", function()
  local fingerprint = chem.fingerprint
  local benzene = fingerprint.from_smiles("c1ccccc1")
  local toluene = fingerprint.from_smiles("Cc1ccccc1")
  local ethanol = fingerprint.from_smiles("CCO")
  assert_true(fingerprint.size(benzene) >= 3)
  assert_near(fingerprint.tanimoto(benzene, benzene), 1, 1e-9)
  assert_near(fingerprint.tanimoto(benzene, ethanol), 0, 1e-9)
  assert_true(fingerprint.tanimoto(benzene, toluene) > 0)
  assert_true(fingerprint.tanimoto(benzene, toluene) < 1)
  assert_near(fingerprint.tanimoto(toluene, benzene),
    fingerprint.tanimoto(benzene, toluene), 1e-12)
end)

test("path fingerprints and Dice similarity", function()
  local fingerprint = chem.fingerprint
  local ethanol = chem.from_smiles("CCO")
  local short = fingerprint.path(ethanol, { max_length = 1 })
  local long = fingerprint.path(ethanol, { max_length = 4 })
  assert_true(fingerprint.size(short) >= 3)
  assert_true(fingerprint.size(long) > fingerprint.size(short))
  assert_near(fingerprint.tanimoto(long, fingerprint.path(ethanol,
    { max_length = 4 })), 1, 1e-9)

  local benzene = fingerprint.path(chem.from_smiles("c1ccccc1"),
    { max_length = 3 })
  local methane = fingerprint.path(chem.from_smiles("C"), { max_length = 3 })
  assert_true(fingerprint.tanimoto(benzene, methane) < 1)
  assert_near(fingerprint.dice(benzene, benzene), 1, 1e-9)
  assert_near(fingerprint.dice(benzene, methane),
    fingerprint.dice(methane, benzene), 1e-12)
  local first = { a = true, b = true }
  local second = { b = true, c = true }
  assert_near(fingerprint.dice(first, second), 0.5, 1e-9)
  assert_near(fingerprint.dice({}, {}), 0, 1e-9)

  assert_error(function() fingerprint.path(nil) end, "needs a Molecule")
  assert_error(function() fingerprint.path(chem.molecule.new()) end,
    "with atoms")
  assert_error(function() fingerprint.path(ethanol, { max_length = 0 }) end,
    "positive integer")
  assert_error(function() fingerprint.dice(nil, short) end,
    "two fingerprints")
end)

test("descriptors and Lipinski", function()
  local caffeine = chem.descriptors.calculate(
    chem.from_smiles("Cn1c(=O)c2c(ncn2C)n(C)c1=O"))
  assert_equal(caffeine.formula, "C8H10N4O2")
  assert_near(caffeine.molecular_weight, 194.194, 1e-3)
  assert_equal(caffeine.heavy_atoms, 14)
  assert_equal(caffeine.rings, 2)
  assert_equal(caffeine.hbd, 0)
  assert_equal(caffeine.hba, 6)

  local rule = chem.descriptors.lipinski(
    chem.from_smiles("Cn1c(=O)c2c(ncn2C)n(C)c1=O"))
  assert_true(rule.pass)

  local long_chain = string.rep("C", 60)
  local big = chem.descriptors.lipinski(chem.from_smiles(long_chain))
  assert_true(not big.pass)
end)
