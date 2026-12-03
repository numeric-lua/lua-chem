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

test("SDF writes molecules with 2-D coordinates", function()
  local molecule = chem.from_smiles("CCO")
  local coords = chem.layout.compute(molecule)
  local path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(path, molecule, coords, { name = "ethanol" })
  local back = chem.load(path)
  os.remove(path)
  assert_equal(back:n_atoms(), 3)
  assert_equal(#back.topology.bonds, 2)
  assert_equal(back.topology:atom(3).symbol, "O")
  local x, y = back:position(1, 1)
  assert_near(x, coords[1][1], 1e-3)
  assert_near(y, coords[1][2], 1e-3)
end)

test("SDF writer records formal charges", function()
  local ion = chem.from_smiles("[Na+]")
  local path = os.tmpname() .. ".sdf"
  chem.io.sdf.write_molecule(path, ion, chem.layout.compute(ion))
  local back = chem.load(path)
  os.remove(path)
  assert_equal(back:n_atoms(), 1)
  assert_equal(back.topology:atom(1).symbol, "Na")
  assert_near(back:charge(), 1, 1e-9)
end)
