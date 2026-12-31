local chem = require("chem")

local function bond_lengths(molecule, coords)
  local lengths = {}
  for _, bond in ipairs(molecule.bonds) do
    local dx = coords[bond.i][1] - coords[bond.j][1]
    local dy = coords[bond.i][2] - coords[bond.j][2]
    lengths[#lengths + 1] = math.sqrt(dx * dx + dy * dy)
  end
  return lengths
end

test("layout centres molecules and normalises bond length", function()
  local ethanol = chem.from_smiles("CCO")
  local coords = chem.layout.compute(ethanol)
  assert_equal(#coords, 3)
  for _, point in ipairs(coords) do
    assert_true(point[1] == point[1] and point[2] == point[2])
  end
  local lengths = bond_lengths(ethanol, coords)
  local mean = (lengths[1] + lengths[2]) / 2
  assert_near(mean, 1, 1e-6)
end)

test("layout is deterministic", function()
  local molecule = chem.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
  local first = chem.layout.compute(molecule)
  local second = chem.layout.compute(molecule)
  for index = 1, molecule.n_atoms do
    assert_near(first[index][1], second[index][1], 0)
    assert_near(first[index][2], second[index][2], 0)
  end
end)

test("ring atoms form a polygon", function()
  local benzene = chem.from_smiles("c1ccccc1")
  local coords = chem.layout.compute(benzene)
  local lengths = bond_lengths(benzene, coords)
  for _, length in ipairs(lengths) do
    assert_near(length, 1, 0.05)
  end
  -- Consecutive bond vectors should turn by about 60 degrees.
  local a, b, c = coords[1], coords[2], coords[3]
  local u = { b[1] - a[1], b[2] - a[2] }
  local v = { c[1] - b[1], c[2] - b[2] }
  local cosine = (u[1] * v[1] + u[2] * v[2]) /
    (math.sqrt(u[1]^2 + u[2]^2) * math.sqrt(v[1]^2 + v[2]^2))
  local angle = math.deg(math.acos(math.max(-1, math.min(1, cosine))))
  assert_near(angle, 60, 15)
end)

test("single atoms and disconnected fragments still lay out", function()
  local ion = chem.from_smiles("[Na+]")
  local coords = chem.layout.compute(ion)
  assert_equal(#coords, 1)
  assert_near(coords[1][1], 0, 1e-12)
  assert_near(coords[1][2], 0, 1e-12)

  local salt = chem.from_smiles("C.C")
  local salt_coords = chem.layout.compute(salt)
  assert_equal(#salt_coords, 2)
  assert_near(salt_coords[2][1] - salt_coords[1][1], 1.5, 1e-9)
  assert_near(salt_coords[1][2], 0, 1e-12)
  assert_near(salt_coords[2][2], 0, 1e-12)
end)

test("disconnected fragments are laid out side by side", function()
  local molecule = chem.from_smiles("CCO.O")
  local coords = chem.layout.compute(molecule)
  assert_equal(#coords, 4)
  local first_min, first_max = math.huge, -math.huge
  for index = 1, 3 do
    first_min = math.min(first_min, coords[index][1])
    first_max = math.max(first_max, coords[index][1])
  end
  local oxygen = coords[4][1]
  assert_true(oxygen > first_max + 1, "fragments should not overlap")
  local second = chem.layout.compute(molecule)
  for index = 1, molecule.n_atoms do
    assert_near(coords[index][1], second[index][1], 0)
    assert_near(coords[index][2], second[index][2], 0)
  end
  local lengths = bond_lengths(molecule, coords)
  local mean = (lengths[1] + lengths[2]) / 2
  assert_near(mean, 1, 1e-6)
  assert_true(first_max > first_min)
end)

test("layout rejects an empty molecule", function()
  assert_error(function() chem.layout.compute(chem.molecule.new()) end, "no atoms")
end)

test("layout validates molecule and options", function()
  local ethanol = chem.from_smiles("CCO")
  assert_error(function() chem.layout.compute(nil) end, "needs a Molecule")
  assert_error(function()
    chem.layout.compute(ethanol, "bad")
  end, "options")
  assert_error(function()
    chem.layout.compute(ethanol, { iterations = -1 })
  end, "non%-negative integer")
  assert_error(function()
    chem.layout.compute(ethanol, { iterations = 1.5 })
  end, "non%-negative integer")
  local zero = chem.layout.compute(ethanol, { iterations = 0 })
  assert_equal(#zero, 3)
end)
