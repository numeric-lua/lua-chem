local chem = require("chem")
local analysis = chem.analysis

local trajectory = chem.load(ROOT .. "/tests/fixtures/alanine_traj.pdb")
local structure = chem.load(ROOT .. "/tests/fixtures/alanine.pdb")
local water = chem.load(ROOT .. "/tests/fixtures/water.gro")

test("RMSF without alignment measures the full displacement", function()
  local values = analysis.rmsf(trajectory, { align = false })
  -- Two frames translated by 1 A: each axis alternates 0 and 1, so the
  -- fluctuation around the mean is 0.5 on x and 0 on y/z.
  assert_near(values[1], 0.5, 1e-9)
  assert_near(values.mean, 0.5, 1e-9)
  assert_equal(#values.reported, 15)
end)

test("RMSF after alignment removes rigid motion", function()
  local values = analysis.rmsf(trajectory)
  assert_near(values[1], 0, 1e-7)
  assert_near(values.mean, 0, 1e-7)
end)

test("RMSF selection only reports the requested atoms", function()
  local values = analysis.rmsf(trajectory, { selection = "name CA", align = false })
  assert_equal(#values.reported, 3)
  assert_near(values[2], 0.5, 1e-9)
  assert_true(values[1] == nil)
end)

test("distance matrix follows the selection", function()
  local matrix = analysis.distance_matrix(structure, 1, "name CA", "name CA")
  assert_equal(#matrix, 3)
  assert_near(matrix[1][2], 3.786819, 1e-5)
  assert_near(matrix[1][1], 0, 1e-12)
end)

test("contact pairs are deduplicated and tracked over frames", function()
  local pairs = analysis.contact_pairs(trajectory, 4.0,
    { selection1 = "name CA", selection2 = "name CA" })
  assert_equal(#pairs, 2)
  local first = pairs[1]
  local second = pairs[2]
  assert_equal(first.i, 2)
  assert_equal(first.j, 7)
  assert_near(first.min, first.max, 1e-9)
  assert_equal(first.frames, 2)
  assert_equal(second.i, 7)
  assert_equal(second.j, 11)
end)

test("contacts respect both selections", function()
  local pairs = analysis.contact_pairs(structure, 4.0,
    { selection1 = "protein", selection2 = "water" })
  assert_equal(#pairs, 0)
end)

test("minimum image distance wraps an orthorhombic box", function()
  local box = { a = 10, b = 10, c = 10 }
  local distance = analysis.minimum_image_distance({ 0, 0, 0 }, { 9, 0, 0 }, box)
  assert_near(distance, 1, 1e-12)
  assert_near(analysis.minimum_image_distance({ 0, 0, 0 }, { 2, 0, 0 },
    box), 2, 1e-12)
  local _ = water
end)
