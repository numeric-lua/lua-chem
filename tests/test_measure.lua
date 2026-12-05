local chem = require("chem")
local measure = chem.measure

test("distance and angle from known points", function()
  assert_near(measure.distance({ 0, 0, 0 }, { 3, 4, 0 }), 5, 1e-12)
  local angle = measure.angle({ 1, 0, 0 }, { 0, 0, 0 }, { 0, 1, 0 })
  assert_near(measure.degrees(angle), 90, 1e-12)
end)

test("dihedral sign convention", function()
  local cis = measure.dihedral({ 1, 0, 0 }, { 0, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 })
  assert_near(measure.degrees(cis), 0, 1e-9)
  local trans = measure.dihedral({ 1, 0, 0 }, { 0, 0, 0 }, { 0, 1, 0 }, { -1, 1, 0 })
  assert_near(math.abs(measure.degrees(trans)), 180, 1e-9)
end)

test("centroid, center of mass and radius of gyration", function()
  local points = { { 0, 0, 0 }, { 2, 0, 0 } }
  local centroid = measure.centroid(points)
  assert_near(centroid[1], 1, 1e-12)
  local com = measure.center_of_mass(points, { 1, 3 })
  assert_near(com[1], 1.5, 1e-12)
  local rg = measure.radius_of_gyration({ { -1, 0, 0 }, { 1, 0, 0 } }, { 1, 1 })
  assert_near(rg, 1, 1e-12)
end)

test("raw rmsd ignores superposition", function()
  local a = { { 0, 0, 0 }, { 1, 0, 0 } }
  local b = { { 1, 0, 0 }, { 2, 0, 0 } }
  assert_near(measure.rmsd(a, b), 1, 1e-12)
end)

local function rotate_z(point, degrees)
  local radians = math.rad(degrees)
  local c, s = math.cos(radians), math.sin(radians)
  return { c * point[1] - s * point[2], s * point[1] + c * point[2], point[3] }
end

test("superposition recovers a rigid transform", function()
  local reference = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 2, 0 }, { 1, 2, 3 },
  }
  local mobile = {}
  for i, point in ipairs(reference) do
    local turned = rotate_z(point, 90)
    mobile[i] = { turned[1] + 1, turned[2] + 2, turned[3] + 3 }
  end
  local fit = measure.superpose(mobile, reference)
  assert_near(fit.rmsd, 0, 1e-9, "superposition rmsd")
  local back = measure.transform(mobile, fit)
  for i, point in ipairs(reference) do
    for axis = 1, 3 do
      assert_near(back[i][axis], point[axis], 1e-9,
        string.format("point %d axis %d", i, axis))
    end
  end
end)

test("superposition rejects degenerate input", function()
  assert_error(function()
    measure.superpose({ { 0, 0, 0 }, { 1, 0, 0 } }, { { 0, 0, 0 }, { 1, 0, 0 } })
  end, "at least three")
end)

test("rmsd and superposition reject mismatched point counts", function()
  local two = { { 0, 0, 0 }, { 1, 0, 0 } }
  local three = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 } }
  assert_error(function() measure.rmsd(two, three) end, "same count")
  assert_error(function() measure.superpose(two, three) end, "same count")
end)

test("System:superpose_to validates the atom count", function()
  local one = chem.system({ { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  local two = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1, 0, 0 } })
  assert_error(function() one:superpose_to(two) end, "same atom count")
end)
