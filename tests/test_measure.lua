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

test("rmsd supports per-point weights", function()
  local a = { { 0, 0, 0 }, { 0, 0, 0 } }
  local b = { { 1, 0, 0 }, { 2, 0, 0 } }
  assert_near(measure.rmsd(a, b), math.sqrt(5 / 2), 1e-12)
  assert_near(measure.rmsd(a, b, nil, { 1, 3 }),
    math.sqrt(13 / 4), 1e-12)
  assert_near(measure.rmsd(a, b, { 1, 2 }, { 0, 1 }), 2, 1e-12)
  assert_error(function()
    measure.rmsd(a, b, nil, "bad")
  end, "weights must be a table")
  assert_error(function()
    measure.rmsd(a, b, nil, { -1, 1 })
  end, "non%-negative numbers")
  assert_error(function()
    measure.rmsd(a, b, { 1, 2 }, { 0, 0 })
  end, "total weight")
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

test("plane fits planar, tilted and nonplanar points", function()
  local square = {
    { 0, 0, 2 }, { 1, 0, 2 }, { 1, 1, 2 }, { 0, 1, 2 },
  }
  local flat = measure.plane(square)
  assert_near(flat.centroid[1], 0.5, 1e-12)
  assert_near(flat.centroid[2], 0.5, 1e-12)
  assert_near(flat.centroid[3], 2, 1e-12)
  assert_near(flat.normal[1], 0, 1e-9)
  assert_near(flat.normal[2], 0, 1e-9)
  assert_near(flat.normal[3], 1, 1e-9)
  assert_near(flat.rmsd, 0, 1e-12)
  assert_near(flat.max_deviation, 0, 1e-12)

  local tilted = {
    { 0, 0, 0 }, { 1, 0, 1 }, { 0, 1, 0 }, { 1, 1, 1 },
  }
  local slope = measure.plane(tilted)
  assert_near(slope.rmsd, 0, 1e-9)
  assert_near(slope.normal[1], 1 / math.sqrt(2), 1e-9)
  assert_near(slope.normal[2], 0, 1e-9)
  assert_near(slope.normal[3], -1 / math.sqrt(2), 1e-9)

  local nonplanar = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 },
  }
  local fit = measure.plane(nonplanar)
  assert_near(fit.normal[1], 1 / math.sqrt(3), 1e-9)
  assert_near(fit.normal[2], 1 / math.sqrt(3), 1e-9)
  assert_near(fit.normal[3], 1 / math.sqrt(3), 1e-9)
  assert_near(fit.rmsd, 0.25, 1e-9)
  assert_near(fit.max_deviation, math.sqrt(3) / 4, 1e-9)

  local subset = measure.plane(nonplanar, { 1, 2, 3 })
  assert_near(subset.rmsd, 0, 1e-9)
  assert_near(subset.centroid[1], 1 / 3, 1e-12)

  assert_error(function()
    measure.plane({ { 0, 0, 0 }, { 1, 0, 0 } })
  end, "at least three")
  assert_error(function()
    measure.plane(nonplanar, { 1, 2, 99 })
  end, "out of range")
end)

test("inertia tensor and principal moments follow masses", function()
  local points = { { 0, 0, 0 }, { 2, 0, 0 } }
  local masses = { 1, 3 }
  local tensor = measure.inertia_tensor(points, masses)
  assert_near(tensor.total_mass, 4, 1e-9)
  assert_near(tensor.center[1], 1.5, 1e-9)
  assert_near(tensor.tensor[1][1], 0, 1e-9)
  assert_near(tensor.tensor[2][2], 3, 1e-9)
  assert_near(tensor.tensor[3][3], 3, 1e-9)
  local principal = measure.principal_moments(points, masses)
  assert_near(principal.moments[1], 0, 1e-9)
  assert_near(principal.moments[2], 3, 1e-9)
  assert_near(principal.moments[3], 3, 1e-9)
  assert_near(principal.axes[1][1], 1, 1e-9)

  local unit = measure.inertia_tensor(points)
  assert_near(unit.total_mass, 2, 1e-9)
  assert_near(unit.center[1], 1, 1e-9)

  assert_error(function()
    measure.inertia_tensor(points, "bad")
  end, "masses must be a table")
  assert_error(function()
    measure.inertia_tensor(points, { -1, 1 })
  end, "non%-negative")
  assert_error(function()
    measure.inertia_tensor(points, masses, { 3 })
  end, "out of range")
  assert_error(function()
    measure.inertia_tensor(points, masses, {})
  end, "empty selection")
  assert_error(function()
    measure.inertia_tensor(points, { 0, 0 })
  end, "positive total mass")
end)

test("bounding_box computes extents and selection", function()
  local points = { { 0, 1, 2 }, { 3, -1, 5 }, { 2, 4, -2 } }
  local box = measure.bounding_box(points)
  assert_near(box.min[1], 0, 1e-12)
  assert_near(box.min[2], -1, 1e-12)
  assert_near(box.min[3], -2, 1e-12)
  assert_near(box.max[1], 3, 1e-12)
  assert_near(box.max[2], 4, 1e-12)
  assert_near(box.max[3], 5, 1e-12)
  assert_near(box.center[1], 1.5, 1e-12)
  assert_near(box.center[2], 1.5, 1e-12)
  assert_near(box.center[3], 1.5, 1e-12)
  assert_near(box.size[1], 3, 1e-12)
  assert_near(box.size[2], 5, 1e-12)
  assert_near(box.size[3], 7, 1e-12)

  local subset = measure.bounding_box(points, { 1, 2 })
  assert_near(subset.min[1], 0, 1e-12)
  assert_near(subset.max[1], 3, 1e-12)
  assert_near(subset.max[3], 5, 1e-12)

  assert_error(function() measure.bounding_box(nil) end, "needs points")
  assert_error(function() measure.bounding_box({}) end, "empty selection")
  assert_error(function() measure.bounding_box(points, { 4 }) end,
    "out of range")
  assert_error(function()
    measure.bounding_box({ { "x", 0, 0 } })
  end, "numeric coordinates")
end)

test("System:transformed applies a fit without mutating the source", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 } })
  source:add_frame({ { 2, 0, 0 }, { 3, 0, 0 } })
  source.times[1] = 2.5
  source.boxes[1] = { a = 20, b = 20, c = 20 }
  local fit = {
    rotation = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } },
    translation = { 1, 2, 3 },
  }
  local moved = source:transformed(fit)
  assert_true(moved.topology ~= source.topology)
  assert_near(moved:position(1, 1), 1, 1e-9)
  assert_near(moved:position(2, 1), 3, 1e-9)
  assert_near(moved:position(1, 2), 2, 1e-9)
  assert_near(moved.times[1], 2.5, 1e-9)
  assert_near(moved.boxes[1].a, 20, 1e-9)
  assert_near(source:position(1, 1), 0, 1e-9)

  local trajectory = chem.load(ROOT .. "/tests/fixtures/alanine_traj.pdb")
  local align = measure.superpose(trajectory:frame(2), trajectory:frame(1))
  local aligned = trajectory:transformed(align)
  assert_near(measure.rmsd(aligned:frame(2), trajectory:frame(1)), 0, 1e-7)
  assert_near(trajectory:rmsd(trajectory, 2, 1), 1, 1e-9)

  assert_error(function() source:transformed(nil) end, "fit")
  assert_error(function()
    source:transformed({ rotation = {}, translation = {} })
  end, "fit")
  assert_error(function()
    source:transformed({ rotation = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, "x" } },
      translation = { 0, 0, 0 } })
  end, "fit")
end)
