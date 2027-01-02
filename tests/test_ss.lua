local chem = require("chem")

-- Two synthetic geometries: an i -> i+4 hydrogen-bond chain (helix) and a
-- mutual pair far apart in sequence (antiparallel strand).

local function helix_system(count)
  local atoms, coords = {}, {}
  local function add(name, resseq, x, y, z)
    atoms[#atoms + 1] = {
      name = name, element = name:sub(1, 1), residue_name = "ALA",
      chain = "A", resseq = resseq,
    }
    coords[#coords + 1] = { x, y, z }
  end
  for residue = 1, count do
    local oxygen = residue * 10
    local nitrogen
    if residue >= 5 then
      nitrogen = (residue - 4) * 10 + 2.9
    else
      nitrogen = oxygen - 5
    end
    add("N", residue, nitrogen, 0, 0)
    add("CA", residue, residue * 3, 10, 0)
    add("C", residue, oxygen - 1.2, 0, 0)
    add("O", residue, oxygen, 0, 0)
    if residue >= 5 then
      add("H", residue, (residue - 4) * 10 + 1.9, 0, 0)
    end
  end
  return chem.system(atoms, coords)
end

local function strand_system()
  local atoms, coords = {}, {}
  local function add(name, residue, x, y, z)
    atoms[#atoms + 1] = {
      name = name, element = name:sub(1, 1), residue_name = "ALA",
      chain = "A", resseq = residue,
    }
    coords[#coords + 1] = { x, y, z }
  end
  local function first_side(residue, y)
    add("N", residue, 8.9, y, 0); add("H", residue, 7.9, y, 0)
    add("C", residue, -1.2, y, 0); add("O", residue, 0, y, 0)
    add("CA", residue, 0, y + 10, 0)
  end
  local function second_side(residue, y)
    add("N", residue, 2.9, y, 0); add("H", residue, 1.9, y, 0)
    add("C", residue, 4.8, y, 0); add("O", residue, 6, y, 0)
    add("CA", residue, 6, y + 10, 0)
  end
  -- Antiparallel bridges (1, 6) and (2, 5) form a ladder; atoms are added in
  -- residue order so residue_index matches sequence position.
  first_side(1, 0)
  first_side(2, 20)
  for residue = 3, 4 do
    add("N", residue, residue * 20, 100, 0)
    add("CA", residue, residue * 20, 110, 0)
    add("C", residue, residue * 20 + 1, 100, 0)
    add("O", residue, residue * 20 + 2, 100, 0)
  end
  second_side(5, 20)
  second_side(6, 0)
  return chem.system(atoms, coords)
end

local helix = helix_system(12)
local assignment = chem.ss.assign(helix)

test("i -> i+4 hydrogen bonds assign an alpha helix", function()
  assert_equal(assignment.string, "CHHHHHHHHHHC")
  assert_equal(chem.ss.of(assignment, 1), "C")
  assert_equal(chem.ss.of(assignment, 2), "H")
  assert_equal(chem.ss.of(assignment, 11), "H")
  assert_equal(chem.ss.of(assignment, 12), "C")
  local helices = 0
  for _, segment in ipairs(assignment.segments) do
    if segment.structure == "H" then
      helices = helices + 1
      assert_equal(segment.start, 2)
      assert_equal(segment.finish, 11)
    end
  end
  assert_equal(helices, 1)
end)

test("mutual bonds assign an extended strand", function()
  local strands = chem.ss.assign(strand_system())
  assert_equal(strands.string, "EECCEE")
  assert_equal(strands.string:sub(1, 2), "EE")
  assert_equal(strands.string:sub(3, 4), "CC")
  assert_equal(strands.string:sub(5, 6), "EE")
end)

test("assignment threshold controls hydrogen-bond acceptance", function()
  local explicit = chem.ss.assign(helix, { threshold = -0.5 })
  assert_equal(explicit.string, assignment.string)
  local strict = chem.ss.assign(helix, { threshold = -1000 })
  assert_equal(strict.string, string.rep("C", 12))
  assert_true(next(strict.bonds) == nil)
  local loose = chem.ss.assign(helix, { threshold = 0 })
  assert_true(loose.string:find("H", 1, true) ~= nil)
  assert_error(function()
    chem.ss.assign(helix, { threshold = "weak" })
  end, "threshold")
end)

test("assign_series assigns every frame with metadata", function()
  local trajectory = chem.System.new(helix.topology:clone())
  trajectory:add_frame(helix:frame(1))
  trajectory:add_frame(helix:frame(1))
  local series = chem.ss.assign_series(trajectory)
  assert_equal(#series, 2)
  assert_equal(series.n_frames, 2)
  assert_near(series.threshold, -0.5, 1e-9)
  assert_equal(series[1].string, "CHHHHHHHHHHC")
  assert_equal(series[2].string, series[1].string)
  local strict = chem.ss.assign_series(trajectory, { threshold = -1000 })
  assert_equal(strict[1].string, string.rep("C", 12))
  assert_error(function()
    chem.ss.assign_series(chem.System.new(chem.Topology.new()))
  end, "at least one frame")
  assert_error(function()
    chem.ss.assign_series(trajectory, "bad")
  end, "options")
  assert_error(function()
    chem.ss.assign_series(trajectory, { threshold = "weak" })
  end, "threshold")
end)

test("summary counts and fractions of structure classes", function()
  local summary = chem.ss.summary(assignment)
  assert_equal(summary.total, 12)
  assert_equal(summary.counts.H, 10)
  assert_equal(summary.counts.C, 2)
  assert_equal(summary.counts.E, 0)
  assert_equal(summary.counts.B, 0)
  assert_near(summary.fractions.H, 10 / 12, 1e-9)
  assert_near(summary.fractions.C, 2 / 12, 1e-9)
  assert_equal(summary.segments, 3)
  local coil = chem.ss.assign(
    chem.load(ROOT .. "/tests/fixtures/alanine.pdb"))
  local coil_summary = chem.ss.summary(coil)
  assert_equal(coil_summary.counts.C, 3)
  assert_near(coil_summary.fractions.C, 1, 1e-9)
  assert_error(function() chem.ss.summary(nil) end,
    "needs an assignment")
  assert_error(function() chem.ss.summary({}) end,
    "needs an assignment")
end)

test("summary_series aggregates assignments over frames", function()
  local trajectory = chem.System.new(helix.topology:clone())
  trajectory:add_frame(helix:frame(1))
  trajectory:add_frame(helix:frame(1))
  local series = chem.ss.assign_series(trajectory)
  local summaries = chem.ss.summary_series(series)
  assert_equal(#summaries, 2)
  assert_equal(summaries.n_frames, 2)
  assert_near(summaries.threshold, -0.5, 1e-9)
  assert_equal(summaries[1].counts.H, 10)
  assert_near(summaries.mean_fractions.H, 10 / 12, 1e-9)
  assert_near(summaries.mean_fractions.C, 2 / 12, 1e-9)
  assert_error(function() chem.ss.summary_series(nil) end,
    "needs an assignment series")
  assert_error(function() chem.ss.summary_series({}) end,
    "at least one frame")
end)

test("no hydrogen bonds means coil", function()
  local structure = chem.load(ROOT .. "/tests/fixtures/alanine.pdb")
  local coil = chem.ss.assign(structure)
  assert_equal(coil.string, "CCC")
  assert_equal(#coil.segments, 1)
  assert_equal(coil.segments[1].structure, "C")
end)

test("cartoon geometry follows the assignment", function()
  local scene = chem.scene.build(helix, {
    representations = { { kind = "cartoon", selection = "protein" } },
  })
  local representation = scene.representations[1]
  assert_equal(representation.kind, "cartoon")
  assert_equal(#representation.atoms, 12)
  assert_equal(#representation.segments, 3)
  local helix_segment = representation.segments[2]
  assert_equal(helix_segment.structure, "H")
  assert_true(helix_segment.quads >= 25, "spline should resample the helix")
  assert_equal(#helix_segment.points, 2 * (helix_segment.quads + 1))
  assert_near(helix_segment.color[1], 0.86, 1e-9)
  local left, right = helix_segment.points[11], helix_segment.points[12]
  local dx, dy, dz = left[1] - right[1], left[2] - right[2], left[3] - right[3]
  assert_near(math.sqrt(dx * dx + dy * dy + dz * dz), 2.2, 1e-9,
    "helix ribbon width")
  local coil_segment = representation.segments[1]
  left, right = coil_segment.points[1], coil_segment.points[2]
  dx, dy, dz = left[1] - right[1], left[2] - right[2], left[3] - right[3]
  assert_near(math.sqrt(dx * dx + dy * dy + dz * dz), 1.4, 1e-9,
    "coil ribbon width")
  for _, point in ipairs(helix_segment.points) do
    assert_true(point[1] == point[1] and point[2] == point[2])
  end
end)

test("cartoon ribbons never twist between cross-sections", function()
  local scene = chem.scene.build(helix, {
    representations = { { kind = "cartoon", selection = "protein" } },
  })
  for _, segment in ipairs(scene.representations[1].segments) do
    for quad = 2, segment.quads do
      local left1, right1 = segment.points[2 * quad - 3],
        segment.points[2 * quad - 2]
      local left2, right2 = segment.points[2 * quad - 1],
        segment.points[2 * quad]
      local ax, ay, az = left1[1] - right1[1], left1[2] - right1[2],
        left1[3] - right1[3]
      local bx, by, bz = left2[1] - right2[1], left2[2] - right2[2],
        left2[3] - right2[3]
      local length = math.sqrt((ax * ax + ay * ay + az * az) *
        (bx * bx + by * by + bz * bz))
      if length > 0 then
        assert_true((ax * bx + ay * by + az * bz) / length > -1e-6,
          "ribbon twisted between quads")
      end
    end
  end
end)

test("cartoon cross-sections stay perpendicular to the spline", function()
  local scene = chem.scene.build(helix, {
    representations = { { kind = "cartoon", selection = "protein" } },
  })
  for _, segment in ipairs(scene.representations[1].segments) do
    for quad = 1, segment.quads do
      local left1, right1 = segment.points[2 * quad - 1],
        segment.points[2 * quad]
      local left2, right2 = segment.points[2 * quad + 1],
        segment.points[2 * quad + 2]
      local mx1 = (left1[1] + right1[1]) / 2
      local my1 = (left1[2] + right1[2]) / 2
      local mz1 = (left1[3] + right1[3]) / 2
      local mx2 = (left2[1] + right2[1]) / 2
      local my2 = (left2[2] + right2[2]) / 2
      local mz2 = (left2[3] + right2[3]) / 2
      local tx, ty, tz = mx2 - mx1, my2 - my1, mz2 - mz1
      local wx, wy, wz = left1[1] - right1[1], left1[2] - right1[2],
        left1[3] - right1[3]
      local dot = tx * wx + ty * wy + tz * wz
      assert_near(dot, 0, 1e-6, "cross-section not perpendicular")
    end
  end
end)

test("cartoon skips structures without a CA trace", function()
  local water = chem.load(ROOT .. "/tests/fixtures/water.gro")
  local scene = chem.scene.build(water, {
    representations = { { kind = "cartoon" } },
  })
  assert_equal(#scene.representations[1].segments, 0)
end)

test("cartoon scenes stay JSON-friendly", function()
  local scene = chem.scene.build(helix, {
    representations = { { kind = "cartoon" } },
  })
  local function walk(value)
    local kind = type(value)
    if kind == "table" then
      assert_true(getmetatable(value) == nil)
      for key, child in pairs(value) do
        assert_true(type(key) == "string" or type(key) == "number")
        walk(child)
      end
    else
      assert_true(kind == "number" or kind == "string" or kind == "boolean")
      if kind == "number" then assert_true(value == value) end
    end
  end
  walk(scene)
end)

test("an isolated mutual bridge is a beta bridge, not a strand", function()
  local system = strand_system()
  -- Rebuild with a single bridge: residues 1 and 4 face each other, 2-3 sit
  -- far away.
  local atoms, coords = {}, {}
  local function add(name, residue, x, y, z)
    atoms[#atoms + 1] = {
      name = name, element = name:sub(1, 1), residue_name = "ALA",
      chain = "A", resseq = residue,
    }
    coords[#coords + 1] = { x, y, z }
  end
  add("N", 1, 8.9, 0, 0); add("H", 1, 7.9, 0, 0)
  add("C", 1, -1.2, 0, 0); add("O", 1, 0, 0, 0); add("CA", 1, 0, 10, 0)
  for residue = 2, 3 do
    add("N", residue, residue * 20, 100, 0)
    add("CA", residue, residue * 20, 110, 0)
    add("C", residue, residue * 20 + 1, 100, 0)
    add("O", residue, residue * 20 + 2, 100, 0)
  end
  add("N", 4, 2.9, 0, 0); add("H", 4, 1.9, 0, 0)
  add("C", 4, 4.8, 0, 0); add("O", 4, 6, 0, 0); add("CA", 4, 6, 10, 0)
  local single = chem.ss.assign(chem.system(atoms, coords))
  assert_equal(single.string, "BCCB")
  assert_equal(#single.segments, 3)
end)
