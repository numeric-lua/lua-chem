local chem = require("chem")
local Surface = require("chem.surface")

local function one_atom(element)
  return chem.system({
    { name = element, element = element, residue_name = "MOL", chain = "A",
      resseq = 1 },
  }, { { 0, 0, 0 } })
end

test("one atom produces a sphere with the SAS radius", function()
  local result = Surface.sas(one_atom("C"), { step = 0.5 })
  local expected = 4 * math.pi * (1.7 + 1.4) ^ 2
  assert_true(result.area > expected * 0.93 and result.area < expected * 1.07,
    string.format("area %.2f vs analytic %.2f", result.area, expected))
  assert_true(#result.triangles > 100)
  for _, triangle in ipairs(result.triangles) do
    assert_equal(#triangle, 9)
    for _, value in ipairs(triangle) do
      assert_true(value == value and value ~= math.huge)
    end
  end
end)

test("overlapping atoms reduce the accessible area", function()
  local single = Surface.sas(one_atom("C"), { step = 0.6 })
  local pair = chem.system({
    { name = "C1", element = "C", residue_name = "MOL", chain = "A",
      resseq = 1 },
    { name = "C2", element = "C", residue_name = "MOL", chain = "A",
      resseq = 2 },
  }, { { 0, 0, 0 }, { 1.5, 0, 0 } })
  local overlap = Surface.sas(pair, { step = 0.6 })
  assert_true(overlap.area > single.area, "two atoms expose more than one")
  assert_true(overlap.area < 2 * single.area, "the spheres overlap")
end)

test("the surface is a closed shell around water", function()
  local water = chem.load(ROOT .. "/tests/fixtures/water.gro")
  local result = Surface.sas(water, { step = 0.6 })
  assert_true(result.area > 0)
  assert_true(#result.triangles > 1000)
  -- A closed triangle mesh has twice as many half-edges as edges; a cheap
  -- sanity check is that every vertex appears at least twice.
  local seen = {}
  for _, triangle in ipairs(result.triangles) do
    for vertex = 0, 2 do
      local key = string.format("%.3f:%.3f:%.3f", triangle[vertex * 3 + 1],
        triangle[vertex * 3 + 2], triangle[vertex * 3 + 3])
      seen[key] = (seen[key] or 0) + 1
    end
  end
  for key, count in pairs(seen) do
    assert_true(count >= 2, "open surface vertex " .. key)
  end
end)

test("scene exposes the surface representation", function()
  local water = chem.load(ROOT .. "/tests/fixtures/water.gro")
  local scene = chem.scene.build(water, {
    representations = { { kind = "surface", step = 0.7,
      color = { 0.2, 0.4, 0.6 } } },
  })
  local representation = scene.representations[1]
  assert_equal(representation.kind, "surface")
  assert_equal(#representation.atoms, 0)
  assert_true(#representation.triangles > 100)
  assert_true(representation.area > 0)
  assert_near(representation.color[3], 0.6, 1e-9)
end)

test("surface validates options and reports the selection", function()
  local carbon = one_atom("C")
  assert_error(function() Surface.sas(carbon, "bad") end, "options")
  assert_error(function() Surface.sas(carbon, { step = 0 }) end, "step")
  assert_error(function() Surface.sas(carbon, { step = -1 }) end, "step")
  assert_error(function() Surface.sas(carbon, { probe = -0.1 }) end, "probe")
  assert_error(function()
    Surface.sas(carbon, { selection = "name ZZ" })
  end, "selection is empty")
  local result = Surface.sas(carbon,
    { step = 1.5, selection = "all" })
  assert_equal(#result.reported, 1)
  assert_equal(result.reported[1], 1)
  assert_near(result.probe, 1.4, 1e-9)
  assert_equal(result.frame, 1)
end)

test("sas_series summarises every frame", function()
  local system = one_atom("C")
  system:add_frame({ { 1, 0, 0 } })
  local series = Surface.sas_series(system, { step = 1.0 })
  assert_equal(#series, 2)
  assert_equal(series.frames, 2)
  assert_near(series.mean_area, (series[1].area + series[2].area) / 2,
    1e-9)
  assert_equal(series[1].frame, 1)
  assert_equal(series[2].frame, 2)
  assert_true(series[1].triangle_count > 0)
  assert_equal(series.reported[1], 1)
  assert_near(series.probe, 1.4, 1e-9)
  assert_near(series.step, 1.0, 1e-9)
  assert_near(series[1].cells[1], series[2].cells[1], 1e-12)

  assert_error(function()
    Surface.sas_series(chem.System.new(chem.Topology.new()))
  end, "at least one frame")
  assert_error(function() Surface.sas_series(system, "bad") end, "options")
  assert_error(function()
    Surface.sas_series(system, { step = 0 })
  end, "step")
end)

test("a grid that is too large asks for a larger step", function()
  local pair = chem.system({
    { name = "C1", element = "C", residue_name = "MOL", chain = "A",
      resseq = 1 },
    { name = "C2", element = "C", residue_name = "MOL", chain = "A",
      resseq = 2 },
  }, { { 0, 0, 0 }, { 20, 0, 0 } })
  assert_error(function()
    Surface.sas(pair, { step = 0.01 })
  end, "increase opts.step")
end)
