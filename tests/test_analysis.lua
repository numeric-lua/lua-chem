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

test("RMSF validates options", function()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.rmsf(empty) end, "at least one frame")
  assert_error(function() analysis.rmsf(trajectory, "bad") end, "options")
  assert_error(function()
    analysis.rmsf(trajectory, { reference = 3 })
  end, "out of range")
  assert_error(function()
    analysis.rmsf(trajectory, { selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.rmsf(trajectory, { fit_indices = "bad" })
  end, "must be a list")
  assert_error(function()
    analysis.rmsf(trajectory, { fit_indices = {} })
  end, "fit_indices is empty")
  assert_error(function()
    analysis.rmsf(trajectory, { fit_indices = { 1, 2, 99 } })
  end, "out of range")
  assert_error(function()
    analysis.rmsf(trajectory, { fit_indices = { 1, 2 } })
  end, "at least three fit")
  assert_error(function()
    analysis.rmsf(trajectory, { align = "yes" })
  end, "boolean")
end)

test("distance matrix follows the selection", function()
  local matrix = analysis.distance_matrix(structure, 1, "name CA", "name CA")
  assert_equal(#matrix, 3)
  assert_near(matrix[1][2], 3.786819, 1e-5)
  assert_near(matrix[1][1], 0, 1e-12)
end)

test("distance analysis supports minimum image boxes", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 1, 0, 0 }, { 9, 0, 0 } })
  source.topology.unit_cell = { a = 10, b = 10, c = 10 }
  source:add_frame({ { 1, 0, 0 }, { 2, 0, 0 } })

  local wrapped = analysis.distance_matrix(source, 1, "name C1", "name C2",
    { minimum_image = true })
  assert_near(wrapped[1][1], 2, 1e-9)
  local raw = analysis.distance_matrix(source, 1, "name C1", "name C2")
  assert_near(raw[1][1], 8, 1e-9)

  local series = analysis.distance_series(source, 1, 2,
    { minimum_image = true })
  assert_near(series[1], 2, 1e-9)
  assert_near(series[2], 1, 1e-9)
  assert_near(series.mean, 1.5, 1e-9)
  local raw_series = analysis.distance_series(source, 1, 2)
  assert_near(raw_series[1], 8, 1e-9)

  assert_error(function()
    analysis.distance_matrix(source, 1, "all", "all", "bad")
  end, "options")
  assert_error(function()
    analysis.distance_series(source, 1, 2, "bad")
  end, "options")
end)

test("contact analysis supports minimum image boxes", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 1, 0, 0 }, { 9, 0, 0 } })
  source.topology.unit_cell = { a = 10, b = 10, c = 10 }
  local wrapped = analysis.contact_pairs(source, 2.5,
    { minimum_image = true })
  assert_equal(#wrapped, 1)
  assert_near(wrapped[1].min, 2, 1e-9)
  assert_equal(wrapped[1].frames, 1)
  assert_equal(#analysis.contact_pairs(source, 2.5), 0)

  local map = analysis.contact_map(source, 2.5, { minimum_image = true })
  assert_near(map[1][2], 1, 1e-9)
  assert_near(map[2][1], 1, 1e-9)
  assert_true(map.minimum_image)
  local raw_map = analysis.contact_map(source, 2.5)
  assert_near(raw_map[1][2], 0, 1e-9)
  assert_true(not raw_map.minimum_image)

  assert_error(function()
    analysis.contact_pairs(source, "bad")
  end, "cutoff")
  assert_error(function()
    analysis.contact_pairs(source, 2.5, "bad")
  end, "options")
  assert_error(function()
    analysis.contact_map(source, 2.5, "bad")
  end, "options")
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

test("SASA of an isolated atom is the full sphere", function()
  local carbon = chem.system({ { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  local areas = analysis.sasa(carbon, { points = 92 })
  local expected = 4 * math.pi * (1.70 + 1.4) ^ 2
  assert_near(areas[1], expected, 1e-9)
  assert_near(areas.total, expected, 1e-9)
  assert_near(areas.probe, 1.4, 1e-9)
  assert_equal(areas.points, 92)
  assert_equal(areas.frame, 1)
end)

test("sasa_by_residue groups per-atom areas by residue", function()
  local alanine = chem.load(ROOT .. "/tests/fixtures/alanine.pdb")
  local result = analysis.sasa_by_residue(alanine, { points = 16 })
  assert_equal(#result, 4)
  assert_equal(result[1].index, 1)
  assert_equal(result[1].name, "ALA")
  assert_equal(#result[1].atoms, 5)
  assert_equal(result[4].name, "HOH")
  assert_equal(#result[4].atoms, 1)
  local sum = 0
  for _, entry in ipairs(result) do
    assert_near(entry.mean, entry.total / #entry.atoms, 1e-9)
    assert_true(entry.max >= entry.mean - 1e-9)
    sum = sum + entry.total
  end
  assert_near(sum, result.total, 1e-9)
  assert_near(result.total,
    analysis.sasa(alanine, { points = 16 }).total, 1e-9)
  assert_equal(result.points, 16)
  assert_equal(result.frame, 1)
  assert_near(result.probe, 1.4, 1e-9)

  local selected = analysis.sasa_by_residue(alanine,
    { points = 16, selection = "name CA" })
  assert_equal(#selected, 3)
  assert_equal(#selected[1].atoms, 1)
  assert_error(function()
    analysis.sasa_by_residue(alanine, { selection = "name ZZ" })
  end, "selection is empty")
end)

test("SASA shrinks when atoms occlude each other", function()
  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 3.0, 0, 0 } })
  local areas = analysis.sasa(pair, { points = 92 })
  assert_true(areas[1] < 120.76)
  assert_true(areas.total < 2 * 120.76)
  assert_near(areas[1], areas[2], 5)
end)

test("SASA reports a selection but all atoms occlude", function()
  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 3.0, 0, 0 } })
  local areas = analysis.sasa(pair, { points = 92, selection = "index 1" })
  assert_equal(#areas.reported, 1)
  assert_true(areas[1] < 120.76)
  assert_near(areas.total, areas[1], 1e-12)
end)

test("cluster superposes away rigid motion and clusters identical frames", function()
  local result = analysis.cluster(trajectory, 0.5)
  assert_equal(result.n_clusters, 1)
  assert_equal(#result.clusters, 1)
  assert_equal(result.clusters[1][1], 1)
  assert_equal(result.clusters[1][2], 2)
  assert_equal(result.assignment[1], 1)
  assert_equal(result.assignment[2], 1)
  assert_near(result.rmsd[1][2], 0, 1e-7)
  assert_equal(#result.reported, 15)
  assert_equal(result.cutoff, 0.5)
end)

test("cluster without alignment separates translated frames", function()
  local result = analysis.cluster(trajectory, 0.5, { align = false })
  assert_equal(result.n_clusters, 2)
  assert_equal(result.assignment[1], 1)
  assert_equal(result.assignment[2], 2)
  assert_near(result.rmsd[1][2], 1.0, 1e-9)
  assert_near(result.rmsd[2][1], 1.0, 1e-9)
end)

test("cluster follows selection and handles a single frame", function()
  local selected = analysis.cluster(trajectory, 0.5,
    { selection = "name CA" })
  assert_equal(#selected.reported, 3)
  assert_equal(selected.n_clusters, 1)

  local single = analysis.cluster(structure, 0)
  assert_equal(single.n_clusters, 1)
  assert_equal(single.clusters[1][1], 1)
  assert_near(single.rmsd[1][1], 0, 1e-12)
end)

test("cluster uses average linkage and merges at the cutoff", function()
  local path = chem.system({ { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  path:add_frame({ { 1, 0, 0 } })
  path:add_frame({ { 2, 0, 0 } })
  local split = analysis.cluster(path, 1.0, { align = false })
  assert_equal(split.n_clusters, 2)
  assert_equal(split.clusters[1][1], 1)
  assert_equal(split.clusters[1][2], 2)
  assert_equal(split.clusters[2][1], 3)
  assert_equal(split.assignment[3], 2)

  local merged = analysis.cluster(path, 1.5, { align = false })
  assert_equal(merged.n_clusters, 1)
  assert_equal(#merged.clusters[1], 3)
end)

test("cluster errors are explicit", function()
  assert_error(function() analysis.cluster(trajectory, -1) end, "cutoff")
  assert_error(function() analysis.cluster(trajectory, "1") end, "cutoff")
  assert_error(function() analysis.cluster(trajectory, 1,
    { selection = "name ZZ" }) end, "selection is empty")
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.cluster(empty, 1) end, "at least one frame")
  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1.4, 0, 0 } })
  pair:add_frame({ { 0, 0, 0 }, { 1.5, 0, 0 } })
  assert_error(function() analysis.cluster(pair, 1) end, "at least three")
end)

test("rmsd_matrix computes symmetric aligned and raw frame RMSD", function()
  local aligned = analysis.rmsd_matrix(trajectory)
  assert_equal(#aligned, 2)
  assert_near(aligned[1][1], 0, 1e-12)
  assert_near(aligned[1][2], 0, 1e-7)
  assert_near(aligned[2][1], 0, 1e-7)
  assert_equal(#aligned.reported, 15)
  assert_equal(aligned.align, true)

  local raw = analysis.rmsd_matrix(trajectory, { align = false })
  assert_near(raw[1][2], 1.0, 1e-9)
  assert_near(raw[2][1], 1.0, 1e-9)
  assert_equal(raw.align, false)

  local selected = analysis.rmsd_matrix(trajectory,
    { selection = "name CA", align = false })
  assert_equal(#selected.reported, 3)
  assert_near(selected[1][2], 1.0, 1e-9)

  local single = analysis.rmsd_matrix(structure)
  assert_equal(#single, 1)
  assert_near(single[1][1], 0, 1e-12)
  local one_atom = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  assert_equal(#analysis.rmsd_matrix(one_atom), 1)
end)

test("rmsd_matrix errors are explicit", function()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.rmsd_matrix(empty) end,
    "at least one frame")
  assert_error(function()
    analysis.rmsd_matrix(trajectory, { selection = "name ZZ" })
  end, "selection is empty")
  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1.4, 0, 0 } })
  pair:add_frame({ { 0, 0, 0 }, { 1.5, 0, 0 } })
  assert_error(function() analysis.rmsd_matrix(pair) end, "at least three")
  assert_error(function()
    analysis.rmsd_matrix(trajectory, "bad")
  end, "options")
  assert_error(function()
    analysis.rmsd_matrix(trajectory, { align = "yes" })
  end, "boolean")
  local raw = analysis.rmsd_matrix(pair, { align = false })
  assert_near(raw[1][2], math.sqrt(0.01 / 2), 1e-9)
end)

test("rmsd_series measures each frame against the reference", function()
  local series = analysis.rmsd_series(trajectory)
  assert_equal(#series, 2)
  assert_near(series[1], 0, 1e-12)
  assert_near(series[2], 0, 1e-7)
  assert_near(series.mean, 0, 1e-7)
  assert_equal(series.reference, 1)
  assert_equal(series.align, true)
  assert_equal(#series.reported, 15)

  local raw = analysis.rmsd_series(trajectory, { align = false })
  assert_near(raw[1], 0, 1e-12)
  assert_near(raw[2], 1, 1e-9)
  assert_near(raw.mean, 0.5, 1e-9)
  local from_two = analysis.rmsd_series(trajectory,
    { align = false, reference = 2 })
  assert_near(from_two[1], 1, 1e-9)
  assert_near(from_two[2], 0, 1e-12)

  local selected = analysis.rmsd_series(trajectory,
    { selection = "name CA", align = false })
  assert_equal(#selected.reported, 3)
  assert_near(selected[2], 1, 1e-9)

  local single = analysis.rmsd_series(structure)
  assert_equal(#single, 1)
  assert_near(single[1], 0, 1e-12)
end)

test("rmsd_matrix and cluster support separate fit indices", function()
  local reference = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 },
  }
  local mobile = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 2 },
  }
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
    { name = "C4", element = "C" },
  }, reference)
  source:add_frame(mobile)
  local matrix = analysis.rmsd_matrix(source, { fit_indices = { 1, 2, 3 } })
  assert_near(matrix[1][2], 0.5, 1e-9)
  assert_equal(#matrix.fit_indices, 3)

  local clustered = analysis.cluster(source, 0.4,
    { fit_indices = { 1, 2, 3 } })
  assert_equal(clustered.n_clusters, 2)
  assert_equal(#clustered.fit_indices, 3)

  assert_error(function()
    analysis.rmsd_matrix(source, { fit_indices = { 1, 2 } })
  end, "at least three fit")
  assert_error(function()
    analysis.cluster(source, 1.0, { fit_indices = { 1, 2, 99 } })
  end, "out of range")
end)

test("rmsd_series can fit on separate atoms from the reported set", function()
  local reference = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 },
  }
  local mobile = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 2 },
  }
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
    { name = "C4", element = "C" },
  }, reference)
  source:add_frame(mobile)
  local series = analysis.rmsd_series(source,
    { fit_indices = { 1, 2, 3 } })
  assert_equal(#series.fit_indices, 3)
  assert_near(series[2], 0.5, 1e-9)
  assert_error(function()
    analysis.rmsd_series(source, { fit_indices = {} })
  end, "fit_indices is empty")
  assert_error(function()
    analysis.rmsd_series(source, { fit_indices = { 1, 2 } })
  end, "at least three fit")
  assert_error(function()
    analysis.rmsd_series(source, { fit_indices = { 1, 2, 99 } })
  end, "out of range")
  assert_error(function()
    analysis.rmsd_series(source, { fit_indices = "bad" })
  end, "must be a list")
end)

test("radius_of_gyration returns per-frame values and weights", function()
  local values = analysis.radius_of_gyration(trajectory)
  assert_equal(#values, 2)
  assert_near(values[1], trajectory:radius_of_gyration(1), 1e-9)
  assert_near(values[2], trajectory:radius_of_gyration(2), 1e-9)
  assert_near(values[1], values[2], 1e-9)
  assert_near(values.mean, values[1], 1e-9)
  assert_equal(#values.reported, 15)
  assert_equal(values.mass_weighted, true)

  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "O1", element = "O" } },
    { { 0, 0, 0 }, { 2, 0, 0 } })
  local weighted = analysis.radius_of_gyration(pair)
  assert_near(weighted[1], pair:radius_of_gyration(1), 1e-9)
  local unweighted = analysis.radius_of_gyration(pair,
    { mass_weighted = false })
  assert_near(unweighted[1], 1, 1e-9)
  assert_equal(unweighted.mass_weighted, false)
  local only_oxygen = analysis.radius_of_gyration(pair,
    { selection = "name O1" })
  assert_equal(#only_oxygen.reported, 1)
  assert_near(only_oxygen[1], 0, 1e-12)
end)

test("rmsd_by_residue groups per-residue RMSD values", function()
  local result = analysis.rmsd_by_residue(trajectory, { align = false })
  assert_equal(#result, 4)
  assert_equal(result[1].name, "ALA")
  assert_equal(#result[1].atoms, 5)
  assert_equal(#result[1].values, 2)
  assert_near(result[1].values[1], 0, 1e-12)
  assert_near(result[1].values[2], 1, 1e-9)
  assert_near(result[1].mean, 0.5, 1e-9)
  assert_near(result[1].max, 1, 1e-9)
  assert_equal(result.frames, 2)
  assert_equal(result.reference, 1)
  assert_equal(result.align, false)

  local aligned = analysis.rmsd_by_residue(trajectory)
  assert_near(aligned[1].mean, 0, 1e-7)
  local selected = analysis.rmsd_by_residue(trajectory,
    { selection = "name CA", align = false })
  assert_equal(#selected, 3)
  assert_equal(#selected[1].atoms, 1)

  assert_error(function()
    analysis.rmsd_by_residue(trajectory, "bad")
  end, "options")
  assert_error(function()
    analysis.rmsd_by_residue(trajectory, { reference = 3 })
  end, "out of range")
  assert_error(function()
    analysis.rmsd_by_residue(trajectory, { selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.rmsd_by_residue(trajectory, { align = "yes" })
  end, "boolean")
  assert_error(function()
    analysis.rmsd_by_residue(trajectory, { fit_indices = { 1, 2 } })
  end, "at least three fit")
end)

test("radius_of_gyration_by_residue groups residue series", function()
  local result = analysis.radius_of_gyration_by_residue(trajectory)
  assert_equal(#result, 4)
  assert_equal(result[1].name, "ALA")
  assert_equal(#result[1].atoms, 5)
  assert_equal(#result[1].values, 2)
  assert_near(result[1].values[1], result[1].values[2], 1e-9)
  assert_near(result[1].mean, result[1].values[1], 1e-9)
  assert_near(result[1].max, result[1].mean, 1e-9)
  assert_equal(result.frames, 2)
  assert_equal(#result.reported, 15)
  assert_true(result.mass_weighted)

  local selected = analysis.radius_of_gyration_by_residue(trajectory,
    { selection = "name CA" })
  assert_equal(#selected, 3)
  for _, entry in ipairs(selected) do
    assert_near(entry.mean, 0, 1e-12)
  end

  assert_error(function()
    analysis.radius_of_gyration_by_residue(
      chem.System.new(chem.Topology.new()))
  end, "at least one frame")
  assert_error(function()
    analysis.radius_of_gyration_by_residue(trajectory, "bad")
  end, "options")
  assert_error(function()
    analysis.radius_of_gyration_by_residue(trajectory,
      { selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.radius_of_gyration_by_residue(trajectory,
      { mass_weighted = "yes" })
  end, "boolean")
end)

test("rmsd_series and radius_of_gyration errors are explicit", function()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.rmsd_series(empty) end,
    "at least one frame")
  assert_error(function()
    analysis.rmsd_series(trajectory, { selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.rmsd_series(trajectory, { reference = 3 })
  end, "out of range")
  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1.4, 0, 0 } })
  pair:add_frame({ { 0, 0, 0 }, { 1.5, 0, 0 } })
  assert_error(function() analysis.rmsd_series(pair) end, "at least three")
  assert_error(function()
    analysis.rmsd_series(trajectory, "bad")
  end, "options")
  assert_error(function()
    analysis.rmsd_series(trajectory, { align = "yes" })
  end, "boolean")
  assert_error(function() analysis.radius_of_gyration(empty) end,
    "at least one frame")
  assert_error(function()
    analysis.radius_of_gyration(trajectory, { selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.radius_of_gyration(trajectory, { mass_weighted = "yes" })
  end, "boolean")
  assert_error(function()
    analysis.radius_of_gyration(trajectory, "bad")
  end, "options")
end)

test("distance and angle series follow each frame", function()
  local geometry = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
    { name = "C4", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 } })
  geometry:add_frame({ { 0, 0, 0 }, { 2, 0, 0 }, { 3, 1, 0 }, { 1, 1, -1 } })

  local distances = analysis.distance_series(geometry, 1, 2)
  assert_equal(#distances, 2)
  assert_near(distances[1], 1, 1e-9)
  assert_near(distances[2], 2, 1e-9)
  assert_near(distances.mean, 1.5, 1e-9)
  assert_equal(distances.atoms[1], 1)
  assert_equal(distances.atoms[2], 2)

  local angles = analysis.angle_series(geometry, 1, 2, 3)
  assert_equal(#angles, 2)
  assert_near(angles[1], math.pi / 2, 1e-9)
  assert_near(angles[2], 3 * math.pi / 4, 1e-9)
  assert_near(angles.mean, (math.pi / 2 + 3 * math.pi / 4) / 2, 1e-9)
  assert_equal(angles.atoms[3], 3)
end)

test("dihedral series follows each frame and matches Measure", function()
  local geometry = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
    { name = "C4", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 } })
  geometry:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, -1 } })
  local values = analysis.dihedral_series(geometry, 1, 2, 3, 4)
  assert_equal(#values, 2)
  assert_near(values[1], chem.measure.dihedral({ 0, 0, 0 }, { 1, 0, 0 },
    { 1, 1, 0 }, { 1, 1, 1 }), 1e-9)
  assert_near(values[2], chem.measure.dihedral({ 0, 0, 0 }, { 1, 0, 0 },
    { 1, 1, 0 }, { 1, 1, -1 }), 1e-9)
  assert_near(values[1], -values[2], 1e-9)
  assert_near(values.mean, 0, 1e-9)
  assert_equal(#values.atoms, 4)

  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.distance_series(empty, 1, 2) end,
    "at least one frame")
  assert_error(function()
    analysis.distance_series(geometry, 1, 99)
  end, "out of range")
  assert_error(function()
    analysis.angle_series(geometry, 1, 1.5, 3)
  end, "out of range")
  assert_error(function()
    analysis.dihedral_series(geometry, 1, 2, 3, nil)
  end, "out of range")
end)

test("hbond_pairs finds explicit-hydrogen hydrogen bonds", function()
  local linear = chem.system({
    { name = "N1", element = "N" },
    { name = "H1", element = "H" },
    { name = "O1", element = "O" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 2.5, 0, 0 } })
  linear.topology:add_bond(1, 2)
  linear:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 20, 0, 0 } })

  local found = analysis.hbond_pairs(linear)
  assert_equal(#found, 1)
  assert_equal(found[1].donor, 1)
  assert_equal(found[1].hydrogen, 2)
  assert_equal(found[1].acceptor, 3)
  assert_near(found[1].distance, 1.5, 1e-9)
  assert_near(found[1].angle, math.pi, 1e-9)
  assert_equal(found.frame, 1)
  assert_near(found.cutoff, 2.5, 1e-9)
  assert_near(found.min_angle_degrees, 120, 1e-9)

  assert_equal(#analysis.hbond_pairs(linear, { cutoff = 1.0 }), 0)
  assert_equal(#analysis.hbond_pairs(linear, { frame = 2 }), 0)

  local bent = chem.system({
    { name = "N1", element = "N" },
    { name = "H1", element = "H" },
    { name = "O1", element = "O" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 1.5, 1.5, 0 } })
  bent.topology:add_bond(1, 2)
  assert_equal(#analysis.hbond_pairs(bent), 0)
  local loose = analysis.hbond_pairs(bent, { min_angle_degrees = 100 })
  assert_equal(#loose, 1)
  assert_near(loose[1].angle, chem.measure.angle({ 0, 0, 0 }, { 1, 0, 0 },
    { 1.5, 1.5, 0 }), 1e-9)

  local covalent = chem.system({
    { name = "N1", element = "N" },
    { name = "H1", element = "H" },
    { name = "O1", element = "O" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 2.5, 0, 0 } })
  covalent.topology:add_bond(1, 2)
  covalent.topology:add_bond(1, 3)
  assert_equal(#analysis.hbond_pairs(covalent), 0)
end)

test("hbond_pairs can filter donor and acceptor atoms by selection", function()
  local system = chem.system({
    { name = "N1", element = "N" },
    { name = "H1", element = "H" },
    { name = "O1", element = "O" },
    { name = "O2", element = "O" },
  }, {
    { 0, 0, 0 }, { 1, 0, 0 }, { 2.5, 0, 0 }, { 2.4, 0, 0 },
  })
  system.topology:add_bond(1, 2)
  assert_equal(#analysis.hbond_pairs(system), 2)
  local filtered = analysis.hbond_pairs(system,
    { selection = "name N1 or name O1" })
  assert_equal(#filtered, 1)
  assert_equal(filtered[1].acceptor, 3)
  assert_equal(#analysis.hbond_pairs(system,
    { selection = "name O1" }), 0)
  local occupancy = analysis.hbond_occupancy(system,
    { selection = "name N1 or name O1" })
  assert_equal(#occupancy, 1)
  assert_equal(occupancy[1].acceptor, 3)
  assert_error(function()
    analysis.hbond_pairs(system, { selection = "name ZZ" })
  end, "selection is empty")
end)

test("hbond_pairs errors are explicit", function()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.hbond_pairs(empty) end,
    "at least one frame")
  local atom = chem.system(
    { { name = "N1", element = "N" } }, { { 0, 0, 0 } })
  assert_error(function() analysis.hbond_pairs(atom, { frame = 2 }) end,
    "out of range")
  assert_error(function() analysis.hbond_pairs(atom, { cutoff = 0 }) end,
    "cutoff")
  assert_error(function()
    analysis.hbond_pairs(atom, { min_angle_degrees = 200 })
  end, "min_angle")
end)

test("hbond_occupancy aggregates hydrogen bonds across frames", function()
  local system = chem.system({
    { name = "N1", element = "N" },
    { name = "H1", element = "H" },
    { name = "O1", element = "O" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 2.5, 0, 0 } })
  system.topology:add_bond(1, 2)
  system:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 2.0, 0, 0 } })
  system:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 20, 0, 0 } })
  system:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 3.0, 0, 0 } })

  local occupancy = analysis.hbond_occupancy(system)
  assert_equal(#occupancy, 1)
  local entry = occupancy[1]
  assert_equal(entry.donor, 1)
  assert_equal(entry.hydrogen, 2)
  assert_equal(entry.acceptor, 3)
  assert_equal(entry.frames, 3)
  assert_near(entry.frequency, 0.75, 1e-9)
  assert_equal(entry.first_frame, 1)
  assert_near(entry.min_distance, 1.0, 1e-9)
  assert_near(entry.max_distance, 2.0, 1e-9)
  assert_near(entry.mean_distance, 1.5, 1e-9)
  assert_near(entry.min_angle, math.pi, 1e-9)
  assert_near(entry.max_angle, math.pi, 1e-9)
  assert_near(entry.mean_angle, math.pi, 1e-9)
  assert_equal(occupancy.frames, 4)
  assert_near(occupancy.cutoff, 2.5, 1e-9)
  assert_near(occupancy.min_angle_degrees, 120, 1e-9)

  local short = analysis.hbond_occupancy(system, { cutoff = 1.2 })
  assert_equal(#short, 1)
  assert_equal(short[1].frames, 1)
  assert_near(short[1].frequency, 0.25, 1e-9)

  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.hbond_occupancy(empty) end,
    "at least one frame")
  assert_error(function()
    analysis.hbond_occupancy(system, { cutoff = 0 })
  end, "cutoff")
end)

test("sasa validates its options", function()
  local carbon = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  assert_error(function() analysis.sasa(carbon, "bad") end, "options")
  assert_error(function()
    analysis.sasa(carbon, { probe = -1 })
  end, "probe")
  assert_error(function()
    analysis.sasa(carbon, { points = 0 })
  end, "points")
  assert_error(function()
    analysis.sasa(carbon, { selection = "name ZZ" })
  end, "selection is empty")
end)

test("pca finds the dominant mode and preserves metadata", function()
  local motion = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
  }, { { 0, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } })
  motion:add_frame({ { 1, 0, 0 }, { 1, 1, 0 }, { 1, 0, 1 } })
  motion:add_frame({ { 2, 0, 0 }, { 2, 1, 0 }, { 2, 0, 1 } })
  local result = analysis.pca(motion, { align = false })
  assert_equal(result.n_components, 2)
  assert_equal(#result.eigenvalues, 2)
  assert_near(result.eigenvalues[1], 3, 1e-7)
  assert_near(result.eigenvalues[2], 0, 1e-7)
  assert_near(result.total_variance, 3, 1e-7)
  assert_near(result.variance_ratio[1], 1, 1e-7)
  assert_near(result.variance_ratio[2], 0, 1e-7)
  assert_near(result.cumulative_variance_ratio[2], 1, 1e-7)
  assert_equal(#result.eigenvectors[1], 9)
  local norm = 0
  for _, value in ipairs(result.eigenvectors[1]) do
    norm = norm + value * value
  end
  assert_near(norm, 1, 1e-7)
  assert_equal(#result.projections, 3)
  assert_near(math.abs(result.projections[1][1]), math.sqrt(3), 1e-7)
  assert_near(result.projections[2][1], 0, 1e-7)
  assert_near(math.abs(result.projections[3][1]), math.sqrt(3), 1e-7)
  assert_equal(result.reported[1], 1)
  assert_equal(result.align, false)
  assert_equal(result.reference, 1)
  assert_equal(#result.mean, 9)
end)

test("pca supports separate fit indices", function()
  local reference = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 },
  }
  local mobile = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 2 },
  }
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
    { name = "C4", element = "C" },
  }, reference)
  source:add_frame(mobile)
  local result = analysis.pca(source, { fit_indices = { 1, 2, 3 } })
  assert_equal(#result.fit_indices, 3)
  assert_near(result.total_variance, 0.5, 1e-9)
  assert_near(result.eigenvalues[1], 0.5, 1e-9)
  assert_error(function()
    analysis.pca(source, { fit_indices = { 1, 2 } })
  end, "at least three fit")
  assert_error(function()
    analysis.pca(source, { fit_indices = { 1, 2, 99 } })
  end, "out of range")
end)

test("pca alignment removes rigid translation and handles zero variance", function()
  local aligned = analysis.pca(trajectory)
  assert_equal(aligned.n_components, 1)
  assert_near(aligned.eigenvalues[1], 0, 1e-7)
  assert_near(aligned.projections[1][1], 0, 1e-7)

  local raw = analysis.pca(trajectory, { align = false })
  assert_near(raw.eigenvalues[1], 7.5, 1e-7)
  assert_near(math.abs(raw.projections[1][1]), math.sqrt(15) / 2, 1e-7)
  assert_near(math.abs(raw.projections[2][1]), math.sqrt(15) / 2, 1e-7)

  local static = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 } })
  static:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 } })
  static:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 } })
  local zero = analysis.pca(static)
  assert_near(zero.eigenvalues[1], 0, 1e-9)
  assert_near(zero.projections[1][1], 0, 1e-9)
  assert_near(zero.total_variance, 0, 1e-9)
  assert_near(zero.variance_ratio[1], 0, 1e-9)
end)

test("pca_project and pca_reconstruct reuse a PCA basis", function()
  local motion = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
    { name = "C3", element = "C" },
  }, { { 0, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } })
  motion:add_frame({ { 1, 0, 0 }, { 1, 1, 0 }, { 1, 0, 1 } })
  motion:add_frame({ { 2, 0, 0 }, { 2, 1, 0 }, { 2, 0, 1 } })
  local pca = analysis.pca(motion, { align = false })
  local projected = analysis.pca_project(motion, pca)
  assert_equal(#projected, 3)
  assert_equal(projected.frames, 3)
  assert_equal(projected.n_components, pca.n_components)
  assert_near(projected[1][1], pca.projections[1][1], 1e-7)
  assert_near(projected[2][1], pca.projections[2][1], 1e-7)
  assert_near(projected[3][1], pca.projections[3][1], 1e-7)

  local reconstructed = analysis.pca_reconstruct(pca, { frame = 1 })
  assert_equal(#reconstructed, 3)
  assert_equal(reconstructed.frame, 1)
  assert_equal(reconstructed.components, pca.n_components)
  local frame = motion:frame(1)
  assert_near(reconstructed[1][1], frame[1][1], 1e-7)
  assert_near(reconstructed[2][2], frame[2][2], 1e-7)
  assert_near(reconstructed[3][3], frame[3][3], 1e-7)
  local partial = analysis.pca_reconstruct(pca,
    { frame = 2, components = 1 })
  assert_equal(partial.components, 1)
  local frame2 = motion:frame(2)
  assert_near(partial[1][1], frame2[1][1], 1e-7)

  local aligned = analysis.pca(trajectory)
  local aligned_projected = analysis.pca_project(trajectory, aligned)
  assert_near(aligned_projected[2][1], 0, 1e-6)

  assert_error(function()
    analysis.pca_project(motion, nil)
  end, "needs a PCA result")
  assert_error(function()
    analysis.pca_project(motion, pca, "bad")
  end, "options")
  assert_error(function()
    analysis.pca_project(motion, pca, { components = 0 })
  end, "positive integer")
  assert_error(function()
    analysis.pca_project(chem.System.new(chem.Topology.new()), pca)
  end, "at least one frame")
  assert_error(function()
    analysis.pca_reconstruct(pca, { frame = 4 })
  end, "out of range")
  assert_error(function()
    analysis.pca_reconstruct(pca, { components = 0 })
  end, "positive integer")
end)

test("cluster supports single and complete linkage", function()
  local path = chem.system({ { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  path:add_frame({ { 1, 0, 0 } })
  path:add_frame({ { 2, 0, 0 } })

  local single = analysis.cluster(path, 1.0,
    { align = false, linkage = "single" })
  assert_equal(single.n_clusters, 1)
  assert_equal(single.linkage, "single")
  assert_equal(single.representatives[1], 2)

  local complete = analysis.cluster(path, 1.0,
    { align = false, linkage = "complete" })
  assert_equal(complete.n_clusters, 2)
  assert_equal(complete.linkage, "complete")
  assert_equal(complete.clusters[1][1], 1)
  assert_equal(complete.clusters[1][2], 2)
  assert_equal(complete.representatives[1], 1)
  assert_equal(complete.representatives[2], 3)
  assert_equal(#complete.merges, 1)
  assert_near(complete.merges[1].distance, 1, 1e-9)
  assert_equal(complete.merges[1].size, 2)
  assert_equal(complete.merges[1].left[1], 1)
  assert_equal(complete.merges[1].right[1], 2)

  local average = analysis.cluster(path, 1.0, { align = false })
  assert_equal(average.n_clusters, 2)
  assert_equal(average.linkage, "average")
  assert_equal(average.representatives[1], 1)
  local wide = analysis.cluster(path, 2.0,
    { align = false, linkage = "complete" })
  assert_equal(wide.n_clusters, 1)
  assert_equal(wide.representatives[1], 2)
  assert_equal(#wide.merges, 2)
  assert_equal(wide.merges[2].size, 3)
  assert_near(wide.merges[2].distance, 2, 1e-9)
  assert_error(function()
    analysis.cluster(path, 1.0, { align = false, linkage = "ward" })
  end, "linkage")
  assert_error(function()
    analysis.cluster(path, 1.0, "bad")
  end, "options")
  assert_error(function()
    analysis.cluster(path, 1.0, { align = "yes" })
  end, "boolean")
end)

test("residue_distance_matrix finds minimum residue distances", function()
  local system = chem.system({
    { name = "C1", element = "C", residue_name = "ALA", chain = "A",
      resseq = 1 },
    { name = "C2", element = "C", residue_name = "GLY", chain = "A",
      resseq = 2 },
  }, { { 0, 0, 0 }, { 3, 0, 0 } })
  system:add_frame({ { 0, 0, 0 }, { 5, 0, 0 } })
  local matrix = analysis.residue_distance_matrix(system)
  assert_near(matrix[1][1], 0, 1e-9)
  assert_near(matrix[1][2], 3, 1e-9)
  assert_near(matrix[2][1], 3, 1e-9)
  assert_equal(matrix.frame, 1)
  assert_equal(#matrix.residues1, 2)
  assert_equal(matrix.residues2[2].name, "GLY")
  assert_true(not matrix.minimum_image)
  local second = analysis.residue_distance_matrix(system, { frame = 2 })
  assert_near(second[1][2], 5, 1e-9)
  assert_equal(second.frame, 2)

  local boxed = chem.system({
    { name = "C1", element = "C", residue_name = "ALA", chain = "A",
      resseq = 1 },
    { name = "C2", element = "C", residue_name = "GLY", chain = "A",
      resseq = 2 },
  }, { { 1, 0, 0 }, { 9, 0, 0 } })
  boxed.topology.unit_cell = { a = 10, b = 10, c = 10 }
  assert_near(analysis.residue_distance_matrix(boxed)[1][2], 8, 1e-9)
  assert_near(analysis.residue_distance_matrix(boxed,
    { minimum_image = true })[1][2], 2, 1e-9)

  assert_error(function()
    analysis.residue_distance_matrix(system, "bad")
  end, "options")
  assert_error(function()
    analysis.residue_distance_matrix(system, { frame = 3 })
  end, "out of range")
  assert_error(function()
    analysis.residue_distance_matrix(system, { selection1 = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.residue_distance_matrix(system, { minimum_image = "yes" })
  end, "boolean")
end)

test("cluster_silhouette scores cluster separation", function()
  local path = chem.system({ { name = "C1", element = "C" } },
    { { 0, 0, 0 } })
  path:add_frame({ { 1, 0, 0 } })
  path:add_frame({ { 10, 0, 0 } })
  local result = analysis.cluster(path, 1.0,
    { align = false, linkage = "complete" })
  local silhouette = analysis.cluster_silhouette(result)
  assert_equal(#silhouette, 3)
  assert_near(silhouette[1], 0.9, 1e-9)
  assert_near(silhouette[2], 8 / 9, 1e-9)
  assert_near(silhouette[3], 0, 1e-9)
  assert_near(silhouette.mean, (0.9 + 8 / 9) / 3, 1e-9)
  assert_equal(silhouette.n_frames, 3)
  assert_equal(silhouette.n_clusters, 2)

  local clustered = chem.system({ { name = "C1", element = "C" } },
    { { 0, 0, 0 } })
  clustered:add_frame({ { 1, 0, 0 } })
  local single = analysis.cluster(clustered, 5.0, { align = false })
  local single_silhouette = analysis.cluster_silhouette(single)
  assert_near(single_silhouette[1], 0, 1e-9)
  assert_near(single_silhouette.mean, 0, 1e-9)

  assert_error(function() analysis.cluster_silhouette(nil) end,
    "needs a cluster result")
  assert_error(function() analysis.cluster_silhouette({}) end,
    "needs a cluster result")
end)

test("distance_histogram bins pair distances across frames", function()
  local system = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 } })
  system:add_frame({ { 0, 0, 0 }, { 3, 0, 0 } })
  local histogram = analysis.distance_histogram(system, {
    cutoff = 4, bins = 4,
    selection1 = "name C1", selection2 = "name C2",
  })
  assert_equal(#histogram, 4)
  assert_equal(histogram[1], 0)
  assert_equal(histogram[2], 1)
  assert_equal(histogram[3], 0)
  assert_equal(histogram[4], 1)
  assert_equal(histogram.pairs, 2)
  assert_equal(histogram.frames, 2)
  assert_equal(histogram.bins, 4)
  assert_near(histogram.cutoff, 4, 1e-9)
  assert_near(histogram.edges[2], 1, 1e-9)
  assert_near(histogram.edges[5], 4, 1e-9)

  local all = analysis.distance_histogram(system, { cutoff = 4, bins = 4 })
  assert_equal(all.pairs, 4)
  assert_equal(all[2], 2)
  assert_equal(all[4], 2)
  assert_true(histogram.probability == nil)
  local normalized = analysis.distance_histogram(system, {
    cutoff = 4, bins = 2, normalize = true,
    selection1 = "name C1", selection2 = "name C2",
  })
  assert_true(normalized.normalize)
  assert_near(normalized.probability[1], 0.5, 1e-9)
  assert_near(normalized.probability[2], 0.5, 1e-9)
  assert_near(normalized.density[1], 0.25, 1e-9)
  assert_near(normalized.density[2], 0.25, 1e-9)

  local boxed = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 1, 0, 0 }, { 9, 0, 0 } })
  boxed.topology.unit_cell = { a = 10, b = 10, c = 10 }
  local raw = analysis.distance_histogram(boxed, {
    cutoff = 5, bins = 5,
    selection1 = "name C1", selection2 = "name C2",
  })
  assert_equal(raw.pairs, 0)
  local wrapped = analysis.distance_histogram(boxed, {
    cutoff = 5, bins = 5, minimum_image = true,
    selection1 = "name C1", selection2 = "name C2",
  })
  assert_equal(wrapped.pairs, 1)
  assert_equal(wrapped[3], 1)

  assert_error(function()
    analysis.distance_histogram(system, "bad")
  end, "options")
  assert_error(function()
    analysis.distance_histogram(system, { cutoff = 0 })
  end, "cutoff")
  assert_error(function()
    analysis.distance_histogram(system, { bins = 0 })
  end, "bins")
  assert_error(function()
    analysis.distance_histogram(system, { minimum_image = "yes" })
  end, "boolean")
  assert_error(function()
    analysis.distance_histogram(system, { normalize = "yes" })
  end, "boolean")
  assert_error(function()
    analysis.distance_histogram(system, { selection1 = "name ZZ" })
  end, "selection is empty")
end)

test("contact_series counts contacting pairs per frame", function()
  local system = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 } })
  system:add_frame({ { 0, 0, 0 }, { 3, 0, 0 } })
  local series = analysis.contact_series(system, 2.0, {
    selection1 = "name C1", selection2 = "name C2",
  })
  assert_equal(#series, 2)
  assert_equal(series[1], 1)
  assert_equal(series[2], 0)
  assert_near(series.mean, 0.5, 1e-9)
  assert_equal(series.frames, 2)
  assert_near(series.cutoff, 2.0, 1e-9)
  assert_true(series.exclude_self)
  assert_true(not series.minimum_image)

  local all = analysis.contact_series(system, 2.0)
  assert_equal(all[1], 1)
  assert_equal(all[2], 0)
  local with_self = analysis.contact_series(system, 2.0,
    { exclude_self = false })
  assert_equal(with_self[1], 3)
  assert_equal(with_self[2], 2)

  local boxed = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 1, 0, 0 }, { 9, 0, 0 } })
  boxed.topology.unit_cell = { a = 10, b = 10, c = 10 }
  assert_equal(analysis.contact_series(boxed, 2.5)[1], 0)
  assert_equal(analysis.contact_series(boxed, 2.5,
    { minimum_image = true })[1], 1)

  assert_error(function()
    analysis.contact_series(system, 2, "bad")
  end, "options")
  assert_error(function()
    analysis.contact_series(system, -1)
  end, "cutoff")
  assert_error(function()
    analysis.contact_series(system, 2, { minimum_image = "yes" })
  end, "boolean")
  assert_error(function()
    analysis.contact_series(system, 2, { selection1 = "name ZZ" })
  end, "selection is empty")
end)

test("residue_contact_map aggregates contacts by residue", function()
  local system = chem.system({
    { name = "C1", element = "C", residue_name = "ALA", chain = "A",
      resseq = 1 },
    { name = "C2", element = "C", residue_name = "ALA", chain = "A",
      resseq = 1 },
    { name = "C3", element = "C", residue_name = "GLY", chain = "A",
      resseq = 2 },
    { name = "C4", element = "C", residue_name = "GLY", chain = "A",
      resseq = 2 },
  }, { { 0, 0, 0 }, { 1, 0, 0 }, { 10, 0, 0 }, { 11, 0, 0 } })
  system:add_frame({ { 0, 0, 0 }, { 1, 0, 0 }, { 2, 0, 0 }, { 3, 0, 0 } })
  local map = analysis.residue_contact_map(system, 2.0)
  assert_equal(#map, 2)
  assert_equal(#map[1], 2)
  assert_near(map[1][1], 0, 1e-9)
  assert_near(map[1][2], 0.5, 1e-9)
  assert_near(map[2][1], 0.5, 1e-9)
  assert_equal(map.residues1[1].name, "ALA")
  assert_equal(map.residues1[2].name, "GLY")
  assert_equal(#map.residues1[1].atoms, 2)
  assert_equal(map.frames, 2)
  assert_near(map.cutoff, 2.0, 1e-9)
  assert_true(map.exclude_self)
  assert_true(not map.minimum_image)

  local with_self = analysis.residue_contact_map(system, 2.0,
    { exclude_self = false })
  assert_near(with_self[1][1], 1, 1e-9)
  local selected = analysis.residue_contact_map(system, 2.0,
    { selection1 = "resname ALA", selection2 = "resname GLY" })
  assert_equal(#selected, 1)
  assert_equal(#selected[1], 1)
  assert_near(selected[1][1], 0.5, 1e-9)

  local boxed = chem.system({
    { name = "C1", element = "C", residue_name = "ALA", chain = "A",
      resseq = 1 },
    { name = "C2", element = "C", residue_name = "GLY", chain = "A",
      resseq = 2 },
  }, { { 1, 0, 0 }, { 9, 0, 0 } })
  boxed.topology.unit_cell = { a = 10, b = 10, c = 10 }
  assert_near(analysis.residue_contact_map(boxed, 2.5)[1][2], 0, 1e-9)
  assert_near(analysis.residue_contact_map(boxed, 2.5,
    { minimum_image = true })[1][2], 1, 1e-9)

  assert_error(function()
    analysis.residue_contact_map(system, "bad")
  end, "cutoff")
  assert_error(function()
    analysis.residue_contact_map(system, 1, "bad")
  end, "options")
  assert_error(function()
    analysis.residue_contact_map(system, 1, { selection1 = "name ZZ" })
  end, "selection is empty")
end)

test("contact_map reports per-pair frame occupancy", function()
  local path = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 0, 0, 0 }, { 0.5, 0, 0 } })
  path:add_frame({ { 0, 0, 0 }, { 1.0, 0, 0 } })
  path:add_frame({ { 0, 0, 0 }, { 0.6, 0, 0 } })
  local map = analysis.contact_map(path, 0.75)
  assert_equal(#map, 2)
  assert_equal(#map[1], 2)
  assert_near(map[1][2], 2 / 3, 1e-9)
  assert_near(map[2][1], 2 / 3, 1e-9)
  assert_near(map[1][1], 0, 1e-9)
  assert_equal(map.frames, 3)
  assert_near(map.cutoff, 0.75, 1e-9)
  assert_equal(map.exclude_self, true)

  local with_self = analysis.contact_map(path, 0.75,
    { exclude_self = false })
  assert_near(with_self[1][1], 1, 1e-9)
  assert_near(with_self[2][2], 1, 1e-9)

  local selected = analysis.contact_map(path, 0.75,
    { selection1 = "name C1", selection2 = "name C2" })
  assert_equal(#selected, 1)
  assert_equal(#selected[1], 1)
  assert_near(selected[1][1], 2 / 3, 1e-9)
  assert_equal(selected.first[1], 1)
  assert_equal(selected.second[1], 2)

  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.contact_map(empty, 1) end,
    "at least one frame")
  assert_error(function() analysis.contact_map(path, -1) end, "cutoff")
  assert_error(function()
    analysis.contact_map(path, 1, { selection1 = "name ZZ" })
  end, "selection is empty")
end)

test("sasa_series reports per-frame totals and metadata", function()
  local values = analysis.sasa_series(water, { points = 32 })
  assert_equal(#values, 2)
  local first = analysis.sasa(water, { frame = 1, points = 32 })
  local second = analysis.sasa(water, { frame = 2, points = 32 })
  assert_near(values[1], first.total, 1e-9)
  assert_near(values[2], second.total, 1e-9)
  assert_near(values[1], values[2], 1e-9)
  assert_near(values.mean, first.total, 1e-9)
  assert_equal(#values.reported, 3)
  assert_near(values.probe, 1.4, 1e-9)
  assert_equal(values.points, 32)

  local oxygen = analysis.sasa_series(water,
    { points = 32, selection = "name OW" })
  assert_equal(#oxygen.reported, 1)
  assert_equal(#oxygen, 2)

  local detailed = analysis.sasa_series(water,
    { points = 32, per_atom = true })
  assert_true(detailed.per_atom)
  assert_equal(#detailed.atoms, 2)
  assert_near(detailed.atoms[1][1], first[1], 1e-9)
  assert_near(detailed.atoms[1].total, detailed[1], 1e-9)
  assert_near(detailed.atoms[2][2], second[2], 1e-9)
  assert_error(function()
    analysis.sasa_series(water, { per_atom = "yes" })
  end, "per_atom")

  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.sasa_series(empty) end,
    "at least one frame")
  assert_error(function()
    analysis.sasa_series(water, { selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.sasa_series(water, { probe = -1 })
  end, "probe")
  assert_error(function()
    analysis.sasa_series(water, { points = 0 })
  end, "points")
end)

test("sasa_series_by_residue groups frame areas", function()
  local series = analysis.sasa_series_by_residue(water, { points = 24 })
  local first = analysis.sasa_by_residue(water, { frame = 1, points = 24 })
  assert_equal(series.frames, 2)
  assert_equal(#series, #first)
  assert_equal(series[1].index, first[1].index)
  assert_equal(#series[1].values, 2)
  assert_near(series[1].values[1], first[1].total, 1e-9)
  assert_near(series[1].mean, series[1].values[1], 1e-9)
  assert_near(series.mean, analysis.sasa_series(water,
    { points = 24 }).mean, 1e-9)
  assert_equal(series.probe, 1.4)
  assert_equal(series.points, 24)

  assert_error(function()
    analysis.sasa_series_by_residue(water, "bad")
  end, "options")
  assert_error(function()
    analysis.sasa_series_by_residue(
      chem.System.new(chem.Topology.new()))
  end, "at least one frame")
  assert_error(function()
    analysis.sasa_series_by_residue(water,
      { selection = "name ZZ", points = 24 })
  end, "selection is empty")
end)

test("rmsf_by_residue groups atom RMSF per residue", function()
  local by_residue = analysis.rmsf_by_residue(trajectory,
    { align = false })
  assert_equal(#by_residue, 4)
  assert_equal(by_residue[1].index, 1)
  assert_equal(by_residue[1].name, "ALA")
  assert_equal(#by_residue[1].atoms, 5)
  assert_near(by_residue[1].mean, 0.5, 1e-9)
  assert_near(by_residue[1].max, 0.5, 1e-9)
  assert_equal(by_residue[2].name, "GLY")
  assert_equal(#by_residue[2].atoms, 4)
  assert_equal(by_residue[4].name, "HOH")
  assert_equal(#by_residue[4].atoms, 1)
  assert_near(by_residue.mean, 0.5, 1e-9)
  assert_equal(#by_residue.reported, 15)

  local selected = analysis.rmsf_by_residue(trajectory,
    { selection = "name CA", align = false })
  assert_equal(#selected, 3)
  assert_equal(#selected[1].atoms, 1)
  assert_equal(selected[1].atoms[1], 2)
  assert_equal(selected[2].atoms[1], 7)
  assert_equal(selected[3].atoms[1], 11)
  assert_near(selected[3].mean, 0.5, 1e-9)

  local aligned = analysis.rmsf_by_residue(trajectory)
  assert_near(aligned[1].mean, 0, 1e-7)

  assert_error(function()
    analysis.rmsf_by_residue(trajectory, { selection = "name ZZ" })
  end, "selection is empty")
end)

test("pca errors are explicit", function()
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() analysis.pca(empty) end, "at least two frames")
  local one = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  assert_error(function() analysis.pca(one) end, "at least two frames")
  local pair = chem.system(
    { { name = "C1", element = "C" }, { name = "C2", element = "C" } },
    { { 0, 0, 0 }, { 1, 0, 0 } })
  pair:add_frame({ { 0, 0, 0 }, { 1.1, 0, 0 } })
  assert_error(function() analysis.pca(pair) end, "at least three")
  assert_error(function()
    analysis.pca(pair, { align = false, selection = "name ZZ" })
  end, "selection is empty")
  assert_error(function()
    analysis.pca(pair, { align = false, reference = 3 })
  end, "out of range")
  assert_error(function()
    analysis.pca(pair, { align = false, components = 0 })
  end, "positive integer")
  assert_error(function()
    analysis.pca(pair, "bad")
  end, "options")
  assert_error(function()
    analysis.pca(pair, { align = "yes" })
  end, "boolean")
end)
