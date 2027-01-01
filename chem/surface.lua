-- Solvent-accessible surface (SAS) via marching tetrahedra.
--
-- Each atom is inflated by the probe radius (1.4 A by default), and the
-- surface is the zero isosurface of f(p) = min_i(|p-c_i| - r_i).  The field is
-- sampled on a regular grid (1 A by default), atom spheres are stamped into
-- the grid, and each cell is split into six tetrahedra so the isosurface is
-- extracted without the 256-case marching-cubes table.
--
-- Returned triangles are flat arrays of nine numbers (three vertices), which
-- keeps scenes JSON-friendly.  The mesh is closed but orientation is not
-- guaranteed, so renderers should draw both faces.

local Element = require("chem.element")

local Surface = {}

local MAX_CELLS = 4000000

local function index_of(i, j, k, nx, ny)
  return (k - 1) * nx * ny + (j - 1) * nx + i
end

local TETRAHEDRA = {
  { 1, 2, 3, 7 }, { 1, 3, 4, 7 }, { 1, 4, 8, 7 },
  { 1, 8, 5, 7 }, { 1, 5, 6, 7 }, { 1, 6, 2, 7 },
}
local EDGES = { { 1, 2 }, { 1, 3 }, { 1, 4 }, { 2, 3 }, { 2, 4 }, { 3, 4 } }

local function add_triangle(triangles, a, b, c)
  triangles[#triangles + 1] = {
    a[1], a[2], a[3], b[1], b[2], b[3], c[1], c[2], c[3],
  }
end

local function emit_tetrahedron(triangles, points, values)
  local inside, count = {}, 0
  for vertex = 1, 4 do
    if values[vertex] < 0 then
      inside[vertex] = true
      count = count + 1
    end
  end
  if count == 0 or count == 4 then return end

  local intersections = {}
  for _, edge in ipairs(EDGES) do
    local first, second = edge[1], edge[2]
    if inside[first] ~= inside[second] then
      local denominator = values[first] - values[second]
      local t = denominator ~= 0 and values[first] / denominator or 0.5
      local a, b = points[first], points[second]
      intersections[#intersections + 1] = {
        a[1] + (b[1] - a[1]) * t,
        a[2] + (b[2] - a[2]) * t,
        a[3] + (b[3] - a[3]) * t,
      }
    end
  end

  if #intersections == 3 then
    add_triangle(triangles, intersections[1], intersections[2],
      intersections[3])
  elseif #intersections == 4 then
    add_triangle(triangles, intersections[1], intersections[2],
      intersections[3])
    add_triangle(triangles, intersections[1], intersections[3],
      intersections[4])
  end
end

local function triangle_area(triangle)
  local ax = triangle[4] - triangle[1]
  local ay = triangle[5] - triangle[2]
  local az = triangle[6] - triangle[3]
  local bx = triangle[7] - triangle[1]
  local by = triangle[8] - triangle[2]
  local bz = triangle[9] - triangle[3]
  local cx = ay * bz - az * by
  local cy = az * bx - ax * bz
  local cz = ax * by - ay * bx
  return 0.5 * math.sqrt(cx * cx + cy * cy + cz * cz)
end

-- opts: frame, selection, probe (1.4), step (1.0)
function Surface.sas(system, opts)
  opts = opts or {}
  if type(opts) ~= "table" then
    error("chem.surface: sasa options must be a table", 3)
  end
  local frame_index = opts.frame or 1
  local frame = system:frame(frame_index)
  local probe = opts.probe or 1.4
  if type(probe) ~= "number" or probe ~= probe or probe < 0 then
    error("chem.surface: sasa probe must be non-negative", 3)
  end
  local step = opts.step or 1.0
  if type(step) ~= "number" or step ~= step or step <= 0 then
    error("chem.surface: sasa step must be positive", 3)
  end
  local selection = opts.selection or "all"

  local indices = system:select(selection)
  if #indices == 0 then
    error("chem.surface: sasa selection is empty", 3)
  end
  local centers, radii = {}, {}
  local minx, miny, minz = math.huge, math.huge, math.huge
  local maxx, maxy, maxz = -math.huge, -math.huge, -math.huge
  for _, index in ipairs(indices) do
    local atom = system.topology:atom(index)
    local element = Element.get(atom.element or atom.symbol or "C")
    local radius = (element and element.vdw_radius or 1.8) + probe
    local point = frame[index]
    local x, y, z = point[1], point[2], point[3]
    centers[#centers + 1] = { x, y, z }
    radii[#radii + 1] = radius
    minx, maxx = math.min(minx, x - radius), math.max(maxx, x + radius)
    miny, maxy = math.min(miny, y - radius), math.max(maxy, y + radius)
    minz, maxz = math.min(minz, z - radius), math.max(maxz, z + radius)
  end

  minx, miny, minz = minx - step, miny - step, minz - step
  maxx, maxy, maxz = maxx + step, maxy + step, maxz + step
  local nx = math.floor((maxx - minx) / step) + 1
  local ny = math.floor((maxy - miny) / step) + 1
  local nz = math.floor((maxz - minz) / step) + 1
  local cells = nx * ny * nz
  if cells > MAX_CELLS then
    error(string.format(
      "chem.surface: grid would need %d cells (limit %d); increase opts.step",
      cells, MAX_CELLS), 3)
  end

  local field = {}
  for index = 1, cells do field[index] = 1e9 end

  for atom = 1, #centers do
    local center, radius = centers[atom], radii[atom]
    local first_x = math.max(1,
      math.floor((center[1] - radius - minx) / step) + 1)
    local last_x = math.min(nx,
      math.ceil((center[1] + radius - minx) / step) + 1)
    local first_y = math.max(1,
      math.floor((center[2] - radius - miny) / step) + 1)
    local last_y = math.min(ny,
      math.ceil((center[2] + radius - miny) / step) + 1)
    local first_z = math.max(1,
      math.floor((center[3] - radius - minz) / step) + 1)
    local last_z = math.min(nz,
      math.ceil((center[3] + radius - minz) / step) + 1)
    for k = first_z, last_z do
      local z = minz + (k - 1) * step
      local dz = z - center[3]
      for j = first_y, last_y do
        local y = miny + (j - 1) * step
        local dy = y - center[2]
        for i = first_x, last_x do
          local x = minx + (i - 1) * step
          local dx = x - center[1]
          local distance = math.sqrt(dx * dx + dy * dy + dz * dz) - radius
          local index = index_of(i, j, k, nx, ny)
          if distance < field[index] then field[index] = distance end
        end
      end
    end
  end

  -- Corner offsets in the same order as the tetrahedra tables.
  local CORNERS = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 },
    { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 },
  }

  local triangles = {}
  for k = 1, nz - 1 do
    for j = 1, ny - 1 do
      for i = 1, nx - 1 do
        local values, points = {}, {}
        local positive, negative = 0, 0
        for corner = 1, 8 do
          local offset = CORNERS[corner]
          local value = field[index_of(i + offset[1], j + offset[2],
            k + offset[3], nx, ny)]
          values[corner] = value
          points[corner] = {
            minx + (i + offset[1] - 1) * step,
            miny + (j + offset[2] - 1) * step,
            minz + (k + offset[3] - 1) * step,
          }
          if value < 0 then negative = negative + 1 else positive = positive + 1 end
        end
        if positive > 0 and negative > 0 then
          for tetrahedron = 1, 6 do
            local tet = TETRAHEDRA[tetrahedron]
            emit_tetrahedron(triangles,
              { points[tet[1]], points[tet[2]], points[tet[3]],
                points[tet[4]] },
              { values[tet[1]], values[tet[2]], values[tet[3]],
                values[tet[4]] })
          end
        end
      end
    end
  end

  local area = 0
  for index = 1, #triangles do area = area + triangle_area(triangles[index]) end

  return {
    triangles = triangles,
    area = area,
    cells = { nx, ny, nz },
    step = step,
    probe = probe,
    frame = frame_index,
    reported = indices,
  }
end

-- Per-frame SAS summaries without retaining full meshes.  Returns
-- { frame, area, triangle_count, cells, reported } entries plus `frames`,
-- `mean_area`, `probe`, `step`, `selection` and `reported` metadata.
function Surface.sas_series(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.surface: sasa_series options must be a table", 3)
  end
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.surface: sasa_series needs at least one frame", 3)
  end
  local results = {}
  local total = 0
  for frame_index = 1, n_frames do
    local frame_opts = {}
    for key, value in pairs(opts) do
      if key ~= "frame" then frame_opts[key] = value end
    end
    frame_opts.frame = frame_index
    local surface = Surface.sas(system, frame_opts)
    results[frame_index] = {
      frame = frame_index,
      area = surface.area,
      triangle_count = #surface.triangles,
      cells = surface.cells,
      reported = surface.reported,
    }
    total = total + surface.area
  end
  results.frames = n_frames
  results.mean_area = total / n_frames
  results.probe = opts.probe or 1.4
  results.step = opts.step or 1.0
  results.selection = opts.selection or "all"
  results.reported = results[1].reported
  return results
end

return Surface
