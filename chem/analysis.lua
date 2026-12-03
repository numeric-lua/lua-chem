-- Trajectory analysis built on the geometry primitives.
--
-- All functions take a System; selections are the same strings the selection
-- module understands.  Results use 1-based atom indices.

local Measure = require("chem.measure")

local A = {}

local function all_indices(system)
  local indices = {}
  for i = 1, system:n_atoms() do indices[i] = i end
  return indices
end

local function selection(system, expr)
  if not expr then return all_indices(system) end
  return system:select(expr)
end

-- Per-atom root-mean-square fluctuation across frames.
--
--   opts.reference    frame used as the reference (default 1)
--   opts.selection    atoms reported (default all)
--   opts.fit_indices  atoms used for the superposition (default all)
--   opts.align        false to skip superposition (default true)
--
-- Returns an array of RMSF values with a `mean` field.
function A.rmsf(system, opts)
  opts = opts or {}
  local n = system:n_atoms()
  local reference = system:frame(opts.reference or 1)
  local reported = selection(system, opts.selection)
  local fit = opts.fit_indices or all_indices(system)

  local sums, squares = {}, {}
  for atom = 1, n do
    sums[atom] = { 0, 0, 0 }
    squares[atom] = { 0, 0, 0 }
  end
  local frames = system:n_frames()
  if frames == 0 then
    error("chem.analysis: rmsf needs at least one frame", 3)
  end

  for frame_index = 1, frames do
    local mobile = system:frame(frame_index)
    local coords = mobile
    if opts.align ~= false then
      local fit_result = Measure.superpose(mobile, reference, fit)
      coords = Measure.transform(mobile, fit_result)
    end
    for atom = 1, n do
      local sum, square = sums[atom], squares[atom]
      for axis = 1, 3 do
        local value = coords[atom][axis]
        sum[axis] = sum[axis] + value
        square[axis] = square[axis] + value * value
      end
    end
  end

  local result = {}
  local total = 0
  for _, atom in ipairs(reported) do
    local sum, square = sums[atom], squares[atom]
    local variance = 0
    for axis = 1, 3 do
      local mean = sum[axis] / frames
      variance = variance + (square[axis] / frames - mean * mean)
    end
    local value = math.sqrt(math.max(variance, 0))
    result[atom] = value
    total = total + value
  end
  result.mean = #reported > 0 and total / #reported or 0
  result.reported = reported
  return result
end

-- Distance matrix between two selections in one frame.
function A.distance_matrix(system, frame, selection1, selection2)
  local first = selection(system, selection1)
  local second = selection(system, selection2)
  local coords = system:frame(frame)
  local matrix = {}
  for i, atom_i in ipairs(first) do
    matrix[i] = {}
    for j, atom_j in ipairs(second) do
      matrix[i][j] = Measure.distance(coords[atom_i], coords[atom_j])
    end
  end
  return matrix
end

-- Atom pairs closer than `cutoff` in at least one frame.
--
--   opts.selection1 / opts.selection2  atom groups (default all)
--   opts.exclude_self                  skip i == j (default true)
--
-- Returns an array of {i, j, min, max, frames} where `frames` counts the
-- frames in which the pair was in contact.  Each pair appears once.
function A.contact_pairs(system, cutoff, opts)
  opts = opts or {}
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  local limit = cutoff * cutoff
  local pairs, order = {}, {}

  for frame_index = 1, system:n_frames() do
    local coords = system:frame(frame_index)
    local seen = {}
    for _, i in ipairs(first) do
      for _, j in ipairs(second) do
        if not (opts.exclude_self ~= false and i == j) then
          local a, b = coords[i], coords[j]
          local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
          local distance = math.sqrt(dx * dx + dy * dy + dz * dz)
          if distance <= cutoff then
            local low, high = i, j
            if low > high then low, high = high, low end
            local key = low .. ":" .. high
            local entry = pairs[key]
            if not entry then
              entry = { i = low, j = high, min = distance, max = distance,
                frames = 0 }
              pairs[key] = entry
              order[#order + 1] = entry
            end
            if distance < entry.min then entry.min = distance end
            if distance > entry.max then entry.max = distance end
            if not seen[key] then
              seen[key] = true
              entry.frames = entry.frames + 1
            end
          end
        end
      end
    end
  end

  local _ = limit
  return order
end

-- Minimum image distance inside an orthorhombic box.
function A.minimum_image_distance(a, b, box)
  if not box or not box.a then
    return Measure.distance(a, b)
  end
  local function wrap(delta, length)
    delta = delta - length * math.floor(delta / length + 0.5)
    return delta
  end
  local dx = wrap(a[1] - b[1], box.a)
  local dy = wrap(a[2] - b[2], box.b)
  local dz = wrap(a[3] - b[3], box.c)
  return math.sqrt(dx * dx + dy * dy + dz * dz)
end


-- Deterministic Fibonacci sphere points, used by the SASA calculation.
local function sphere_points(count)
  local points = {}
  local golden = math.pi * (1 + math.sqrt(5))
  for k = 1, count do
    local y = 1 - 2 * (k - 0.5) / count
    local radius = math.sqrt(math.max(0, 1 - y * y))
    local theta = golden * (k - 1)
    points[k] = { math.cos(theta) * radius, y, math.sin(theta) * radius }
  end
  return points
end

-- Solvent-accessible surface area, Shrake-Rupley.
--
--   opts.probe     probe radius (default 1.4 A)
--   opts.points    test points per atom (default 92)
--   opts.selection atoms reported (default all); all atoms occlude
--   opts.frame     frame used (default 1)
--
-- Returns an array of per-atom areas in A^2 with `total` and `reported`.
function A.sasa(system, opts)
  opts = opts or {}
  local probe = opts.probe or 1.4
  local count = opts.points or 92
  local frame = system:frame(opts.frame or 1)
  local reported = selection(system, opts.selection)
  local atoms = system.topology.atoms

  local radii = {}
  for index, atom in ipairs(atoms) do
    local element = atom.element
    local vdw = element and element.vdw_radius or 1.80
    radii[index] = vdw + probe
  end

  local points = sphere_points(count)
  local areas = {}
  local total = 0
  for _, index in ipairs(reported) do
    local center = frame[index]
    local radius = radii[index]
    local accessible = 0
    for _, direction in ipairs(points) do
      local px = center[1] + direction[1] * radius
      local py = center[2] + direction[2] * radius
      local pz = center[3] + direction[3] * radius
      local buried = false
      for other = 1, #radii do
        if other ~= index then
          local neighbor = frame[other]
          local dx, dy, dz = px - neighbor[1], py - neighbor[2],
            pz - neighbor[3]
          if dx * dx + dy * dy + dz * dz < radii[other] * radii[other] then
            buried = true
            break
          end
        end
      end
      if not buried then accessible = accessible + 1 end
    end
    local area = 4 * math.pi * radius * radius * accessible / count
    areas[index] = area
    total = total + area
  end

  areas.total = total
  areas.reported = reported
  return areas
end

return A
