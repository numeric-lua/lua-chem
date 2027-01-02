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
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: rmsf options must be a table", 3)
  end
  opts = opts or {}
  local n = system:n_atoms()
  local frames = system:n_frames()
  if frames == 0 then
    error("chem.analysis: rmsf needs at least one frame", 3)
  end
  local reference_index = opts.reference or 1
  if type(reference_index) ~= "number" or
     reference_index ~= math.floor(reference_index) or
     reference_index < 1 or reference_index > frames then
    error(string.format("chem.analysis: rmsf reference frame %s is out of range",
      tostring(reference_index)), 3)
  end
  local reference = system:frame(reference_index)
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: rmsf selection is empty", 3)
  end
  local fit = all_indices(system)
  if opts.fit_indices ~= nil then
    if type(opts.fit_indices) ~= "table" then
      error("chem.analysis: rmsf fit_indices must be a list", 3)
    end
    if #opts.fit_indices == 0 then
      error("chem.analysis: rmsf fit_indices is empty", 3)
    end
    fit = {}
    for _, index in ipairs(opts.fit_indices) do
      if type(index) ~= "number" or index ~= math.floor(index) or
         index < 1 or index > n then
        error(string.format(
          "chem.analysis: rmsf fit atom index %s is out of range",
          tostring(index)), 3)
      end
      fit[#fit + 1] = index
    end
  end
  if opts.align ~= nil and type(opts.align) ~= "boolean" then
    error("chem.analysis: rmsf align must be a boolean", 3)
  end
  local align = opts.align ~= false
  if align and #fit < 3 then
    error("chem.analysis: rmsf alignment needs at least three fit atoms", 3)
  end

  local sums, squares = {}, {}
  for atom = 1, n do
    sums[atom] = { 0, 0, 0 }
    squares[atom] = { 0, 0, 0 }
  end

  for frame_index = 1, frames do
    local mobile = system:frame(frame_index)
    local coords = mobile
    if align then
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

-- Per-residue RMSF summaries grouped from the per-atom RMSF report.
--
-- Returns an array of { index, name, atoms, mean, max } entries ordered by
-- residue index, plus `reported` (atom indices) and `mean` (mean of residue
-- means).  Empty selections raise a chem.analysis error.
function A.rmsf_by_residue(system, opts)
  opts = opts or {}
  local atom_values = A.rmsf(system, opts)
  if #atom_values.reported == 0 then
    error("chem.analysis: rmsf_by_residue selection is empty", 3)
  end
  local entries, order = {}, {}
  for _, atom_index in ipairs(atom_values.reported) do
    local atom = system.topology:atom(atom_index)
    local residue_index = atom.residue_index
    local entry = entries[residue_index]
    if not entry then
      entry = {
        index = residue_index,
        name = atom.residue_name or "UNK",
        atoms = {},
        sum = 0,
        count = 0,
        max = 0,
      }
      entries[residue_index] = entry
      order[#order + 1] = residue_index
    end
    local value = atom_values[atom_index]
    entry.atoms[#entry.atoms + 1] = atom_index
    entry.sum = entry.sum + value
    entry.count = entry.count + 1
    if value > entry.max then entry.max = value end
  end
  table.sort(order)
  local result = {}
  local residue_total = 0
  for position, residue_index in ipairs(order) do
    local entry = entries[residue_index]
    entry.mean = entry.sum / entry.count
    entry.sum, entry.count = nil, nil
    residue_total = residue_total + entry.mean
    result[position] = entry
  end
  result.reported = atom_values.reported
  result.mean = residue_total / #result
  return result
end

local function series_index(system, name, index)
  if type(index) ~= "number" or index ~= math.floor(index) or
     index < 1 or index > system:n_atoms() then
    error(string.format("chem.analysis: %s atom index %s is out of range",
      name, tostring(index)), 3)
  end
end

local function series_frames(system, name)
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: " .. name .. " needs at least one frame", 3)
  end
  return n_frames
end

-- Per-frame distance between atoms i and j (Angstrom), with `mean` and
-- `atoms` fields.  opts.minimum_image wraps through the frame box (falling
-- back to topology.unit_cell) when present.
function A.distance_series(system, i, j, opts)
  opts = opts or {}
  if type(opts) ~= "table" then
    error("chem.analysis: distance_series options must be a table", 3)
  end
  local n_frames = series_frames(system, "distance_series")
  series_index(system, "distance_series", i)
  series_index(system, "distance_series", j)
  local values = {}
  local total = 0
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local value
    if opts.minimum_image then
      local box = system.boxes[frame_index] or system.topology.unit_cell
      value = A.minimum_image_distance(coords[i], coords[j], box)
    else
      value = Measure.distance(coords[i], coords[j])
    end
    values[frame_index] = value
    total = total + value
  end
  values.mean = total / n_frames
  values.atoms = { i, j }
  return values
end

-- Per-frame angle i-j-k in radians, with `mean` and `atoms` fields.
function A.angle_series(system, i, j, k)
  local n_frames = series_frames(system, "angle_series")
  series_index(system, "angle_series", i)
  series_index(system, "angle_series", j)
  series_index(system, "angle_series", k)
  local values = {}
  local total = 0
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local value = Measure.angle(coords[i], coords[j], coords[k])
    values[frame_index] = value
    total = total + value
  end
  values.mean = total / n_frames
  values.atoms = { i, j, k }
  return values
end

-- Per-frame IUPAC dihedral i-j-k-l in radians, with `mean` and `atoms`.
function A.dihedral_series(system, i, j, k, l)
  local n_frames = series_frames(system, "dihedral_series")
  series_index(system, "dihedral_series", i)
  series_index(system, "dihedral_series", j)
  series_index(system, "dihedral_series", k)
  series_index(system, "dihedral_series", l)
  local values = {}
  local total = 0
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local value = Measure.dihedral(coords[i], coords[j], coords[k], coords[l])
    values[frame_index] = value
    total = total + value
  end
  values.mean = total / n_frames
  values.atoms = { i, j, k, l }
  return values
end

-- Distance matrix between two selections in one frame.  opts.minimum_image
-- wraps orthorhombic distances through system.boxes[frame] or the topology
-- unit cell.
function A.distance_matrix(system, frame, selection1, selection2, opts)
  opts = opts or {}
  if type(opts) ~= "table" then
    error("chem.analysis: distance_matrix options must be a table", 3)
  end
  local frame_index = frame or 1
  local first = selection(system, selection1)
  local second = selection(system, selection2)
  local coords = system:frame(frame_index)
  local box = system.boxes[frame_index] or system.topology.unit_cell
  local matrix = {}
  for i, atom_i in ipairs(first) do
    matrix[i] = {}
    for j, atom_j in ipairs(second) do
      if opts.minimum_image then
        matrix[i][j] = A.minimum_image_distance(coords[atom_i], coords[atom_j],
          box)
      else
        matrix[i][j] = Measure.distance(coords[atom_i], coords[atom_j])
      end
    end
  end
  return matrix
end

-- Atom pairs closer than `cutoff` in at least one frame.
--
--   opts.selection1 / opts.selection2  atom groups (default all)
--   opts.exclude_self                  skip i == j (default true)
--   opts.minimum_image                 wrap orthorhombic distances
--
-- Returns an array of {i, j, min, max, frames} where `frames` counts the
-- frames in which the pair was in contact.  Each pair appears once.
function A.contact_pairs(system, cutoff, opts)
  opts = opts or {}
  if type(opts) ~= "table" then
    error("chem.analysis: contact_pairs options must be a table", 3)
  end
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff < 0 then
    error("chem.analysis: contact_pairs cutoff must be a non-negative number", 3)
  end
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  local pairs, order = {}, {}

  for frame_index = 1, system:n_frames() do
    local coords = system:frame(frame_index)
    local box = system.boxes[frame_index] or system.topology.unit_cell
    local seen = {}
    for _, i in ipairs(first) do
      for _, j in ipairs(second) do
        if not (opts.exclude_self ~= false and i == j) then
          local a, b = coords[i], coords[j]
          local distance
          if opts.minimum_image then
            distance = A.minimum_image_distance(a, b, box)
          else
            local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
            distance = math.sqrt(dx * dx + dy * dy + dz * dz)
          end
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

  return order
end

-- Number of unique contacting atom pairs per frame.
--
--   opts.selection1 / opts.selection2  atom groups (default all)
--   opts.exclude_self                  skip i == j (default true)
--   opts.minimum_image                 wrap orthorhombic distances
--
-- Returns an array of per-frame counts with `mean`, `frames`, `cutoff`,
-- `first`, `second`, `exclude_self` and `minimum_image` metadata.
function A.contact_series(system, cutoff, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: contact_series options must be a table", 3)
  end
  opts = opts or {}
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff < 0 then
    error("chem.analysis: contact_series cutoff must be a non-negative number",
      3)
  end
  if opts.exclude_self ~= nil and type(opts.exclude_self) ~= "boolean" then
    error("chem.analysis: contact_series exclude_self must be a boolean", 3)
  end
  if opts.minimum_image ~= nil and type(opts.minimum_image) ~= "boolean" then
    error("chem.analysis: contact_series minimum_image must be a boolean", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: contact_series needs at least one frame", 3)
  end
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  if #first == 0 or #second == 0 then
    error("chem.analysis: contact_series selection is empty", 3)
  end
  local exclude_self = opts.exclude_self ~= false
  local values, total = {}, 0
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local box = system.boxes[frame_index] or system.topology.unit_cell
    local seen, count = {}, 0
    for _, i in ipairs(first) do
      local a = coords[i]
      for _, j in ipairs(second) do
        if not (exclude_self and i == j) then
          local b = coords[j]
          local distance
          if opts.minimum_image then
            distance = A.minimum_image_distance(a, b, box)
          else
            local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
            distance = math.sqrt(dx * dx + dy * dy + dz * dz)
          end
          if distance <= cutoff then
            local low, high = i, j
            if low > high then low, high = high, low end
            local key = low .. ":" .. high
            if not seen[key] then
              seen[key] = true
              count = count + 1
            end
          end
        end
      end
    end
    values[frame_index] = count
    total = total + count
  end
  values.mean = total / n_frames
  values.frames = n_frames
  values.cutoff = cutoff
  values.first = first
  values.second = second
  values.exclude_self = exclude_self
  values.minimum_image = opts.minimum_image == true
  return values
end

-- Pairwise contact occupancy matrix across frames.
--
--   opts.selection1 / opts.selection2  atom groups (default all)
--   opts.exclude_self                  skip i == j (default true)
--   opts.minimum_image                 wrap orthorhombic distances
--
-- Returns a rows x columns matrix of fractions of frames in which each pair
-- is within `cutoff` Angstrom, with `first`, `second`, `frames`, `cutoff`,
-- `exclude_self` and `minimum_image` metadata fields.
function A.contact_map(system, cutoff, opts)
  opts = opts or {}
  if type(opts) ~= "table" then
    error("chem.analysis: contact_map options must be a table", 3)
  end
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff < 0 then
    error("chem.analysis: contact_map cutoff must be a non-negative number", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: contact_map needs at least one frame", 3)
  end
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  if #first == 0 or #second == 0 then
    error("chem.analysis: contact_map selection is empty", 3)
  end
  local exclude_self = opts.exclude_self ~= false
  local matrix = {}
  for i = 1, #first do
    matrix[i] = {}
    for j = 1, #second do matrix[i][j] = 0 end
  end
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local box = system.boxes[frame_index] or system.topology.unit_cell
    for i, atom_i in ipairs(first) do
      local a = coords[atom_i]
      for j, atom_j in ipairs(second) do
        if not (exclude_self and atom_i == atom_j) then
          local b = coords[atom_j]
          local distance
          if opts.minimum_image then
            distance = A.minimum_image_distance(a, b, box)
          else
            local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
            distance = math.sqrt(dx * dx + dy * dy + dz * dz)
          end
          if distance <= cutoff then
            matrix[i][j] = matrix[i][j] + 1
          end
        end
      end
    end
  end
  for i = 1, #first do
    for j = 1, #second do matrix[i][j] = matrix[i][j] / n_frames end
  end
  matrix.first = first
  matrix.second = second
  matrix.frames = n_frames
  matrix.cutoff = cutoff
  matrix.exclude_self = exclude_self
  matrix.minimum_image = opts.minimum_image == true
  return matrix
end

-- Residue-level contact occupancy matrix across frames.
--
--   opts.selection1 / opts.selection2  atom groups (default all)
--   opts.exclude_self                  skip residue i == j (default true)
--   opts.minimum_image                 wrap orthorhombic distances
--
-- Returns a rows x columns matrix of fractions of frames in which any atom
-- pair between two residues is within `cutoff` Angstrom, with `residues1`,
-- `residues2`, `frames`, `cutoff`, `exclude_self` and `minimum_image` fields.
function A.residue_contact_map(system, cutoff, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: residue_contact_map options must be a table", 3)
  end
  opts = opts or {}
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff < 0 then
    error("chem.analysis: residue_contact_map cutoff must be a non-negative number",
      3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: residue_contact_map needs at least one frame", 3)
  end
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  if #first == 0 or #second == 0 then
    error("chem.analysis: residue_contact_map selection is empty", 3)
  end
  local function groups(indices)
    local map, list = {}, {}
    for _, atom_index in ipairs(indices) do
      local atom = system.topology:atom(atom_index)
      local residue_index = atom.residue_index
      local group = map[residue_index]
      if not group then
        group = {
          index = residue_index,
          name = atom.residue_name or "UNK",
          chain = atom.chain or "",
          atoms = {},
        }
        map[residue_index] = group
        list[#list + 1] = group
      end
      group.atoms[#group.atoms + 1] = atom_index
    end
    table.sort(list, function(a, b) return a.index < b.index end)
    return list
  end
  local rows, cols = groups(first), groups(second)
  local exclude_self = opts.exclude_self ~= false
  local matrix = {}
  for i = 1, #rows do
    matrix[i] = {}
    for j = 1, #cols do matrix[i][j] = 0 end
  end
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local box = system.boxes[frame_index] or system.topology.unit_cell
    for i, row in ipairs(rows) do
      for j, col in ipairs(cols) do
        if not (exclude_self and row.index == col.index) then
          local contact = false
          for _, atom_i in ipairs(row.atoms) do
            local a = coords[atom_i]
            for _, atom_j in ipairs(col.atoms) do
              local b = coords[atom_j]
              local distance
              if opts.minimum_image then
                distance = A.minimum_image_distance(a, b, box)
              else
                local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
                distance = math.sqrt(dx * dx + dy * dy + dz * dz)
              end
              if distance <= cutoff then
                contact = true
                break
              end
            end
            if contact then break end
          end
          if contact then matrix[i][j] = matrix[i][j] + 1 end
        end
      end
    end
  end
  for i = 1, #rows do
    for j = 1, #cols do matrix[i][j] = matrix[i][j] / n_frames end
  end
  matrix.residues1 = rows
  matrix.residues2 = cols
  matrix.frames = n_frames
  matrix.cutoff = cutoff
  matrix.exclude_self = exclude_self
  matrix.minimum_image = opts.minimum_image == true
  return matrix
end

-- Pairwise distance histogram over every frame.
--
--   opts.selection1 / opts.selection2  atom groups (default all)
--   opts.cutoff                       upper distance bound (default 10 A)
--   opts.bins                         positive integer bin count (default 20)
--   opts.exclude_self                 skip i == j (default true)
--   opts.minimum_image                wrap orthorhombic distances
--
-- Returns an array of `bins` counts plus `edges`, `frames`, `cutoff`, `bins`,
-- `first`, `second`, `exclude_self`, `minimum_image` and `pairs` metadata.
function A.distance_histogram(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: distance_histogram options must be a table", 3)
  end
  opts = opts or {}
  local cutoff = opts.cutoff or 10
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff <= 0 then
    error("chem.analysis: distance_histogram cutoff must be positive", 3)
  end
  local bins = opts.bins or 20
  if type(bins) ~= "number" or bins ~= math.floor(bins) or bins < 1 then
    error("chem.analysis: distance_histogram bins must be a positive integer",
      3)
  end
  if opts.minimum_image ~= nil and type(opts.minimum_image) ~= "boolean" then
    error("chem.analysis: distance_histogram minimum_image must be a boolean",
      3)
  end
  if opts.normalize ~= nil and type(opts.normalize) ~= "boolean" then
    error("chem.analysis: distance_histogram normalize must be a boolean", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: distance_histogram needs at least one frame", 3)
  end
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  if #first == 0 or #second == 0 then
    error("chem.analysis: distance_histogram selection is empty", 3)
  end
  local exclude_self = opts.exclude_self ~= false
  local width = cutoff / bins
  local counts = {}
  for bin = 1, bins do counts[bin] = 0 end
  local pairs_count = 0
  for frame_index = 1, n_frames do
    local coords = system:frame(frame_index)
    local box = system.boxes[frame_index] or system.topology.unit_cell
    for _, i in ipairs(first) do
      local a = coords[i]
      for _, j in ipairs(second) do
        if not (exclude_self and i == j) then
          local distance
          if opts.minimum_image then
            distance = A.minimum_image_distance(a, coords[j], box)
          else
            local b = coords[j]
            local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
            distance = math.sqrt(dx * dx + dy * dy + dz * dz)
          end
          if distance <= cutoff then
            local bin = math.floor(distance / width) + 1
            if bin < 1 then bin = 1 elseif bin > bins then bin = bins end
            counts[bin] = counts[bin] + 1
            pairs_count = pairs_count + 1
          end
        end
      end
    end
  end
  counts.frames = n_frames
  counts.cutoff = cutoff
  counts.bins = bins
  counts.first = first
  counts.second = second
  counts.exclude_self = exclude_self
  counts.minimum_image = opts.minimum_image == true
  counts.pairs = pairs_count
  counts.edges = {}
  for edge = 0, bins do counts.edges[edge + 1] = edge * width end
  counts.normalize = opts.normalize == true
  if counts.normalize then
    counts.probability = {}
    counts.density = {}
    for bin = 1, bins do
      local count = counts[bin]
      counts.probability[bin] =
        pairs_count > 0 and count / pairs_count or 0
      counts.density[bin] =
        pairs_count > 0 and count / (pairs_count * width) or 0
    end
  end
  return counts
end

-- Minimum atom-pair distance between residues in one frame.
--
--   opts.frame          frame used (default 1)
--   opts.selection1/2   atom groups (default all)
--   opts.minimum_image  wrap orthorhombic distances
--
-- Returns a residues1 x residues2 matrix in Angstrom with `residues1`,
-- `residues2`, `frame` and `minimum_image` metadata.
function A.residue_distance_matrix(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: residue_distance_matrix options must be a table", 3)
  end
  opts = opts or {}
  if opts.minimum_image ~= nil and type(opts.minimum_image) ~= "boolean" then
    error("chem.analysis: residue_distance_matrix minimum_image must be a boolean",
      3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: residue_distance_matrix needs at least one frame", 3)
  end
  local frame_index = opts.frame or 1
  if type(frame_index) ~= "number" or
     frame_index ~= math.floor(frame_index) or
     frame_index < 1 or frame_index > n_frames then
    error(string.format(
      "chem.analysis: residue_distance_matrix frame %s is out of range",
      tostring(frame_index)), 3)
  end
  local first = selection(system, opts.selection1)
  local second = selection(system, opts.selection2)
  if #first == 0 or #second == 0 then
    error("chem.analysis: residue_distance_matrix selection is empty", 3)
  end
  local function groups(indices)
    local map, list = {}, {}
    for _, atom_index in ipairs(indices) do
      local atom = system.topology:atom(atom_index)
      local residue_index = atom.residue_index
      local group = map[residue_index]
      if not group then
        group = {
          index = residue_index,
          name = atom.residue_name or "UNK",
          chain = atom.chain or "",
          atoms = {},
        }
        map[residue_index] = group
        list[#list + 1] = group
      end
      group.atoms[#group.atoms + 1] = atom_index
    end
    table.sort(list, function(a, b) return a.index < b.index end)
    return list
  end
  local rows, cols = groups(first), groups(second)
  local matrix = {}
  for i = 1, #rows do
    matrix[i] = {}
    for j = 1, #cols do matrix[i][j] = math.huge end
  end
  local coords = system:frame(frame_index)
  local box = system.boxes[frame_index] or system.topology.unit_cell
  for i, row in ipairs(rows) do
    for j, col in ipairs(cols) do
      local best = math.huge
      for _, atom_i in ipairs(row.atoms) do
        local a = coords[atom_i]
        for _, atom_j in ipairs(col.atoms) do
          local b = coords[atom_j]
          local distance
          if opts.minimum_image then
            distance = A.minimum_image_distance(a, b, box)
          else
            local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
            distance = math.sqrt(dx * dx + dy * dy + dz * dz)
          end
          if distance < best then best = distance end
        end
      end
      matrix[i][j] = best
    end
  end
  matrix.residues1 = rows
  matrix.residues2 = cols
  matrix.frame = frame_index
  matrix.minimum_image = opts.minimum_image == true
  return matrix
end

-- Explicit-hydrogen hydrogen-bond geometry in one frame.
--
--   opts.frame              frame used (default 1)
--   opts.cutoff             H...acceptor distance cutoff in Angstrom (default 2.5)
--   opts.min_angle_degrees  minimum D-H...A angle in degrees (default 120)
--   opts.selection          donor parent and acceptor atom filter
--
-- Donors are N/O/S atoms with an explicit H atom bonded in the topology;
-- acceptors are N/O/F/S atoms.  Covalently bonded donor/acceptor and
-- hydrogen/acceptor pairs are excluded.  Returns entries {donor, hydrogen,
-- acceptor, distance, angle} with angle in radians, plus `frame`, `cutoff`
-- and `min_angle_degrees` metadata.
function A.hbond_pairs(system, opts)
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: hbond_pairs needs at least one frame", 3)
  end
  local frame_index = opts.frame or 1
  if type(frame_index) ~= "number" or
     frame_index ~= math.floor(frame_index) or
     frame_index < 1 or frame_index > n_frames then
    error(string.format("chem.analysis: hbond_pairs frame %s is out of range",
      tostring(frame_index)), 3)
  end
  local cutoff = opts.cutoff or 2.5
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff <= 0 then
    error("chem.analysis: hbond_pairs cutoff must be positive", 3)
  end
  local min_angle_degrees = opts.min_angle_degrees or 120
  if type(min_angle_degrees) ~= "number" or
     min_angle_degrees ~= min_angle_degrees or
     min_angle_degrees < 0 or min_angle_degrees > 180 then
    error("chem.analysis: hbond_pairs min_angle_degrees must be between 0 and 180", 3)
  end
  local min_angle = min_angle_degrees * math.pi / 180
  local allowed
  if opts.selection ~= nil then
    local selected = system:select(opts.selection)
    if #selected == 0 then
      error("chem.analysis: hbond_pairs selection is empty", 3)
    end
    allowed = {}
    for _, index in ipairs(selected) do allowed[index] = true end
  end
  local atoms = system.topology.atoms
  local donor_elements = { N = true, O = true, S = true }
  local acceptor_elements = { N = true, O = true, F = true, S = true }
  local donors, acceptors = {}, {}
  for index, atom in ipairs(atoms) do
    if atom.symbol == "H" then
      for _, bond in ipairs(system.topology:bonds_of(index)) do
        local other = bond.i == index and bond.j or bond.i
        local parent = atoms[other]
        if parent and donor_elements[parent.symbol] and
           (not allowed or allowed[other]) then
          donors[#donors + 1] = { donor = other, hydrogen = index }
        end
      end
    elseif acceptor_elements[atom.symbol] and
           (not allowed or allowed[index]) then
      acceptors[#acceptors + 1] = index
    end
  end

  local coords = system:frame(frame_index)
  local pairs_found = {}
  for _, donor in ipairs(donors) do
    for _, acceptor in ipairs(acceptors) do
      if acceptor ~= donor.donor and acceptor ~= donor.hydrogen and
         not system.topology:is_bonded(donor.donor, acceptor) and
         not system.topology:is_bonded(donor.hydrogen, acceptor) then
        local distance = Measure.distance(coords[donor.hydrogen],
          coords[acceptor])
        if distance <= cutoff then
          local angle = Measure.angle(coords[donor.donor],
            coords[donor.hydrogen], coords[acceptor])
          if angle >= min_angle then
            pairs_found[#pairs_found + 1] = {
              donor = donor.donor,
              hydrogen = donor.hydrogen,
              acceptor = acceptor,
              distance = distance,
              angle = angle,
            }
          end
        end
      end
    end
  end
  pairs_found.frame = frame_index
  pairs_found.cutoff = cutoff
  pairs_found.min_angle_degrees = min_angle_degrees
  return pairs_found
end

-- Hydrogen-bond occupancy across every frame of a trajectory.
--
-- Geometry options are forwarded to hbond_pairs (opts.frame is ignored).
-- Returns entries { donor, hydrogen, acceptor, frames, frequency,
-- first_frame, min_distance, max_distance, min_angle, max_angle } ordered
-- by first appearance, plus `frames`, `cutoff` and `min_angle_degrees`.
function A.hbond_occupancy(system, opts)
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: hbond_occupancy needs at least one frame", 3)
  end
  local frame_opts = {}
  for key, value in pairs(opts) do
    if key ~= "frame" then frame_opts[key] = value end
  end
  local entries, order = {}, {}
  local distance_sums, angle_sums = {}, {}
  for frame_index = 1, n_frames do
    frame_opts.frame = frame_index
    local found = A.hbond_pairs(system, frame_opts)
    for _, item in ipairs(found) do
      local key = item.donor .. ":" .. item.hydrogen .. ":" .. item.acceptor
      local entry = entries[key]
      if not entry then
        entry = {
          donor = item.donor,
          hydrogen = item.hydrogen,
          acceptor = item.acceptor,
          frames = 0,
          frequency = 0,
          first_frame = frame_index,
          min_distance = item.distance,
          max_distance = item.distance,
          min_angle = item.angle,
          max_angle = item.angle,
        }
        entries[key] = entry
        order[#order + 1] = entry
        distance_sums[key] = 0
        angle_sums[key] = 0
      end
      entry.frames = entry.frames + 1
      distance_sums[key] = distance_sums[key] + item.distance
      angle_sums[key] = angle_sums[key] + item.angle
      if item.distance < entry.min_distance then
        entry.min_distance = item.distance
      end
      if item.distance > entry.max_distance then
        entry.max_distance = item.distance
      end
      if item.angle < entry.min_angle then entry.min_angle = item.angle end
      if item.angle > entry.max_angle then entry.max_angle = item.angle end
    end
  end
  for _, entry in ipairs(order) do
    local key = entry.donor .. ":" .. entry.hydrogen .. ":" .. entry.acceptor
    entry.frequency = entry.frames / n_frames
    entry.mean_distance = distance_sums[key] / entry.frames
    entry.mean_angle = angle_sums[key] / entry.frames
  end
  order.frames = n_frames
  order.cutoff = opts.cutoff or 2.5
  order.min_angle_degrees = opts.min_angle_degrees or 120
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

local function resolve_fit_indices(system, opts, reported, name)
  if opts.fit_indices == nil then return reported end
  if type(opts.fit_indices) ~= "table" then
    error("chem.analysis: " .. name .. " fit_indices must be a list", 3)
  end
  if #opts.fit_indices == 0 then
    error("chem.analysis: " .. name .. " fit_indices is empty", 3)
  end
  local fit = {}
  for _, index in ipairs(opts.fit_indices) do
    if type(index) ~= "number" or index ~= math.floor(index) or
       index < 1 or index > system:n_atoms() then
      error(string.format(
        "chem.analysis: %s fit atom index %s is out of range",
        name, tostring(index)), 3)
    end
    fit[#fit + 1] = index
  end
  return fit
end

local function pairwise_rmsd(system, reported, align, fit)
  local n_frames = system:n_frames()
  local frames = {}
  for index = 1, n_frames do frames[index] = system:frame(index) end
  local matrix = {}
  for i = 1, n_frames do
    matrix[i] = {}
    matrix[i][i] = 0
  end
  for i = 1, n_frames - 1 do
    for j = i + 1, n_frames do
      local distance
      if align then
        if fit then
          local mobile, reference = frames[j], frames[i]
          local moved = Measure.transform(mobile,
            Measure.superpose(mobile, reference, fit))
          distance = Measure.rmsd(moved, reference, reported)
        else
          distance = Measure.superpose(frames[j], frames[i], reported).rmsd
        end
      else
        distance = Measure.rmsd(frames[i], frames[j], reported)
      end
      matrix[i][j] = distance
      matrix[j][i] = distance
    end
  end
  return matrix
end

-- Pairwise frame RMSD matrix.
--
--   opts.selection    atoms reported for the RMSD (default all)
--   opts.fit_indices  separate atoms used to superpose each pair (default
--                     reported)
--   opts.align        superpose each pair before RMSD (default true);
--                     alignment needs at least three fit atoms when there
--                     is more than one frame
--
-- Returns an n_frames x n_frames symmetric matrix with `reported`,
-- `fit_indices` and `align` fields; diagonal entries are 0.
function A.rmsd_matrix(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: rmsd_matrix options must be a table", 3)
  end
  opts = opts or {}
  if opts.align ~= nil and type(opts.align) ~= "boolean" then
    error("chem.analysis: rmsd_matrix align must be a boolean", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: rmsd_matrix needs at least one frame", 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: rmsd_matrix selection is empty", 3)
  end
  local fit = resolve_fit_indices(system, opts, reported, "rmsd_matrix")
  local align = opts.align ~= false
  if align and n_frames > 1 and #fit < 3 then
    local role = opts.fit_indices and "fit" or "selected"
    error("chem.analysis: rmsd_matrix alignment needs at least three " ..
      role .. " atoms", 3)
  end
  local matrix = pairwise_rmsd(system, reported, align,
    opts.fit_indices and fit or nil)
  matrix.reported = reported
  matrix.fit_indices = fit
  matrix.align = align
  return matrix
end

-- Per-frame RMSD against a reference frame.
--
--   opts.reference    reference frame (default 1)
--   opts.selection    atoms reported for the RMSD (default all)
--   opts.fit_indices  atoms used for superposition (default reported)
--   opts.align        superpose each frame onto the reference (default true);
--                     alignment needs at least three fit atoms when there
--                     is more than one frame
--
-- Returns an array of RMSD values (reference frame is 0) with `mean`,
-- `reference`, `reported`, `fit_indices` and `align` fields.
function A.rmsd_series(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: rmsd_series options must be a table", 3)
  end
  opts = opts or {}
  if opts.align ~= nil and type(opts.align) ~= "boolean" then
    error("chem.analysis: rmsd_series align must be a boolean", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: rmsd_series needs at least one frame", 3)
  end
  local reference_index = opts.reference or 1
  if type(reference_index) ~= "number" or
     reference_index ~= math.floor(reference_index) or
     reference_index < 1 or reference_index > n_frames then
    error(string.format(
      "chem.analysis: rmsd_series reference frame %s is out of range",
      tostring(reference_index)), 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: rmsd_series selection is empty", 3)
  end
  local fit = resolve_fit_indices(system, opts, reported, "rmsd_series")
  local align = opts.align ~= false
  if align and n_frames > 1 and #fit < 3 then
    local role = opts.fit_indices and "fit" or "selected"
    error("chem.analysis: rmsd_series alignment needs at least three " ..
      role .. " atoms", 3)
  end
  local reference = system:frame(reference_index)
  local values = {}
  local total = 0
  for frame_index = 1, n_frames do
    local value
    if frame_index == reference_index then
      value = 0
    elseif align then
      local frame = system:frame(frame_index)
      local fitted = Measure.transform(frame,
        Measure.superpose(frame, reference, fit))
      value = Measure.rmsd(fitted, reference, reported)
    else
      value = Measure.rmsd(system:frame(frame_index), reference, reported)
    end
    values[frame_index] = value
    total = total + value
  end
  values.mean = total / n_frames
  values.reference = reference_index
  values.reported = reported
  values.fit_indices = fit
  values.align = align
  return values
end

-- Per-residue RMSD against a reference frame after global superposition.
-- Returns { index, name, atoms, values, mean, max } entries ordered by
-- residue index, plus frames, reference, reported, fit_indices and align.
function A.rmsd_by_residue(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: rmsd_by_residue options must be a table", 3)
  end
  opts = opts or {}
  if opts.align ~= nil and type(opts.align) ~= "boolean" then
    error("chem.analysis: rmsd_by_residue align must be a boolean", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: rmsd_by_residue needs at least one frame", 3)
  end
  local reference_index = opts.reference or 1
  if type(reference_index) ~= "number" or
     reference_index ~= math.floor(reference_index) or
     reference_index < 1 or reference_index > n_frames then
    error(string.format(
      "chem.analysis: rmsd_by_residue reference frame %s is out of range",
      tostring(reference_index)), 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: rmsd_by_residue selection is empty", 3)
  end
  local fit = resolve_fit_indices(system, opts, reported, "rmsd_by_residue")
  local align = opts.align ~= false
  if align and n_frames > 1 and #fit < 3 then
    local role = opts.fit_indices and "fit" or "selected"
    error("chem.analysis: rmsd_by_residue alignment needs at least three " ..
      role .. " atoms", 3)
  end
  local reference = system:frame(reference_index)
  local groups, order = {}, {}
  for _, atom_index in ipairs(reported) do
    local atom = system.topology:atom(atom_index)
    local residue_index = atom.residue_index
    local group = groups[residue_index]
    if not group then
      group = {
        index = residue_index,
        name = atom.residue_name or "UNK",
        atoms = {},
        values = {},
        max = 0,
      }
      groups[residue_index] = group
      order[#order + 1] = residue_index
    end
    group.atoms[#group.atoms + 1] = atom_index
  end
  table.sort(order)
  local result = {}
  for position, residue_index in ipairs(order) do
    local group = groups[residue_index]
    local total = 0
    for frame_index = 1, n_frames do
      local value
      if frame_index == reference_index then
        value = 0
      else
        local frame = system:frame(frame_index)
        if align then
          local fitted = Measure.transform(frame,
            Measure.superpose(frame, reference, fit))
          value = Measure.rmsd(fitted, reference, group.atoms)
        else
          value = Measure.rmsd(frame, reference, group.atoms)
        end
      end
      group.values[frame_index] = value
      total = total + value
      if value > group.max then group.max = value end
    end
    group.mean = total / n_frames
    result[position] = group
  end
  result.frames = n_frames
  result.reference = reference_index
  result.reported = reported
  result.fit_indices = fit
  result.align = align
  return result
end

-- Per-frame radius of gyration for a selection.
--
--   opts.selection      atoms included (default all)
--   opts.mass_weighted  use topology atom masses (default true); false uses
--                       unit masses
--
-- Returns an array of Rg values in Angstrom with `mean`, `reported` and
-- `mass_weighted` fields.
function A.radius_of_gyration(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: radius_of_gyration options must be a table", 3)
  end
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: radius_of_gyration needs at least one frame", 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: radius_of_gyration selection is empty", 3)
  end
  if opts.mass_weighted ~= nil and type(opts.mass_weighted) ~= "boolean" then
    error("chem.analysis: radius_of_gyration mass_weighted must be a boolean", 3)
  end
  local mass_weighted = opts.mass_weighted ~= false
  local masses = {}
  for index, atom in ipairs(system.topology.atoms) do
    masses[index] = mass_weighted and (atom.mass or 1) or 1
  end
  local values = {}
  local total = 0
  for frame_index = 1, n_frames do
    local value = Measure.radius_of_gyration(system:frame(frame_index),
      masses, reported)
    values[frame_index] = value
    total = total + value
  end
  values.mean = total / n_frames
  values.reported = reported
  values.mass_weighted = mass_weighted
  return values
end

-- Per-residue radius of gyration across frames.
--
-- Returns { index, name, atoms, values, mean, max } entries ordered by
-- residue index, plus frames, reported and mass_weighted metadata.
function A.radius_of_gyration_by_residue(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: radius_of_gyration_by_residue options must be a table",
      3)
  end
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: radius_of_gyration_by_residue needs at least one frame",
      3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: radius_of_gyration_by_residue selection is empty", 3)
  end
  if opts.mass_weighted ~= nil and type(opts.mass_weighted) ~= "boolean" then
    error(
      "chem.analysis: radius_of_gyration_by_residue mass_weighted must be a boolean",
      3)
  end
  local mass_weighted = opts.mass_weighted ~= false
  local masses = {}
  for index, atom in ipairs(system.topology.atoms) do
    masses[index] = mass_weighted and (atom.mass or 1) or 1
  end
  local entries, order = {}, {}
  for _, atom_index in ipairs(reported) do
    local atom = system.topology:atom(atom_index)
    local residue_index = atom.residue_index
    local entry = entries[residue_index]
    if not entry then
      entry = {
        index = residue_index,
        name = atom.residue_name or "UNK",
        atoms = {},
        values = {},
        max = 0,
      }
      entries[residue_index] = entry
      order[#order + 1] = residue_index
    end
    entry.atoms[#entry.atoms + 1] = atom_index
  end
  table.sort(order)
  local result = {}
  for position, residue_index in ipairs(order) do
    local entry = entries[residue_index]
    local total = 0
    for frame_index = 1, n_frames do
      local value = Measure.radius_of_gyration(system:frame(frame_index),
        masses, entry.atoms)
      entry.values[frame_index] = value
      total = total + value
      if value > entry.max then entry.max = value end
    end
    entry.mean = total / n_frames
    result[position] = entry
  end
  result.frames = n_frames
  result.reported = reported
  result.mass_weighted = mass_weighted
  return result
end

-- Principal component analysis of selected atoms over frames.
--
-- The covariance is diagonalised through the frame Gram matrix
-- D D^T/(F-1) (F <= 3*N normally), which keeps the eigensolve at F x F
-- instead of 3N x 3N.  opts.selection, opts.fit_indices (default reported),
-- opts.reference (default 1), opts.align (default true, Horn superposition
-- onto the reference) and opts.components (default 3) control the analysis.
--
-- Returns eigenvalues (variance in A^2, descending), flat 3*N eigenvectors,
-- projections[frame][component], flat mean coordinates, n_components,
-- reported, fit_indices, align and reference.
function A.pca(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: pca options must be a table", 3)
  end
  opts = opts or {}
  if opts.align ~= nil and type(opts.align) ~= "boolean" then
    error("chem.analysis: pca align must be a boolean", 3)
  end
  local n_frames = system:n_frames()
  if n_frames < 2 then
    error("chem.analysis: pca needs at least two frames", 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: pca selection is empty", 3)
  end
  local fit = resolve_fit_indices(system, opts, reported, "pca")
  local align = opts.align ~= false
  if align and #fit < 3 then
    local role = opts.fit_indices and "fit" or "selected"
    error("chem.analysis: pca alignment needs at least three " ..
      role .. " atoms", 3)
  end
  local reference_index = opts.reference or 1
  if type(reference_index) ~= "number" or
     reference_index ~= math.floor(reference_index) or
     reference_index < 1 or reference_index > n_frames then
    error(string.format("chem.analysis: pca reference frame %s is out of range",
      tostring(reference_index)), 3)
  end
  local requested = opts.components or 3
  if type(requested) ~= "number" or requested ~= math.floor(requested) or
     requested < 1 then
    error("chem.analysis: pca components must be a positive integer", 3)
  end
  local dim = #reported * 3
  local count = math.min(requested, n_frames - 1, dim)

  local reference_frame = system:frame(reference_index)
  local reference_points = {}
  for position, atom_index in ipairs(reported) do
    local point = reference_frame[atom_index]
    reference_points[position] = { point[1], point[2], point[3] }
  end
  local fit_reference_points = {}
  for position, atom_index in ipairs(fit) do
    local point = reference_frame[atom_index]
    fit_reference_points[position] = { point[1], point[2], point[3] }
  end
  local data = {}
  for frame_index = 1, n_frames do
    local frame = system:frame(frame_index)
    local points = {}
    for position, atom_index in ipairs(reported) do
      local point = frame[atom_index]
      points[position] = { point[1], point[2], point[3] }
    end
    if align and frame_index ~= reference_index then
      if opts.fit_indices ~= nil then
        local fit_points = {}
        for position, atom_index in ipairs(fit) do
          local point = frame[atom_index]
          fit_points[position] = { point[1], point[2], point[3] }
        end
        points = Measure.transform(points,
          Measure.superpose(fit_points, fit_reference_points))
      else
        points = Measure.transform(points,
          Measure.superpose(points, reference_points))
      end
    end
    local flat = {}
    for position = 1, #points do
      local point = points[position]
      flat[3 * position - 2] = point[1]
      flat[3 * position - 1] = point[2]
      flat[3 * position] = point[3]
    end
    data[frame_index] = flat
  end

  local mean = {}
  for coordinate = 1, dim do
    local sum = 0
    for frame_index = 1, n_frames do
      sum = sum + data[frame_index][coordinate]
    end
    mean[coordinate] = sum / n_frames
  end
  local displacement = {}
  for frame_index = 1, n_frames do
    local row = {}
    for coordinate = 1, dim do
      row[coordinate] = data[frame_index][coordinate] - mean[coordinate]
    end
    displacement[frame_index] = row
  end
  local gram = {}
  for i = 1, n_frames do gram[i] = {} end
  for i = 1, n_frames do
    for j = i, n_frames do
      local sum = 0
      for coordinate = 1, dim do
        sum = sum + displacement[i][coordinate] * displacement[j][coordinate]
      end
      local value = sum / (n_frames - 1)
      gram[i][j], gram[j][i] = value, value
    end
  end
  local values, vectors = Measure._jacobi(gram, 100)
  local order = {}
  for index = 1, n_frames do order[index] = index end
  table.sort(order, function(a, b)
    if values[a] ~= values[b] then return values[a] > values[b] end
    return a < b
  end)

  local total_variance = 0
  for index = 1, n_frames do
    total_variance = total_variance + gram[index][index]
  end
  local eigenvalues, eigenvectors = {}, {}
  local variance_ratio, cumulative_variance_ratio = {}, {}
  local projections = {}
  for frame_index = 1, n_frames do projections[frame_index] = {} end
  local cumulative = 0
  for component = 1, count do
    local column = order[component]
    local lambda = values[column]
    if lambda < 0 then lambda = 0 end
    eigenvalues[component] = lambda
    variance_ratio[component] = total_variance > 0 and
      lambda / total_variance or 0
    cumulative = cumulative + variance_ratio[component]
    cumulative_variance_ratio[component] = cumulative
    local eigenvector = {}
    if lambda > 1e-12 then
      local denominator = math.sqrt((n_frames - 1) * lambda)
      for coordinate = 1, dim do
        local sum = 0
        for frame_index = 1, n_frames do
          sum = sum + displacement[frame_index][coordinate] *
            vectors[frame_index][column]
        end
        eigenvector[coordinate] = sum / denominator
      end
    else
      for coordinate = 1, dim do eigenvector[coordinate] = 0 end
    end
    eigenvectors[component] = eigenvector
    for frame_index = 1, n_frames do
      local score = 0
      for coordinate = 1, dim do
        score = score + displacement[frame_index][coordinate] *
          eigenvector[coordinate]
      end
      projections[frame_index][component] = score
    end
  end

  local fit_reference = {}
  for position, point in ipairs(fit_reference_points) do
    fit_reference[3 * position - 2] = point[1]
    fit_reference[3 * position - 1] = point[2]
    fit_reference[3 * position] = point[3]
  end

  return {
    eigenvalues = eigenvalues,
    eigenvectors = eigenvectors,
    projections = projections,
    mean = mean,
    variance_ratio = variance_ratio,
    cumulative_variance_ratio = cumulative_variance_ratio,
    total_variance = total_variance,
    n_components = count,
    reported = reported,
    fit_indices = fit,
    fit_reference = fit_reference,
    align = align,
    reference = reference_index,
  }
end

local function validate_pca(pca, name)
  if type(pca) ~= "table" or type(pca.eigenvectors) ~= "table" or
     type(pca.mean) ~= "table" or type(pca.reported) ~= "table" then
    error("chem.analysis: " .. name .. " needs a PCA result", 3)
  end
  if #pca.eigenvectors == 0 then
    error("chem.analysis: " .. name .. " PCA result has no components", 3)
  end
end

-- Project frames onto a PCA basis, aligning to the stored fit reference when
-- the PCA was aligned.  Returns projections[frame][component] plus frames,
-- n_components, reported, fit_indices and align metadata.
function A.pca_project(system, pca, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: pca_project options must be a table", 3)
  end
  opts = opts or {}
  validate_pca(pca, "pca_project")
  local requested = opts.components or #pca.eigenvectors
  if type(requested) ~= "number" or requested ~= math.floor(requested) or
     requested < 1 then
    error("chem.analysis: pca_project components must be a positive integer", 3)
  end
  local count = math.min(requested, #pca.eigenvectors)
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: pca_project needs at least one frame", 3)
  end
  local n_atoms = system:n_atoms()
  for _, atom_index in ipairs(pca.reported) do
    if type(atom_index) ~= "number" or atom_index < 1 or
       atom_index > n_atoms then
      error(string.format(
        "chem.analysis: pca_project PC atom index %s is out of range",
        tostring(atom_index)), 3)
    end
  end
  local align = pca.align ~= false
  local fit_reference_points
  if align then
    if type(pca.fit_reference) ~= "table" or
       type(pca.fit_indices) ~= "table" then
      error("chem.analysis: pca_project needs fit_reference for alignment", 3)
    end
    fit_reference_points = {}
    for position, atom_index in ipairs(pca.fit_indices) do
      if type(atom_index) ~= "number" or atom_index < 1 or
         atom_index > n_atoms then
        error(string.format(
          "chem.analysis: pca_project fit atom index %s is out of range",
          tostring(atom_index)), 3)
      end
      local base = 3 * position - 3
      fit_reference_points[position] = {
        pca.fit_reference[base + 1],
        pca.fit_reference[base + 2],
        pca.fit_reference[base + 3],
      }
    end
  end
  local dim = #pca.mean
  local projections = {}
  for frame_index = 1, n_frames do
    local frame = system:frame(frame_index)
    local points = frame
    if align then
      local fit_points = {}
      for position, atom_index in ipairs(pca.fit_indices) do
        local point = frame[atom_index]
        fit_points[position] = { point[1], point[2], point[3] }
      end
      points = Measure.transform(frame,
        Measure.superpose(fit_points, fit_reference_points))
    end
    local displacement = {}
    for position, atom_index in ipairs(pca.reported) do
      local point = points[atom_index]
      local base = 3 * position - 3
      displacement[base + 1] = point[1] - pca.mean[base + 1]
      displacement[base + 2] = point[2] - pca.mean[base + 2]
      displacement[base + 3] = point[3] - pca.mean[base + 3]
    end
    local scores = {}
    for component = 1, count do
      local eigenvector = pca.eigenvectors[component]
      local score = 0
      for coordinate = 1, dim do
        score = score + displacement[coordinate] * eigenvector[coordinate]
      end
      scores[component] = score
    end
    projections[frame_index] = scores
  end
  projections.frames = n_frames
  projections.n_components = count
  projections.reported = pca.reported
  projections.fit_indices = pca.fit_indices
  projections.align = align
  return projections
end

-- Reconstruct reported atom coordinates from a PCA result and one frame's
-- projections (in the aligned basis).  Returns `{x, y, z}` points plus
-- `frame`, `components` and `reported` metadata.
function A.pca_reconstruct(pca, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: pca_reconstruct options must be a table", 3)
  end
  opts = opts or {}
  validate_pca(pca, "pca_reconstruct")
  if type(pca.projections) ~= "table" then
    error("chem.analysis: pca_reconstruct needs a PCA result", 3)
  end
  local frame_index = opts.frame or 1
  if type(frame_index) ~= "number" or
     frame_index ~= math.floor(frame_index) or
     frame_index < 1 or frame_index > #pca.projections then
    error(string.format(
      "chem.analysis: pca_reconstruct frame %s is out of range",
      tostring(frame_index)), 3)
  end
  local requested = opts.components or #pca.eigenvectors
  if type(requested) ~= "number" or requested ~= math.floor(requested) or
     requested < 1 then
    error("chem.analysis: pca_reconstruct components must be a positive integer",
      3)
  end
  local count = math.min(requested, #pca.eigenvectors)
  local dim = #pca.mean
  local flat = {}
  for coordinate = 1, dim do flat[coordinate] = pca.mean[coordinate] end
  for component = 1, count do
    local score = pca.projections[frame_index][component] or 0
    local eigenvector = pca.eigenvectors[component]
    for coordinate = 1, dim do
      flat[coordinate] = flat[coordinate] +
        score * eigenvector[coordinate]
    end
  end
  local points = {}
  for position = 1, #pca.reported do
    local base = 3 * position - 3
    points[position] = {
      flat[base + 1], flat[base + 2], flat[base + 3],
    }
  end
  points.frame = frame_index
  points.components = count
  points.reported = pca.reported
  return points
end

-- Pairwise frame RMSD and hierarchical clustering.
--
--   cutoff            merge clusters while the linkage distance <= cutoff
--   opts.selection    atoms reported for the RMSD (default all)
--   opts.fit_indices  separate atoms used to superpose pairs (default
--                     reported)
--   opts.align        superpose each pair before RMSD (default true);
--                     alignment needs at least three fit atoms when there
--                     is more than one frame
--   opts.linkage      "average" (UPGMA, default), "single" or "complete"
--
-- Returns { clusters, assignment, representatives, n_clusters, cutoff,
-- linkage, reported, fit_indices, rmsd, merges }.  `merges` records each
-- accepted merge as { left, right, distance, size } in merge order.
-- Clusters are sorted lists of
-- 1-based frame indices ordered by their first frame; `assignment[frame]` is
-- the 1-based cluster index and `representatives[cluster]` is the medoid
-- frame (lowest mean intra-cluster RMSD, ties broken by the lowest frame
-- index).
function A.cluster(system, cutoff, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: cluster options must be a table", 3)
  end
  opts = opts or {}
  if opts.align ~= nil and type(opts.align) ~= "boolean" then
    error("chem.analysis: cluster align must be a boolean", 3)
  end
  if type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff < 0 then
    error("chem.analysis: cluster cutoff must be a non-negative number", 3)
  end
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: cluster needs at least one frame", 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: cluster selection is empty", 3)
  end
  local fit = resolve_fit_indices(system, opts, reported, "cluster")
  local align = opts.align ~= false
  if align and n_frames > 1 and #fit < 3 then
    local role = opts.fit_indices and "fit" or "selected"
    error("chem.analysis: cluster alignment needs at least three " ..
      role .. " atoms", 3)
  end
  local linkage = opts.linkage or "average"
  if linkage ~= "average" and linkage ~= "single" and
     linkage ~= "complete" then
    error("chem.analysis: cluster linkage must be average, single or complete", 3)
  end

  local matrix = pairwise_rmsd(system, reported, align,
    opts.fit_indices and fit or nil)

  local active = {}
  for frame_index = 1, n_frames do active[frame_index] = { frame_index } end
  local merges = {}

  while #active > 1 do
    local best_i, best_j, best_distance
    for i = 1, #active - 1 do
      for j = i + 1, #active do
        local distance
        if linkage == "single" then
          distance = math.huge
          for _, a in ipairs(active[i]) do
            for _, b in ipairs(active[j]) do
              if matrix[a][b] < distance then distance = matrix[a][b] end
            end
          end
        elseif linkage == "complete" then
          distance = -math.huge
          for _, a in ipairs(active[i]) do
            for _, b in ipairs(active[j]) do
              if matrix[a][b] > distance then distance = matrix[a][b] end
            end
          end
        else
          local total, count = 0, 0
          for _, a in ipairs(active[i]) do
            for _, b in ipairs(active[j]) do
              total = total + matrix[a][b]
              count = count + 1
            end
          end
          distance = total / count
        end
        if not best_distance or distance < best_distance then
          best_i, best_j, best_distance = i, j, distance
        end
      end
    end
    if not best_distance or best_distance > cutoff then break end
    local target, source = active[best_i], active[best_j]
    local left, right = {}, {}
    for _, member in ipairs(target) do left[#left + 1] = member end
    for _, member in ipairs(source) do right[#right + 1] = member end
    merges[#merges + 1] = {
      left = left,
      right = right,
      distance = best_distance,
      size = #left + #right,
    }
    for _, member in ipairs(source) do target[#target + 1] = member end
    table.sort(target)
    table.remove(active, best_j)
  end

  table.sort(active, function(a, b) return a[1] < b[1] end)
  local assignment = {}
  local representatives = {}
  for cluster_index, members in ipairs(active) do
    for _, frame_index in ipairs(members) do
      assignment[frame_index] = cluster_index
    end
    local best_frame, best_score
    for _, candidate in ipairs(members) do
      local total = 0
      for _, other in ipairs(members) do
        if other ~= candidate then total = total + matrix[candidate][other] end
      end
      local score = #members > 1 and total / (#members - 1) or 0
      if not best_frame or score < best_score - 1e-12 or
         (math.abs(score - best_score) <= 1e-12 and candidate < best_frame) then
        best_frame, best_score = candidate, score
      end
    end
    representatives[cluster_index] = best_frame
  end
  return {
    clusters = active,
    assignment = assignment,
    representatives = representatives,
    n_clusters = #active,
    cutoff = cutoff,
    linkage = linkage,
    reported = reported,
    fit_indices = fit,
    rmsd = matrix,
    merges = merges,
  }
end

-- Silhouette score per frame from a cluster result; singleton and single-
-- cluster cases score 0.  Returns an array of values plus `mean`, `n_frames`
-- and `n_clusters` metadata.
function A.cluster_silhouette(result)
  if type(result) ~= "table" or type(result.clusters) ~= "table" or
     type(result.assignment) ~= "table" or type(result.rmsd) ~= "table" then
    error("chem.analysis: cluster_silhouette needs a cluster result", 3)
  end
  local n_frames = #result.assignment
  if n_frames == 0 then
    error("chem.analysis: cluster_silhouette needs at least one frame", 3)
  end
  local values, total = {}, 0
  for frame_index = 1, n_frames do
    local cluster_index = result.assignment[frame_index]
    local cluster = result.clusters[cluster_index]
    if not cluster then
      error("chem.analysis: cluster_silhouette result has invalid assignments",
        3)
    end
    local own_total, own_count = 0, 0
    for _, other in ipairs(cluster) do
      if other ~= frame_index then
        own_total = own_total + result.rmsd[frame_index][other]
        own_count = own_count + 1
      end
    end
    local a = own_count > 0 and own_total / own_count or 0
    local b = math.huge
    for other_index, other_cluster in ipairs(result.clusters) do
      if other_index ~= cluster_index then
        local sum = 0
        for _, other in ipairs(other_cluster) do
          sum = sum + result.rmsd[frame_index][other]
        end
        local average = #other_cluster > 0 and sum / #other_cluster or 0
        if average < b then b = average end
      end
    end
    local score = 0
    if own_count > 0 and b ~= math.huge then
      local denominator = math.max(a, b)
      if denominator > 0 then score = (b - a) / denominator end
    end
    values[frame_index] = score
    total = total + score
  end
  values.mean = total / n_frames
  values.n_frames = n_frames
  values.n_clusters = result.n_clusters or #result.clusters
  return values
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
  if type(opts) ~= "table" then
    error("chem.analysis: sasa options must be a table", 3)
  end
  local probe = opts.probe or 1.4
  if type(probe) ~= "number" or probe ~= probe or probe < 0 then
    error("chem.analysis: sasa probe must be non-negative", 3)
  end
  local count = opts.points or 92
  if type(count) ~= "number" or count ~= math.floor(count) or count < 1 then
    error("chem.analysis: sasa points must be a positive integer", 3)
  end
  local frame_index = opts.frame or 1
  local frame = system:frame(frame_index)
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: sasa selection is empty", 3)
  end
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
  areas.probe = probe
  areas.points = count
  areas.frame = frame_index
  return areas
end

-- Per-residue SASA summary from one frame.  Grouping uses residue_index of
-- the reported atoms; all atoms still occlude as in A.sasa.
-- Returns entries { index, name, atoms, total, mean, max } ordered by residue
-- index, plus total, reported, probe, points and frame metadata.
function A.sasa_by_residue(system, opts)
  opts = opts or {}
  local areas = A.sasa(system, opts)
  local entries, order = {}, {}
  for _, atom_index in ipairs(areas.reported) do
    local atom = system.topology:atom(atom_index)
    local residue_index = atom.residue_index
    local entry = entries[residue_index]
    if not entry then
      entry = {
        index = residue_index,
        name = atom.residue_name or "UNK",
        atoms = {},
        total = 0,
        max = 0,
      }
      entries[residue_index] = entry
      order[#order + 1] = residue_index
    end
    local value = areas[atom_index]
    entry.atoms[#entry.atoms + 1] = atom_index
    entry.total = entry.total + value
    if value > entry.max then entry.max = value end
  end
  table.sort(order)
  local result = {}
  for position, residue_index in ipairs(order) do
    local entry = entries[residue_index]
    entry.mean = entry.total / #entry.atoms
    result[position] = entry
  end
  result.total = areas.total
  result.reported = areas.reported
  result.probe = areas.probe
  result.points = areas.points
  result.frame = areas.frame
  return result
end

-- Per-frame total Shrake-Rupley SASA for the same probe/points/selection.
-- Returns an array of total areas in A^2 with `mean`, `reported`, `probe`
-- and `points` metadata.  With opts.per_atom = true, values.atoms[frame]
-- carries the reported atoms' areas (keyed by 1-based atom index) plus total.
function A.sasa_series(system, opts)
  opts = opts or {}
  if type(opts) ~= "table" then
    error("chem.analysis: sasa_series options must be a table", 3)
  end
  if opts.per_atom ~= nil and type(opts.per_atom) ~= "boolean" then
    error("chem.analysis: sasa_series per_atom must be a boolean", 3)
  end
  local per_atom = opts.per_atom == true
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.analysis: sasa_series needs at least one frame", 3)
  end
  local reported = selection(system, opts.selection)
  if #reported == 0 then
    error("chem.analysis: sasa_series selection is empty", 3)
  end
  local probe = opts.probe or 1.4
  if type(probe) ~= "number" or probe ~= probe or probe < 0 then
    error("chem.analysis: sasa_series probe must be non-negative", 3)
  end
  local count = opts.points or 92
  if type(count) ~= "number" or count ~= math.floor(count) or count < 1 then
    error("chem.analysis: sasa_series points must be a positive integer", 3)
  end
  local values = {}
  local atom_values
  if per_atom then atom_values = {} end
  local total = 0
  for frame_index = 1, n_frames do
    local areas = A.sasa(system, {
      frame = frame_index,
      probe = probe,
      points = count,
      selection = opts.selection,
    })
    values[frame_index] = areas.total
    if per_atom then
      local frame_values = {}
      for _, atom_index in ipairs(reported) do
        frame_values[atom_index] = areas[atom_index]
      end
      frame_values.total = areas.total
      atom_values[frame_index] = frame_values
    end
    total = total + areas.total
  end
  values.mean = total / n_frames
  values.reported = reported
  values.probe = probe
  values.points = count
  if per_atom then
    values.per_atom = true
    values.atoms = atom_values
  end
  return values
end

-- Per-residue SASA series: each entry carries `values[frame]` (residue total
-- area), `mean` and `max`, ordered by residue index.  Metadata includes
-- `frames`, `mean` (mean total area per frame), `reported`, `probe` and
-- `points`.
function A.sasa_series_by_residue(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.analysis: sasa_series_by_residue options must be a table", 3)
  end
  opts = opts or {}
  local series = A.sasa_series(system, {
    probe = opts.probe,
    points = opts.points,
    selection = opts.selection,
    per_atom = true,
  })
  local n_frames = system:n_frames()
  local entries, order = {}, {}
  for _, atom_index in ipairs(series.reported) do
    local atom = system.topology:atom(atom_index)
    local residue_index = atom.residue_index
    local entry = entries[residue_index]
    if not entry then
      entry = {
        index = residue_index,
        name = atom.residue_name or "UNK",
        atoms = {},
        values = {},
        max = 0,
      }
      entries[residue_index] = entry
      order[#order + 1] = residue_index
    end
    entry.atoms[#entry.atoms + 1] = atom_index
  end
  table.sort(order)
  local result = {}
  for position, residue_index in ipairs(order) do
    local entry = entries[residue_index]
    local total = 0
    for frame_index = 1, n_frames do
      local frame_values = series.atoms[frame_index]
      local frame_total = 0
      for _, atom_index in ipairs(entry.atoms) do
        frame_total = frame_total + frame_values[atom_index]
      end
      entry.values[frame_index] = frame_total
      total = total + frame_total
      if frame_total > entry.max then entry.max = frame_total end
    end
    entry.mean = total / n_frames
    result[position] = entry
  end
  result.mean = series.mean
  result.frames = n_frames
  result.reported = series.reported
  result.probe = series.probe
  result.points = series.points
  return result
end

return A
