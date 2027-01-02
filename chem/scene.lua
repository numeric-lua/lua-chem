-- Viewer scene: a plain, JSON-serialisable description of a molecular system.
--
-- lua-notebooks takes `result.scene` from a cell and serialises it, so every
-- value here is a number, string, boolean or table; there are no functions,
-- metatables or userdata.  The host decides how to draw it.
--
-- Scene layout:
--   type, version, title, frame, time, n_frames, n_atoms
--   atoms        {x, y, z, element, name, residue, chain, index, radius, color}
--   bonds        {i, j, order}
--   representations  {kind, radius, bond_radius, atoms = {indices...}}
--   center       {x, y, z}
--   radius       number, camera distance hint
--   cell         {a, b, c, alpha, beta, gamma} or nil (frame box preferred)

local Scene = {}

local CHAIN_COLORS = {
  { 0.20, 0.45, 0.90 }, { 0.90, 0.35, 0.25 }, { 0.25, 0.70, 0.35 },
  { 0.85, 0.65, 0.15 }, { 0.55, 0.35, 0.80 }, { 0.20, 0.70, 0.75 },
  { 0.85, 0.45, 0.70 }, { 0.55, 0.55, 0.55 },
}

local REPRESENTATIONS = {
  ["ball-and-stick"] = { radius = 0.28, bond_radius = 0.10 },
  cartoon = { radius = 0, bond_radius = 0 },
  surface = { radius = 0, bond_radius = 0 },
  licorice = { radius = 0.12, bond_radius = 0.12 },
  spacefill = { radius = 1.0, bond_radius = 0.0 },
  line = { radius = 0.0, bond_radius = 0.03 },
}

local COLOR_MODES = { element = true, chain = true, residue = true }

local function chain_index(system, chain)
  local index = 0
  for _, id in ipairs(system.topology:chain_ids()) do
    index = index + 1
    if id == (chain or "") then return index end
  end
  return 1
end

local function color_for(atom, system, color_by)
  if color_by == "chain" then
    local index = chain_index(system, atom.chain)
    return CHAIN_COLORS[(index - 1) % #CHAIN_COLORS + 1]
  elseif color_by == "residue" then
    local palette = CHAIN_COLORS
    return palette[(atom.residue_index - 1) % #palette + 1]
  end
  local element = atom.element
  if element and element.color then return element.color end
  return { 0.6, 0.6, 0.6 }
end


-- Colours for the three secondary-structure classes.
local STRUCTURE_COLORS = {
  H = { 0.86, 0.34, 0.34 },
  E = { 0.93, 0.76, 0.24 },
  B = { 0.93, 0.76, 0.24 },
  C = { 0.62, 0.65, 0.70 },
}

-- Half-widths per secondary-structure class (Angstrom).
local CARTOON_HALF_WIDTH = { H = 1.1, E = 0.9, B = 0.9, C = 0.7 }
local CARTOON_SAMPLES = 3

local function normalize(x, y, z)
  local length = math.sqrt(x * x + y * y + z * z)
  if length < 1e-9 then return nil end
  return x / length, y / length, z / length
end

-- Catmull-Rom interpolation of one coordinate.
local function spline(a, b, c, d, t)
  local t2, t3 = t * t, t * t * t
  return 0.5 * ((2 * b) + (-a + c) * t + (2 * a - 5 * b + 4 * c - d) * t2 +
    (-a + 3 * b - 3 * c + d) * t3)
end

-- Derivative of the same spline, for the ribbon tangent.
local function spline_derivative(a, b, c, d, t)
  local t2 = t * t
  return 0.5 * ((-a + c) + (2 * a - 5 * b + 4 * c - d) * 2 * t +
    (-a + 3 * b - 3 * c + d) * 3 * t2)
end

-- Builds the ribbon strips for a cartoon representation.  The CA trace is
-- smoothed with a Catmull-Rom spline (three samples per residue interval),
-- the ribbon width follows the secondary-structure class, and each
-- contiguous class becomes one strip of cross-section vertex pairs.
local function cartoon_segments(system, frame, selection, assignment)
  local indices = system:select(selection, { frame = frame })
  local ca, oxygen = {}, {}
  for _, index in ipairs(indices) do
    local atom = system.topology:atom(index)
    if atom.name == "CA" then
      ca[atom.residue_index] = index
    elseif atom.name == "O" then
      oxygen[atom.residue_index] = index
    end
  end
  local residues = {}
  for residue_index in pairs(ca) do residues[#residues + 1] = residue_index end
  table.sort(residues)
  if #residues < 2 then
    return { atoms = {}, segments = {} }
  end

  assignment = assignment or require("chem.ss").assign(system, { frame = frame })

  local points, normals, width, letters = {}, {}, {}, {}
  for position_index, residue_index in ipairs(residues) do
    points[position_index] = { system:position(frame, ca[residue_index]) }
    letters[position_index] = assignment.residues[residue_index] or "C"
    width[position_index] = CARTOON_HALF_WIDTH[letters[position_index]] or
      CARTOON_HALF_WIDTH.C
  end

  for position_index = 1, #points do
    local previous = points[math.max(1, position_index - 1)]
    local following = points[math.min(#points, position_index + 1)]
    local tx, ty, tz = following[1] - previous[1], following[2] - previous[2],
      following[3] - previous[3]
    tx, ty, tz = normalize(tx, ty, tz)
    if not tx then tx, ty, tz = 1, 0, 0 end

    local hint = { 0, 1, 0 }
    local oxygen_index = oxygen[residues[position_index]]
    if oxygen_index then
      local o = { system:position(frame, oxygen_index) }
      local here = points[position_index]
      hint = { here[1] - o[1], here[2] - o[2], here[3] - o[3] }
    end
    local dot = hint[1] * tx + hint[2] * ty + hint[3] * tz
    local nx, ny, nz = hint[1] - dot * tx, hint[2] - dot * ty, hint[3] - dot * tz
    nx, ny, nz = normalize(nx, ny, nz)
    if not nx then
      nx, ny, nz = normalize(-ty, tx, 0)
      if not nx then nx, ny, nz = 0, 0, 1 end
    end
    normals[position_index] = { nx, ny, nz }
  end

  -- Keep the ribbon from flipping over: the carbonyl-derived normal can point
  -- to either side between consecutive residues, which would twist the strip.
  -- Flip a normal whose dot product with the previous one is negative.
  for position_index = 2, #normals do
    local previous, current = normals[position_index - 1],
      normals[position_index]
    local dot = previous[1] * current[1] + previous[2] * current[2] +
      previous[3] * current[3]
    if dot < 0 then
      normals[position_index] = { -current[1], -current[2], -current[3] }
    end
  end

  -- Sample the spline, keeping the class and half-width of the nearer CA.
  local samples = {}
  local function add_sample(position, normal, letter, half_width)
    samples[#samples + 1] = {
      position = position, normal = normal, letter = letter,
      width = half_width,
    }
  end
  for position_index = 1, #points - 1 do
    local p0 = points[math.max(1, position_index - 1)]
    local p1 = points[position_index]
    local p2 = points[position_index + 1]
    local p3 = points[math.min(#points, position_index + 2)]
    for step = 0, CARTOON_SAMPLES - 1 do
      local t = step / CARTOON_SAMPLES
      local position = {
        spline(p0[1], p1[1], p2[1], p3[1], t),
        spline(p0[2], p1[2], p2[2], p3[2], t),
        spline(p0[3], p1[3], p2[3], p3[3], t),
      }
      local tx = spline_derivative(p0[1], p1[1], p2[1], p3[1], t)
      local ty = spline_derivative(p0[2], p1[2], p2[2], p3[2], t)
      local tz = spline_derivative(p0[3], p1[3], p2[3], p3[3], t)
      tx, ty, tz = normalize(tx, ty, tz)
      if not tx then tx, ty, tz = 1, 0, 0 end
      local n1, n2 = normals[position_index], normals[position_index + 1]
      local nx = n1[1] + (n2[1] - n1[1]) * t
      local ny = n1[2] + (n2[2] - n1[2]) * t
      local nz = n1[3] + (n2[3] - n1[3]) * t
      local dot = nx * tx + ny * ty + nz * tz
      nx, ny, nz = normalize(nx - dot * tx, ny - dot * ty, nz - dot * tz)
      if not nx then nx, ny, nz = 0, 0, 1 end
      local nearer = t < 0.5 and position_index or position_index + 1
      add_sample(position, { nx, ny, nz }, letters[nearer],
        width[position_index] + (width[position_index + 1] -
          width[position_index]) * t)
    end
  end
  add_sample(points[#points], normals[#points], letters[#points],
    width[#points])

  local function cross_section(sample)
    local point, normal = sample.position, sample.normal
    return {
      { point[1] + normal[1] * sample.width,
        point[2] + normal[2] * sample.width,
        point[3] + normal[3] * sample.width },
      { point[1] - normal[1] * sample.width,
        point[2] - normal[2] * sample.width,
        point[3] - normal[3] * sample.width },
    }
  end

  local segments, current, last_letter = {}, nil, nil
  local atoms = {}
  for position_index, residue_index in ipairs(residues) do
    atoms[#atoms + 1] = ca[residue_index]
  end
  for sample_index, sample in ipairs(samples) do
    if not current or sample.letter ~= last_letter then
      current = {
        structure = sample.letter,
        color = STRUCTURE_COLORS[sample.letter] or STRUCTURE_COLORS.C,
        points = {},
        quads = 0,
      }
      segments[#segments + 1] = current
      if sample_index > 1 then
        for _, vertex in ipairs(cross_section(samples[sample_index - 1])) do
          current.points[#current.points + 1] = vertex
        end
      end
      last_letter = sample.letter
    end
    for _, vertex in ipairs(cross_section(sample)) do
      current.points[#current.points + 1] = vertex
    end
    if #current.points >= 4 then
      current.quads = math.floor(#current.points / 2) - 1
    end
  end

  return { atoms = atoms, segments = segments }
end

local function selection_set(system, expression, frame)
  local list = system:select(expression or "all", { frame = frame })
  local set = {}
  for _, index in ipairs(list) do set[index] = true end
  return list, set
end

function Scene.build(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.scene: build options must be a table", 3)
  end
  opts = opts or {}
  if not system or not system.topology then
    error("chem.scene: build needs a System", 3)
  end
  local frame = opts.frame or 1
  if type(frame) ~= "number" or frame ~= math.floor(frame) or
     frame < 1 or frame > system:n_frames() then
    error(string.format("chem.scene: build frame %s is out of range",
      tostring(frame)), 3)
  end
  local coords = system:frame(frame)
  local color_by = opts.color_by or "element"
  if not COLOR_MODES[color_by] then
    error("chem.scene: unknown color_by '" .. tostring(color_by) ..
      "' (expected element, chain or residue)", 3)
  end
  local selection = opts.selection or "all"
  local atoms_index, selected = selection_set(system, selection, frame)

  local atoms = {}
  for _, index in ipairs(atoms_index) do
    local atom = system.topology:atom(index)
    local element = atom.element
    atoms[#atoms + 1] = {
      index = index,
      x = coords[index][1],
      y = coords[index][2],
      z = coords[index][3],
      element = atom.symbol,
      name = atom.name,
      residue = atom.residue_name,
      residue_index = atom.residue_index,
      chain = atom.chain or "",
      radius = element and element.vdw_radius or 1.8,
      color = color_for(atom, system, color_by),
    }
  end

  local bonds = {}
  for _, bond in ipairs(system.topology.bonds) do
    if selected[bond.i] and selected[bond.j] then
      bonds[#bonds + 1] = {
        i = bond.i, j = bond.j, order = bond.order or 1,
      }
    end
  end

  if opts.representations ~= nil and type(opts.representations) ~= "table" then
    error("chem.scene: build representations must be a list", 3)
  end
  local definitions = opts.representations or { { kind = "ball-and-stick" } }
  local representations = {}
  for _, definition in ipairs(definitions) do
    local kind = definition.kind or "ball-and-stick"
    local defaults = REPRESENTATIONS[kind]
    if not defaults then
      error("chem.scene: unknown representation '" .. tostring(kind) .. "'", 3)
    end
    local list = system:select(definition.selection or selection,
      { frame = frame })
    local representation = {
      kind = kind,
      radius = definition.radius or defaults.radius,
      bond_radius = definition.bond_radius or defaults.bond_radius,
      atoms = list,
    }
    if kind == "cartoon" then
      local geometry = cartoon_segments(system, frame,
        definition.selection or selection, opts.assignment)
      representation.atoms = geometry.atoms
      representation.segments = geometry.segments
    elseif kind == "surface" then
      local surface = require("chem.surface").sas(system, {
        frame = frame,
        selection = definition.selection or selection,
        probe = definition.probe,
        step = definition.step,
      })
      representation.atoms = {}
      representation.triangles = surface.triangles
      representation.area = surface.area
      representation.color = definition.color or { 0.72, 0.75, 0.80 }
    end
    representations[#representations + 1] = representation
  end

  local center, radius = { 0, 0, 0 }, 0
  if #atoms > 0 then
    local cx, cy, cz = 0, 0, 0
    for _, atom in ipairs(atoms) do
      cx, cy, cz = cx + atom.x, cy + atom.y, cz + atom.z
    end
    cx, cy, cz = cx / #atoms, cy / #atoms, cz / #atoms
    center = { cx, cy, cz }
    for _, atom in ipairs(atoms) do
      local dx, dy, dz = atom.x - cx, atom.y - cy, atom.z - cz
      radius = math.max(radius, math.sqrt(dx * dx + dy * dy + dz * dz) +
        atom.radius)
    end
  end

  local cell
  local unit_cell = system.boxes[frame] or system.topology.unit_cell
  if unit_cell and unit_cell.a then
    cell = {
      a = unit_cell.a, b = unit_cell.b, c = unit_cell.c,
      alpha = unit_cell.alpha or 90, beta = unit_cell.beta or 90,
      gamma = unit_cell.gamma or 90,
    }
  end

  local time = system.times and system.times[frame] or nil
  local title = opts.title
  if title == nil and system.frame_comments then
    title = system.frame_comments[frame]
  end
  if title == nil then title = system.topology.title end
  return {
    type = "molecule",
    version = 1,
    title = title,
    frame = frame,
    time = time,
    n_frames = system:n_frames(),
    n_atoms = #atoms,
    atoms = atoms,
    bonds = bonds,
    representations = representations,
    center = center,
    radius = radius,
    cell = cell,
  }
end

-- Convenience for notebook cells: returns { scene = ... }.
function Scene.cell(system, opts)
  return { scene = Scene.build(system, opts) }
end

return Scene
