-- Viewer scene: a plain, JSON-serialisable description of a molecular system.
--
-- lua-notebooks takes `result.scene` from a cell and serialises it, so every
-- value here is a number, string, boolean or table; there are no functions,
-- metatables or userdata.  The host decides how to draw it.
--
-- Scene layout:
--   type, version, title, frame, n_frames, n_atoms
--   atoms        {x, y, z, element, name, residue, chain, index, radius, color}
--   bonds        {i, j, order}
--   representations  {kind, radius, bond_radius, atoms = {indices...}}
--   center       {x, y, z}
--   radius       number, camera distance hint
--   cell         {a, b, c, alpha, beta, gamma} or nil

local Scene = {}

local CHAIN_COLORS = {
  { 0.20, 0.45, 0.90 }, { 0.90, 0.35, 0.25 }, { 0.25, 0.70, 0.35 },
  { 0.85, 0.65, 0.15 }, { 0.55, 0.35, 0.80 }, { 0.20, 0.70, 0.75 },
  { 0.85, 0.45, 0.70 }, { 0.55, 0.55, 0.55 },
}

local REPRESENTATIONS = {
  ["ball-and-stick"] = { radius = 0.28, bond_radius = 0.10 },
  cartoon = { radius = 0, bond_radius = 0 },
  licorice = { radius = 0.12, bond_radius = 0.12 },
  spacefill = { radius = 1.0, bond_radius = 0.0 },
  line = { radius = 0.0, bond_radius = 0.03 },
}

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

local CARTOON_HALF_WIDTH = 0.8

-- Builds the ribbon strips for a cartoon representation: one strip per
-- contiguous secondary-structure segment, each a list of cross-section
-- vertices in pairs (left, right) plus the quad count.
local function cartoon_segments(system, frame, selection, assignment)
  local indices = system:select(selection)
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

  local points = {}
  for position_index, residue_index in ipairs(residues) do
    points[position_index] = { system:position(frame, ca[residue_index]) }
  end

  local normals = {}
  for position_index = 1, #points do
    local previous = points[math.max(1, position_index - 1)]
    local following = points[math.min(#points, position_index + 1)]
    local tx, ty, tz = following[1] - previous[1], following[2] - previous[2],
      following[3] - previous[3]
    local length = math.sqrt(tx * tx + ty * ty + tz * tz)
    if length == 0 then tx, ty, tz, length = 1, 0, 0, 1 end
    tx, ty, tz = tx / length, ty / length, tz / length

    local hint = { 0, 1, 0 }
    local oxygen_index = oxygen[residues[position_index]]
    if oxygen_index then
      local o = { system:position(frame, oxygen_index) }
      local here = points[position_index]
      hint = { here[1] - o[1], here[2] - o[2], here[3] - o[3] }
    end
    local dot = hint[1] * tx + hint[2] * ty + hint[3] * tz
    local nx, ny, nz = hint[1] - dot * tx, hint[2] - dot * ty, hint[3] - dot * tz
    local normal_length = math.sqrt(nx * nx + ny * ny + nz * nz)
    if normal_length < 1e-6 then
      nx, ny, nz = -ty, tx, 0
      normal_length = math.sqrt(nx * nx + ny * ny)
      if normal_length < 1e-6 then nx, ny, nz, normal_length = 0, 0, 1, 1 end
    end
    normals[position_index] = { nx / normal_length, ny / normal_length,
      nz / normal_length }
  end

  local function cross_section(position_index)
    local point, normal = points[position_index], normals[position_index]
    return {
      { point[1] + normal[1] * CARTOON_HALF_WIDTH,
        point[2] + normal[2] * CARTOON_HALF_WIDTH,
        point[3] + normal[3] * CARTOON_HALF_WIDTH },
      { point[1] - normal[1] * CARTOON_HALF_WIDTH,
        point[2] - normal[2] * CARTOON_HALF_WIDTH,
        point[3] - normal[3] * CARTOON_HALF_WIDTH },
    }
  end

  local segments, current, last_letter = {}, nil, nil
  local atoms = {}
  for position_index, residue_index in ipairs(residues) do
    atoms[#atoms + 1] = ca[residue_index]
    local letter = assignment.residues[residue_index] or "C"
    if not current or letter ~= last_letter then
      current = {
        structure = letter,
        color = STRUCTURE_COLORS[letter] or STRUCTURE_COLORS.C,
        points = {},
        quads = 0,
      }
      segments[#segments + 1] = current
      if position_index > 1 then
        for _, vertex in ipairs(cross_section(position_index - 1)) do
          current.points[#current.points + 1] = vertex
        end
      end
      last_letter = letter
    end
    for _, vertex in ipairs(cross_section(position_index)) do
      current.points[#current.points + 1] = vertex
    end
    if #current.points >= 4 then
      current.quads = math.floor(#current.points / 2) - 1
    end
  end

  return { atoms = atoms, segments = segments }
end

local function selection_set(system, expression)
  local list = system:select(expression or "all")
  local set = {}
  for _, index in ipairs(list) do set[index] = true end
  return list, set
end

function Scene.build(system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.scene: build needs a System", 3)
  end
  local frame = opts.frame or 1
  local coords = system:frame(frame)
  local color_by = opts.color_by or "element"
  local selection = opts.selection or "all"
  local atoms_index, selected = selection_set(system, selection)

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

  local definitions = opts.representations or { { kind = "ball-and-stick" } }
  local representations = {}
  for _, definition in ipairs(definitions) do
    local kind = definition.kind or "ball-and-stick"
    local defaults = REPRESENTATIONS[kind]
    if not defaults then
      error("chem.scene: unknown representation '" .. tostring(kind) .. "'", 3)
    end
    local list = system:select(definition.selection or selection)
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
  local unit_cell = system.topology.unit_cell or system.boxes[frame]
  if unit_cell and unit_cell.a then
    cell = {
      a = unit_cell.a, b = unit_cell.b, c = unit_cell.c,
      alpha = unit_cell.alpha or 90, beta = unit_cell.beta or 90,
      gamma = unit_cell.gamma or 90,
    }
  end

  return {
    type = "molecule",
    version = 1,
    title = opts.title or system.topology.title,
    frame = frame,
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
