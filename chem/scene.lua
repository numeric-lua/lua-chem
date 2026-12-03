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
    representations[#representations + 1] = {
      kind = kind,
      radius = definition.radius or defaults.radius,
      bond_radius = definition.bond_radius or defaults.bond_radius,
      atoms = list,
    }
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
