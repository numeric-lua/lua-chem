-- Deterministic 2-D coordinates for molecules.
--
-- Rings start as regular polygons, the remaining atoms are seeded from their
-- placed neighbours, and a Fruchterman-Reingold relaxation settles the graph.
-- The result is centred and scaled so the mean bond length is 1.

local Layout = {}

local function bond_length(coords, i, j)
  local dx = coords[i][1] - coords[j][1]
  local dy = coords[i][2] - coords[j][2]
  return math.sqrt(dx * dx + dy * dy)
end

local function connected_components(molecule)
  local seen, result = {}, {}
  for start = 1, molecule.n_atoms do
    if not seen[start] then
      local list, stack = {}, { start }
      seen[start] = true
      while #stack > 0 do
        local index = table.remove(stack)
        list[#list + 1] = index
        for _, neighbor in ipairs(molecule:neighbors(index)) do
          if not seen[neighbor.index] then
            seen[neighbor.index] = true
            stack[#stack + 1] = neighbor.index
          end
        end
      end
      table.sort(list)
      result[#result + 1] = list
    end
  end
  return result
end

local function seed(molecule)
  local n = molecule.n_atoms or #molecule.atoms
  local coords, placed = {}, {}
  for i = 1, n do coords[i] = { 0, 0 } end

  -- Rings as regular polygons, smallest first.
  for _, ring in ipairs(molecule:rings()) do
    local free = true
    for _, atom in ipairs(ring) do
      if placed[atom] then free = false; break end
    end
    if free then
      local count = #ring
      local radius = 1 / (2 * math.sin(math.pi / count))
      for position, atom in ipairs(ring) do
        local angle = 2 * math.pi * (position - 1) / count + math.pi / 2
        coords[atom] = { radius * math.cos(angle), radius * math.sin(angle) }
        placed[atom] = true
      end
    end
  end

  -- BFS from placed atoms, then a golden-angle spiral for the rest.
  local queue = {}
  for atom = 1, n do
    if placed[atom] then queue[#queue + 1] = atom end
  end
  local head = 1
  while head <= #queue do
    local atom = queue[head]
    head = head + 1
    local neighbours = molecule:neighbors(atom)
    local unplaced = {}
    for _, neighbour in ipairs(neighbours) do
      if not placed[neighbour.index] then
        unplaced[#unplaced + 1] = neighbour.index
      end
    end
    for position, index in ipairs(unplaced) do
      local base = math.atan2(coords[atom][2], coords[atom][1])
      local angle = base + (position - (#unplaced + 1) / 2) * (2 * math.pi / 3)
      coords[index] = {
        coords[atom][1] + math.cos(angle),
        coords[atom][2] + math.sin(angle),
      }
      placed[index] = true
      queue[#queue + 1] = index
    end
  end
  for atom = 1, n do
    if not placed[atom] then
      local angle = (atom - 1) * 2.399963229728653
      local radius = 0.8 * math.sqrt(atom)
      coords[atom] = { radius * math.cos(angle), radius * math.sin(angle) }
    end
  end
  return coords
end

function Layout.compute(molecule, opts)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.layout: compute needs a Molecule", 3)
  end
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.layout: options must be a table", 3)
  end
  opts = opts or {}
  local n = molecule.n_atoms or #molecule.atoms
  if n == 0 then
    error("chem.layout: molecule has no atoms", 3)
  end
  local iterations = opts.iterations or 300
  if type(iterations) ~= "number" or iterations ~= math.floor(iterations) or
     iterations < 0 then
    error("chem.layout: iterations must be a non-negative integer", 3)
  end
  local coords = seed(molecule)
  local area = math.max(n, 2)
  local k = math.sqrt(area / n)

  for step = 1, iterations do
    local disp = {}
    for i = 1, n do disp[i] = { 0, 0 } end

    for i = 1, n do
      for j = i + 1, n do
        local dx = coords[i][1] - coords[j][1]
        local dy = coords[i][2] - coords[j][2]
        local distance = math.sqrt(dx * dx + dy * dy) + 1e-6
        local force = k * k / distance
        local ux, uy = dx / distance, dy / distance
        disp[i][1] = disp[i][1] + ux * force
        disp[i][2] = disp[i][2] + uy * force
        disp[j][1] = disp[j][1] - ux * force
        disp[j][2] = disp[j][2] - uy * force
      end
    end

    for _, bond in ipairs(molecule.bonds) do
      local dx = coords[bond.j][1] - coords[bond.i][1]
      local dy = coords[bond.j][2] - coords[bond.i][2]
      local distance = math.sqrt(dx * dx + dy * dy) + 1e-6
      local force = distance * distance / k
      local ux, uy = dx / distance, dy / distance
      disp[bond.i][1] = disp[bond.i][1] + ux * force
      disp[bond.i][2] = disp[bond.i][2] + uy * force
      disp[bond.j][1] = disp[bond.j][1] - ux * force
      disp[bond.j][2] = disp[bond.j][2] - uy * force
    end

    local temperature = k * (1 - (step - 1) / iterations) + 0.01
    for i = 1, n do
      local dx, dy = disp[i][1], disp[i][2]
      local length = math.sqrt(dx * dx + dy * dy) + 1e-9
      local move = math.min(length, temperature)
      coords[i][1] = coords[i][1] + dx / length * move
      coords[i][2] = coords[i][2] + dy / length * move
    end
  end

  -- Centre and scale to unit mean bond length.
  local cx, cy = 0, 0
  for i = 1, n do cx, cy = cx + coords[i][1], cy + coords[i][2] end
  cx, cy = cx / n, cy / n
  for i = 1, n do
    coords[i][1], coords[i][2] = coords[i][1] - cx, coords[i][2] - cy
  end
  local total, count = 0, 0
  for _, bond in ipairs(molecule.bonds) do
    total = total + bond_length(coords, bond.i, bond.j)
    count = count + 1
  end
  if count > 0 and total > 0 then
    local scale = count / total
    for i = 1, n do
      coords[i][1], coords[i][2] = coords[i][1] * scale, coords[i][2] * scale
    end
  end

  -- Put disconnected fragments side by side with a fixed gap so they do not
  -- overlap, then centre the overall bounding box.
  local groups = connected_components(molecule)
  if #groups > 1 then
    local gap = 1.5
    local bounds = {}
    local width_total = gap * (#groups - 1)
    for group_index, group in ipairs(groups) do
      local minx, miny = math.huge, math.huge
      local maxx, maxy = -math.huge, -math.huge
      for _, atom_index in ipairs(group) do
        local p = coords[atom_index]
        minx, maxx = math.min(minx, p[1]), math.max(maxx, p[1])
        miny, maxy = math.min(miny, p[2]), math.max(maxy, p[2])
      end
      bounds[group_index] = {
        minx = minx, maxx = maxx, miny = miny, maxy = maxy,
        midy = (miny + maxy) / 2,
      }
      width_total = width_total + (maxx - minx)
    end
    local cursor = -width_total / 2
    for group_index, group in ipairs(groups) do
      local box = bounds[group_index]
      local shift_x = cursor - box.minx
      local shift_y = -box.midy
      for _, atom_index in ipairs(group) do
        coords[atom_index][1] = coords[atom_index][1] + shift_x
        coords[atom_index][2] = coords[atom_index][2] + shift_y
      end
      cursor = cursor + (box.maxx - box.minx) + gap
    end
    local minx, miny = math.huge, math.huge
    local maxx, maxy = -math.huge, -math.huge
    for i = 1, n do
      local p = coords[i]
      minx, maxx = math.min(minx, p[1]), math.max(maxx, p[1])
      miny, maxy = math.min(miny, p[2]), math.max(maxy, p[2])
    end
    local off_x, off_y = -(minx + maxx) / 2, -(miny + maxy) / 2
    for i = 1, n do
      coords[i][1] = coords[i][1] + off_x
      coords[i][2] = coords[i][2] + off_y
    end
  end

  return coords
end

return Layout
