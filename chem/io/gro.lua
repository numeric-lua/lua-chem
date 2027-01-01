-- GROMACS GRO reader and writer.
--
-- GRO coordinates are in nanometres; they are converted to Angstrom here.
-- The format is fixed-width and has no element column, so the element comes
-- from the atom name with the usual ion/protein heuristics.  A file with
-- several frames is a trajectory: each frame is a title, a count, the atom
-- lines, and a box line.

local Structure = require("chem.structure")
local Element = require("chem.element")

local GRO = {}

local DEG = 180 / math.pi
local RAD = math.pi / 180

local function vnorm(v)
  return math.sqrt(v[1] * v[1] + v[2] * v[2] + v[3] * v[3])
end

local function vdot(a, b)
  return a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
end

local function angle_degrees(a, b)
  local denominator = vnorm(a) * vnorm(b)
  if denominator == 0 then return 90 end
  local cosine = vdot(a, b) / denominator
  if cosine > 1 then cosine = 1 elseif cosine < -1 then cosine = -1 end
  return math.acos(cosine) * DEG
end

local function parse_box(line)
  local values = {}
  for token in line:gmatch("%S+") do
    local value = tonumber(token)
    if not value then return nil end
    values[#values + 1] = value
  end
  if #values < 3 then return nil end
  if #values >= 9 then
    -- GROMACS stores the box vectors in this order:
    -- v1x v2y v3z v1y v1z v2x v2z v3x v3y (nm).
    local b = values
    local v1 = { b[1], b[4], b[5] }
    local v2 = { b[6], b[2], b[7] }
    local v3 = { b[8], b[9], b[3] }
    local a, length_b, length_c = vnorm(v1), vnorm(v2), vnorm(v3)
    if a <= 0 or length_b <= 0 or length_c <= 0 then return nil end
    return {
      a = a * 10, b = length_b * 10, c = length_c * 10,
      alpha = angle_degrees(v2, v3),
      beta = angle_degrees(v1, v3),
      gamma = angle_degrees(v1, v2),
    }
  end
  -- Three values are the orthorhombic lengths.
  local a, b, c = values[1] * 10, values[2] * 10, values[3] * 10
  if a <= 0 or b <= 0 or c <= 0 then return nil end
  return { a = a, b = b, c = c, alpha = 90, beta = 90, gamma = 90 }
end

local function box_fields(box)
  local a, b, c = (box and box.a or 0) / 10, (box and box.b or 0) / 10,
    (box and box.c or 0) / 10
  local alpha = box and box.alpha or 90
  local beta = box and box.beta or 90
  local gamma = box and box.gamma or 90
  local function square(value)
    return math.abs((value or 90) - 90) < 1e-6
  end
  if square(alpha) and square(beta) and square(gamma) then
    return { a, b, c }
  end
  local ar, br, gr = alpha * RAD, beta * RAD, gamma * RAD
  local sin_gamma, cos_gamma = math.sin(gr), math.cos(gr)
  if math.abs(sin_gamma) < 1e-9 then
    error("chem.io.gro: invalid triclinic box gamma angle", 3)
  end
  local cx = c * math.cos(br)
  local cy = c * (math.cos(ar) - math.cos(br) * cos_gamma) / sin_gamma
  local cz_squared = c * c - cx * cx - cy * cy
  local cz = cz_squared > 0 and math.sqrt(cz_squared) or 0
  -- v1 is along x and v2 lies in the xy plane, matching GROMACS order.
  return {
    a, b * sin_gamma, cz,
    0, 0, b * cos_gamma,
    0, cx, cy,
  }
end

local function parse_blocks(text)
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end
  local blocks = {}
  local position = 1
  while position <= #lines do
    if lines[position]:gsub("%s", "") == "" then
      position = position + 1
    else
      local title = lines[position]:gsub("%s+$", "")
      local count = tonumber(lines[position + 1])
      if not count then
        error("chem.io.gro: expected an atom count after '" .. title .. "'", 3)
      end
      if count < 0 or count ~= math.floor(count) then
        error("chem.io.gro: atom count must be a non-negative integer", 3)
      end
      position = position + 2
      if count > 0 then
        local entries, frame = {}, {}
        for atom = 1, count do
          local line = lines[position + atom - 1]
          if not line then
            error("chem.io.gro: truncated frame", 3)
          end
          local resseq = tonumber(line:sub(1, 5))
          local resname = line:sub(6, 10):gsub("%s+$", ""):gsub("^%s+", "")
          local name = line:sub(11, 15):gsub("%s+$", ""):gsub("^%s+", "")
          local x = tonumber(line:sub(21, 28))
          local y = tonumber(line:sub(29, 36))
          local z = tonumber(line:sub(37, 44))
          if not x or not y or not z then
            error("chem.io.gro: malformed atom line '" .. line .. "'", 3)
          end
          entries[atom] = {
            name = name,
            element = Element.from_md_name(name, resname),
            residue_name = resname ~= "" and resname or "MOL",
            chain = "A",
            resseq = resseq,
            hetero = false,
          }
          -- nm -> Angstrom
          frame[atom] = { x * 10, y * 10, z * 10 }
        end
        position = position + count
        local box
        if position <= #lines and
           lines[position]:match("^%s*[-%d%.]+%s+[-%d%.]+") then
          box = parse_box(lines[position])
          position = position + 1
        end
        blocks[#blocks + 1] = {
          title = title, entries = entries, frame = frame, box = box,
        }
      end
    end
  end
  return blocks
end

local function block_topology(block, opts)
  local topology = Structure.Topology.new({
    format = "gro", source = opts.source,
  })
  topology.title = block.title
  if block.box then topology.unit_cell = block.box end
  for _, entry in ipairs(block.entries) do topology:add_atom(entry) end
  return topology
end

function GRO.parse(text, opts)
  opts = opts or {}
  local blocks = parse_blocks(text)
  if #blocks == 0 then
    error("chem.io.gro: no atoms found", 3)
  end
  local topology = block_topology(blocks[1], opts)
  local system = Structure.System.new(topology)
  for index, block in ipairs(blocks) do
    if #block.frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.gro: frame %d has %d coordinates for %d atoms",
        index, #block.frame, topology.n_atoms), 3)
    end
    system:add_frame(block.frame,
      { box = block.box, comment = block.title })
  end
  return system
end

function GRO.parse_all(text, opts)
  opts = opts or {}
  local blocks = parse_blocks(text)
  if #blocks == 0 then
    error("chem.io.gro: no atoms found", 3)
  end
  local systems = {}
  for index, block in ipairs(blocks) do
    local system = Structure.System.new(block_topology(block, opts))
    system:add_frame(block.frame,
      { box = block.box, comment = block.title })
    systems[index] = system
  end
  return systems
end

function GRO.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.gro: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return GRO.parse(text, opts)
end

function GRO.read_all(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.gro: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return GRO.parse_all(text, opts)
end

function GRO.read_molecules(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  local result = {}
  for index, system in ipairs(GRO.read_all(path, opts)) do
    result[index] = Molecule.from_system(system, opts)
  end
  return result
end

local function clean_field(value, fallback, width)
  local text = tostring(value or fallback or "")
  text = text:gsub("%s+", "_")
  if text == "" then text = fallback or "" end
  return text:sub(1, width)
end

-- Write a System as GRO.  One title/count/atom/box block is emitted per
-- frame; coordinates are converted from Angstrom to nm (GRO stores nm).
-- Residue numbers and names are fixed-width columns, and the box line uses
-- the frame's own box, falling back to the topology unit cell.  Orthorhombic
-- cells use the three-value box line; triclinic cells use the nine-value
-- GROMACS vector order.
local function write_system_blocks(handle, system, opts)
  for frame_index = 1, system:n_frames() do
    local title = opts.title
    if title == nil and system.frame_comments then
      title = system.frame_comments[frame_index]
    end
    if title == nil then title = system.topology.title or "lua-chem" end
    title = tostring(title):gsub("[\r\n]+", " ")
    handle:write(title, "\n")
    handle:write(string.format("%5d\n", system:n_atoms()))
    for index, atom in ipairs(system.topology.atoms) do
      local x, y, z = system:position(frame_index, index)
      local resseq = atom.resseq or atom.residue_index or 1
      local resname = clean_field(atom.residue_name, "MOL", 5)
      local name = clean_field(atom.name, atom.symbol or "X", 5)
      handle:write(string.format("%5d%-5s%-5s%5d%8.3f%8.3f%8.3f\n",
        resseq, resname, name, index, x / 10, y / 10, z / 10))
    end
    local box = opts.box or (system.boxes and system.boxes[frame_index]) or
      system.topology.unit_cell
    local fields = box_fields(box)
    for _, value in ipairs(fields) do
      handle:write(string.format("%10.5f", value))
    end
    handle:write("\n")
  end
end

function GRO.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.gro: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.gro: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.gro: system has no atoms", 3)
  end
  if opts.box ~= nil and type(opts.box) ~= "table" then
    error("chem.io.gro: box must be a table", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.gro: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  write_system_blocks(handle, system, opts)
  handle:close()
  return path
end

function GRO.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(GRO.read(path, opts), opts)
end

local function molecule_system(molecule, coords, opts)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.gro: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.gro: molecule has no atoms", 3)
  end
  if opts.box ~= nil and type(opts.box) ~= "table" then
    error("chem.io.gro: box must be a table", 3)
  end
  if coords == nil then
    coords = require("chem.layout").compute(molecule)
  end
  if type(coords) ~= "table" then
    error("chem.io.gro: coordinates must be a list", 3)
  end
  local topology = Structure.Topology.new({
    title = opts.title or molecule.name or "molecule",
    unit_cell = opts.box,
  })
  local frame = {}
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format(
        "chem.io.gro: coordinates are missing atom %d", index), 3)
    end
    topology:add_atom({
      name = atom.symbol .. index,
      element = atom.element,
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
      charge = atom.charge,
      type = atom.type,
      hetero = true,
    })
    frame[index] = { point[1], point[2], point[3] or 0 }
  end
  local system = Structure.System.new(topology)
  system:add_frame(frame, { box = opts.box })
  return system
end

-- Write a Molecule as one GRO frame.  Coordinates default to
-- chem.layout.compute(molecule); GRO carries no bonds, and opts.box supplies
-- an optional unit cell.
function GRO.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  local system = molecule_system(molecule, coords, opts)
  return GRO.write(path, system, opts)
end

local function record_molecule(item)
  if type(item) ~= "table" then return nil end
  if type(item.molecule) == "table" then return item.molecule end
  if type(item.atoms) == "table" then return item end
  return nil
end

-- Write multiple Molecules (or { molecule, coords, title, box } records) as
-- appended GRO blocks.
function GRO.write_molecules(path, records, opts)
  opts = opts or {}
  if type(records) ~= "table" then
    error("chem.io.gro: write_molecules needs a list", 3)
  end
  if #records == 0 then
    error("chem.io.gro: write_molecules needs a non-empty list", 3)
  end
  for index, item in ipairs(records) do
    if not record_molecule(item) then
      error(string.format(
        "chem.io.gro: record %d needs a Molecule", index), 3)
    end
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.gro: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  for _, item in ipairs(records) do
    local molecule = record_molecule(item)
    local coords, record_opts = nil, {}
    for key, value in pairs(opts) do record_opts[key] = value end
    if type(item.molecule) == "table" then
      coords = item.coords
      if item.title ~= nil then record_opts.title = item.title end
      if item.box ~= nil then record_opts.box = item.box end
    end
    local system = molecule_system(molecule, coords, record_opts)
    write_system_blocks(handle, system, record_opts)
  end
  handle:close()
  return path
end

return GRO
