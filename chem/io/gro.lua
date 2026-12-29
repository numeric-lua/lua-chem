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

local function parse_box(line)
  local values = {}
  for token in line:gmatch("%S+") do
    local value = tonumber(token)
    if not value then return nil end
    values[#values + 1] = value
  end
  if #values < 3 then return nil end
  -- Three values are the orthorhombic lengths; nine values are the full
  -- triclinic box, whose first three are the diagonal lengths.
  local a, b, c = values[1] * 10, values[2] * 10, values[3] * 10
  if a <= 0 or b <= 0 or c <= 0 then return nil end
  return { a = a, b = b, c = c }
end

function GRO.parse(text, opts)
  opts = opts or {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end

  local topology, frames, boxes = nil, {}, {}
  local position = 1
  while position <= #lines and lines[position]:gsub("%s", "") ~= "" do
    local title = lines[position]:gsub("%s+$", "")
    local count = tonumber(lines[position + 1])
    if not count then
      error("chem.io.gro: expected an atom count after '" .. title .. "'", 3)
    end
    position = position + 2
    local frame = {}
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
      if not topology then
        topology = Structure.Topology.new({ format = "gro", source = opts.source })
        topology.title = title
      end
      if #frames == 0 then
        topology:add_atom({
          name = name,
          element = Element.from_md_name(name, resname),
          residue_name = resname ~= "" and resname or "MOL",
          chain = "A",
          resseq = resseq,
          hetero = false,
        })
      end
      -- nm -> Angstrom
      frame[atom] = { x * 10, y * 10, z * 10 }
    end
    position = position + count
    frames[#frames + 1] = frame
    local box
    if position <= #lines and lines[position]:match("^%s*[-%d%.]+%s+[-%d%.]+") then
      box = parse_box(lines[position])
      position = position + 1
    end
    boxes[#frames] = box
  end

  if not topology or #frames == 0 then
    error("chem.io.gro: no atoms found", 3)
  end

  -- GRO carries one box per frame; expose the first one as the topology cell
  -- the same way PDB/mmCIF do, while keeping every frame's box in System.boxes.
  if boxes[1] then
    topology.unit_cell = boxes[1]
  end

  local system = Structure.System.new(topology)
  for index, frame in ipairs(frames) do
    if #frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.gro: frame %d has %d coordinates for %d atoms",
        index, #frame, topology.n_atoms), 3)
    end
    system:add_frame(frame, { box = boxes[index] })
  end
  return system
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

local function clean_field(value, fallback, width)
  local text = tostring(value or fallback or "")
  text = text:gsub("%s+", "_")
  if text == "" then text = fallback or "" end
  return text:sub(1, width)
end

-- Write a System as GRO.  One title/count/atom/box block is emitted per
-- frame; coordinates are converted from Angstrom to nm (GRO stores nm).
-- Residue numbers and names are fixed-width columns, and the box line uses
-- the frame's own box, falling back to the topology unit cell.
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

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.gro: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  local title = opts.title or system.topology.title or "lua-chem"
  title = title:gsub("[\r\n]+", " ")

  for frame_index = 1, system:n_frames() do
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
    local box = system.boxes and system.boxes[frame_index] or
      system.topology.unit_cell
    local a = box and box.a or 0
    local b = box and box.b or 0
    local c = box and box.c or 0
    handle:write(string.format("%10.5f%10.5f%10.5f\n",
      a / 10, b / 10, c / 10))
  end
  handle:close()
  return path
end

return GRO
