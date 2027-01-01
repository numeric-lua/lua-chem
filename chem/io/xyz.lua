-- XYZ coordinate reader.  Each block is "<n>\n<comment>\n<n atom lines>"; a
-- file with several blocks becomes a multi-frame System.

local Structure = require("chem.structure")
local Element = require("chem.element")

local XYZ = {}

local function parse_blocks(text)
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end
  local blocks = {}
  local position = 1
  while position <= #lines do
    local count_text = lines[position]:gsub("%s", "")
    if count_text == "" then
      position = position + 1
    else
      local count = tonumber(count_text)
      if not count then
        error("chem.io.xyz: expected an atom count, got '" ..
          lines[position] .. "'", 3)
      end
      if count < 0 or count ~= math.floor(count) then
        error("chem.io.xyz: atom count must be a non-negative integer", 3)
      end
      local comment = lines[position + 1] or ""
      position = position + 2
      if count > 0 then
        local frame, symbols = {}, {}
        for i = 1, count do
          local line = lines[position + i - 1]
          if not line or line:match("^%s*$") then
            error("chem.io.xyz: truncated frame", 3)
          end
          local symbol, x, y, z =
            line:match("^%s*(%a%a?)%s+(%S+)%s+(%S+)%s+(%S+)")
          if not symbol then
            error("chem.io.xyz: malformed atom line '" .. line .. "'", 3)
          end
          local element = Element.get(symbol)
          if not element then
            error("chem.io.xyz: unknown element '" .. symbol .. "'", 3)
          end
          local nx, ny, nz = tonumber(x), tonumber(y), tonumber(z)
          if not nx or not ny or not nz then
            error("chem.io.xyz: non-numeric coordinates in '" .. line .. "'", 3)
          end
          frame[#frame + 1] = { nx, ny, nz }
          symbols[#symbols + 1] = element
        end
        blocks[#blocks + 1] = {
          count = count,
          comment = comment,
          frame = frame,
          symbols = symbols,
        }
        position = position + count
      end
    end
  end
  return blocks
end

local function block_topology(block, opts)
  local topology = Structure.Topology.new({
    format = "xyz", source = opts.source,
  })
  topology.title = block.comment
  for _, element in ipairs(block.symbols) do
    topology:add_atom({
      name = element.symbol,
      element = element,
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
      hetero = true,
    })
  end
  return topology
end

function XYZ.parse(text, opts)
  opts = opts or {}
  local blocks = parse_blocks(text)
  if #blocks == 0 then
    error("chem.io.xyz: no atoms found", 3)
  end
  local topology = block_topology(blocks[1], opts)
  local system = Structure.System.new(topology)
  for index, block in ipairs(blocks) do
    if #block.frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.xyz: frame %d has %d atoms, expected %d",
        index, #block.frame, topology.n_atoms), 3)
    end
    system:add_frame(block.frame, { comment = block.comment })
  end
  return system
end

function XYZ.parse_all(text, opts)
  opts = opts or {}
  local blocks = parse_blocks(text)
  if #blocks == 0 then
    error("chem.io.xyz: no atoms found", 3)
  end
  local systems = {}
  for index, block in ipairs(blocks) do
    local system = Structure.System.new(block_topology(block, opts))
    system:add_frame(block.frame, { comment = block.comment })
    systems[index] = system
  end
  return systems
end

function XYZ.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.xyz: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return XYZ.parse(text, opts)
end

function XYZ.read_all(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.xyz: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return XYZ.parse_all(text, opts)
end

function XYZ.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(XYZ.read(path, opts), opts)
end

function XYZ.read_molecules(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  local result = {}
  for index, system in ipairs(XYZ.read_all(path, opts)) do
    result[index] = Molecule.from_system(system, opts)
  end
  return result
end

local function write_system_blocks(handle, system, opts)
  for frame_index = 1, system:n_frames() do
    local title = opts.title
    if title == nil and system.frame_comments then
      title = system.frame_comments[frame_index]
    end
    if title == nil then title = system.topology.title or "" end
    title = tostring(title):gsub("[\r\n]+", " "):sub(1, 200)
    handle:write(string.format("%d\n%s\n", system:n_atoms(), title))
    for index, atom in ipairs(system.topology.atoms) do
      local x, y, z = system:position(frame_index, index)
      handle:write(string.format("%-2s %14.6f %14.6f %14.6f\n",
        atom.symbol or "X", x, y, z))
    end
  end
end

-- Write a System as XYZ: one "<count>\n<comment>" block per frame.  XYZ keeps
-- no topology, so only the element symbol and the coordinates survive; pair
-- the file with a topology when the reader needs more than geometry.
function XYZ.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.xyz: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.xyz: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.xyz: system has no atoms", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.xyz: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  write_system_blocks(handle, system, opts)
  handle:close()
  return path
end

local function molecule_system(molecule, coords, opts)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.xyz: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.xyz: molecule has no atoms", 3)
  end
  if coords == nil then
    coords = require("chem.layout").compute(molecule)
  end
  if type(coords) ~= "table" then
    error("chem.io.xyz: coordinates must be a list", 3)
  end
  local topology = Structure.Topology.new({
    title = opts.title or molecule.name or "",
  })
  local frame = {}
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format(
        "chem.io.xyz: coordinates are missing atom %d", index), 3)
    end
    topology:add_atom({
      name = atom.symbol,
      element = atom.element,
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
      hetero = true,
    })
    frame[index] = { point[1], point[2], point[3] or 0 }
  end
  local system = Structure.System.new(topology)
  system:add_frame(frame)
  return system
end

-- Write a Molecule as one XYZ block.  Coordinates default to
-- chem.layout.compute(molecule); implicit hydrogens are not materialized.
function XYZ.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  local system = molecule_system(molecule, coords, opts)
  return XYZ.write(path, system, opts)
end

local function record_molecule(item)
  if type(item) ~= "table" then return nil end
  if type(item.molecule) == "table" then return item.molecule end
  if type(item.atoms) == "table" then return item end
  return nil
end

-- Write multiple Molecules (or { molecule, coords, title } records) as
-- appended XYZ blocks.
function XYZ.write_molecules(path, records, opts)
  opts = opts or {}
  if type(records) ~= "table" then
    error("chem.io.xyz: write_molecules needs a list", 3)
  end
  if #records == 0 then
    error("chem.io.xyz: write_molecules needs a non-empty list", 3)
  end
  for index, item in ipairs(records) do
    if not record_molecule(item) then
      error(string.format(
        "chem.io.xyz: record %d needs a Molecule", index), 3)
    end
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.xyz: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  for _, item in ipairs(records) do
    local molecule = record_molecule(item)
    local coords, record_opts = nil, {}
    for key, value in pairs(opts) do record_opts[key] = value end
    if type(item.molecule) == "table" then
      coords = item.coords
      if item.title ~= nil then record_opts.title = item.title end
    end
    local system = molecule_system(molecule, coords, record_opts)
    write_system_blocks(handle, system, record_opts)
  end
  handle:close()
  return path
end

return XYZ
