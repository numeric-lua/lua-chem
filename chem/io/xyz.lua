-- XYZ coordinate reader.  Each block is "<n>\n<comment>\n<n atom lines>"; a
-- file with several blocks becomes a multi-frame System.

local Structure = require("chem.structure")
local Element = require("chem.element")

local XYZ = {}

function XYZ.parse(text, opts)
  opts = opts or {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end

  local topology, frames, comments = nil, {}, {}
  local position, comment = 1, nil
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
      comment = lines[position + 1] or ""
      position = position + 2
      local frame = {}
      for i = 1, count do
        local line = lines[position + i - 1]
        if not line or line:match("^%s*$") then
          error("chem.io.xyz: truncated frame", 3)
        end
        local symbol, x, y, z = line:match("^%s*(%a%a?)%s+(%S+)%s+(%S+)%s+(%S+)")
        if not symbol then
          error("chem.io.xyz: malformed atom line '" .. line .. "'", 3)
        end
        local element = Element.get(symbol)
        if not element then
          error("chem.io.xyz: unknown element '" .. symbol .. "'", 3)
        end
        if not topology then
          topology = Structure.Topology.new({ format = "xyz", source = opts.source })
          topology.title = comment
        end
        if #frames == 0 then
          topology:add_atom({
            name = element.symbol,
            element = element,
            residue_name = "MOL",
            chain = "A",
            resseq = 1,
            hetero = true,
          })
        end
        frame[#frame + 1] = { tonumber(x), tonumber(y), tonumber(z) }
      end
      position = position + count
      frames[#frames + 1] = frame
      comments[#comments + 1] = comment
    end
  end

  if not topology or #frames == 0 then
    error("chem.io.xyz: no atoms found", 3)
  end

  local system = Structure.System.new(topology)
  for index, frame in ipairs(frames) do
    if #frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.xyz: frame %d has %d atoms, expected %d",
        index, #frame, topology.n_atoms), 3)
    end
    system:add_frame(frame, { comment = comments[index] })
  end
  return system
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

function XYZ.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(XYZ.read(path, opts), opts)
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
  handle:close()
  return path
end

-- Write a Molecule as one XYZ block.  Coordinates default to
-- chem.layout.compute(molecule); implicit hydrogens are not materialized.
function XYZ.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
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
  return XYZ.write(path, system, opts)
end

return XYZ
