-- GROMACS GRO reader.
--
-- GRO coordinates are in nanometres; they are converted to Angstrom here.
-- The format is fixed-width and has no element column, so the element comes
-- from the atom name with the usual ion/protein heuristics.  A file with
-- several frames is a trajectory: each frame is a title, a count, the atom
-- lines, and a box line.

local Structure = require("chem.structure")
local Element = require("chem.element")

local GRO = {}

function GRO.parse(text, opts)
  opts = opts or {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end

  local topology, frames = nil, {}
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
    -- Skip the box line.
    if position <= #lines and lines[position]:match("^%s*[-%d%.]+%s+[-%d%.]+") then
      position = position + 1
    end
  end

  if not topology or #frames == 0 then
    error("chem.io.gro: no atoms found", 3)
  end

  local system = Structure.System.new(topology)
  for index, frame in ipairs(frames) do
    if #frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.gro: frame %d has %d coordinates for %d atoms",
        index, #frame, topology.n_atoms), 3)
    end
    system:add_frame(frame)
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

return GRO
