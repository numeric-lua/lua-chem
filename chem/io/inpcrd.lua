-- Amber inpcrd coordinate reader.
--
-- Layout: a title line, a line with NATOM (optionally followed by time), then
-- 3*NATOM floats (six per line) and an optional box: either three lengths or
-- six values (a, b, c, alpha, beta, gamma).  Coordinates are Angstrom.
--
-- inpcrd has no atom names, so pass opts.topology (a System or a path) to
-- attach the coordinates to a real topology.

local Structure = require("chem.structure")

local INPCRD = {}

function INPCRD.parse(text, opts)
  opts = opts or {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end
  if #lines < 2 then
    error("chem.io.inpcrd: file is too short", 3)
  end

  local title = lines[1]:gsub("%s+$", "")
  local count = tonumber(lines[2]:match("^%s*(%d+)"))
  if not count then
    error("chem.io.inpcrd: second line has no atom count", 3)
  end

  local numbers = {}
  for position = 3, #lines do
    for token in lines[position]:gmatch("[^%s]+") do
      local value = tonumber(token)
      if value then numbers[#numbers + 1] = value end
    end
  end

  if #numbers < count * 3 then
    error(string.format(
      "chem.io.inpcrd: found %d coordinates for %d atoms",
      #numbers, count), 3)
  end

  local frame = {}
  for atom = 1, count do
    frame[atom] = {
      numbers[3 * atom - 2], numbers[3 * atom - 1], numbers[3 * atom],
    }
  end

  local extra = #numbers - count * 3
  local box
  if extra >= 6 then
    box = { a = numbers[count * 3 + 1], b = numbers[count * 3 + 2],
      c = numbers[count * 3 + 3], alpha = numbers[count * 3 + 4],
      beta = numbers[count * 3 + 5], gamma = numbers[count * 3 + 6] }
  elseif extra >= 3 then
    box = { a = numbers[count * 3 + 1], b = numbers[count * 3 + 2],
      c = numbers[count * 3 + 3], alpha = 90, beta = 90, gamma = 90 }
  end

  local topology
  if opts.topology then
    if type(opts.topology) == "string" then
      topology = require("chem").load(opts.topology).topology:clone()
    elseif opts.topology.topology then
      topology = opts.topology.topology:clone()
    else
      topology = opts.topology:clone()
    end
    if topology.n_atoms ~= count then
      error(string.format(
        "chem.io.inpcrd: %d coordinates for a topology with %d atoms",
        count, topology.n_atoms), 3)
    end
  else
    error("chem.io.inpcrd: coordinates have no atom names; pass opts.topology", 3)
  end

  topology.title = title
  if box then topology.unit_cell = box end

  local system = Structure.System.new(topology)
  system:add_frame(frame, { box = box })
  return system
end

function INPCRD.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.inpcrd: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return INPCRD.parse(text, opts)
end

return INPCRD
