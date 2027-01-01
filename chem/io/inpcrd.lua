-- Amber inpcrd coordinate reader and writer.
--
-- Layout: a title line, a line with NATOM (optionally followed by time), then
-- 3*NATOM floats (six per line) and an optional box: either three lengths or
-- six values (a, b, c, alpha, beta, gamma).  Coordinates are Angstrom.
--
-- inpcrd has no atom names, so pass opts.topology (a System or a path) to
-- attach the coordinates to a real topology.  The writer stores a single
-- frame; use opts.frame to choose one from a trajectory.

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
  local count_text, rest = lines[2]:match("^%s*(%d+)%s*(.*)$")
  local count = tonumber(count_text)
  if not count then
    error("chem.io.inpcrd: second line has no atom count", 3)
  end
  local time
  if rest and rest ~= "" then
    time = tonumber(rest)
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
      topology = require("chem").load_topology(opts.topology):clone()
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
  system:add_frame(frame, { box = box, time = time })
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

local function write_numbers(handle, values)
  for start = 1, #values, 6 do
    for index = start, math.min(start + 5, #values) do
      handle:write(string.format("%12.7f", values[index]))
    end
    handle:write("\n")
  end
end

local function all_right_angles(box)
  local function right(angle)
    return angle == nil or math.abs(angle - 90) < 1e-6
  end
  return right(box.alpha) and right(box.beta) and right(box.gamma)
end

-- Write one frame of a System as Amber inpcrd text (6F12.7 coordinates and
-- optional box).  The topology is not embedded, so pair the file with a
-- prmtop/PDB topology when reading.
function INPCRD.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.inpcrd: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.inpcrd: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.inpcrd: system has no atoms", 3)
  end
  local frame_index = opts.frame
  if frame_index == nil then
    if system:n_frames() > 1 then
      error("chem.io.inpcrd: write stores a single frame; pass opts.frame", 3)
    end
    frame_index = 1
  elseif type(frame_index) ~= "number" or
         frame_index ~= math.floor(frame_index) or
         frame_index < 1 or frame_index > system:n_frames() then
    error(string.format("chem.io.inpcrd: frame %s is out of range",
      tostring(frame_index)), 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.inpcrd: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  local topology = system.topology
  local title = tostring(opts.title or topology.title or "lua-chem")
  title = title:gsub("[\r\n]+", " "):sub(1, 80)
  handle:write(title, "\n")
  local time = opts.time
  if time == nil and system.times then time = system.times[frame_index] end
  if time ~= nil then
    handle:write(string.format("%6d %12.7E\n", system:n_atoms(), time))
  else
    handle:write(string.format("%6d\n", system:n_atoms()))
  end

  local values = {}
  for index = 1, system:n_atoms() do
    local x, y, z = system:position(frame_index, index)
    values[#values + 1] = x
    values[#values + 1] = y
    values[#values + 1] = z
  end
  write_numbers(handle, values)

  local box = opts.box
  if not box and system.boxes then box = system.boxes[frame_index] end
  if not box then box = topology.unit_cell end
  if box and box.a and box.b and box.c then
    local box_values = { box.a, box.b, box.c }
    if not all_right_angles(box) then
      box_values[#box_values + 1] = box.alpha or 90
      box_values[#box_values + 1] = box.beta or 90
      box_values[#box_values + 1] = box.gamma or 90
    end
    write_numbers(handle, box_values)
  end
  handle:close()
  return path
end

function INPCRD.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(INPCRD.read(path, opts), opts)
end

-- Write a Molecule as one inpcrd frame.  inpcrd stores no topology, so
-- reading a Molecule back requires opts.topology as usual.
function INPCRD.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.inpcrd: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.inpcrd: molecule has no atoms", 3)
  end
  if coords == nil then
    coords = require("chem.layout").compute(molecule)
  end
  if type(coords) ~= "table" then
    error("chem.io.inpcrd: coordinates must be a list", 3)
  end
  local topology = Structure.Topology.new({
    title = opts.title or molecule.name or "lua-chem",
    unit_cell = opts.box,
  })
  local frame = {}
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format(
        "chem.io.inpcrd: coordinates are missing atom %d", index), 3)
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
  return INPCRD.write(path, system, opts)
end

return INPCRD
