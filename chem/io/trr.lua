-- GROMACS TRR trajectory reader (uncompressed coordinates).
--
-- Validated against the GROMACS 2020-era files shipped with nglview: each
-- frame begins with magic 1993, a version, the "GMX_trn_file" title, a 40-byte
-- prologue (which repeats the coordinate byte count), then natoms, step, a
-- reserved integer, time, lambda, the box matrix and, finally, 3*natoms
-- float32 coordinates.  Older TRR variants that omit the title header are
-- rejected with a clear error rather than misread.
--
-- TRR has no topology: pass opts.topology, like DCD and XTC.  Coordinates and
-- the box are converted from nm to Angstrom.

local Binary = require("chem.io.binary")
local Structure = require("chem.structure")

local TRR = {}

local MAGIC = 1993
local PROLOGUE = 40

local function box_from(vec)
  local a = { vec[1] * 10, vec[2] * 10, vec[3] * 10 }
  local b = { vec[4] * 10, vec[5] * 10, vec[6] * 10 }
  local c = { vec[7] * 10, vec[8] * 10, vec[9] * 10 }
  local function length(v)
    return math.sqrt(v[1] * v[1] + v[2] * v[2] + v[3] * v[3])
  end
  local function angle(u, v)
    local dot = u[1] * v[1] + u[2] * v[2] + u[3] * v[3]
    local denominator = length(u) * length(v)
    if denominator == 0 then return 90 end
    local cosine = math.max(-1, math.min(1, dot / denominator))
    return math.deg(math.acos(cosine))
  end
  return {
    a = length(a), b = length(b), c = length(c),
    alpha = angle(b, c), beta = angle(a, c), gamma = angle(a, b),
  }
end

function TRR.parse(data, opts)
  opts = opts or {}
  if #data < 128 then
    error("chem.io.trr: file is too short", 3)
  end

  local topology
  if opts.topology then
    if type(opts.topology) == "string" then
      local chem = require("chem")
      if opts.topology:match("%.prmtop$") or opts.topology:match("%.parm7$") or
         opts.topology:match("%.psf$") or opts.topology:match("%.top$") then
        topology = chem.load_topology(opts.topology)
      else
        topology = chem.load(opts.topology).topology:clone()
      end
    elseif opts.topology.topology then
      topology = opts.topology.topology:clone()
    else
      topology = opts.topology:clone()
    end
  else
    error("chem.io.trr: TRR has no topology; pass opts.topology", 3)
  end

  local frames, boxes, times, steps = {}, {}, {}, {}
  local position = 1
  local natoms
  while position + 120 <= #data do
    local magic = Binary.int(data, position, 4)
    if magic ~= MAGIC then
      error(string.format("chem.io.trr: bad frame magic at byte %d",
        position - 1), 3)
    end
    local title_length = Binary.int(data, position + 8, 4)
    if title_length < 0 or title_length > 256 then
      error("chem.io.trr: unsupported title length (old TRR layout?)", 3)
    end
    local prologue = position + 12 + title_length +
      ((4 - (title_length % 4)) % 4)

    local count = Binary.int(data, prologue + 40, 4)
    if natoms and count ~= natoms then
      error("chem.io.trr: frame atom count changed", 3)
    end
    natoms = count
    local repeated = Binary.int(data, prologue + 28, 4)
    if repeated ~= 0 and repeated ~= natoms * 12 then
      error(string.format(
        "chem.io.trr: coordinate byte count %d does not match %d atoms",
        repeated, natoms), 3)
    end

    steps[#steps + 1] = Binary.int(data, prologue + 44, 4)
    times[#times + 1] = Binary.float(data, prologue + 52)
    local box = {}
    for index = 1, 9 do
      box[index] = Binary.float(data, prologue + 60 + (index - 1) * 4)
    end
    boxes[#boxes + 1] = box_from(box)

    local coordinates = {}
    local start = prologue + 96
    for index = 1, natoms * 3 do
      coordinates[index] = Binary.float(data, start + (index - 1) * 4) * 10
    end
    frames[#frames + 1] = coordinates
    position = start + natoms * 12
  end

  if #frames == 0 then
    error("chem.io.trr: no frames found", 3)
  end
  if topology.n_atoms ~= natoms then
    error(string.format(
      "chem.io.trr: trajectory has %d atoms but the topology has %d",
      natoms, topology.n_atoms), 3)
  end

  local system = Structure.System.new(topology)
  for index, coordinates in ipairs(frames) do
    local frame = {}
    for atom = 1, natoms do
      local offset = 3 * atom - 2
      frame[atom] = { coordinates[offset], coordinates[offset + 1],
        coordinates[offset + 2] }
    end
    system:add_frame(frame, { time = times[index], box = boxes[index] })
  end
  system.steps = steps
  return system
end

function TRR.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.trr: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local data = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return TRR.parse(data, opts)
end

return TRR
