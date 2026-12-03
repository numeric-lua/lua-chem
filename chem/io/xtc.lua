-- GROMACS XTC trajectory reader.
--
-- XTC stores compressed float coordinates.  Each frame is
--   magic(1995), natoms, step, time, box[9], count, compressed block
-- and the compressed block either holds raw floats (nine atoms or fewer) or
-- the 3dfcoord encoding: precision, minint[3], maxint[3], smallidx, byte
-- length, then a bit stream of mixed-radix integers.
--
-- The decoder below follows the published GROMACS 3dfcoord algorithm.  XTC
-- has no topology, so opts.topology (a System or a path) is required, exactly
-- like the DCD reader.  Coordinates and box are converted from nm to A.

local Binary = require("chem.io.binary")
local Structure = require("chem.structure")

local XTC = {}

local MAGIC = 1995
local FIRSTIDX = 9
local LASTIDX = 72

-- GROMACS' magicints[]: about 2^(index/3), the number of distinct values the
-- small-integer coder can represent at each index.
local MAGICINTS = {
  8, 10, 12, 16, 20, 25, 32, 40, 50, 64,
  80, 101, 128, 161, 203, 256, 322, 406, 512, 645,
  812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501,
  8192, 10321, 13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570,
  104031, 131072, 165140, 208063, 262144, 330280, 416127, 524287, 660561,
  832255, 1048576, 1321122, 1664510, 2097152, 2642245, 3329021, 4194304,
  5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
}
-- Index in MAGICINTS starts at FIRSTIDX, mirroring C's magicints[9].
local magic = {}
for offset, value in ipairs(MAGICINTS) do
  magic[FIRSTIDX + offset - 1] = value
end

local function bits_needed(range)
  local power, bits = 1, 0
  while range >= power and bits < 32 do
    bits = bits + 1
    power = power * 2
  end
  return bits
end

-- Bits needed for a mixed-radix number with the given component ranges.
local function bits_for_sizes(sizes)
  local bytes = { 1 }
  for index = 1, #sizes do
    local carry = 0
    for byte = 1, #bytes do
      local value = bytes[byte] * sizes[index] + carry
      bytes[byte] = value % 256
      carry = math.floor(value / 256)
    end
    while carry ~= 0 do
      bytes[#bytes + 1] = carry % 256
      carry = math.floor(carry / 256)
    end
  end
  local top = bytes[#bytes]
  local power, high = 1, 0
  while top >= power do
    high = high + 1
    power = power * 2
  end
  return high + (#bytes - 1) * 8
end

local BitReader = {}
BitReader.__index = BitReader

local function bit_reader(bytes)
  return setmetatable({ bytes = bytes, bit = 0 }, BitReader)
end

function BitReader:read(count)
  local value = 0
  for _ = 1, count do
    local byte = self.bytes:byte(math.floor(self.bit / 8) + 1) or 0
    local shift = 7 - (self.bit % 8)
    value = value * 2 + math.floor(byte / 2 ^ shift) % 2
    self.bit = self.bit + 1
  end
  return value
end

-- Mixed-radix decoding of `count` integers packed into `bits` bits.
local function decode_ints(reader, count, bits, sizes)
  local bytes = {}
  while bits > 8 do
    bytes[#bytes + 1] = reader:read(8)
    bits = bits - 8
  end
  if bits > 0 then
    bytes[#bytes + 1] = reader:read(bits)
  end
  local big = 0
  for index = #bytes, 1, -1 do
    big = big * 256 + bytes[index]
  end
  local values = {}
  for index = count, 2, -1 do
    local quotient = math.floor(big / sizes[index])
    values[index] = big - quotient * sizes[index]
    big = quotient
  end
  values[1] = big
  return values
end

-- Decompresses one frame's coordinate block starting at `position` (1-based).
local function decompress(data, position, natoms)
  local coordinates = {}
  if natoms <= 9 then
    for index = 1, natoms * 3 do
      coordinates[index] = Binary.float(data, position + (index - 1) * 4)
    end
    return coordinates, position + natoms * 12
  end

  local precision = Binary.float(data, position)
  position = position + 4
  local minint, maxint, sizeint = {}, {}, {}
  for axis = 1, 3 do
    minint[axis] = Binary.int(data, position, 4)
    position = position + 4
  end
  for axis = 1, 3 do
    maxint[axis] = Binary.int(data, position, 4)
    position = position + 4
  end
  for axis = 1, 3 do
    sizeint[axis] = maxint[axis] - minint[axis] + 1
  end

  local bitsize, bitsizeint
  if sizeint[1] > 0xffffff or sizeint[2] > 0xffffff or
     sizeint[3] > 0xffffff then
    bitsize = 0
    bitsizeint = {
      bits_needed(sizeint[1]), bits_needed(sizeint[2]), bits_needed(sizeint[3]),
    }
  else
    bitsize = bits_for_sizes(sizeint)
  end

  local smallidx = Binary.int(data, position, 4)
  position = position + 4
  local bufsize = Binary.int(data, position, 4)
  position = position + 4
  local bytes = data:sub(position, position + bufsize - 1)
  position = position + bufsize
  position = position + (4 - (bufsize % 4)) % 4

  local reader = bit_reader(bytes)
  local scale = 10 / precision

  local smallnum = magic[smallidx] / 2
  local smaller = magic[math.max(FIRSTIDX, smallidx - 1)] / 2
  local sizesmall = { magic[smallidx], magic[smallidx], magic[smallidx] }

  local function emit(target, coordinate)
    target[#target + 1] = coordinate[1] * scale
    target[#target + 1] = coordinate[2] * scale
    target[#target + 1] = coordinate[3] * scale
  end

  local atom = 0
  local run = 0
  while atom < natoms do
    local coordinate
    if bitsize == 0 then
      coordinate = {
        reader:read(bitsizeint[1]), reader:read(bitsizeint[2]),
        reader:read(bitsizeint[3]),
      }
    else
      coordinate = decode_ints(reader, 3, bitsize, sizeint)
    end
    atom = atom + 1
    for axis = 1, 3 do coordinate[axis] = coordinate[axis] + minint[axis] end

    local previous = { coordinate[1], coordinate[2], coordinate[3] }
    local flag = reader:read(1)
    local is_smaller = 0
    if flag == 1 then
      run = reader:read(5)
      is_smaller = run % 3
      run = run - is_smaller
      is_smaller = is_smaller - 1
    end

    if run > 0 then
      for offset = 0, run - 1, 3 do
        local delta = decode_ints(reader, 3, smallidx, sizesmall)
        atom = atom + 1
        for axis = 1, 3 do
          delta[axis] = delta[axis] + previous[axis] - smallnum
        end
        if offset == 0 then
          -- The encoder swapped the first two atoms of a water-like run.
          -- Undo it: `previous` is the decoded second atom and `delta` now
          -- holds the stored first one, so emit second then first.
          previous, delta = delta, previous
          emit(coordinates, previous)
          emit(coordinates, delta)
        else
          previous = delta
          emit(coordinates, delta)
        end
      end
    else
      emit(coordinates, previous)
    end

    smallidx = smallidx + is_smaller
    if is_smaller < 0 then
      smallnum = smaller
      if smallidx > FIRSTIDX then
        smaller = magic[smallidx - 1] / 2
      else
        smaller = 0
      end
    elseif is_smaller > 0 then
      smaller = smallnum
      smallnum = magic[smallidx] / 2
    end
    sizesmall = { magic[smallidx], magic[smallidx], magic[smallidx] }
  end

  return coordinates, position
end

local function box_from(vec)
  -- GROMACS box vectors are in nm; convert to Angstrom and derive the cell.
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

function XTC.parse(data, opts)
  opts = opts or {}
  if #data < 56 then
    error("chem.io.xtc: file is too short", 3)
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
    error("chem.io.xtc: XTC has no topology; pass opts.topology", 3)
  end

  local frames, boxes, times, steps = {}, {}, {}, {}
  local position = 1
  local natoms
  while position + 52 <= #data do
    local magic = Binary.int(data, position, 4)
    if magic ~= MAGIC then
      error(string.format("chem.io.xtc: bad frame magic at byte %d",
        position - 1), 3)
    end
    local count = Binary.int(data, position + 4, 4)
    if natoms and count ~= natoms then
      error("chem.io.xtc: frame atom count changed", 3)
    end
    natoms = count
    steps[#steps + 1] = Binary.int(data, position + 8, 4)
    times[#times + 1] = Binary.float(data, position + 12)

    local box = {}
    for index = 1, 9 do
      box[index] = Binary.float(data, position + 16 + (index - 1) * 4)
    end
    boxes[#boxes + 1] = box_from(box)

    local stored = Binary.int(data, position + 52, 4)
    if stored ~= natoms then
      error(string.format(
        "chem.io.xtc: frame stores %d atoms but the header says %d",
        stored, natoms), 3)
    end

    local coordinates, next_position = decompress(data, position + 56, natoms)
    frames[#frames + 1] = coordinates
    position = next_position
  end

  if #frames == 0 then
    error("chem.io.xtc: no frames found", 3)
  end
  if topology.n_atoms ~= natoms then
    error(string.format(
      "chem.io.xtc: trajectory has %d atoms but the topology has %d",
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

function XTC.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.xtc: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local data = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return XTC.parse(data, opts)
end

return XTC
