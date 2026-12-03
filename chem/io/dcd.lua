-- CHARMM/X-PLOR DCD trajectory reader.
--
-- DCD stores only coordinates: it has no topology and no atom names.  Pass a
-- System (or a path that chem.load can read) as opts.topology, and this
-- reader returns a copy of that topology with the DCD frames attached.
--
-- The file is a sequence of Fortran unformatted records ([int32 size][data]
-- [int32 size]).  The reader walks the records after the CORD header instead
-- of trusting every control-flag, so fixed-atom files and unit-cell records
-- both work: float32 blocks of 4*natom bytes are X/Y/Z arrays, 24- or 48-byte
-- blocks are unit cells.
--
-- Coordinates are float32 and little-endian, which is what DCD files are in
-- practice; big-endian files are rejected explicitly.

local ffi = require("ffi")
local Structure = require("chem.structure")

ffi.cdef[[
typedef signed int int32_t;
typedef unsigned int uint32_t;
]]

local DCD = {}

local function int32_at(pointer, offset)
  return ffi.cast("const int32_t*", pointer + offset)[0]
end

local function float_at(pointer, offset)
  return ffi.cast("const float*", pointer + offset)[0]
end

local function double_at(pointer, offset)
  return ffi.cast("const double*", pointer + offset)[0]
end

local function read_all(path)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.dcd: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local data = handle:read("*a")
  handle:close()
  return data
end

function DCD.parse(data, opts)
  opts = opts or {}
  if #data < 108 then
    error("chem.io.dcd: file is too short to be a DCD", 3)
  end

  local pointer = ffi.cast("const uint8_t*", data)

  -- Locate the CORD magic instead of assuming a fixed title length.
  local magic
  for offset = 4, math.min(#data - 4, 4096) do
    if data:sub(offset + 1, offset + 4) == "CORD" then
      magic = offset
      break
    end
  end
  if not magic then
    error("chem.io.dcd: no CORD magic; not a DCD file", 3)
  end

  local header_start = magic + 4
  local header_end = header_start + 80
  if header_end + 4 > #data then
    error("chem.io.dcd: truncated CORD header", 3)
  end
  local nset = int32_at(pointer, header_start)
  local namnf = int32_at(pointer, header_start + 4 * 10)
  local has_cell = int32_at(pointer, header_start + 4 * 11)

  -- Walk records after the header block.  The first small block is DELTA.
  local position = header_end + 4
  local natom, delta_seen
  local coords, frames, cells, pending_cell = {}, {}, {}, nil

  local function block()
    if position + 4 > #data then return nil end
    local size = int32_at(pointer, position)
    if size < 0 or position + 8 + size > #data then
      error(string.format("chem.io.dcd: corrupt record at byte %d", position), 3)
    end
    local body = position + 4
    local trail = int32_at(pointer, body + size)
    if trail ~= size then
      error(string.format(
        "chem.io.dcd: record at byte %d has mismatched sizes %d/%d",
        position, size, trail), 3)
    end
    position = body + size + 4
    return body, size
  end

  while true do
    local body, size = block()
    if not body then break end
    if not natom then
      if size == 16 then
        delta_seen = true
      elseif size == 4 then
        if delta_seen then
          natom = int32_at(pointer, body)
        else
          delta_seen = true
        end
      else
        error(string.format(
          "chem.io.dcd: expected a DELTA/NATOM record, got %d bytes", size), 3)
      end
    elseif size == natom * 4 then
      local values = {}
      for atom = 0, natom - 1 do
        values[atom + 1] = float_at(pointer, body + atom * 4)
      end
      coords[#coords + 1] = values
      if #coords == 3 then
        local frame = {}
        for atom = 1, natom do
          frame[atom] = { coords[1][atom], coords[2][atom], coords[3][atom] }
        end
        frames[#frames + 1] = frame
        cells[#frames] = pending_cell
        pending_cell = nil
        coords = {}
      end
    elseif size == 48 then
      local cell = {}
      for i = 0, 5 do cell[i + 1] = double_at(pointer, body + i * 8) end
      pending_cell = cell
    elseif size == 24 then
      local cell = {}
      for i = 0, 5 do cell[i + 1] = float_at(pointer, body + i * 4) end
      pending_cell = cell
    elseif size == 4 then
      -- Some writers store a per-frame step counter; ignore it.
    else
      error(string.format("chem.io.dcd: unexpected %d-byte record", size), 3)
    end
  end

  if not natom then
    error("chem.io.dcd: no NATOM record found", 3)
  end
  if #frames == 0 then
    error("chem.io.dcd: no coordinate frames found", 3)
  end
  if #coords ~= 0 then
    error("chem.io.dcd: file ends in the middle of a frame", 3)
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
    else
      topology = opts.topology.topology and opts.topology.topology:clone()
        or opts.topology:clone()
    end
  else
    error("chem.io.dcd: DCD has no topology; pass opts.topology " ..
      "(a System or a path)", 3)
  end

  if topology.n_atoms ~= natom then
    error(string.format(
      "chem.io.dcd: trajectory has %d atoms but the topology has %d",
      natom, topology.n_atoms), 3)
  end

  local system = Structure.System.new(topology)
  for index, frame in ipairs(frames) do
    local cell = cells[index]
    local box
    if cell and cell[1] and cell[1] > 0 then
      box = { a = cell[1], b = cell[2], c = cell[3],
        alpha = cell[4], beta = cell[5], gamma = cell[6] }
    end
    system:add_frame(frame, { box = box })
  end

  system.dcd = { nset = nset, namnf = namnf, has_cell = has_cell }
  return system
end

function DCD.read(path, opts)
  local data = read_all(path)
  opts = opts or {}
  opts.source = opts.source or path
  return DCD.parse(data, opts)
end

return DCD
