-- NetCDF classic (CDF-1 and CDF-2) reader.
--
-- Implements the on-disk format rather than binding libnetcdf: header parsing
-- (dimensions, global attributes, variables), fixed-size variables and record
-- variables with the interleaved record stride.  Byte order is big-endian, as
-- the format requires.
--
-- Amber trajectories store `coordinates(frame, atom, spatial)` as a float
-- record variable; `NetCDF.trajectory` turns that into a System when given a
-- topology, like the DCD reader.

local ffi = require("ffi")
local Structure = require("chem.structure")

local NetCDF = {}

local TAG = { DIMENSION = 10, VARIABLE = 11, ATTRIBUTE = 12 }
local TYPE = {
  BYTE = 1, CHAR = 2, SHORT = 3, INT = 4, FLOAT = 5, DOUBLE = 6,
}
local TYPE_SIZE = { [1] = 1, [2] = 1, [3] = 2, [4] = 4, [5] = 4, [6] = 8 }

local function load(path)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.netcdf: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local data = handle:read("*a")
  handle:close()
  return data
end

local Reader = {}
Reader.__index = Reader

-- NetCDF stores every header integer big-endian.
local function be_uint(data, position, size)
  local value = 0
  for offset = 1, size do
    value = value * 256 + data:byte(position + offset)
  end
  return value
end

local function be_int(data, position, size)
  local value = be_uint(data, position, size)
  local limit = 2 ^ (size * 8 - 1)
  if value >= limit then value = value - 2 * limit end
  return value
end

-- IEEE-754 values are big-endian on disk and little-endian in memory here.
local function be_float(data, position)
  local buffer = ffi.new("uint8_t[4]")
  for index = 0, 3 do buffer[index] = data:byte(position + 3 - index) end
  return ffi.cast("const float*", buffer)[0]
end

local function be_double(data, position)
  local buffer = ffi.new("uint8_t[8]")
  for index = 0, 7 do buffer[index] = data:byte(position + 7 - index) end
  return ffi.cast("const double*", buffer)[0]
end

local function read_int(reader)
  local value = be_int(reader.data, reader.position, reader.int_size)
  reader.position = reader.position + reader.int_size
  return value
end

local function read_name(reader)
  local length = read_int(reader)
  local name = reader.data:sub(reader.position + 1, reader.position + length)
  reader.position = reader.position + length
  reader.position = reader.position + (4 - (length % 4)) % 4
  return name
end

local function decode(reader, type_id, count)
  local size = TYPE_SIZE[type_id]
  if not size then
    error("chem.io.netcdf: unsupported type id " .. tostring(type_id), 3)
  end
  local data, position = reader.data, reader.position + 1
  local values = {}
  if type_id == TYPE.FLOAT then
    for index = 0, count - 1 do
      values[#values + 1] = be_float(data, position + index * 4)
    end
  elseif type_id == TYPE.DOUBLE then
    for index = 0, count - 1 do
      values[#values + 1] = be_double(data, position + index * 8)
    end
  elseif type_id == TYPE.INT then
    for index = 0, count - 1 do
      values[#values + 1] = be_int(data, position + index * 4, 4)
    end
  elseif type_id == TYPE.SHORT then
    for index = 0, count - 1 do
      values[#values + 1] = be_int(data, position + index * 2, 2)
    end
  elseif type_id == TYPE.BYTE then
    for index = 0, count - 1 do
      values[#values + 1] = data:byte(position + index)
    end
  else
    for index = 0, count - 1 do
      values[#values + 1] = data:byte(position + index)
    end
  end
  local bytes = count * size
  reader.position = reader.position + bytes + (4 - (bytes % 4)) % 4
  return values
end

local function read_attributes(reader)
  local tag = read_int(reader)
  if tag == 0 then return {} end
  if tag ~= TAG.ATTRIBUTE then
    error("chem.io.netcdf: expected an attribute list", 3)
  end
  local count = read_int(reader)
  local attributes, named = {}, {}
  for _ = 1, count do
    local attribute = {
      name = read_name(reader),
      type = read_int(reader),
    }
    local length = read_int(reader)
    attribute.values = decode(reader, attribute.type, length)
    attributes[#attributes + 1] = attribute
    named[attribute.name] = attribute
  end
  return attributes, named
end

function NetCDF.open(path)
  local data = load(path)
  if #data < 8 then
    error("chem.io.netcdf: file is too short", 3)
  end
  local magic = data:sub(1, 4)
  if magic:sub(1, 3) ~= "CDF" then
    error("chem.io.netcdf: not a NetCDF file", 3)
  end
  local version = data:byte(4)
  if version ~= 1 and version ~= 2 then
    error("chem.io.netcdf: unsupported NetCDF version " .. tostring(version), 3)
  end

  local reader = setmetatable({
    data = data,
    position = 4,
    int_size = version == 2 and 8 or 4,
    dimensions = {},
    variables = {},
    attribute_lists = {},
  }, Reader)

  reader.numrecs = read_int(reader)

  local tag = read_int(reader)
  if tag ~= 0 then
    if tag ~= TAG.DIMENSION then
      error("chem.io.netcdf: expected a dimension list", 3)
    end
    local count = read_int(reader)
    for index = 1, count do
      reader.dimensions[index] = {
        name = read_name(reader),
        size = read_int(reader),
      }
    end
  end

  local global_attributes, named_attributes = read_attributes(reader)
  reader.attributes = global_attributes
  reader.attribute_by_name = named_attributes

  tag = read_int(reader)
  if tag ~= 0 then
    if tag ~= TAG.VARIABLE then
      error("chem.io.netcdf: expected a variable list", 3)
    end
    local count = read_int(reader)
    for index = 1, count do
      local variable = {
        name = read_name(reader),
        dimension_ids = {},
      }
      local dimensions = read_int(reader)
      for dimension = 1, dimensions do
        variable.dimension_ids[dimension] = read_int(reader)
      end
      variable.attributes = read_attributes(reader)
      variable.type = read_int(reader)
      variable.vsize = read_int(reader)
      variable.begin = read_int(reader)
      reader.variables[index] = variable
      reader.variables[variable.name] = variable
    end
  end

  reader.record_dimension = nil
  for index, dimension in ipairs(reader.dimensions) do
    if dimension.size == 0 then
      reader.record_dimension = index
      break
    end
  end

  reader.record_size = 0
  for _, variable in ipairs(reader.variables) do
    if reader:is_record(variable) then
      reader.record_size = reader.record_size + variable.vsize
    end
  end

  return reader
end

function Reader:is_record(variable)
  return self.record_dimension ~= nil and
    variable.dimension_ids[1] == self.record_dimension - 1
end

function Reader:shape(name)
  local variable = self.variables[name]
  if not variable then
    error("chem.io.netcdf: no variable '" .. tostring(name) .. "'", 3)
  end
  local shape = {}
  for position, id in ipairs(variable.dimension_ids) do
    local dimension = self.dimensions[id + 1]
    if not dimension then
      error("chem.io.netcdf: variable '" .. name .. "' has a bad dimension", 3)
    end
    if dimension.size == 0 then
      shape[position] = self.numrecs
    else
      shape[position] = dimension.size
    end
  end
  return shape
end

-- Reads every value of a variable into a flat array (row-major).
function Reader:read(name)
  local variable = self.variables[name]
  if not variable then
    error("chem.io.netcdf: no variable '" .. tostring(name) .. "'", 3)
  end
  local shape = self:shape(name)
  local count = 1
  for _, size in ipairs(shape) do count = count * size end

  local values = {}
  local saved = self.position
  if self:is_record(variable) then
    local per_record = count / math.max(shape[1], 1)
    for record = 0, shape[1] - 1 do
      self.position = variable.begin + record * self.record_size
      for _, value in ipairs(decode(self, variable.type, per_record)) do
        values[#values + 1] = value
      end
    end
  else
    self.position = variable.begin
    values = decode(self, variable.type, count)
  end
  self.position = saved
  return values, shape
end

-- Reads a trajectory written by Amber (coordinates as a float record variable).
function NetCDF.trajectory(path, opts)
  opts = opts or {}
  local reader = NetCDF.open(path)
  local name
  for _, candidate in ipairs({ "coordinates", "coord" }) do
    if reader.variables[candidate] then
      name = candidate
      break
    end
  end
  if not name then
    error("chem.io.netcdf: no coordinates variable", 3)
  end
  local shape = reader:shape(name)
  if #shape ~= 3 then
    error("chem.io.netcdf: coordinates must be (frame, atom, spatial)", 3)
  end
  local frames, atoms = shape[1], shape[2]
  if shape[3] ~= 3 then
    error("chem.io.netcdf: coordinates must have three spatial values", 3)
  end

  local flat = reader:read(name)

  local topology
  if opts.topology then
    if type(opts.topology) == "string" then
      topology = require("chem").load_topology(opts.topology)
    elseif opts.topology.topology then
      topology = opts.topology.topology:clone()
    else
      topology = opts.topology:clone()
    end
  else
    error("chem.io.netcdf: trajectories have no topology; pass opts.topology", 3)
  end
  if topology.n_atoms ~= atoms then
    error(string.format(
      "chem.io.netcdf: trajectory has %d atoms but the topology has %d",
      atoms, topology.n_atoms), 3)
  end

  local cell_lengths, cell_angles
  if reader.variables.cell_lengths then
    cell_lengths = reader:read("cell_lengths")
  end
  if reader.variables.cell_angles then
    cell_angles = reader:read("cell_angles")
  end
  local times
  if reader.variables.time then
    local raw = reader:read("time")
    times = raw
  end

  local system = Structure.System.new(topology)
  for frame = 0, frames - 1 do
    local coordinates = {}
    local base = frame * atoms * 3
    for atom = 1, atoms do
      local offset = base + (atom - 1) * 3 + 1
      coordinates[atom] = { flat[offset], flat[offset + 1], flat[offset + 2] }
    end
    local box
    if cell_lengths then
      local offset = frame * 3 + 1
      box = { a = cell_lengths[offset], b = cell_lengths[offset + 1],
        c = cell_lengths[offset + 2], alpha = 90, beta = 90, gamma = 90 }
      if cell_angles then
        box.alpha = cell_angles[offset]
        box.beta = cell_angles[offset + 1]
        box.gamma = cell_angles[offset + 2]
      end
    end
    system:add_frame(coordinates, {
      time = times and times[frame + 1] or nil,
      box = box,
    })
  end
  return system
end

function NetCDF.read(path, opts)
  return NetCDF.trajectory(path, opts)
end

return NetCDF
