-- Big-endian binary helpers shared by the XDR-style readers (XTC, NetCDF).
--
-- Positions are 1-based byte indices into the Lua string.  IEEE-754 values are
-- big-endian on disk and little-endian in memory on x86-64, so the byte order
-- is reversed before the cast.

local ffi = require("ffi")

local Binary = {}

function Binary.uint(data, position, size)
  local value = 0
  for offset = 0, size - 1 do
    value = value * 256 + data:byte(position + offset)
  end
  return value
end

function Binary.int(data, position, size)
  local value = Binary.uint(data, position, size)
  local limit = 2 ^ (size * 8 - 1)
  if value >= limit then value = value - 2 * limit end
  return value
end

function Binary.float(data, position)
  local buffer = ffi.new("uint8_t[4]")
  for index = 0, 3 do buffer[index] = data:byte(position + 3 - index) end
  return ffi.cast("const float*", buffer)[0]
end

function Binary.double(data, position)
  local buffer = ffi.new("uint8_t[8]")
  for index = 0, 7 do buffer[index] = data:byte(position + 7 - index) end
  return ffi.cast("const double*", buffer)[0]
end

return Binary
