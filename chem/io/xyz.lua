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

  local topology, frames = nil, {}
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
    system:add_frame(frame)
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

return XYZ
