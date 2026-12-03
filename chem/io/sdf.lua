-- MDL SDF / molfile (V2000) reader.
--
-- Each record is one molecule: the atom block has x/y/z and the element
-- symbol, the bond block has 1-based atom indices and bond orders, and
-- "M  CHG" lines carry formal charges.  `read` returns the first record;
-- `read_all` returns every record in an SDF file.

local Structure = require("chem.structure")
local Element = require("chem.element")

local SDF = {}

local function number_field(line, first, last)
  return tonumber(line:sub(first, last))
end

local function parse_record(lines, opts)
  if #lines < 4 then
    error("chem.io.sdf: truncated record", 3)
  end
  local name = lines[1]:gsub("%s+$", "")
  local counts = lines[4]
  local n_atoms = number_field(counts, 1, 3)
  local n_bonds = number_field(counts, 4, 6)
  if not n_atoms or not n_bonds then
    error("chem.io.sdf: malformed counts line '" .. counts .. "'", 3)
  end

  local topology = Structure.Topology.new({ format = "sdf", source = opts.source })
  topology.title = name
  local frame = {}

  for i = 1, n_atoms do
    local line = lines[4 + i]
    if not line then
      error("chem.io.sdf: atom block is truncated", 3)
    end
    local x = number_field(line, 1, 10)
    local y = number_field(line, 11, 20)
    local z = number_field(line, 21, 30)
    local symbol = line:sub(32, 34):gsub("%s", "")
    if not x or not y or not z then
      error("chem.io.sdf: malformed atom line '" .. line .. "'", 3)
    end
    topology:add_atom({
      name = symbol .. i,
      element = Element.get(symbol),
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
      hetero = true,
    })
    frame[i] = { x, y, z }
  end

  for bond = 1, n_bonds do
    local line = lines[4 + n_atoms + bond]
    if not line then
      error("chem.io.sdf: bond block is truncated", 3)
    end
    local i = number_field(line, 1, 3)
    local j = number_field(line, 4, 6)
    local order = number_field(line, 7, 9)
    topology:add_bond(i, j, order)
  end

  for position = 5 + n_atoms + n_bonds, #lines do
    local line = lines[position]
    local count, rest = line:match("^M%s+CHG%s+(%d+)%s*(.*)$")
    if count then
      local values = {}
      for token in rest:gmatch("%S+") do values[#values + 1] = tonumber(token) end
      for pair = 1, tonumber(count) do
        local atom = values[2 * pair - 1]
        local charge = values[2 * pair]
        if atom and charge and topology.atoms[atom] then
          topology.atoms[atom].charge = charge
        end
      end
    end
  end

  return topology, frame
end

local function trim_trailing_blank(lines)
  while #lines > 0 and lines[#lines]:gsub("%s", "") == "" do
    lines[#lines] = nil
  end
  return lines
end

local function parse_text(text, opts)
  local records, current = {}, {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    if line:gsub("%s+$", "") == "$$$$" then
      trim_trailing_blank(current)
      if #current > 0 then records[#records + 1] = current end
      current = {}
    else
      current[#current + 1] = line
    end
  end
  trim_trailing_blank(current)
  if #current > 0 then
    records[#records + 1] = current
  end
  if #records == 0 then
    error("chem.io.sdf: no records found", 3)
  end

  local systems = {}
  for _, lines in ipairs(records) do
    local topology, frame = parse_record(lines, opts)
    local system = Structure.System.new(topology)
    system:add_frame(frame)
    systems[#systems + 1] = system
  end
  return systems
end

function SDF.parse(text, opts)
  opts = opts or {}
  return parse_text(text, opts)[1]
end

function SDF.read_all(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.sdf: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return parse_text(text, opts)
end

function SDF.read(path, opts)
  return SDF.read_all(path, opts)[1]
end

return SDF
