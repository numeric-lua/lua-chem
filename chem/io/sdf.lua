-- MDL SDF / molfile (V2000) reader and writers.
--
-- Each record is one molecule: the atom block has x/y/z and the element
-- symbol, the bond block has 1-based atom indices and bond orders (4 is
-- aromatic and maps to order 1.5), and "M  CHG" lines carry formal charges.
-- `read` returns the first record; `read_all` returns every record in an SDF
-- file.  `write_molecule` serializes a 2-D Molecule, while `write` emits one
-- complete record per frame of a System.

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
    if order == 4 then order = 1.5 end
    topology:add_bond(i, j, order)
  end

  local properties
  local position = 5 + n_atoms + n_bonds
  while position <= #lines do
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
      position = position + 1
    else
      local name = line:match("^>%s*<([^>]+)>")
      if name then
        properties = properties or {}
        position = position + 1
        local values = {}
        while position <= #lines do
          local value_line = lines[position]
          if value_line:match("^>%s*<[^>]+>") or
             value_line:match("^%s*$") then
            break
          end
          values[#values + 1] = value_line
          position = position + 1
        end
        properties[name] = table.concat(values, "\n")
      else
        position = position + 1
      end
    end
  end
  if properties then topology.properties = properties end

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

function SDF.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(SDF.read(path, opts), opts)
end

function SDF.read_molecules(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  local result = {}
  for index, system in ipairs(SDF.read_all(path, opts)) do
    result[index] = Molecule.from_system(system, opts)
  end
  return result
end

local function bond_order(bond)
  if bond.aromatic or bond.order == 1.5 then return 4 end
  return math.floor((bond.order or 1) + 0.5)
end

local function write_charges(handle, charged)
  for start = 1, #charged, 8 do
    local slice = {}
    for position = start, math.min(start + 7, #charged) do
      slice[#slice + 1] = charged[position]
    end
    handle:write(string.format("M  CHG%3d", #slice))
    for _, pair in ipairs(slice) do
      handle:write(string.format("%4d%4d", pair[1], pair[2]))
    end
    handle:write("\n")
  end
end

local function write_properties(handle, properties)
  if not properties then return end
  local keys = {}
  for key in pairs(properties) do keys[#keys + 1] = key end
  table.sort(keys, function(a, b) return tostring(a) < tostring(b) end)
  for _, key in ipairs(keys) do
    local value = tostring(properties[key]):gsub("\r\n", "\n"):gsub("\r", "\n")
    handle:write(">  <", tostring(key), ">\n", value, "\n\n")
  end
end

local function write_record(handle, molecule, coords, opts)
  handle:write((opts.name or molecule.name or "molecule"):gsub("\n", " "), "\n")
  handle:write("  lua-chem\n\n")
  handle:write(string.format("%3d%3d  0  0  0  0  0  0  0  0999 V2000\n",
    molecule.n_atoms, #molecule.bonds))
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    handle:write(string.format(
      "%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0\n",
      coords[index][1], coords[index][2], coords[index][3] or 0, atom.symbol))
  end
  for _, bond in ipairs(molecule.bonds) do
    handle:write(string.format("%3d%3d%3d  0  0  0  0\n", bond.i, bond.j,
      bond_order(bond)))
  end
  local charged = {}
  for index = 1, molecule.n_atoms do
    local charge = molecule:atom(index).charge or 0
    if charge ~= 0 then charged[#charged + 1] = { index, charge } end
  end
  write_charges(handle, charged)
  handle:write("M  END\n")
  write_properties(handle, opts.properties or molecule.properties)
  handle:write("$$$$\n")
end

-- Write a Molecule (not a System) as one SDF record.  Coordinates default to
-- chem.layout.compute(molecule); a third coordinate is written when present
-- (otherwise z defaults to 0 for 2-D layout tables).
function SDF.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  if not coords then
    coords = require("chem.layout").compute(molecule)
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.sdf: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  write_record(handle, molecule, coords, opts)
  handle:close()
  return path
end

local function record_molecule(item)
  if type(item) ~= "table" then return nil end
  if type(item.molecule) == "table" then return item.molecule end
  if type(item.atoms) == "table" then return item end
  return nil
end

-- Write a list of Molecules (or { molecule, coords, title, properties }
-- records) as appended SDF records.
function SDF.write_molecules(path, records, opts)
  opts = opts or {}
  if type(records) ~= "table" then
    error("chem.io.sdf: write_molecules needs a list", 3)
  end
  if #records == 0 then
    error("chem.io.sdf: write_molecules needs a non-empty list", 3)
  end
  for index, item in ipairs(records) do
    local molecule = record_molecule(item)
    if not molecule then
      error(string.format(
        "chem.io.sdf: record %d needs a Molecule", index), 3)
    end
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.sdf: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  for _, item in ipairs(records) do
    local molecule = record_molecule(item)
    local coords, record_opts = nil, {}
    for key, value in pairs(opts) do record_opts[key] = value end
    if type(item.molecule) == "table" then
      coords = item.coords
      if item.title ~= nil then record_opts.name = item.title end
      if item.properties ~= nil then record_opts.properties = item.properties end
    end
    if coords == nil then
      coords = require("chem.layout").compute(molecule)
    end
    write_record(handle, molecule, coords, record_opts)
  end
  handle:close()
  return path
end

-- Write a System as SDF: one V2000 record per frame, coordinates in
-- Angstrom, bond order 4 for aromatic/order-1.5 bonds, and M CHG lines.
function SDF.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.sdf: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.sdf: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.sdf: system has no atoms", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.sdf: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  local topology = system.topology
  local title = tostring(opts.title or topology.title or "molecule")
  title = title:gsub("[\r\n]+", " ")
  local charged = {}
  for index = 1, topology.n_atoms do
    local charge = topology.atoms[index].charge or 0
    if charge ~= 0 then charged[#charged + 1] = { index, charge } end
  end

  for frame_index = 1, system:n_frames() do
    handle:write(title, "\n")
    handle:write("  lua-chem\n\n")
    handle:write(string.format("%3d%3d  0  0  0  0  0  0  0  0999 V2000\n",
      topology.n_atoms, #topology.bonds))
    for index, atom in ipairs(topology.atoms) do
      local x, y, z = system:position(frame_index, index)
      handle:write(string.format(
        "%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0\n",
        x, y, z, atom.symbol or "X"))
    end
    for _, bond in ipairs(topology.bonds) do
      handle:write(string.format("%3d%3d%3d  0  0  0  0\n",
        bond.i, bond.j, bond_order(bond)))
    end
    write_charges(handle, charged)
    handle:write("M  END\n")
    write_properties(handle, opts.properties or topology.properties)
    handle:write("$$$$\n")
  end
  handle:close()
  return path
end

return SDF
