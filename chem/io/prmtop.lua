-- Amber prmtop topology reader.
--
-- prmtop is a text file of %FLAG/%FORMAT sections.  This reader decodes the
-- sections needed to build a Topology: POINTERS, ATOM_NAME, CHARGE, MASS,
-- AMBER_ATOM_TYPE, RESIDUE_LABEL, RESIDUE_POINTER, the two bond sections and
-- BOX_DIMENSIONS.  Charges are stored by Amber in units of 18.2223 times the
-- elementary charge and are converted to e here.
--
-- prmtop carries no coordinates: pair it with an inpcrd or a trajectory.

local Structure = require("chem.structure")
local Element = require("chem.element")

local PRMTOP = {}

local AMBER_CHARGE = 18.2223

local function decode_section(section)
  local format = section.format
  if not format then
    return {}
  end
  local count, kind, width = format:match("^%s*(%d+)([aAiIeEfF])(%d+)")
  if not count then
    -- e.g. "1a80" or a format with no explicit width
    local single, single_kind = format:match("^%s*(%d+)([aAiIeEfF])$")
    if single then
      count, kind, width = single, single_kind, 1
    else
      error("chem.io.prmtop: unsupported format '" .. format .. "'", 3)
    end
  end
  count = tonumber(count)
  width = tonumber(width)
  local values = {}
  for _, line in ipairs(section.lines) do
    for field = 0, count - 1 do
      local chunk = line:sub(field * width + 1, field * width + width)
      if chunk == "" then
        break
      end
      local lower = kind:lower()
      if lower == "a" then
        local text = chunk:gsub("^%s+", ""):gsub("%s+$", "")
        values[#values + 1] = text
      elseif lower == "i" then
        local number = tonumber(chunk)
        if number then values[#values + 1] = number end
      else
        local number = tonumber(chunk)
        if number then values[#values + 1] = number end
      end
    end
  end
  return values
end

local function section_map(lines)
  local sections, current = {}, nil
  for _, line in ipairs(lines) do
    local flag = line:match("^%%FLAG%s+(%S+)")
    if flag then
      current = { name = flag, lines = {}, format = nil }
      sections[#sections + 1] = current
      sections[flag] = current
    elseif current then
      local format = line:match("^%%FORMAT%s*%((.-)%)")
      if format then
        current.format = format
      elseif line:sub(1, 1) ~= "%" then
        current.lines[#current.lines + 1] = line
      end
    end
  end
  return sections
end

local function element_from_amber_type(amber_type)
  if not amber_type or amber_type == "" then return nil end
  local symbol = amber_type:gsub("[%d%+%-%.]", "")
  symbol = symbol:match("^[%a]+") or ""
  if symbol == "" then return nil end
  -- Amber distinguishes aromatic carbon "CA" from calcium "Ca" by case.
  local two = symbol:sub(1, 2)
  if #two == 2 and two:sub(1, 1):match("%u") and two:sub(2, 2):match("%l") then
    local element = Element.get(two)
    if element then return element end
  end
  return Element.get(symbol:sub(1, 1))
end

function PRMTOP.parse(text, opts)
  opts = opts or {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end
  local sections = section_map(lines)

  local function values(name)
    local section = sections[name]
    if not section then return {} end
    if not section.values then section.values = decode_section(section) end
    return section.values
  end

  local pointers = values("POINTERS")
  local natom = pointers[1]
  if not natom then
    error("chem.io.prmtop: missing POINTERS/NATOM", 3)
  end

  local names = values("ATOM_NAME")
  local charges = values("CHARGE")
  local masses = values("MASS")
  local types = values("AMBER_ATOM_TYPE")
  local labels = values("RESIDUE_LABEL")
  local residue_pointers = values("RESIDUE_POINTER")
  if #names ~= natom then
    error(string.format(
      "chem.io.prmtop: ATOM_NAME has %d names for %d atoms", #names, natom), 3)
  end
  if #residue_pointers ~= #labels then
    error(string.format(
      "chem.io.prmtop: %d residue pointers for %d labels",
      #residue_pointers, #labels), 3)
  end

  local topology = Structure.Topology.new({ format = "prmtop", source = opts.source })
  local box = values("BOX_DIMENSIONS")
  if #box >= 3 then
    topology.unit_cell = {
      a = box[2] or box[1], b = box[3] or box[2], c = box[4] or box[3],
      alpha = 90, beta = 90, gamma = 90,
    }
  end

  local function residue_for(atom_index)
    local found = 1
    for index, first in ipairs(residue_pointers) do
      if atom_index >= first then found = index end
    end
    return found
  end

  for index = 1, natom do
    local residue = residue_for(index)
    topology:add_atom({
      name = names[index],
      element = element_from_amber_type(types[index]),
      residue_name = labels[residue] or "UNK",
      chain = "A",
      resseq = residue,
      mass = masses[index],
      charge = (charges[index] or 0) / AMBER_CHARGE,
      type = types[index],
      hetero = false,
    })
  end

  for _, section in ipairs({ "BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN" }) do
    local triplets = values(section)
    for i = 1, #triplets - 2, 3 do
      local first = triplets[i] / 3 + 1
      local second = triplets[i + 1] / 3 + 1
      local order = triplets[i + 2]
      if first >= 1 and second >= 1 and first <= natom and second <= natom then
        topology:add_bond(first, second, order)
      end
    end
  end

  return topology
end

function PRMTOP.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.prmtop: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return PRMTOP.parse(text, opts)
end

function PRMTOP.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_topology(PRMTOP.read(path, opts), opts)
end

-- Decoded sections by name, for parameter consumers such as chem.ff.
local function decoded_sections(lines)
  local sections = section_map(lines)
  local values = {}
  for name, section in pairs(sections) do
    if type(name) == "string" then
      values[name] = decode_section(section)
    end
  end
  return values
end

-- Returns the topology and every decoded section.
function PRMTOP.read_full(path)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.prmtop: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end
  local topology = PRMTOP.parse(text, { source = path })
  return topology, decoded_sections(lines)
end

return PRMTOP
