-- GROMACS .top topology reader.
--
-- Parses [ atomtypes ], every [ moleculetype ] block (atoms and bonds), and
-- [ molecules ] to instantiate the system.  `#include` files are followed
-- relative to the including file, `#define`/`#ifdef` directives are skipped,
-- and `;` starts a comment.
--
-- GROMACS atom numbers are local to each moleculetype; the reader offsets them
-- when a molecule is instantiated more than once, and residue numbers are made
-- globally increasing so the Topology stays 1-based and flat.

local Structure = require("chem.structure")
local Element = require("chem.element")

local TOP = {}

local function strip_comment(line)
  local position = line:find(";", 1, true)
  if position then line = line:sub(1, position - 1) end
  return line:gsub("^%s+", ""):gsub("%s+$", "")
end

local function fields(line)
  local out = {}
  for token in line:gmatch("%S+") do out[#out + 1] = token end
  return out
end

local function read_file(path, seen)
  seen = seen or {}
  local absolute = path
  local handle, open_error = io.open(absolute, "rb")
  if not handle then
    error("chem.io.top: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()

  local base = path:match("^(.*)[/\\][^/\\]+$") or "."
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    local trimmed = strip_comment(line)
    local include = trimmed:match('^#include%s+"([^"]+)"')
    if include then
      local included = include
      if not included:match("^/") then
        included = base .. "/" .. included
      end
      if not seen[included] then
        seen[included] = true
        for _, included_line in ipairs(read_file(included, seen)) do
          lines[#lines + 1] = included_line
        end
      end
    elseif trimmed:match("^#") then
      -- conditional or define directives are not evaluated
    elseif trimmed ~= "" then
      lines[#lines + 1] = trimmed
    end
  end
  return lines
end

local function element_for_atom(atom, atomtypes)
  local atom_type = atomtypes[atom.type]
  if atom_type and atom_type.number and atom_type.number > 0 then
    local element = Element.get(atom_type.number)
    if element then return element end
  end
  return Element.from_md_name(atom.name, atom.residue)
end

local function parse_lines(lines)
  local atomtypes = {}
  local moleculetypes = {}
  local molecules = {}
  local current_section, current_type
  local pending_molecule_header = false

  for _, line in ipairs(lines) do
    local section = line:match("^%[%s*([%w_]+)%s*%]$")
    if section then
      current_section = section:lower()
      if current_section == "moleculetype" then
        pending_molecule_header = true
      elseif current_section == "atomtypes" then
        current_type = nil
      end
    elseif current_section == "atomtypes" then
      local values = fields(line)
      local name = values[1]
      if name then
        atomtypes[name] = {
          name = name,
          number = tonumber(values[2]),
          mass = tonumber(values[3]),
          charge = tonumber(values[4]),
          ptype = values[5],
          sigma = tonumber(values[6]),
          epsilon = tonumber(values[7]),
        }
      end
    elseif current_section == "moleculetype" then
      if pending_molecule_header then
        local values = fields(line)
        current_type = {
          name = values[1],
          nrexcl = tonumber(values[2]),
          atoms = {},
          bonds = {},
        }
        moleculetypes[current_type.name] = current_type
        pending_molecule_header = false
      end
    elseif current_section == "atoms" and current_type then
      local values = fields(line)
      if #values >= 6 then
        current_type.atoms[#current_type.atoms + 1] = {
          number = tonumber(values[1]),
          type = values[2],
          resnr = tonumber(values[3]),
          residue = values[4],
          name = values[5],
          cgnr = tonumber(values[6]),
          charge = tonumber(values[7]) or 0,
          mass = tonumber(values[8]),
        }
      end
    elseif current_section == "bonds" and current_type then
      local values = fields(line)
      if #values >= 2 then
        current_type.bonds[#current_type.bonds + 1] = {
          i = tonumber(values[1]),
          j = tonumber(values[2]),
        }
      end
    elseif current_section == "molecules" then
      local values = fields(line)
      if #values >= 2 then
        molecules[#molecules + 1] = {
          name = values[1],
          count = tonumber(values[2]),
        }
      end
    end
  end

  return atomtypes, moleculetypes, molecules
end

-- opts.path is used to resolve includes; opts.text parses a string directly.
function TOP.parse(text, opts)
  opts = opts or {}
  local lines
  if opts.path then
    lines = read_file(opts.path, { [opts.path] = true })
  else
    lines = {}
    for line in (text .. "\n"):gmatch("([^\n]*)\n") do
      local trimmed = strip_comment(line)
      if trimmed ~= "" and not trimmed:match("^#") then
        lines[#lines + 1] = trimmed
      end
    end
  end

  local atomtypes, moleculetypes, molecules = parse_lines(lines)

  if #molecules == 0 then
    -- No [ molecules ]: instantiate every moleculetype once, in file order.
    local names = {}
    for name in pairs(moleculetypes) do names[#names + 1] = name end
    table.sort(names)
    for _, name in ipairs(names) do
      molecules[#molecules + 1] = { name = name, count = 1 }
    end
  end

  local topology = Structure.Topology.new({ format = "top", source = opts.path })
  local residual = 0

  for _, entry in ipairs(molecules) do
    local moleculetype = moleculetypes[entry.name]
    if not moleculetype then
      error("chem.io.top: [ molecules ] names unknown moleculetype '" ..
        entry.name .. "'", 3)
    end
    for _ = 1, entry.count do
      local offset = topology.n_atoms
      local residue_base = residual
      local max_resnr = 0
      for _, atom in ipairs(moleculetype.atoms) do
        max_resnr = math.max(max_resnr, atom.resnr or 0)
        topology:add_atom({
          name = atom.name,
          element = element_for_atom(atom, atomtypes),
          residue_name = atom.residue,
          chain = "A",
          resseq = residue_base + (atom.resnr or 1),
          charge = atom.charge,
          mass = atom.mass,
        })
      end
      for _, bond in ipairs(moleculetype.bonds) do
        if bond.i and bond.j then
          topology:add_bond(offset + bond.i, offset + bond.j)
        end
      end
      residual = residue_base + max_resnr
    end
  end

  if topology.n_atoms == 0 then
    error("chem.io.top: no atoms found; missing [ moleculetype ]?", 3)
  end
  return topology
end

function TOP.read(path, opts)
  opts = opts or {}
  opts.path = path
  local handle = io.open(path, "rb")
  if not handle then
    error("chem.io.top: cannot open " .. path, 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts.text = text
  return TOP.parse(text, opts)
end

return TOP
