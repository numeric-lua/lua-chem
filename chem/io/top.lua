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
  local defaults = {}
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
          angles = {},
          dihedrals = {},
          pairs = {},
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
    elseif current_section == "defaults" then
      local values = fields(line)
      if #values >= 5 and not defaults.fudgeQQ then
        defaults = {
          nbfunc = tonumber(values[1]),
          comb_rule = tonumber(values[2]),
          gen_pairs = values[3],
          fudgeLJ = tonumber(values[4]),
          fudgeQQ = tonumber(values[5]),
        }
      end
    elseif current_section == "bonds" and current_type then
      local values = fields(line)
      if #values >= 2 then
        current_type.bonds[#current_type.bonds + 1] = {
          i = tonumber(values[1]),
          j = tonumber(values[2]),
          funct = tonumber(values[3]),
          params = { tonumber(values[4]), tonumber(values[5]) },
        }
      end
    elseif current_section == "angles" and current_type then
      local values = fields(line)
      if #values >= 3 then
        current_type.angles[#current_type.angles + 1] = {
          i = tonumber(values[1]),
          j = tonumber(values[2]),
          k = tonumber(values[3]),
          funct = tonumber(values[4]),
          params = { tonumber(values[5]), tonumber(values[6]) },
        }
      end
    elseif current_section == "dihedrals" and current_type then
      local values = fields(line)
      if #values >= 4 then
        current_type.dihedrals[#current_type.dihedrals + 1] = {
          i = tonumber(values[1]),
          j = tonumber(values[2]),
          k = tonumber(values[3]),
          l = tonumber(values[4]),
          funct = tonumber(values[5]),
          params = { tonumber(values[6]), tonumber(values[7]),
            tonumber(values[8]) },
        }
      end
    elseif current_section == "pairs" and current_type then
      local values = fields(line)
      if #values >= 2 then
        current_type.pairs[#current_type.pairs + 1] = {
          i = tonumber(values[1]),
          j = tonumber(values[2]),
          funct = tonumber(values[3]),
          params = { tonumber(values[4]), tonumber(values[5]) },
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

  return atomtypes, moleculetypes, molecules, defaults
end

local function instantiate(atomtypes, moleculetypes, molecules, opts)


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
          type = atom.type,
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

  local atomtypes, moleculetypes, molecules, defaults = parse_lines(lines)
  return instantiate(atomtypes, moleculetypes, molecules, opts)
end



-- Returns the topology and the raw force-field data: atomtypes, every
-- moleculetype with its interactions, the [ molecules ] list and [ defaults ].
function TOP.read_full(path, opts)
  opts = opts or {}
  opts.path = path
  local lines = read_file(path, { [path] = true })
  local atomtypes, moleculetypes, molecules, defaults = parse_lines(lines)
  local topology = instantiate(atomtypes, moleculetypes, molecules, opts)
  return topology, {
    atomtypes = atomtypes,
    moleculetypes = moleculetypes,
    molecules = molecules,
    defaults = defaults,
  }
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

function TOP.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_topology(TOP.read(path, opts), opts)
end

local function field_name(value, fallback)
  local text = tostring(value or fallback or "")
  text = text:gsub("%s+", "_")
  if text == "" then text = fallback or "X" end
  return text
end

-- Write a minimal topology-only GROMACS .top (atomtypes, one moleculetype,
-- atoms and bonds, one molecule entry).  Coordinates and force-field
-- parameters are not stored; bond orders are written as funct 1.
function TOP.write(path, input, opts)
  opts = opts or {}
  local topology
  if type(input) == "table" and input.topology then
    topology = input.topology
  elseif type(input) == "table" and input.atoms then
    topology = input
  else
    error("chem.io.top: write needs a Topology or System", 3)
  end
  if #topology.atoms == 0 then
    error("chem.io.top: topology has no atoms", 3)
  end
  if opts.box ~= nil and type(opts.box) ~= "table" then
    error("chem.io.top: box must be a table", 3)
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.top: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local atom_types, type_order = {}, {}
  for index, atom in ipairs(topology.atoms) do
    local name = field_name(atom.type,
      field_name(atom.symbol or atom.name, "X"))
    if not atom_types[name] then
      atom_types[name] = {
        name = name,
        number = atom.element and atom.element.number or 0,
        mass = atom.mass or (atom.element and atom.element.mass) or 1,
      }
      type_order[#type_order + 1] = atom_types[name]
    end
  end
  local molecule_name = field_name(opts.title or topology.title, "MOL")

  handle:write("; Generated by lua-chem\n")
  handle:write("[ defaults ]\n")
  handle:write("; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n")
  handle:write("1 2 yes 0.5 0.8333\n\n")
  handle:write("[ atomtypes ]\n")
  handle:write("; name at.num mass charge ptype sigma epsilon\n")
  for _, atom_type in ipairs(type_order) do
    handle:write(string.format("%s %d %.4f 0.0000 A 0.3000 0.4000\n",
      atom_type.name, atom_type.number, atom_type.mass))
  end
  handle:write("\n[ moleculetype ]\n; name nrexcl\n")
  handle:write(string.format("%s 3\n\n", molecule_name))
  handle:write("[ atoms ]\n")
  handle:write("; nr type resnr residue atom cgnr charge mass\n")
  local residue_numbers, next_residue = {}, 0
  for index, atom in ipairs(topology.atoms) do
    local residue_index = atom.residue_index or index
    local resnr = residue_numbers[residue_index]
    if not resnr then
      next_residue = next_residue + 1
      resnr = next_residue
      residue_numbers[residue_index] = resnr
    end
    local name = field_name(atom.type,
      field_name(atom.symbol or atom.name, "X"))
    local atom_name = field_name(atom.name, atom.symbol or ("A" .. index))
    local residue_name = field_name(atom.residue_name, "MOL")
    local mass = atom.mass or (atom.element and atom.element.mass) or 1
    handle:write(string.format("%d %s %d %s %s %d %.6f %.4f\n",
      index, name, resnr, residue_name, atom_name, index,
      atom.charge or 0, mass))
  end
  handle:write("\n[ bonds ]\n; i j funct\n")
  for _, bond in ipairs(topology.bonds) do
    handle:write(string.format("%d %d 1\n", bond.i, bond.j))
  end
  handle:write("\n[ molecules ]\n; name count\n")
  handle:write(string.format("%s 1\n", molecule_name))
  handle:close()
  return path
end

-- Write a Molecule as a one-molecule topology file (bond orders are written
-- as single bonds because GROMACS topology bond entries store funct codes).
function TOP.write_molecule(path, molecule, opts)
  opts = opts or {}
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.top: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.top: molecule has no atoms", 3)
  end
  local topology = Structure.Topology.new({
    title = opts.title or molecule.name or "molecule",
  })
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    topology:add_atom({
      name = atom.symbol .. index,
      element = atom.element,
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
      charge = atom.charge,
      mass = atom.element and atom.element.mass,
      type = atom.type or atom.symbol,
      hetero = true,
    })
  end
  for _, bond in ipairs(molecule.bonds) do
    topology:add_bond(bond.i, bond.j, bond.order)
  end
  return TOP.write(path, topology, opts)
end

return TOP
