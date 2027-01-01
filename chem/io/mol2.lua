-- Tripos MOL2 reader and writer.
--
-- Reads the first MOLECULE block: the ATOM section (id, name, x, y, z, type,
-- subst_id, subst_name, charge) and the BOND section (id, a1, a2, type).
-- The SYBYL atom type before the first dot gives the element ("C.ar" is
-- carbon, "Cl" is chlorine).  Extra MOLECULE blocks with the same atom count
-- become frames; blocks with a different atom count are ignored.  The writer
-- emits one complete MOLECULE/ATOM/BOND block per frame.

local Structure = require("chem.structure")
local Element = require("chem.element")

local MOL2 = {}

local BOND_ORDER = { ["1"] = 1, ["2"] = 2, ["3"] = 3, ar = 1.5,
  am = 1, du = 0, un = 0, nc = 0 }

local function element_from_type(sybil)
  if not sybil then return nil end
  local symbol = sybil:match("^([%a]+)")
  if not symbol then return nil end
  return Element.get(symbol)
end

-- Splits a MOL2 line on whitespace.
local function fields(line)
  local out = {}
  for token in line:gmatch("%S+") do out[#out + 1] = token end
  return out
end

local function scan_blocks(text)
  local blocks, current = {}, nil
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    local marker = line:match("^@<TRIPOS>(%u+)")
    if marker then
      if marker == "MOLECULE" then
        current = { section = "MOLECULE", atoms = {}, bonds = {}, header = {} }
        blocks[#blocks + 1] = current
      elseif current then
        current.section = marker
      end
    elseif current then
      local trimmed = line:gsub("^%s+", ""):gsub("%s+$", "")
      if trimmed ~= "" and trimmed:sub(1, 1) ~= "#" then
        if current.section == "MOLECULE" then
          current.header[#current.header + 1] = trimmed
        elseif current.section == "ATOM" then
          current.atoms[#current.atoms + 1] = fields(line)
        elseif current.section == "BOND" then
          current.bonds[#current.bonds + 1] = fields(line)
        end
      end
    end
  end
  return blocks
end

function MOL2.parse(text, opts)
  opts = opts or {}
  local blocks = scan_blocks(text)

  if #blocks == 0 or #blocks[1].atoms == 0 then
    error("chem.io.mol2: no MOLECULE/ATOM section found", 3)
  end

  local first = blocks[1]
  local topology = Structure.Topology.new({ format = "mol2", source = opts.source })
  topology.title = first.header[1]

  local serial_to_index = {}
  for order, atom in ipairs(first.atoms) do
    local name = atom[2] or ("A" .. order)
    local x, y, z = tonumber(atom[3]), tonumber(atom[4]), tonumber(atom[5])
    if not x or not y or not z then
      error("chem.io.mol2: atom " .. tostring(atom[1]) ..
        " has no coordinates", 3)
    end
    local residue_index = tonumber(atom[7])
    local residue_name = atom[8] or "MOL"
    local charge = tonumber(atom[9])
    local added = topology:add_atom({
      name = name,
      element = element_from_type(atom[6]) or Element.from_atom_name(name),
      residue_name = residue_name,
      chain = "A",
      resseq = residue_index or 1,
      charge = charge,
      type = atom[6],
      hetero = true,
    })
    serial_to_index[tonumber(atom[1]) or order] = added.index
    atom.x, atom.y, atom.z = x, y, z
  end

  for _, bond in ipairs(first.bonds) do
    local i = serial_to_index[tonumber(bond[2])]
    local j = serial_to_index[tonumber(bond[3])]
    if i and j then
      topology:add_bond(i, j, BOND_ORDER[bond[4]] or 1)
    end
  end

  local system = Structure.System.new(topology)
  local function add_block_frame(block)
    local frame = {}
    for _, atom in ipairs(block.atoms) do
      if not atom.x then
        atom.x, atom.y, atom.z = tonumber(atom[3]), tonumber(atom[4]), tonumber(atom[5])
      end
      frame[#frame + 1] = { atom.x, atom.y, atom.z }
    end
    if #frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.mol2: block has %d atoms, expected %d",
        #frame, topology.n_atoms), 3)
    end
    system:add_frame(frame, { comment = block.header[1] })
  end

  for _, block in ipairs(blocks) do
    if #block.atoms == topology.n_atoms then
      add_block_frame(block)
    end
  end

  return system
end

local function system_from_block(block, opts)
  if #block.atoms == 0 then
    error("chem.io.mol2: MOLECULE block has no ATOM section", 3)
  end
  local topology = Structure.Topology.new({
    format = "mol2", source = opts.source,
  })
  topology.title = block.header[1]
  local serial_to_index = {}
  for order, atom in ipairs(block.atoms) do
    local name = atom[2] or ("A" .. order)
    local x, y, z = tonumber(atom[3]), tonumber(atom[4]), tonumber(atom[5])
    if not x or not y or not z then
      error("chem.io.mol2: atom " .. tostring(atom[1]) ..
        " has no coordinates", 3)
    end
    local residue_index = tonumber(atom[7])
    local residue_name = atom[8] or "MOL"
    local charge = tonumber(atom[9])
    local added = topology:add_atom({
      name = name,
      element = element_from_type(atom[6]) or Element.from_atom_name(name),
      residue_name = residue_name,
      chain = "A",
      resseq = residue_index or 1,
      charge = charge,
      type = atom[6],
      hetero = true,
    })
    serial_to_index[tonumber(atom[1]) or order] = added.index
    atom.x, atom.y, atom.z = x, y, z
  end
  for _, bond in ipairs(block.bonds) do
    local i = serial_to_index[tonumber(bond[2])]
    local j = serial_to_index[tonumber(bond[3])]
    if i and j then topology:add_bond(i, j, BOND_ORDER[bond[4]] or 1) end
  end
  local frame = {}
  for _, atom in ipairs(block.atoms) do
    frame[#frame + 1] = { atom.x, atom.y, atom.z }
  end
  local system = Structure.System.new(topology)
  system:add_frame(frame, { comment = block.header[1] })
  return system
end

function MOL2.parse_all(text, opts)
  opts = opts or {}
  local blocks = scan_blocks(text)
  if #blocks == 0 then
    error("chem.io.mol2: no MOLECULE/ATOM section found", 3)
  end
  local systems = {}
  for _, block in ipairs(blocks) do
    systems[#systems + 1] = system_from_block(block, opts)
  end
  return systems
end

function MOL2.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.mol2: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return MOL2.parse(text, opts)
end

function MOL2.read_all(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.mol2: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return MOL2.parse_all(text, opts)
end

function MOL2.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(MOL2.read(path, opts), opts)
end

function MOL2.read_molecules(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  local result = {}
  for index, system in ipairs(MOL2.read_all(path, opts)) do
    result[index] = Molecule.from_system(system, opts)
  end
  return result
end

local function clean(text, fallback)
  local value = tostring(text or fallback or "")
  value = value:gsub("%s+", "_")
  if value == "" then value = fallback or "" end
  return value
end

local function sybil_type(system, index, atom)
  if atom.type and atom.type ~= "" then return tostring(atom.type) end
  local symbol = atom.symbol or "X"
  local aromatic = false
  for _, bond in ipairs(system.topology.bonds) do
    if (bond.i == index or bond.j == index) then
      if bond.aromatic or bond.order == 1.5 then
        aromatic = true
        break
      end
    end
  end
  if aromatic and (symbol == "C" or symbol == "N" or symbol == "O" or
      symbol == "S" or symbol == "P") then
    return symbol .. ".ar"
  end
  if symbol == "C" or symbol == "N" or symbol == "O" or symbol == "S" or
      symbol == "P" then
    return symbol .. ".3"
  end
  return symbol
end

local function bond_type(bond)
  if bond.aromatic or bond.order == 1.5 then return "ar" end
  local order = math.floor((bond.order or 1) + 0.5)
  if order == 2 then return "2" end
  if order == 3 then return "3" end
  return "1"
end

local function write_system_blocks(handle, system, opts)
  local topology = system.topology
  for frame_index = 1, system:n_frames() do
    local title = opts.title
    if title == nil and system.frame_comments then
      title = system.frame_comments[frame_index]
    end
    if title == nil then title = topology.title or "molecule" end
    title = tostring(title):gsub("[\r\n]+", " ")
    handle:write("@<TRIPOS>MOLECULE\n")
    handle:write(title, "\n")
    handle:write(string.format("%d %d 1 0 0\n", topology.n_atoms,
      #topology.bonds))
    handle:write("SMALL\nUSER_CHARGES\n\n")
    handle:write("@<TRIPOS>ATOM\n")
    for index, atom in ipairs(topology.atoms) do
      local x, y, z = system:position(frame_index, index)
      local name = clean(atom.name, atom.symbol or ("A" .. index))
      local subst_id = atom.residue_index or 1
      local subst_name = clean(atom.residue_name, "MOL")
      handle:write(string.format(
        "%7d %-8s %10.4f %10.4f %10.4f %-8s %5d %-8s %10.6f\n",
        index, name, x, y, z, sybil_type(system, index, atom),
        subst_id, subst_name, atom.charge or 0))
    end
    if #topology.bonds > 0 then
      handle:write("@<TRIPOS>BOND\n")
      for bond_index, bond in ipairs(topology.bonds) do
        handle:write(string.format("%6d %4d %4d %s\n",
          bond_index, bond.i, bond.j, bond_type(bond)))
      end
    end
  end
end

-- Write a System as MOL2.  Every frame becomes a MOLECULE block with the
-- same atom/bond topology; coordinates stay in Angstrom.  MOL2 has no chain
-- or insertion column, so the writer uses residue_index as subst_id.
function MOL2.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.mol2: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.mol2: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.mol2: system has no atoms", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.mol2: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  write_system_blocks(handle, system, opts)
  handle:close()
  return path
end

local function molecule_system(molecule, coords, opts)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.mol2: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.mol2: molecule has no atoms", 3)
  end
  if coords == nil then
    coords = require("chem.layout").compute(molecule)
  end
  if type(coords) ~= "table" then
    error("chem.io.mol2: coordinates must be a list", 3)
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
      type = atom.type,
      hetero = true,
    })
  end
  for _, bond in ipairs(molecule.bonds) do
    local order = bond.order or (bond.aromatic and 1.5) or 1
    topology:add_bond(bond.i, bond.j, order)
  end
  local system = Structure.System.new(topology)
  local frame = {}
  for index = 1, molecule.n_atoms do
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format(
        "chem.io.mol2: coordinates are missing atom %d", index), 3)
    end
    frame[index] = { point[1], point[2], point[3] or 0 }
  end
  system:add_frame(frame)
  return system
end

-- Write a Molecule (not a System) as one MOL2 block.  Coordinates default to
-- chem.layout.compute(molecule); a missing z coordinate defaults to 0, and
-- atom.type values are preserved in the SYBYL type column.
function MOL2.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  local system = molecule_system(molecule, coords, opts)
  return MOL2.write(path, system, opts)
end

local function record_molecule(item)
  if type(item) ~= "table" then return nil end
  if type(item.molecule) == "table" then return item.molecule end
  if type(item.atoms) == "table" then return item end
  return nil
end

-- Write a list of Molecules (or { molecule, coords, title } records) as
-- appended MOL2 blocks.
function MOL2.write_molecules(path, records, opts)
  opts = opts or {}
  if type(records) ~= "table" then
    error("chem.io.mol2: write_molecules needs a list", 3)
  end
  if #records == 0 then
    error("chem.io.mol2: write_molecules needs a non-empty list", 3)
  end
  for index, item in ipairs(records) do
    if not record_molecule(item) then
      error(string.format(
        "chem.io.mol2: record %d needs a Molecule", index), 3)
    end
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.mol2: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  for _, item in ipairs(records) do
    local molecule = record_molecule(item)
    local coords, record_opts = nil, {}
    for key, value in pairs(opts) do record_opts[key] = value end
    if type(item.molecule) == "table" then
      coords = item.coords
      if item.title ~= nil then record_opts.title = item.title end
    end
    local system = molecule_system(molecule, coords, record_opts)
    write_system_blocks(handle, system, record_opts)
  end
  handle:close()
  return path
end

return MOL2
