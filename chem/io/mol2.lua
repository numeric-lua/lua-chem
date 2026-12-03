-- Tripos MOL2 reader.
--
-- Reads the first MOLECULE block: the ATOM section (id, name, x, y, z, type,
-- subst_id, subst_name, charge) and the BOND section (id, a1, a2, type).
-- The SYBYL atom type before the first dot gives the element ("C.ar" is
-- carbon, "Cl" is chlorine).  Extra MOLECULE blocks with the same atom count
-- become frames; blocks with a different atom count are ignored.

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

function MOL2.parse(text, opts)
  opts = opts or {}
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
    system:add_frame(frame)
  end

  for _, block in ipairs(blocks) do
    if #block.atoms == topology.n_atoms then
      add_block_frame(block)
    end
  end

  return system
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

return MOL2
