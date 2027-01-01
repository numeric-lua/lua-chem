-- CHARMM/X-PLOR PSF topology reader and writer.
--
-- PSF is a text file of `!SECTION` headers with a count.  This reader decodes
-- !NATOM (segid, resid, resname, atom name, atom type, charge, mass) and
-- !NBOND (1-based bonded pairs).  Coordinates come from a separate DCD or
-- PDB file; pair them with `chem.load("run.dcd", { topology = "system.psf" })`.
-- The writer serializes a Topology (or a System's topology); coordinates and
-- force-field sections other than bonds are not stored by this implementation.

local Structure = require("chem.structure")
local Element = require("chem.element")

local PSF = {}

local function fields(line)
  local out = {}
  for token in line:gmatch("%S+") do out[#out + 1] = token end
  return out
end

function PSF.parse(text, opts)
  opts = opts or {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end

  local atom_header, bond_header, title_lines = nil, nil, {}
  for index, line in ipairs(lines) do
    if line:match("!NTITLE") then
      local count = tonumber(line:match("(%d+)%s*!NTITLE"))
      for offset = 1, count or 0 do
        local title = lines[index + offset]
        if title then
          title = title:gsub("^%s*!?", ""):gsub("%s+$", "")
          if title ~= "" then title_lines[#title_lines + 1] = title end
        end
      end
    elseif line:match("!NATOM") and not atom_header then
      atom_header = { index = index, count = tonumber(line:match("(%d+)%s*!NATOM")) }
    elseif line:match("!NBOND") and not bond_header then
      bond_header = { index = index, count = tonumber(line:match("(%d+)%s*!NBOND")) }
    end
  end

  if not atom_header or not atom_header.count then
    error("chem.io.psf: no !NATOM section", 3)
  end

  local topology = Structure.Topology.new({ format = "psf", source = opts.source })
  if #title_lines > 0 then topology.title = table.concat(title_lines, " ") end

  for offset = 1, atom_header.count do
    local line = lines[atom_header.index + offset]
    if not line or line:match("^%s*$") then
      error("chem.io.psf: atom section is truncated", 3)
    end
    local values = fields(line)
    if #values < 8 then
      error("chem.io.psf: malformed atom line '" .. line .. "'", 3)
    end
    local segid = values[2]
    local resid = tonumber(values[3])
    local resname = values[4]
    local name = values[5]
    local charge = tonumber(values[7])
    local mass = tonumber(values[8])
    topology:add_atom({
      name = name,
      element = Element.from_md_name(name, resname),
      residue_name = resname,
      chain = segid,
      resseq = resid,
      charge = charge,
      mass = mass,
      segid = segid,
      type = values[6],
    })
  end

  if bond_header and bond_header.count and bond_header.count > 0 then
    local numbers = {}
    local position = bond_header.index + 1
    while #numbers < bond_header.count * 2 and position <= #lines do
      for token in lines[position]:gmatch("%-?%d+") do
        numbers[#numbers + 1] = tonumber(token)
      end
      position = position + 1
    end
    if #numbers < bond_header.count * 2 then
      error("chem.io.psf: bond section is truncated", 3)
    end
    for pair = 1, bond_header.count do
      local i = numbers[2 * pair - 1]
      local j = numbers[2 * pair]
      if i and j and topology.atoms[i] and topology.atoms[j] then
        topology:add_bond(i, j)
      end
    end
  end

  return topology
end

function PSF.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.psf: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return PSF.parse(text, opts)
end

local function field(value, fallback, width)
  local text = tostring(value or fallback or "")
  text = text:gsub("%s+", "_")
  if text == "" then text = fallback or "" end
  return text:sub(1, width)
end

-- Write a Topology or a System's topology as CHARMM/X-PLOR PSF text.
-- Atom lines use !NATOM columns (segid, resid, resname, name, type, charge,
-- mass, unused), bonds use !NBOND pairs with four pairs per line, and the
-- remaining sections are emitted empty because Topology stores only bonds.
function PSF.write(path, target, opts)
  opts = opts or {}
  local topology = target
  if topology and topology.topology then topology = topology.topology end
  if not topology or not topology.atoms then
    error("chem.io.psf: write needs a Topology or System", 3)
  end
  if #topology.atoms == 0 then
    error("chem.io.psf: topology has no atoms", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.psf: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  handle:write("PSF EXT\n\n")

  local titles = {}
  local title = opts.title or topology.title
  if title and title ~= "" then
    titles[1] = tostring(title):gsub("[\r\n]+", " "):sub(1, 200)
  end
  handle:write(string.format("%8d !NTITLE\n", #titles))
  for _, line in ipairs(titles) do handle:write(" " .. line .. "\n") end

  handle:write(string.format("%8d !NATOM\n", #topology.atoms))
  for index, atom in ipairs(topology.atoms) do
    local segid = field(atom.segid and atom.segid ~= "" and atom.segid or
      atom.chain, "SYS", 4)
    local resid = atom.resseq or atom.residue_index or 1
    local resname = field(atom.residue_name, "UNK", 4)
    local name = field(atom.name, atom.symbol or "X", 4)
    local atom_type = field(atom.type or atom.symbol, atom.symbol or "X", 4)
    handle:write(string.format(
      "%8d %-4s %4d %-4s %-4s %-4s %10.6f %10.4f %8d\n",
      index, segid, resid, resname, name, atom_type,
      atom.charge or 0, atom.mass or 0, 0))
  end

  handle:write(string.format("%8d !NBOND: bonds\n", #topology.bonds))
  local pairs_on_line, parts = 0, {}
  for _, bond in ipairs(topology.bonds) do
    parts[#parts + 1] = string.format("%8d%8d", bond.i, bond.j)
    pairs_on_line = pairs_on_line + 1
    if pairs_on_line == 4 then
      handle:write(table.concat(parts), "\n")
      parts, pairs_on_line = {}, 0
    end
  end
  if #parts > 0 then handle:write(table.concat(parts), "\n") end
  handle:write("       0 !NTHETA: angles\n")
  handle:write("       0 !NPHI: dihedrals\n")
  handle:close()
  return path
end

function PSF.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_topology(PSF.read(path, opts), opts)
end

-- Write a Molecule as PSF topology (no coordinates).  Atom names use
-- symbol+index, residue MOL/chain SYS, and bond orders are not representable.
function PSF.write_molecule(path, molecule, opts)
  opts = opts or {}
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.psf: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.psf: molecule has no atoms", 3)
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
      chain = "SYS",
      resseq = 1,
      charge = atom.charge,
      type = atom.type or atom.symbol,
      hetero = true,
    })
  end
  for _, bond in ipairs(molecule.bonds) do
    topology:add_bond(bond.i, bond.j, bond.order)
  end
  return PSF.write(path, topology, opts)
end

return PSF
