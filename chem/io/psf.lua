-- CHARMM/X-PLOR PSF topology reader.
--
-- PSF is a text file of `!SECTION` headers with a count.  This reader decodes
-- !NATOM (segid, resid, resname, atom name, atom type, charge, mass) and
-- !NBOND (1-based bonded pairs).  Coordinates come from a separate DCD or
-- PDB file; pair them with `chem.load("run.dcd", { topology = "system.psf" })`.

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

return PSF
