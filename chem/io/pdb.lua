-- Protein Data Bank (PDB) reader.
--
-- Understands ATOM/HETATM, CONECT, MODEL/ENDMDL (as trajectory frames),
-- CRYST1 (unit cell) and TITLE/HEADER.  Fixed-width columns are used, with
-- whitespace splitting as a fallback for files that lost their padding.
--
-- Multi-model files become a System with one frame per model.  Alternative
-- locations are kept for blank conformers and the conformer named by
-- opts.altloc (default "A"), matching what most analysis tools do by default.

local Structure = require("chem.structure")
local Element = require("chem.element")

local PDB = {}

local function number_or_nil(text)
  if not text then return nil end
  text = text:gsub("%s+$", ""):gsub("^%s+", "")
  if text == "" then return nil end
  return tonumber(text)
end

local function parse_charge(text)
  if not text then return nil end
  text = text:gsub("%s", "")
  if text == "" then return nil end
  local magnitude, sign = text:match("^(%d)([+-])$")
  if magnitude then
    return (sign == "+") and tonumber(magnitude) or -tonumber(magnitude)
  end
  local signed, s = text:match("^([+-])(%d)$")
  if signed then
    return (signed == "+") and tonumber(s) or -tonumber(s)
  end
  return nil
end

local function split_columns(line)
  -- Fallback for unpadded files: whitespace tokens.
  local tokens = {}
  for token in line:gmatch("%S+") do tokens[#tokens + 1] = token end
  return tokens
end

function PDB.parse(text, opts)
  opts = opts or {}
  local keep_altloc = opts.altloc or "A"
  if type(keep_altloc) ~= "string" or #keep_altloc ~= 1 then
    error("chem.io.pdb: altloc must be a single character", 3)
  end
  local topology = Structure.Topology.new({ format = "pdb", source = opts.source })
  local frames = {}
  local serial_to_index = {}
  local conect_dirs = {}
  local conect_order = {}
  local titles = {}
  local remarks = {}
  local current = nil
  local seen_model = false

  local function ensure_frame()
    if not current then
      current = {}
      frames[#frames + 1] = current
    end
    return current
  end

  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    local record = line:sub(1, 6):gsub("%s+$", "")
    if record == "MODEL" then
      seen_model = true
      current = {}
      frames[#frames + 1] = current
    elseif record == "ENDMDL" then
      current = nil
    elseif record == "ATOM" or record == "HETATM" then
      local altloc = line:sub(17, 17)
      if altloc == " " or altloc == "" or altloc == keep_altloc then
        local frame = ensure_frame()
        local name = line:sub(13, 16):gsub("^%s+", ""):gsub("%s+$", "")
        local resname = line:sub(18, 20):gsub("%s+$", "")
        if name == "" or resname == "" then
          local tokens = split_columns(line)
          name = name ~= "" and name or (tokens[3] or "?")
          resname = resname ~= "" and resname or (tokens[4] or "UNK")
        end
        local chain = line:sub(22, 22)
        if chain == " " then chain = nil end
        local resseq = number_or_nil(line:sub(23, 26))
        local insertion = line:sub(27, 27)
        local x = number_or_nil(line:sub(31, 38))
        local y = number_or_nil(line:sub(39, 46))
        local z = number_or_nil(line:sub(47, 54))
        if not resseq or not x or not y or not z then
          -- Last-resort whitespace parse: record serial name resname chain resseq x y z
          local tokens = split_columns(line)
          x = x or tonumber(tokens[6])
          y = y or tonumber(tokens[7])
          z = z or tonumber(tokens[8])
          resseq = resseq or tonumber(tokens[5])
          chain = chain or tokens[4]
          resname = (resname ~= "" and resname) or tokens[3]
          name = (name ~= "" and name) or tokens[2]
        end
        if x and y and z then
          local element_field = line:sub(77, 78):gsub("%s", "")
          local element = Element.from_atom_name(name, element_field, line:sub(13, 16))
          local atom
          if not seen_model or #frames == 1 then
            atom = topology:add_atom({
              name = name,
              element = element,
              residue_name = resname,
              chain = chain,
              resseq = resseq,
              insertion = insertion,
              altloc = (altloc ~= " " and altloc ~= "") and altloc or nil,
              occupancy = number_or_nil(line:sub(55, 60)),
              bfactor = number_or_nil(line:sub(61, 66)),
              segid = line:sub(73, 76):gsub("%s+$", ""),
              hetero = record == "HETATM",
              charge = parse_charge(line:sub(79, 80)),
            })
            local serial = number_or_nil(line:sub(7, 11))
            if serial then serial_to_index[serial] = atom.index end
          else
            atom = topology.atoms[#frame + 1]
          end
          frame[#frame + 1] = { x, y, z }
        end
      end
    elseif record == "CONECT" then
      local serials = {}
      for position = 7, #line, 5 do
        local value = number_or_nil(line:sub(position, position + 4))
        if value then serials[#serials + 1] = value end
      end
      for i = 2, #serials do
        local first, second = serials[1], serials[i]
        if first ~= second then
          local key = first .. ":" .. second
          if not conect_dirs[key] then
            conect_dirs[key] = 1
            conect_order[#conect_order + 1] = { first, second }
          else
            conect_dirs[key] = conect_dirs[key] + 1
          end
        end
      end
    elseif record == "CRYST1" then
      local a = number_or_nil(line:sub(7, 15))
      local b = number_or_nil(line:sub(16, 24))
      local c = number_or_nil(line:sub(25, 33))
      local alpha = number_or_nil(line:sub(34, 40))
      local beta = number_or_nil(line:sub(41, 47))
      local gamma = number_or_nil(line:sub(48, 54))
      if a and b and c then
        topology.unit_cell = { a = a, b = b, c = c, alpha = alpha,
          beta = beta, gamma = gamma }
      end
    elseif record == "TITLE" then
      titles[#titles + 1] = line:sub(11):gsub("^%s+", ""):gsub("%s+$", "")
    elseif record == "HEADER" then
      local header = line:sub(11):gsub("^%s+", ""):gsub("%s+$", "")
      if header ~= "" then topology.header = header end
    elseif record == "REMARK" then
      remarks[#remarks + 1] = line:sub(7):gsub("^%s+", ""):gsub("%s+$", "")
    end
  end

  if #frames == 0 then
    error("chem.io.pdb: no ATOM or HETATM records found", 3)
  end

  local seen_conect = {}
  for _, pair in ipairs(conect_order) do
    local low, high = pair[1], pair[2]
    if low > high then low, high = high, low end
    local key = low .. ":" .. high
    if not seen_conect[key] then
      local forward = conect_dirs[low .. ":" .. high] or 0
      local reverse = conect_dirs[high .. ":" .. low] or 0
      local order = math.max(forward, reverse)
      if order < 1 then order = 1 end
      local i, j = serial_to_index[low], serial_to_index[high]
      if i and j then
        topology:add_bond(i, j, order)
      end
      seen_conect[key] = true
    end
  end

  if #titles > 0 then
    topology.title = table.concat(titles, " ")
  end
  if #remarks > 0 then topology.remarks = remarks end

  local system = Structure.System.new(topology)
  for index, frame in ipairs(frames) do
    system:add_frame(frame, { box = topology.unit_cell })
    if #frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.pdb: model %d has %d coordinates for %d atoms",
        index, #frame, topology.n_atoms), 3)
    end
  end
  return system
end

function PDB.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.pdb: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return PDB.parse(text, opts)
end


local function charge_field(charge)
  if not charge or charge == 0 then return "  " end
  local magnitude = math.floor(math.abs(charge) + 0.5)
  if magnitude < 1 or magnitude > 9 then return "  " end
  return string.format("%1d%s", magnitude, charge > 0 and "+" or "-")
end

local function title_lines(text, width)
  local lines = {}
  text = tostring(text):gsub("[\r\n]+", " ")
  while #text > width do
    local prefix = text:sub(1, width + 1)
    local cut = prefix:match("^.*()%s")
    if cut and cut > 1 then
      lines[#lines + 1] = text:sub(1, cut - 1):gsub("%s+$", "")
      text = text:sub(cut + 1):gsub("^%s+", "")
    else
      lines[#lines + 1] = text:sub(1, width)
      text = text:sub(width + 1)
    end
  end
  if text ~= "" or #lines == 0 then lines[#lines + 1] = text end
  return lines
end

-- Write a System as PDB.  One MODEL per frame when there is more than one,
-- CONECT for each bond, CRYST1 when the topology carries a unit cell.  Atom
-- lines preserve insertion code, altloc, occupancy, B-factor, segid, element
-- and formal charge columns; TER records separate chains.
function PDB.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.pdb: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.pdb: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.pdb: system has no atoms", 3)
  end
  if opts.remarks ~= nil and type(opts.remarks) ~= "table" then
    error("chem.io.pdb: remarks must be a list", 3)
  end
  if opts.box ~= nil and type(opts.box) ~= "table" then
    error("chem.io.pdb: box must be a table", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.pdb: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end

  local topology = system.topology
  local header = opts.header or topology.header
  if header and header ~= "" then
    header = tostring(header):gsub("[\r\n]+", " ")
    handle:write(string.format("HEADER    %s\n", header:sub(1, 70)))
  end
  local title = opts.title or topology.title
  if title then
    for _, line in ipairs(title_lines(title, 70)) do
      handle:write(string.format("TITLE     %s\n", line))
    end
  end
  local remarks = opts.remarks or topology.remarks
  if remarks then
    for _, remark in ipairs(remarks) do
      local text = tostring(remark):gsub("[\r\n]+", " ")
      handle:write("REMARK ", text, "\n")
    end
  end
  local cell = opts.box or topology.unit_cell
  if cell and cell.a then
    handle:write(string.format(
      "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n",
      cell.a, cell.b, cell.c, cell.alpha or 90, cell.beta or 90,
      cell.gamma or 90))
  end

  local multiple = system:n_frames() > 1
  for frame_index = 1, system:n_frames() do
    if multiple then
      handle:write(string.format("MODEL     %4d\n", frame_index))
    end
    for index, atom in ipairs(topology.atoms) do
      local x, y, z = system:position(frame_index, index)
      local name = tostring(atom.name or atom.symbol or "X"):sub(1, 4)
      local record = atom.hetero and "HETATM" or "ATOM  "
      local resname = tostring(atom.residue_name or "UNK"):sub(1, 3)
      local insertion = atom.insertion or " "
      local altloc = atom.altloc or " "
      local segid = tostring(atom.segid or ""):sub(1, 4)
      handle:write(string.format(
        "%s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f      %-4s%2s%2s\n",
        record, index, name, altloc, resname,
        atom.chain or " ", atom.resseq or 0, insertion,
        x, y, z, atom.occupancy or 1.00, atom.bfactor or 0.00,
        segid, atom.symbol or "X", charge_field(atom.charge)))
      local next_atom = topology.atoms[index + 1]
      if not next_atom or (next_atom.chain or "") ~= (atom.chain or "") then
        handle:write("TER\n")
      end
    end
    if multiple then
      handle:write("ENDMDL\n")
    end
  end

  for _, bond in ipairs(topology.bonds) do
    local repetitions = 1
    if bond.order == 2 then repetitions = 2
    elseif bond.order == 3 then repetitions = 3 end
    for _ = 1, repetitions do
      handle:write(string.format("CONECT%5d%5d\n", bond.i, bond.j))
    end
  end
  handle:write("END\n")
  handle:close()
  return path
end

function PDB.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(PDB.read(path, opts), opts)
end

-- Write a Molecule as a single-frame PDB with CONECT records for its bonds.
-- Coordinates default to chem.layout.compute(molecule); implicit hydrogens
-- are not materialized.
function PDB.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.pdb: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.pdb: molecule has no atoms", 3)
  end
  if coords == nil then
    coords = require("chem.layout").compute(molecule)
  end
  if type(coords) ~= "table" then
    error("chem.io.pdb: coordinates must be a list", 3)
  end
  local topology = Structure.Topology.new({
    title = opts.title or molecule.name,
  })
  local frame = {}
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format(
        "chem.io.pdb: coordinates are missing atom %d", index), 3)
    end
    topology:add_atom({
      name = atom.symbol .. index,
      element = atom.element,
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
      charge = atom.charge,
      hetero = true,
    })
    frame[index] = { point[1], point[2], point[3] or 0 }
  end
  for _, bond in ipairs(molecule.bonds) do
    topology:add_bond(bond.i, bond.j, bond.order)
  end
  local system = Structure.System.new(topology)
  system:add_frame(frame)
  return PDB.write(path, system, opts)
end

return PDB
