-- mmCIF / PDBx reader and writer.
--
-- Parses the `_atom_site` loop (the PDBx atom table), optional `_struct_conn`
-- covalent links, the `_cell` unit-cell items and `_struct.title`.  Models
-- are grouped by `pdbx_PDB_model_num` and become frames; the topology comes
-- from the first model.  Values may be quoted with ' or " or written as
-- ; ... ; text blocks (the text blocks are skipped here, atom_site never uses
-- them).
--
-- Both author and label identifiers are accepted, preferring the author
-- columns when present because they match PDB chain names.  The writer emits
-- matching author and label identifiers so bonds resolve on re-read.

local Structure = require("chem.structure")
local Element = require("chem.element")

local CIF = {}

local function is_null(value)
  return value == nil or value == "." or value == "?"
end

local function tokenize(line)
  local tokens, position, length = {}, 1, #line
  while position <= length do
    local char = line:sub(position, position)
    if char:match("%s") then
      position = position + 1
    elseif char == "#" then
      break
    elseif char == "'" or char == '"' then
      local close = line:find(char, position + 1, true)
      if close then
        tokens[#tokens + 1] = line:sub(position + 1, close - 1)
        position = close + 1
      else
        -- CIF allows an unterminated quote when the value runs to the end.
        tokens[#tokens + 1] = line:sub(position + 1)
        break
      end
    else
      local word = line:match("^[^%s]+", position)
      tokens[#tokens + 1] = word
      position = position + #word
    end
  end
  return tokens
end

-- Returns { items = {tag = value}, loops = { {tags=..., rows=...} } }.
local function parse(text)
  local items, loops = {}, {}
  local lines = {}
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    lines[#lines + 1] = line
  end

  local index = 1
  local in_text = false
  while index <= #lines do
    local line = lines[index]
    if in_text then
      if line:sub(1, 1) == ";" then in_text = false end
      index = index + 1
    elseif line:sub(1, 1) == ";" then
      in_text = true
      index = index + 1
    else
      local trimmed = line:gsub("^%s+", ""):gsub("%s+$", "")
      if trimmed == "loop_" then
        index = index + 1
        local tags = {}
        while index <= #lines do
          local tag_line = lines[index]:gsub("^%s+", ""):gsub("%s+$", "")
          if tag_line:sub(1, 1) == "_" then
            for token in tag_line:gmatch("%S+") do tags[#tags + 1] = token end
            index = index + 1
          else
            break
          end
        end
        local rows = {}
        while index <= #lines do
          local row_line = lines[index]
          local row_trimmed = row_line:gsub("^%s+", ""):gsub("%s+$", "")
          if row_trimmed == "" or row_trimmed:sub(1, 1) == "#" or
             row_trimmed:sub(1, 1) == "_" or
             row_trimmed:sub(1, 5) == "loop_" or
             row_trimmed:sub(1, 5) == "data_" or
             row_line:sub(1, 1) == ";" then
            break
          end
          local tokens = tokenize(row_line)
          if #tokens > 0 then
            rows[#rows + 1] = tokens
          end
          index = index + 1
        end
        loops[#loops + 1] = { tags = tags, rows = rows }
      elseif trimmed:sub(1, 1) == "_" then
        local tokens = tokenize(trimmed)
        if #tokens >= 2 then
          items[tokens[1]] = tokens[2]
        end
        index = index + 1
      else
        index = index + 1
      end
    end
  end
  return items, loops
end

local function find_loop(loops, prefix)
  for _, loop in ipairs(loops) do
    if loop.tags[1] and loop.tags[1]:sub(1, #prefix) == prefix then
      return loop
    end
  end
  return nil
end

local function column_map(loop, prefix)
  local map = {}
  for position, tag in ipairs(loop.tags) do
    map[tag:sub(#prefix + 1)] = position
  end
  return map
end

local function pick(row, map, ...)
  for _, name in ipairs({ ... }) do
    local position = map[name]
    if position then
      local value = row[position]
      if not is_null(value) then
        return value
      end
    end
  end
  return nil
end

local function number(value)
  if is_null(value) then return nil end
  return tonumber(value)
end

local function split_blocks(text)
  local blocks, current, started = {}, {}, false
  local in_text = false
  for line in (text .. "\n"):gmatch("([^\n]*)\n") do
    if in_text then
      current[#current + 1] = line
      if line:sub(1, 1) == ";" then in_text = false end
    elseif line:sub(1, 1) == ";" then
      in_text = true
      current[#current + 1] = line
    elseif line:match("^%s*data_") then
      if started and #current > 0 then
        blocks[#blocks + 1] = table.concat(current, "\n")
      end
      current = { line }
      started = true
    elseif started then
      current[#current + 1] = line
    end
  end
  if started then
    if #current > 0 then blocks[#blocks + 1] = table.concat(current, "\n") end
  else
    blocks[1] = text
  end
  return blocks
end

function CIF.parse(text, opts)
  opts = opts or {}
  local keep_altloc = opts.altloc or "A"
  if type(keep_altloc) ~= "string" or #keep_altloc ~= 1 then
    error("chem.io.mmcif: altloc must be a single character", 3)
  end
  local items, loops = parse(text)

  local atom_loop = find_loop(loops, "_atom_site.")
  if not atom_loop or #atom_loop.rows == 0 then
    error("chem.io.mmcif: no _atom_site records found", 3)
  end
  local columns = column_map(atom_loop, "_atom_site.")

  local topology = Structure.Topology.new({ format = "mmcif", source = opts.source })
  local title = items["_struct.title"]
  if not is_null(title) then topology.title = title end
  local a = tonumber(items["_cell.length_a"])
  local b = tonumber(items["_cell.length_b"])
  local c = tonumber(items["_cell.length_c"])
  if a and b and c then
    topology.unit_cell = {
      a = a, b = b, c = c,
      alpha = tonumber(items["_cell.angle_alpha"]),
      beta = tonumber(items["_cell.angle_beta"]),
      gamma = tonumber(items["_cell.angle_gamma"]),
    }
  end

  local models, model_order = {}, {}
  local model_index = {}
  for _, row in ipairs(atom_loop.rows) do
    local model = pick(row, columns, "pdbx_PDB_model_num") or "1"
    if not model_index[model] then
      model_index[model] = true
      model_order[#model_order + 1] = model
      models[model] = {}
    end
    models[model][#models[model] + 1] = row
  end

  local function build_topology()
    local first = model_order[1]
    for _, row in ipairs(models[first]) do
      local altloc = pick(row, columns, "label_alt_id")
      if not altloc or altloc == "" or altloc == keep_altloc then
        local name = pick(row, columns, "label_atom_id", "auth_atom_id")
        local resname = pick(row, columns, "label_comp_id", "auth_comp_id") or "UNK"
        local chain = pick(row, columns, "auth_asym_id", "label_asym_id")
        local resseq = tonumber(pick(row, columns, "auth_seq_id", "label_seq_id"))
        local symbol = pick(row, columns, "type_symbol")
        local insertion = pick(row, columns, "pdbx_PDB_ins_code")
        topology:add_atom({
          name = name or "?",
          element = symbol,
          residue_name = resname,
          chain = chain,
          resseq = resseq,
          insertion = insertion,
          altloc = (altloc ~= "" and altloc) or nil,
          occupancy = number(pick(row, columns, "occupancy")),
          bfactor = number(pick(row, columns, "B_iso_or_equiv")),
          charge = number(pick(row, columns, "pdbx_formal_charge", "charge")),
          hetero = (pick(row, columns, "group_PDB") or "ATOM") == "HETATM",
        })
      end
    end
  end

  build_topology()
  if topology.n_atoms == 0 then
    error("chem.io.mmcif: no _atom_site records found for the selected altloc", 3)
  end

  -- Covalent links (_struct_conn) become bonds when both partners resolve.
  local conn = find_loop(loops, "_struct_conn.")
  if conn then
    local map = column_map(conn, "_struct_conn.")
    local key_to_index = {}
    local function key(chain, resseq, atom)
      return table.concat({ chain or "", resseq or 0, atom or "" }, "|")
    end
    for _, atom in ipairs(topology.atoms) do
      key_to_index[key(atom.chain, atom.resseq, atom.name)] = atom.index
    end
    for _, row in ipairs(conn.rows) do
      local kind = pick(row, map, "conn_type_id")
      if kind == "covale" or kind == "disulf" then
        local chain1 = pick(row, map, "ptnr1_label_asym_id")
        local seq1 = tonumber(pick(row, map, "ptnr1_label_seq_id"))
        local atom1 = pick(row, map, "ptnr1_label_atom_id")
        local chain2 = pick(row, map, "ptnr2_label_asym_id")
        local seq2 = tonumber(pick(row, map, "ptnr2_label_seq_id"))
        local atom2 = pick(row, map, "ptnr2_label_atom_id")
        local i = chain1 and key_to_index[key(chain1, seq1, atom1)]
        local j = chain2 and key_to_index[key(chain2, seq2, atom2)]
        local order = 1
        local order_text = pick(row, map, "pdbx_value_order", "value_order")
        if order_text then
          local lower = tostring(order_text):lower()
          if lower == "doub" or lower == "2" then order = 2
          elseif lower == "trip" or lower == "3" then order = 3
          elseif lower == "arom" or lower == "1.5" then order = 1.5
          end
        end
        if i and j then
          local bond = topology:add_bond(i, j, order)
          if bond then bond.conn_type = kind end
        end
      end
    end
  end

  local system = Structure.System.new(topology)
  for _, model in ipairs(model_order) do
    local frame = {}
    for _, row in ipairs(models[model]) do
      local altloc = pick(row, columns, "label_alt_id")
      if not altloc or altloc == "" or altloc == keep_altloc then
        local x = number(pick(row, columns, "Cartn_x"))
        local y = number(pick(row, columns, "Cartn_y"))
        local z = number(pick(row, columns, "Cartn_z"))
        if x and y and z then
          frame[#frame + 1] = { x, y, z }
        end
      end
    end
    if #frame ~= topology.n_atoms then
      error(string.format(
        "chem.io.mmcif: model %s has %d coordinates for %d atoms",
        tostring(model), #frame, topology.n_atoms), 3)
    end
    system:add_frame(frame, { box = topology.unit_cell })
  end

  return system
end

function CIF.read(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.mmcif: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return CIF.parse(text, opts)
end

function CIF.parse_all(text, opts)
  opts = opts or {}
  local blocks = split_blocks(text)
  if #blocks == 0 then
    error("chem.io.mmcif: no _atom_site records found", 3)
  end
  local systems = {}
  for index, block in ipairs(blocks) do
    systems[index] = CIF.parse(block, opts)
  end
  return systems
end

function CIF.read_all(path, opts)
  local handle, open_error = io.open(path, "rb")
  if not handle then
    error("chem.io.mmcif: cannot open " .. path .. ": " .. tostring(open_error), 3)
  end
  local text = handle:read("*a")
  handle:close()
  opts = opts or {}
  opts.source = opts.source or path
  return CIF.parse_all(text, opts)
end

function CIF.read_molecule(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  return Molecule.from_system(CIF.read(path, opts), opts)
end

function CIF.read_molecules(path, opts)
  opts = opts or {}
  local Molecule = require("chem.molecule")
  local result = {}
  for index, system in ipairs(CIF.read_all(path, opts)) do
    result[index] = Molecule.from_system(system, opts)
  end
  return result
end

local function quote(value)
  if value == nil then return "." end
  value = tostring(value)
  if value == "" then return "''" end
  if value:find("%s") or value:match("^[_#%$%[%]'\";]") then
    local has_single = value:find("'", 1, true)
    local has_double = value:find('"', 1, true)
    if not has_single then return "'" .. value .. "'" end
    if not has_double then return '"' .. value .. '"' end
    error("chem.io.mmcif: cannot quote value '" .. value .. "'", 3)
  end
  return value
end

local function format_number(value, pattern)
  if value == nil then return "." end
  return string.format(pattern, value)
end

local function bond_order_name(order)
  if order == 1.5 then return "arom" end
  if order == 2 then return "doub" end
  if order == 3 then return "trip" end
  return "sing"
end

local ATOM_TAGS = {
  "_atom_site.group_PDB",
  "_atom_site.id",
  "_atom_site.type_symbol",
  "_atom_site.label_atom_id",
  "_atom_site.label_alt_id",
  "_atom_site.label_comp_id",
  "_atom_site.label_asym_id",
  "_atom_site.label_entity_id",
  "_atom_site.label_seq_id",
  "_atom_site.pdbx_PDB_ins_code",
  "_atom_site.Cartn_x",
  "_atom_site.Cartn_y",
  "_atom_site.Cartn_z",
  "_atom_site.occupancy",
  "_atom_site.B_iso_or_equiv",
  "_atom_site.auth_seq_id",
  "_atom_site.auth_comp_id",
  "_atom_site.auth_asym_id",
  "_atom_site.auth_atom_id",
  "_atom_site.pdbx_PDB_model_num",
  "_atom_site.pdbx_formal_charge",
}

local function write_system(handle, system, opts, block_name)
  local topology = system.topology
  handle:write("data_" .. (block_name or "lua_chem") .. "\n#\n")
  local title = opts.title or topology.title
  if title and title ~= "" then
    title = tostring(title):gsub("[\r\n]+", " ")
    handle:write("_struct.title ", quote(title), "\n")
  end
  local cell = opts.box or topology.unit_cell
  if cell and cell.a then
    handle:write(string.format("_cell.length_a %.3f\n", cell.a))
    handle:write(string.format("_cell.length_b %.3f\n", cell.b))
    handle:write(string.format("_cell.length_c %.3f\n", cell.c))
    handle:write(string.format("_cell.angle_alpha %.2f\n", cell.alpha or 90))
    handle:write(string.format("_cell.angle_beta %.2f\n", cell.beta or 90))
    handle:write(string.format("_cell.angle_gamma %.2f\n", cell.gamma or 90))
  end

  handle:write("loop_\n")
  for _, tag in ipairs(ATOM_TAGS) do handle:write(tag, "\n") end
  local serial = 0
  for frame_index = 1, system:n_frames() do
    for index, atom in ipairs(topology.atoms) do
      serial = serial + 1
      local x, y, z = system:position(frame_index, index)
      local chain = atom.chain or ""
      local resseq = atom.resseq or atom.residue_index or 1
      local name = atom.name or atom.symbol or "X"
      local resname = atom.residue_name or "UNK"
      local row = {
        atom.hetero and "HETATM" or "ATOM",
        tostring(serial),
        quote(atom.symbol or "X"),
        quote(name),
        quote(atom.altloc or "."),
        quote(resname),
        quote(chain),
        "1",
        tostring(resseq),
        quote(atom.insertion or "."),
        string.format("%.3f", x),
        string.format("%.3f", y),
        string.format("%.3f", z),
        format_number(atom.occupancy, "%.2f"),
        format_number(atom.bfactor, "%.2f"),
        tostring(resseq),
        quote(resname),
        quote(chain),
        quote(name),
        tostring(frame_index),
        (atom.charge and atom.charge ~= 0) and tostring(atom.charge) or ".",
      }
      handle:write(table.concat(row, " "), "\n")
    end
  end

  if #topology.bonds > 0 then
    handle:write("loop_\n")
    handle:write("_struct_conn.conn_type_id\n")
    handle:write("_struct_conn.ptnr1_label_asym_id\n")
    handle:write("_struct_conn.ptnr1_label_seq_id\n")
    handle:write("_struct_conn.ptnr1_label_atom_id\n")
    handle:write("_struct_conn.ptnr2_label_asym_id\n")
    handle:write("_struct_conn.ptnr2_label_seq_id\n")
    handle:write("_struct_conn.ptnr2_label_atom_id\n")
    handle:write("_struct_conn.pdbx_value_order\n")
    for _, bond in ipairs(topology.bonds) do
      local first = topology.atoms[bond.i]
      local second = topology.atoms[bond.j]
      if first and second then
        local row = {
          bond.conn_type or "covale",
          quote(first.chain or ""),
          tostring(first.resseq or first.residue_index or 1),
          quote(first.name or first.symbol or "X"),
          quote(second.chain or ""),
          tostring(second.resseq or second.residue_index or 1),
          quote(second.name or second.symbol or "X"),
          bond_order_name(bond.order),
        }
        handle:write(table.concat(row, " "), "\n")
      end
    end
  end
  handle:write("#\n")
end

-- Write a System as mmCIF: one `_atom_site` loop with one model per frame,
-- plus `_cell`, `_struct.title` and `_struct_conn` covalent links when
-- present.  Coordinates stay in Angstrom, matching the reader.
function CIF.write(path, system, opts)
  opts = opts or {}
  if not system or not system.topology then
    error("chem.io.mmcif: write needs a System", 3)
  end
  if system:n_frames() == 0 then
    error("chem.io.mmcif: system has no frames", 3)
  end
  if system:n_atoms() == 0 then
    error("chem.io.mmcif: system has no atoms", 3)
  end
  if opts.box ~= nil and type(opts.box) ~= "table" then
    error("chem.io.mmcif: box must be a table", 3)
  end

  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.mmcif: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  write_system(handle, system, opts, "lua_chem")
  handle:close()
  return path
end

local function molecule_system(molecule, coords, opts)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.io.mmcif: write_molecule needs a Molecule", 3)
  end
  if (molecule.n_atoms or 0) == 0 then
    error("chem.io.mmcif: molecule has no atoms", 3)
  end
  if opts.box ~= nil and type(opts.box) ~= "table" then
    error("chem.io.mmcif: box must be a table", 3)
  end
  if coords == nil then
    coords = require("chem.layout").compute(molecule)
  end
  if type(coords) ~= "table" then
    error("chem.io.mmcif: coordinates must be a list", 3)
  end
  local topology = Structure.Topology.new({
    title = opts.title or molecule.name,
    unit_cell = opts.box,
  })
  local frame = {}
  for index = 1, molecule.n_atoms do
    local atom = molecule:atom(index)
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format(
        "chem.io.mmcif: coordinates are missing atom %d", index), 3)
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
    local order = bond.order or (bond.aromatic and 1.5) or 1
    topology:add_bond(bond.i, bond.j, order)
  end
  local system = Structure.System.new(topology)
  system:add_frame(frame)
  return system
end

-- Write a Molecule as one single-frame mmCIF model, preserving bond orders
-- and formal charges; coordinates default to chem.layout.compute(molecule).
function CIF.write_molecule(path, molecule, coords, opts)
  opts = opts or {}
  local system = molecule_system(molecule, coords, opts)
  return CIF.write(path, system, opts)
end

local function record_molecule(item)
  if type(item) ~= "table" then return nil end
  if type(item.molecule) == "table" then return item.molecule end
  if type(item.atoms) == "table" then return item end
  return nil
end

-- Write multiple Molecules (or { molecule, coords, title, box } records) as
-- independent mmCIF data blocks.
function CIF.write_molecules(path, records, opts)
  opts = opts or {}
  if type(records) ~= "table" then
    error("chem.io.mmcif: write_molecules needs a list", 3)
  end
  if #records == 0 then
    error("chem.io.mmcif: write_molecules needs a non-empty list", 3)
  end
  for index, item in ipairs(records) do
    if not record_molecule(item) then
      error(string.format(
        "chem.io.mmcif: record %d needs a Molecule", index), 3)
    end
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.io.mmcif: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  for index, item in ipairs(records) do
    local molecule = record_molecule(item)
    local coords, record_opts = nil, {}
    for key, value in pairs(opts) do record_opts[key] = value end
    if type(item.molecule) == "table" then
      coords = item.coords
      if item.title ~= nil then record_opts.title = item.title end
      if item.box ~= nil then record_opts.box = item.box end
    end
    local system = molecule_system(molecule, coords, record_opts)
    write_system(handle, system, record_opts, "lua_chem_" .. index)
  end
  handle:close()
  return path
end

return CIF
