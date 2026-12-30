-- SMILES parser.
--
-- Supports the organic subset (B C N O P S F Cl Br I), aromatic lowercase
-- atoms, branches, ring-closure digits (1-9 and %nn), the bond characters
-- - = # : / \, disconnected components with '.', wildcard '*', and bracket
-- atoms with isotope, chirality, explicit hydrogens and charge:
--
--   [13CH3-]   [nH]   [NH4+]   [C@@H](O)
--
-- Stereochemistry is recorded (chirality string) but not interpreted, and
-- aromaticity is taken from the lowercase spelling rather than perceived.

local Molecule = require("chem.molecule")
local Element = require("chem.element")

local SMILES = {}

local ORGANIC = {
  B = true, C = true, N = true, O = true, P = true, S = true,
  F = true, Cl = true, Br = true, I = true,
}

local AROMATIC = { b = true, c = true, n = true, o = true, p = true, s = true }

local function parse_bracket(content)
  local position = 1
  local isotope
  local digits = content:match("^(%d+)", position)
  if digits then
    isotope = tonumber(digits)
    position = position + #digits
  end

  local symbol
  local aromatic = false
  local two = content:match("^([A-Z][a-z])", position)
  if two and Element.get(two) then
    symbol = two
    position = position + 2
  else
    local one = content:match("^([A-Za-z*])", position)
    if not one then
      error("chem.smiles: bad bracket atom '[" .. content .. "]'", 3)
    end
    symbol = one
    position = position + 1
    if symbol:match("^%l") then
      aromatic = true
      symbol = symbol:upper()
    end
  end

  local chirality
  local chirality_text = content:match("^(@+)", position)
  if chirality_text then
    chirality = chirality_text
    position = position + #chirality_text
  end

  local hydrogens
  local hydrogen_text = content:match("^H(%d*)", position)
  if hydrogen_text then
    hydrogens = hydrogen_text == "" and 1 or tonumber(hydrogen_text)
    position = position + 1 + #hydrogen_text
  end

  local charge = 0
  local sign = content:match("^([%+%-])", position)
  if sign then
    local magnitude_text = content:match("^(%d+)", position + 1)
    if magnitude_text then
      charge = (sign == "+" and 1 or -1) * tonumber(magnitude_text)
      position = position + 1 + #magnitude_text
    else
      local signs = content:match("^([%+%-]+)", position)
      for index = 1, #signs do
        if signs:sub(index, index) ~= sign then
          error("chem.smiles: mixed charge signs in '[" .. content .. "]'", 3)
        end
      end
      charge = (sign == "+" and 1 or -1) * #signs
      position = position + #signs
    end
  end

  local map
  local atom_class = content:match("^:(%d+)", position)
  if atom_class then
    map = tonumber(atom_class)
    position = position + 1 + #atom_class
  end

  if content:sub(position, position) ~= "" then
    error("chem.smiles: trailing text in '[" .. content .. "]'", 3)
  end

  return {
    symbol = symbol == "*" and nil or symbol,
    wildcard = symbol == "*",
    aromatic = aromatic,
    isotope = isotope,
    hydrogens = hydrogens,
    charge = charge,
    chirality = chirality,
    map = map,
  }
end

function SMILES.parse(text)
  if type(text) ~= "string" or text == "" then
    error("chem.smiles: SMILES must be a non-empty string", 3)
  end
  local molecule = Molecule.new()
  local position = 1
  local length = #text
  local current
  local pending_order
  local pending_aromatic
  local stack = {}
  local rings = {}

  local function connect(atom_index)
    if current and current ~= atom_index then
      local order = pending_order
      local aromatic = pending_aromatic
      if not order then
        if molecule.atoms[current].aromatic and molecule.atoms[atom_index].aromatic then
          order = 1.5
          aromatic = true
        else
          order = 1
        end
      end
      molecule:add_bond(current, atom_index, order, aromatic)
    end
    current = atom_index
    pending_order = nil
    pending_aromatic = nil
  end

  local function add_atom(spec)
    local index = molecule:add_atom(spec)
    connect(index)
    return index
  end

  while position <= length do
    local char = text:sub(position, position)
    if char == "[" then
      local close = text:find("]", position + 1, true)
      if not close then
        error("chem.smiles: unterminated bracket atom", 3)
      end
      local spec = parse_bracket(text:sub(position + 1, close - 1))
      position = close + 1
      add_atom(spec)
    elseif char == "*" then
      position = position + 1
      add_atom({ wildcard = true, hydrogens = 0 })
    elseif char == "(" then
      if not current then
        error("chem.smiles: branch without an atom", 3)
      end
      stack[#stack + 1] = current
      position = position + 1
    elseif char == ")" then
      if #stack == 0 then
        error("chem.smiles: unbalanced ')'", 3)
      end
      current = stack[#stack]
      stack[#stack] = nil
      position = position + 1
    elseif char == "." then
      current = nil
      position = position + 1
    elseif char == "-" or char == "=" or char == "#" or char == ":" or
           char == "/" or char == "\\" then
      if char == "-" then pending_order = 1
      elseif char == "=" then pending_order = 2
      elseif char == "#" then pending_order = 3
      elseif char == ":" then pending_order = 1.5; pending_aromatic = true
      else pending_order = 1 end
      position = position + 1
    elseif char:match("%d") or char == "%" then
      local key
      if char == "%" then
        key = text:sub(position + 1, position + 2)
        if #key < 2 or not key:match("^%d%d$") then
          error("chem.smiles: '%' ring closure needs two digits", 3)
        end
        position = position + 3
      else
        key = char
        position = position + 1
      end
      if not current then
        error("chem.smiles: ring closure without an atom", 3)
      end
      local open = rings[key]
      if open then
        local order = pending_order or open.order
        local aromatic = pending_aromatic or open.aromatic
        if not order then
          if molecule.atoms[current].aromatic and molecule.atoms[open.atom].aromatic then
            order = 1.5
            aromatic = true
          else
            order = 1
          end
        end
        molecule:add_bond(open.atom, current, order, aromatic)
        rings[key] = nil
        pending_order = nil
        pending_aromatic = nil
      else
        rings[key] = { atom = current, order = pending_order,
          aromatic = pending_aromatic }
        pending_order = nil
        pending_aromatic = nil
      end
    elseif char == "]" or char == ")" then
      error("chem.smiles: unexpected '" .. char .. "'", 3)
    elseif char:match("%u") then
      local two = text:sub(position, position + 1)
      local symbol
      if ORGANIC[two] then
        symbol = two
        position = position + 2
      else
        symbol = char
        position = position + 1
        if not ORGANIC[symbol] then
          error("chem.smiles: '" .. symbol .. "' must be written in brackets", 3)
        end
      end
      add_atom({ symbol = symbol })
    elseif AROMATIC[char] then
      position = position + 1
      add_atom({ symbol = char:upper(), aromatic = true })
    else
      error("chem.smiles: unexpected character '" .. char .. "'", 3)
    end
  end

  if #stack > 0 then
    error("chem.smiles: unbalanced '('", 3)
  end
  for key in pairs(rings) do
    error("chem.smiles: unclosed ring " .. key, 3)
  end
  if molecule.n_atoms == 0 then
    error("chem.smiles: no atoms parsed", 3)
  end
  return molecule
end

local function atom_token(atom)
  local symbol = atom.symbol or "*"
  if atom.wildcard or symbol == "*" then return "*" end
  local aromatic = atom.aromatic
  local simple = (not aromatic and ORGANIC[symbol]) or
    (aromatic and AROMATIC[symbol:lower()] ~= nil)
  local charge = atom.charge or 0
  local needs_bracket = atom.isotope ~= nil or charge ~= 0 or
    atom.explicit_hydrogens ~= nil or atom.chirality ~= nil or
    atom.map ~= nil or not simple
  if not needs_bracket then
    return aromatic and symbol:lower() or symbol
  end

  local parts = {}
  if atom.isotope then parts[#parts + 1] = tostring(atom.isotope) end
  parts[#parts + 1] = aromatic and symbol:lower() or symbol
  if atom.chirality and atom.chirality ~= "" then
    parts[#parts + 1] = atom.chirality
  end
  if atom.explicit_hydrogens ~= nil then
    if atom.explicit_hydrogens > 0 then
      parts[#parts + 1] = "H" ..
        (atom.explicit_hydrogens > 1 and tostring(atom.explicit_hydrogens) or "")
    elseif atom.explicit_hydrogens == 0 then
      parts[#parts + 1] = "H0"
    end
  end
  if charge ~= 0 then
    local sign = charge > 0 and "+" or "-"
    local magnitude = math.abs(charge)
    if magnitude == 1 then
      parts[#parts + 1] = sign
    else
      parts[#parts + 1] = sign .. tostring(magnitude)
    end
  end
  if atom.map ~= nil then
    parts[#parts + 1] = ":" .. tostring(atom.map)
  end
  return "[" .. table.concat(parts) .. "]"
end

local function bond_symbol(bond, from_atom, to_atom)
  local order = bond.order or 1
  local both_aromatic = from_atom.aromatic and to_atom.aromatic
  if bond.aromatic or order == 1.5 then
    return both_aromatic and "" or ":"
  end
  if order == 2 then return "=" end
  if order == 3 then return "#" end
  if order == 1 then
    return both_aromatic and "-" or ""
  end
  error("chem.smiles: cannot write bond order " .. tostring(order), 3)
end

local function write_component(molecule, root, visited)
  local children = {}
  local preorder = {}
  local counter = 0
  local ring_edges = {}
  local ring_seen = {}
  local parent_bond = {}

  local function visit(atom)
    visited[atom] = true
    counter = counter + 1
    preorder[atom] = counter
    children[atom] = {}
    local neighbors = molecule:neighbors(atom)
    table.sort(neighbors, function(a, b) return a.index < b.index end)
    for _, neighbor in ipairs(neighbors) do
      local other = neighbor.index
      local bond = neighbor.bond
      if bond ~= parent_bond[atom] then
        if not visited[other] then
          parent_bond[other] = bond
          children[atom][#children[atom] + 1] = { atom = other, bond = bond }
          visit(other)
        elseif not ring_seen[bond] and bond ~= parent_bond[other] then
          ring_seen[bond] = true
          ring_edges[#ring_edges + 1] = { a = atom, b = other, bond = bond }
        end
      end
    end
  end
  visit(root)

  table.sort(ring_edges, function(x, y)
    local ax, ay = preorder[x.a], preorder[x.b]
    if ax > ay then ax, ay = ay, ax end
    local bx, by = preorder[y.a], preorder[y.b]
    if bx > by then bx, by = by, bx end
    if ax ~= bx then return ax < bx end
    return ay < by
  end)

  local markers = {}
  for number, edge in ipairs(ring_edges) do
    if number > 99 then
      error("chem.smiles: too many ring closures to serialize", 3)
    end
    local digit = number <= 9 and tostring(number) or
      ("%" .. string.format("%02d", number))
    local earlier, later = edge.a, edge.b
    if preorder[earlier] > preorder[later] then
      earlier, later = later, earlier
    end
    local symbol = bond_symbol(edge.bond, molecule.atoms[earlier],
      molecule.atoms[later])
    markers[earlier] = markers[earlier] or {}
    markers[earlier][#markers[earlier] + 1] = { digit = digit, bond = symbol }
    markers[later] = markers[later] or {}
    markers[later][#markers[later] + 1] = { digit = digit, bond = "" }
  end

  local out = {}
  local function emit(atom_index)
    out[#out + 1] = atom_token(molecule.atoms[atom_index])
    local atom_markers = markers[atom_index]
    if atom_markers then
      for _, marker in ipairs(atom_markers) do
        out[#out + 1] = marker.bond
        out[#out + 1] = marker.digit
      end
    end
    local atom_children = children[atom_index]
    local count = #atom_children
    for index = 1, count - 1 do
      local child = atom_children[index]
      out[#out + 1] = "("
      out[#out + 1] = bond_symbol(child.bond, molecule.atoms[atom_index],
        molecule.atoms[child.atom])
      emit(child.atom)
      out[#out + 1] = ")"
    end
    if count > 0 then
      local child = atom_children[count]
      out[#out + 1] = bond_symbol(child.bond, molecule.atoms[atom_index],
        molecule.atoms[child.atom])
      emit(child.atom)
    end
  end
  emit(root)
  return table.concat(out)
end

-- Deterministic (non-canonical) SMILES serialization of a Molecule.  Atom
-- order follows the input graph starting at the lowest unvisited atom, and
-- ring-closure digits follow the spanning-tree traversal.
function SMILES.write(molecule)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.smiles: write needs a Molecule", 3)
  end
  local n_atoms = molecule.n_atoms or #molecule.atoms
  if n_atoms == 0 then
    error("chem.smiles: molecule has no atoms", 3)
  end
  local visited = {}
  local parts = {}
  for index = 1, n_atoms do
    if not visited[index] then
      parts[#parts + 1] = write_component(molecule, index, visited)
    end
  end
  return table.concat(parts, ".")
end

return SMILES
