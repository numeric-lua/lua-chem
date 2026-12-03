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
  local signs = content:match("^([%+%-]+)", position)
  if signs then
    local positive = signs:sub(1, 1) == "+"
    charge = positive and #signs or -#signs
    position = position + #signs
  else
    local sign, magnitude = content:match("^([%+%-])(%d+)", position)
    if sign then
      charge = (sign == "+" and 1 or -1) * tonumber(magnitude)
      position = position + 1 + #magnitude
    end
  end

  local atom_class = content:match("^:(%d+)", position)
  if atom_class then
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

return SMILES
