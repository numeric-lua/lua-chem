-- SMARTS parser producing a pattern graph for substructure search.
--
-- Supported atom primitives: element symbols (`C`, `c`), `a`/`A`, `*`, `#n`,
-- `Dn`/`Xn` degree, `xn` ring connectivity, `vn` total valence, `Hn`, `Rn`,
-- `rn`, `+`/`-`/`+n`/`-n`, `@` (ignored), with `;` as AND, `,` as OR and a
-- leading `!` for negation, plus `[...]` lists.
--
-- Bonds: `-` single, `=` double, `#` triple, `:` aromatic, `~` any, `/` and
-- `\` as single.  Branches, ring closures and `.` work as in SMILES.

local Element = require("chem.element")

local SMARTS = {}

local AROMATIC = { b = true, c = true, n = true, o = true, p = true, s = true }

local function number_suffix(text)
  local digits = text:match("^(%d+)")
  if digits then
    return tonumber(digits), text:sub(#digits + 1)
  end
  return 1, text
end

local function ring_size_of(molecule, index)
  local smallest
  for _, ring in ipairs(molecule:rings()) do
    for _, atom in ipairs(ring) do
      if atom == index then
        if not smallest or #ring < smallest then smallest = #ring end
        break
      end
    end
  end
  return smallest
end

local function total_valence(molecule, index)
  local total = molecule:hydrogen_count(index)
  for _, neighbor in ipairs(molecule:neighbors(index)) do
    total = total + neighbor.bond.order
  end
  return total
end

local function ring_connectivity(molecule, index)
  local neighbors = {}
  for _, ring in ipairs(molecule:rings()) do
    local count = #ring
    for position = 1, count do
      if ring[position] == index then
        local previous = position == 1 and count or position - 1
        local following = position == count and 1 or position + 1
        neighbors[ring[previous]] = true
        neighbors[ring[following]] = true
      end
    end
  end
  local total = 0
  for _ in pairs(neighbors) do total = total + 1 end
  return total
end

-- An atom expression such as C, c, N+, NH4+, CH3 or O-.
local function atom_expression(text)
  local symbol, rest = text:match("^([A-Z][a-z]?)(.*)$")
  local aromatic = false
  if not symbol then
    symbol, rest = text:match("^([a-z])(.*)$")
    aromatic = symbol ~= nil
  end
  if not symbol then return nil end
  local element = Element.get(symbol)
  if not element then return nil end
  local hydrogens
  local hydrogen_text = rest:match("^H(%d*)")
  if hydrogen_text then
    hydrogens = hydrogen_text == "" and 1 or tonumber(hydrogen_text)
    rest = rest:gsub("^H%d*", "")
  end
  local charge
  local sign, magnitude = rest:match("^([%+%-])(%d*)")
  if sign then
    charge = (sign == "+" and 1 or -1) * (tonumber(magnitude) or 1)
    rest = rest:gsub("^[%+%-]%d*", "")
  end
  if rest ~= "" then return nil end
  return function(atom, molecule, index)
    if atom.symbol ~= element.symbol then return false end
    if aromatic and atom.aromatic ~= true then return false end
    if not aromatic and atom.aromatic == true then return false end
    if hydrogens and molecule:hydrogen_count(index) ~= hydrogens then return false end
    if charge and (atom.charge or 0) ~= charge then return false end
    return true
  end
end

local function primitive(text)
  local negated = false
  if text:sub(1, 1) == "!" then
    negated = true
    text = text:sub(2)
  end
  local predicate = atom_expression(text)
  if text == "*" then
    predicate = function() return true end
  elseif text == "a" then
    predicate = function(atom) return atom.aromatic == true end
  elseif text == "A" then
    predicate = function(atom) return atom.aromatic ~= true end
  elseif text:match("^#%d+$") then
    local number = tonumber(text:sub(2))
    predicate = function(atom)
      return atom.element ~= nil and atom.element.number == number
    end
  elseif text:match("^D%d+$") then
    local degree = tonumber(text:sub(2))
    predicate = function(_, molecule, index) return molecule:degree(index) == degree end
  elseif text:match("^X%d+$") then
    local degree = tonumber(text:sub(2))
    predicate = function(_, molecule, index) return molecule:degree(index) == degree end
  elseif text:match("^x%d+$") then
    local count = tonumber(text:sub(2))
    predicate = function(_, molecule, index)
      return ring_connectivity(molecule, index) == count
    end
  elseif text:match("^v%d+$") then
    local count = tonumber(text:sub(2))
    predicate = function(_, molecule, index)
      return total_valence(molecule, index) == count
    end
  elseif text:match("^H%d*$") then
    local count = tonumber(text:sub(2)) or 1
    predicate = function(_, molecule, index)
      return molecule:hydrogen_count(index) == count
    end
  elseif text:match("^R%d*$") then
    local size = tonumber(text:sub(2))
    predicate = function(_, molecule, index)
      if size == 0 then return not molecule:is_in_ring(index) end
      if size then
        return ring_size_of(molecule, index) == size
      end
      return molecule:is_in_ring(index)
    end
  elseif text:match("^r%d+$") then
    local size = tonumber(text:sub(2))
    predicate = function(_, molecule, index)
      if size == 0 then return not molecule:is_in_ring(index) end
      return ring_size_of(molecule, index) == size
    end
  elseif text:match("^[%+%-]%d*$") then
    local sign = text:sub(1, 1) == "+" and 1 or -1
    local magnitude = tonumber(text:sub(2)) or 1
    local charge = sign * magnitude
    predicate = function(atom) return (atom.charge or 0) == charge end
  elseif AROMATIC[text] then
    local symbol = text:upper()
    predicate = function(atom)
      return atom.aromatic == true and atom.symbol == symbol
    end
  elseif text:match("^[A-Z][a-z]?$") then
    local element = Element.get(text)
    if element then
      predicate = function(atom)
        return atom.symbol == element.symbol and atom.aromatic ~= true
      end
    end
  end
  if not predicate then
    error("chem.smarts: unsupported primitive '" .. text .. "'", 3)
  end
  if negated then
    local inner = predicate
    return function(atom, molecule, index)
      return not inner(atom, molecule, index)
    end
  end
  return predicate
end

local function bracket_predicate(content)
  local terms = {}
  for term in (content .. ";"):gmatch("([^;]+)") do
    local alternatives = {}
    for alternative in (term .. ","):gmatch("([^,]+)") do
      alternatives[#alternatives + 1] = primitive(alternative)
    end
    terms[#terms + 1] = function(atom, molecule, index)
      for _, predicate in ipairs(alternatives) do
        if predicate(atom, molecule, index) then return true end
      end
      return false
    end
  end
  return function(atom, molecule, index)
    for _, predicate in ipairs(terms) do
      if not predicate(atom, molecule, index) then return false end
    end
    return true
  end
end

function SMARTS.parse(text)
  if type(text) ~= "string" or text == "" then
    error("chem.smarts: pattern must be a non-empty string", 3)
  end
  local pattern = { atoms = {}, bonds = {}, n_atoms = 0 }
  local position, length = 1, #text
  local current, pending_order, pending_any
  local stack, rings = {}, {}

  local function add_atom(predicate, description)
    pattern.n_atoms = pattern.n_atoms + 1
    pattern.atoms[pattern.n_atoms] = {
      predicate = predicate,
      description = description or "?",
    }
    return pattern.n_atoms
  end

  local function connect(index)
    if current and current ~= index then
      pattern.bonds[#pattern.bonds + 1] = {
        i = current, j = index, order = pending_order, any = pending_any,
      }
    end
    current = index
    pending_order, pending_any = nil, nil
  end

  while position <= length do
    local char = text:sub(position, position)
    if char == "[" then
      local close = text:find("]", position + 1, true)
      if not close then
        error("chem.smarts: unterminated bracket", 3)
      end
      local content = text:sub(position + 1, close - 1)
      position = close + 1
      connect(add_atom(bracket_predicate(content), content))
    elseif char == "*" then
      position = position + 1
      connect(add_atom(function() return true end, "*"))
    elseif char == "(" then
      stack[#stack + 1] = current
      position = position + 1
    elseif char == ")" then
      if #stack == 0 then
        error("chem.smarts: unbalanced ')'", 3)
      end
      current = stack[#stack]
      stack[#stack] = nil
      position = position + 1
    elseif char == "." then
      current = nil
      position = position + 1
    elseif char == "-" or char == "=" or char == "#" or char == ":" or
           char == "~" or char == "/" or char == "\\" then
      if char == "-" or char == "/" or char == "\\" then
        pending_order = 1
      elseif char == "=" then pending_order = 2
      elseif char == "#" then pending_order = 3
      elseif char == ":" then pending_order = 1.5
      else pending_any = true end
      position = position + 1
    elseif char:match("%d") or char == "%" then
      local key
      if char == "%" then
        key = text:sub(position + 1, position + 2)
        position = position + 3
      else
        key = char
        position = position + 1
      end
      if rings[key] then
        pattern.bonds[#pattern.bonds + 1] = {
          i = rings[key], j = current, order = pending_order,
          any = pending_any,
        }
        rings[key] = nil
        pending_order, pending_any = nil, nil
      else
        rings[key] = current
        pending_order, pending_any = nil, nil
      end
    elseif char:match("%u") then
      local two = text:sub(position, position + 1)
      if Element.get(two) and two:match("^[A-Z][a-z]$") then
        local element = Element.get(two)
        position = position + 2
        connect(add_atom(function(atom)
          return atom.symbol == element.symbol and atom.aromatic ~= true
        end, two))
      else
        local element = Element.get(char)
        if not element then
          error("chem.smarts: unknown element '" .. char .. "'", 3)
        end
        position = position + 1
        connect(add_atom(function(atom)
          return atom.symbol == element.symbol and atom.aromatic ~= true
        end, char))
      end
    elseif AROMATIC[char] then
      position = position + 1
      local symbol = char:upper()
      connect(add_atom(function(atom)
        return atom.symbol == symbol and atom.aromatic == true
      end, char))
    else
      error("chem.smarts: unexpected character '" .. char .. "'", 3)
    end
  end

  if #stack > 0 then
    error("chem.smarts: unbalanced '('", 3)
  end
  for key in pairs(rings) do
    error("chem.smarts: unclosed ring " .. key, 3)
  end
  if pattern.n_atoms == 0 then
    error("chem.smarts: no atoms parsed", 3)
  end
  return pattern
end

return SMARTS
