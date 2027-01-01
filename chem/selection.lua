-- NGL/MDAnalysis-inspired atom selection language.
--
--   protein, nucleic, backbone, sidechain, water, ion, hetero, polymer
--   name CA, name CA,C,N
--   resname ALA,GLY
--   resseq 1-10,15        (residue sequence number, insertion codes ignored)
--   resindex 1-3          (1-based residue order in the topology)
--   index 1-5,9           (1-based atom order)
--   chain A, chain A,B
--   element C,N,O         (symbols, case-insensitive)
--   segid PROA
--   insertion A,B         (PDB insertion codes)
--   altloc A,B            (PDB alternate-location identifiers)
--   within 5 of (protein)
--   within image 5 of (protein)  (minimum image through topology.unit_cell)
--   byres (<selection>)   all atoms of residues touched by <selection>
--   bychain (<selection>) all atoms of chains touched by <selection>
--   bonded to (<selection>) atoms directly bonded to <selection>
--   and / or / not, parentheses
--
-- Keywords are case-insensitive; residue and element values are folded to
-- upper case, atom names are compared exactly.

local Selection = {}

local AMINO = {}
for _, name in ipairs({
  "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
  "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
  "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH",
  "LYN", "MSE", "SEC", "PYL",
}) do
  AMINO[name] = true
end

local NUCLEIC = {}
for _, name in ipairs({
  "A", "C", "G", "U", "T", "DA", "DC", "DG", "DT", "DU",
  "ADE", "CYT", "GUA", "THY", "URA", "RA", "RC", "RG", "RU",
}) do
  NUCLEIC[name] = true
end

local WATER = {}
for _, name in ipairs({ "HOH", "WAT", "H2O", "TIP", "TIP3", "TIP4", "SPC", "SOL" }) do
  WATER[name] = true
end

local IONS = {}
for _, name in ipairs({
  "NA", "CL", "K", "MG", "CA", "ZN", "FE", "MN", "CU", "CO", "NI", "CD",
  "HG", "LI", "CS", "RB", "SR", "BA", "AL", "BR", "IOD", "F",
}) do
  IONS[name] = true
end

local PROTEIN_BACKBONE = { N = true, CA = true, C = true, O = true, OXT = true }
local NUCLEIC_BACKBONE = {
  P = true, OP1 = true, OP2 = true, ["O5'"] = true, ["C5'"] = true,
  ["C4'"] = true, ["C3'"] = true, ["O3'"] = true,
}

local KEYWORDS = {
  all = true, none = true, protein = true, nucleic = true, backbone = true,
  sidechain = true, water = true, ion = true, hetero = true, polymer = true,
  hydrogen = true, name = true, resname = true, resseq = true, resid = true,
  resindex = true, index = true, chain = true, element = true, segid = true,
  insertion = true, altloc = true,
  within = true, byres = true, bychain = true, bonded = true,
  ["and"] = true, ["or"] = true, ["not"] = true,
}

local function tokenize(expr)
  local tokens, position = {}, 1
  local length = #expr
  while position <= length do
    local char = expr:sub(position, position)
    if char:match("%s") then
      position = position + 1
    elseif char == "(" or char == ")" or char == "," then
      tokens[#tokens + 1] = char
      position = position + 1
    elseif char == "'" or char == '"' then
      local close = expr:find(char, position + 1, true)
      if not close then
        error("chem.selection: unterminated quote in '" .. expr .. "'", 3)
      end
      tokens[#tokens + 1] = expr:sub(position + 1, close - 1)
      position = close + 1
    else
      local word = expr:match("^[^%s(),]+", position)
      tokens[#tokens + 1] = word
      position = position + #word
    end
  end
  return tokens
end

local function parse_ranges(text)
  local set = {}
  for part in tostring(text):gmatch("[^,]+") do
    part = part:gsub("%s", "")
    if part ~= "" then
      local first, last = part:match("^(%-?%d+)%-(%-?%d+)$")
      if first then
        first, last = tonumber(first), tonumber(last)
        if first > last then first, last = last, first end
        for value = first, last do set[value] = true end
      else
        local value = tonumber(part)
        if not value then
          error("chem.selection: '" .. part .. "' is not an integer or range", 3)
        end
        set[value] = true
      end
    end
  end
  return set
end

local function upper(value)
  return tostring(value):upper()
end

local function is_terminal(token)
  return token == nil or token == "(" or token == ")" or token == "and" or
    token == "or" or token == "not" or KEYWORDS[token]
end

local function distance2(a, b)
  local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
  return dx * dx + dy * dy + dz * dz
end

local function image_distance2(a, b, box)
  if not box or not box.a then return distance2(a, b) end
  local function wrap(delta, length)
    return delta - length * math.floor(delta / length + 0.5)
  end
  local dx = wrap(a[1] - b[1], box.a)
  local dy = wrap(a[2] - b[2], box.b)
  local dz = wrap(a[3] - b[3], box.c)
  return dx * dx + dy * dy + dz * dz
end

local Parser = {}
Parser.__index = Parser

local function new_parser(expr)
  return setmetatable({ tokens = tokenize(expr), position = 1, expr = expr }, Parser)
end

function Parser:peek()
  return self.tokens[self.position]
end

function Parser:next()
  local token = self.tokens[self.position]
  self.position = self.position + 1
  return token
end

function Parser:expect(word)
  local token = self:next()
  if token ~= word then
    error(string.format("chem.selection: expected '%s' in '%s', got '%s'",
      word, self.expr, tostring(token)), 3)
  end
end

function Parser:parse()
  local predicate = self:parse_or()
  if self:peek() ~= nil then
    error(string.format("chem.selection: unexpected '%s' in '%s'",
      tostring(self:peek()), self.expr), 3)
  end
  return predicate
end

function Parser:parse_or()
  local left = self:parse_and()
  while self:peek() == "or" do
    self:next()
    local right = self:parse_and()
    local previous = left
    left = function(atom, index, coords, atoms, topology)
      return previous(atom, index, coords, atoms, topology) or
        right(atom, index, coords, atoms, topology)
    end
  end
  return left
end

function Parser:parse_and()
  local left = self:parse_unary()
  while self:peek() == "and" do
    self:next()
    local right = self:parse_unary()
    local previous = left
    left = function(atom, index, coords, atoms, topology)
      return previous(atom, index, coords, atoms, topology) and
        right(atom, index, coords, atoms, topology)
    end
  end
  return left
end

function Parser:parse_unary()
  local token = self:peek()
  local lower = token and token:lower()
  if lower == "not" then
    self:next()
    local inner = self:parse_unary()
    return function(atom, index, coords, atoms, topology)
      return not inner(atom, index, coords, atoms, topology)
    end
  end
  if lower == "byres" or lower == "bychain" then
    self:next()
    local inner = self:parse_unary()
    local mode = lower
    return function(atom, index, coords, atoms, topology)
      if not atoms then
        error("chem.selection: '" .. mode .. "' needs topology atoms", 3)
      end
      local residue_index = atom.residue_index
      local chain = atom.chain or ""
      for other = 1, #atoms do
        local candidate = atoms[other]
        local same
        if mode == "byres" then
          same = candidate.residue_index == residue_index
        else
          same = (candidate.chain or "") == chain
        end
        if same and inner(candidate, other, coords, atoms, topology) then
          return true
        end
      end
      return false
    end
  end
  return self:parse_primary()
end

function Parser:parse_primary()
  local token = self:peek()
  if token == "(" then
    self:next()
    local inner = self:parse_or()
    self:expect(")")
    return inner
  end
  return self:parse_term()
end

function Parser:parse_values()
  local values = {}
  local token = self:peek()
  if token == nil or token == "(" or token == ")" or
     token == "and" or token == "or" or token == "not" or KEYWORDS[token] then
    error(string.format("chem.selection: '%s' needs a value", self.expr), 3)
  end
  while true do
    token = self:peek()
    if token == "," then
      self:next()
    elseif token ~= nil and token ~= "(" and token ~= ")" and
           token ~= "and" and token ~= "or" and token ~= "not" and
           not KEYWORDS[token] then
      values[#values + 1] = self:next()
    else
      break
    end
  end
  return values
end

function Parser:parse_term()
  local token = self:next()
  if not token then
    error("chem.selection: empty selection", 3)
  end
  local word = upper(token)

  if word == "ALL" then
    return function() return true end
  elseif word == "NONE" then
    return function() return false end
  elseif word == "PROTEIN" then
    return function(atom) return AMINO[upper(atom.residue_name)] or false end
  elseif word == "NUCLEIC" then
    return function(atom) return NUCLEIC[upper(atom.residue_name)] or false end
  elseif word == "WATER" then
    return function(atom) return WATER[upper(atom.residue_name)] or false end
  elseif word == "ION" then
    return function(atom)
      return IONS[upper(atom.residue_name)] or false
    end
  elseif word == "HETERO" then
    return function(atom) return atom.hetero == true end
  elseif word == "POLYMER" then
    return function(atom) return atom.hetero ~= true end
  elseif word == "HYDROGEN" then
    return function(atom) return atom.symbol == "H" end
  elseif word == "BACKBONE" then
    return function(atom)
      local name = atom.name
      if AMINO[upper(atom.residue_name)] then
        return PROTEIN_BACKBONE[name] or false
      end
      if NUCLEIC[upper(atom.residue_name)] then
        return NUCLEIC_BACKBONE[name] or false
      end
      return false
    end
  elseif word == "SIDECHAIN" then
    return function(atom)
      if not AMINO[upper(atom.residue_name)] then return false end
      return not PROTEIN_BACKBONE[atom.name]
    end
  elseif word == "WITHIN" then
    local image = false
    local token = upper(self:next())
    if token == "IMAGE" then
      image = true
      token = self:next()
    end
    local distance = tonumber(token)
    if not distance then
      error("chem.selection: 'within' needs a distance", 3)
    end
    local of = upper(self:next())
    if of ~= "OF" then
      error("chem.selection: 'within' needs 'of'", 3)
    end
    local inner = self:parse_primary()
    local cutoff = distance * distance
    return function(atom, index, coords, atoms, topology, box_override)
      if not coords or not atoms then
        error("chem.selection: 'within' needs coordinates", 3)
      end
      local here = coords[index]
      local box = image and
        (box_override or (topology and topology.unit_cell)) or nil
      for other = 1, #coords do
        if inner(atoms[other], other, coords, atoms, topology, box_override) then
          local d2
          if image then
            d2 = image_distance2(here, coords[other], box)
          else
            d2 = distance2(here, coords[other])
          end
          if d2 <= cutoff then return true end
        end
      end
      return false
    end
  elseif word == "BONDED" then
    local to = upper(self:next())
    if to ~= "TO" then
      error("chem.selection: 'bonded' needs 'to'", 3)
    end
    local inner = self:parse_primary()
    return function(atom, index, coords, atoms, topology)
      if not topology or not topology.bonds or not atoms then
        error("chem.selection: 'bonded' needs topology bonds", 3)
      end
      for _, bond in ipairs(topology.bonds) do
        local other
        if bond.i == index then
          other = bond.j
        elseif bond.j == index then
          other = bond.i
        end
        if other and inner(atoms[other], other, coords, atoms, topology) then
          return true
        end
      end
      return false
    end
  end

  local value_keywords = {
    NAME = true, RESNAME = true, RESSEQ = true, RESID = true,
    RESINDEX = true, INDEX = true, CHAIN = true, ELEMENT = true,
    SEGID = true, INSERTION = true, ALTLOC = true,
  }
  if not value_keywords[word] then
    error(string.format("chem.selection: unknown keyword '%s' in '%s'",
      word, self.expr), 3)
  end

  local values = self:parse_values()
  if #values == 0 then
    error(string.format("chem.selection: '%s' needs a value", word), 3)
  end

  if word == "NAME" then
    local set = {}
    for _, value in ipairs(values) do set[value] = true end
    return function(atom) return set[atom.name] or false end
  elseif word == "RESNAME" then
    local set = {}
    for _, value in ipairs(values) do set[upper(value)] = true end
    return function(atom) return set[upper(atom.residue_name)] or false end
  elseif word == "RESSEQ" or word == "RESID" then
    local set = {}
    for _, value in ipairs(values) do
      for number in pairs(parse_ranges(value)) do set[number] = true end
    end
    return function(atom) return set[atom.resseq] or false end
  elseif word == "RESINDEX" then
    local set = {}
    for _, value in ipairs(values) do
      for number in pairs(parse_ranges(value)) do set[number] = true end
    end
    return function(atom) return set[atom.residue_index] or false end
  elseif word == "INDEX" then
    local set = {}
    for _, value in ipairs(values) do
      for number in pairs(parse_ranges(value)) do set[number] = true end
    end
    return function(_, index) return set[index] or false end
  elseif word == "CHAIN" then
    local set = {}
    for _, value in ipairs(values) do set[value] = true end
    return function(atom) return set[atom.chain or ""] or false end
  elseif word == "ELEMENT" then
    local set = {}
    for _, value in ipairs(values) do
      local symbol = value:sub(1, 1):upper() .. value:sub(2):lower()
      set[symbol] = true
    end
    return function(atom) return set[atom.symbol] or false end
  elseif word == "SEGID" then
    local set = {}
    for _, value in ipairs(values) do set[upper(value)] = true end
    return function(atom) return set[upper(atom.segid or "")] or false end
  elseif word == "INSERTION" then
    local set = {}
    for _, value in ipairs(values) do set[value] = true end
    return function(atom) return set[atom.insertion or ""] or false end
  elseif word == "ALTLOC" then
    local set = {}
    for _, value in ipairs(values) do set[value] = true end
    return function(atom) return set[atom.altloc or ""] or false end
  end

  error(string.format("chem.selection: unknown keyword '%s' in '%s'",
    word, self.expr), 3)
end

function Selection.compile(expr)
  if type(expr) == "function" then return expr end
  if type(expr) ~= "string" or expr:match("^%s*$") then
    error("chem.selection: selection must be a non-empty string", 3)
  end
  return new_parser(expr):parse()
end

-- Returns the 1-based atom indices selected by expr.  Optional box overrides
-- topology.unit_cell for `within image`; coords/box are used by System:select.
function Selection.select(topology, expr, coords, box)
  local predicate = Selection.compile(expr)
  local result = {}
  for index, atom in ipairs(topology.atoms) do
    if predicate(atom, index, coords, topology.atoms, topology, box) then
      result[#result + 1] = index
    end
  end
  return result
end

function Selection.matches(atom, expr)
  return Selection.compile(expr)(atom, atom.index, nil)
end

return Selection
