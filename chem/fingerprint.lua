-- Circular (Morgan/ECFP-style) and topological path fingerprints with
-- Tanimoto/Dice similarity.
--
-- Morgan/ECFP: each atom starts from an invariant hash and is re-hashed for
-- `radius` rounds with its neighbours' previous hashes and bond orders.
-- Path: hashes atom invariants and simple bond paths up to `max_length` edges
-- using a canonical forward/reverse atom-bond sequence.  Hashes are 32-bit
-- integers; similarities compare the resulting sets.

local bit = require("bit")

local Fingerprint = {}

local PRIME = 16777619

local function multiply_prime(hash)
  -- FNV-1a's multiply, kept in 32 bits with shifts.
  local high = bit.lshift(hash, 24)
  local middle = bit.lshift(hash, 8)
  local low = bit.tobit(hash * 0x93)
  return bit.tobit(high + middle + low)
end

local function hash_string(text, seed)
  local hash = bit.tobit(seed or 2166136261)
  for position = 1, #text do
    hash = bit.bxor(hash, text:byte(position))
    hash = multiply_prime(hash)
  end
  return hash
end

Fingerprint.hash_string = hash_string

local function round(value)
  return string.format("%.3f", value)
end

local function ring_membership(molecule)
  local info = {}
  for index = 1, molecule.n_atoms do info[index] = 0 end
  for _, ring in ipairs(molecule:rings()) do
    for _, index in ipairs(ring) do
      if info[index] == 0 or #ring < info[index] then info[index] = #ring end
    end
  end
  return info
end

local function invariant(atom, molecule, index, rings)
  return table.concat({
    atom.symbol,
    atom.aromatic and "a" or "A",
    atom.charge or 0,
    atom.isotope or 0,
    molecule:degree(index),
    molecule:hydrogen_count(index),
    rings[index],
  }, "|")
end

-- Returns a table mapping 32-bit hash -> true.
function Fingerprint.morgan(molecule, options)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.fingerprint: morgan needs a Molecule", 3)
  end
  local n_atoms = molecule.n_atoms or #molecule.atoms
  if n_atoms == 0 then
    error("chem.fingerprint: morgan needs a molecule with atoms", 3)
  end
  if options ~= nil and type(options) ~= "table" then
    error("chem.fingerprint: morgan options must be a table", 3)
  end
  options = options or {}
  local radius = options.radius or 2
  if type(radius) ~= "number" or radius ~= math.floor(radius) or radius < 0 then
    error("chem.fingerprint: morgan radius must be a non-negative integer", 3)
  end
  local hashes = {}
  local current = {}
  local rings = ring_membership(molecule)

  for index = 1, n_atoms do
    current[index] = hash_string(
      invariant(molecule:atom(index), molecule, index, rings))
    hashes[current[index]] = true
  end

  for _ = 1, radius do
    local next_hashes = {}
    for index = 1, n_atoms do
      local parts = {}
      for _, neighbor in ipairs(molecule:neighbors(index)) do
        parts[#parts + 1] = string.format("%.2f:%d", neighbor.bond.order,
          current[neighbor.index])
      end
      table.sort(parts)
      local seed = hash_string(table.concat(parts, ","), current[index])
      next_hashes[index] = seed
      hashes[seed] = true
    end
    current = next_hashes
  end

  return hashes
end

local function count(set)
  local total = 0
  for _ in pairs(set) do total = total + 1 end
  return total
end

function Fingerprint.size(set)
  return count(set)
end

local function canonical_path(atoms_seq, bonds_seq)
  local forward = {}
  for index = 1, #atoms_seq do
    forward[#forward + 1] = atoms_seq[index]
    if bonds_seq[index] then forward[#forward + 1] = bonds_seq[index] end
  end
  local reverse = {}
  for index = #atoms_seq, 1, -1 do
    reverse[#reverse + 1] = atoms_seq[index]
    if index > 1 then reverse[#reverse + 1] = bonds_seq[index - 1] end
  end
  local forward_text = table.concat(forward, "|")
  local reverse_text = table.concat(reverse, "|")
  return forward_text < reverse_text and forward_text or reverse_text
end

-- Hashed atom invariants and simple bond paths up to options.max_length
-- edges (default 5).  Paths are canonicalised against reversal and have the
-- atom/bond sequence hashed as a set entry.
function Fingerprint.path(molecule, options)
  if options ~= nil and type(options) ~= "table" then
    error("chem.fingerprint: path options must be a table", 3)
  end
  options = options or {}
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.fingerprint: path needs a Molecule", 3)
  end
  local n_atoms = molecule.n_atoms or #molecule.atoms
  if n_atoms == 0 then
    error("chem.fingerprint: path needs a molecule with atoms", 3)
  end
  local max_length = options.max_length or 5
  if type(max_length) ~= "number" or max_length < 1 or
     max_length ~= math.floor(max_length) then
    error("chem.fingerprint: path max_length must be a positive integer", 3)
  end

  local rings = ring_membership(molecule)
  local tokens = {}
  local hashes = {}
  for index = 1, n_atoms do
    tokens[index] = invariant(molecule:atom(index), molecule, index, rings)
    hashes[hash_string("A|" .. tokens[index])] = true
  end

  local adjacency = {}
  for index = 1, n_atoms do adjacency[index] = {} end
  for _, bond in ipairs(molecule.bonds) do
    adjacency[bond.i][#adjacency[bond.i] + 1] = { index = bond.j, bond = bond }
    adjacency[bond.j][#adjacency[bond.j] + 1] = { index = bond.i, bond = bond }
  end
  for index = 1, n_atoms do
    table.sort(adjacency[index], function(a, b) return a.index < b.index end)
  end

  local function walk(current, visited, atoms_seq, bonds_seq, depth)
    for _, neighbor in ipairs(adjacency[current]) do
      local next_index = neighbor.index
      if not visited[next_index] then
        visited[next_index] = true
        atoms_seq[#atoms_seq + 1] = tokens[next_index]
        bonds_seq[#bonds_seq + 1] = string.format("%.2f",
          neighbor.bond.order or 1)
        local key = "P|" .. canonical_path(atoms_seq, bonds_seq)
        hashes[hash_string(key)] = true
        if depth + 1 < max_length then
          walk(next_index, visited, atoms_seq, bonds_seq, depth + 1)
        end
        atoms_seq[#atoms_seq] = nil
        bonds_seq[#bonds_seq] = nil
        visited[next_index] = nil
      end
    end
  end

  for start = 1, n_atoms do
    local visited = { [start] = true }
    walk(start, visited, { tokens[start] }, {}, 0)
  end
  return hashes
end

function Fingerprint.tanimoto(first, second)
  if type(first) ~= "table" or type(second) ~= "table" then
    error("chem.fingerprint: tanimoto needs two fingerprints", 3)
  end
  local intersection = 0
  for hash in pairs(first) do
    if second[hash] then intersection = intersection + 1 end
  end
  local union = count(first) + count(second) - intersection
  if union == 0 then return 0 end
  return intersection / union
end

function Fingerprint.tversky(first, second, alpha, beta)
  if type(first) ~= "table" or type(second) ~= "table" then
    error("chem.fingerprint: tversky needs two fingerprints", 3)
  end
  alpha, beta = alpha or 1, beta or 1
  if type(alpha) ~= "number" or alpha ~= alpha or alpha < 0 then
    error("chem.fingerprint: tversky alpha must be a non-negative number", 3)
  end
  if type(beta) ~= "number" or beta ~= beta or beta < 0 then
    error("chem.fingerprint: tversky beta must be a non-negative number", 3)
  end
  local intersection = 0
  for hash in pairs(first) do
    if second[hash] then intersection = intersection + 1 end
  end
  local only_first = count(first) - intersection
  local only_second = count(second) - intersection
  local denominator = intersection + alpha * only_first + beta * only_second
  if denominator == 0 then return 0 end
  return intersection / denominator
end

function Fingerprint.symmetric_difference(first, second)
  if type(first) ~= "table" or type(second) ~= "table" then
    error("chem.fingerprint: symmetric_difference needs two fingerprints", 3)
  end
  local total = 0
  for hash in pairs(first) do
    if not second[hash] then total = total + 1 end
  end
  for hash in pairs(second) do
    if not first[hash] then total = total + 1 end
  end
  return total
end

function Fingerprint.dice(first, second)
  if type(first) ~= "table" or type(second) ~= "table" then
    error("chem.fingerprint: dice needs two fingerprints", 3)
  end
  local intersection = 0
  for hash in pairs(first) do
    if second[hash] then intersection = intersection + 1 end
  end
  local total = count(first) + count(second)
  if total == 0 then return 0 end
  return 2 * intersection / total
end

-- Convenience: fingerprint a SMILES string.
function Fingerprint.from_smiles(text, options)
  local smiles = require("chem.smiles")
  return Fingerprint.morgan(smiles.parse(text), options)
end

return Fingerprint
