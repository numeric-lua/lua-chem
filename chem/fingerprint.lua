-- Circular (Morgan/ECFP-style) fingerprints and Tanimoto similarity.
--
-- Each atom starts from an invariant hash and is re-hashed for `radius`
-- rounds with its neighbours' previous hashes and bond orders.  Every hash at
-- every round is collected, which is the ECFP construction.  Hashes are
-- 32-bit integers; Tanimoto compares the resulting sets.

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
  options = options or {}
  local radius = options.radius or 2
  local hashes = {}
  local current = {}
  local rings = ring_membership(molecule)

  for index = 1, molecule.n_atoms do
    current[index] = hash_string(
      invariant(molecule:atom(index), molecule, index, rings))
    hashes[current[index]] = true
  end

  for _ = 1, radius do
    local next_hashes = {}
    for index = 1, molecule.n_atoms do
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

-- Convenience: fingerprint a SMILES string.
function Fingerprint.from_smiles(text, options)
  local smiles = require("chem.smiles")
  return Fingerprint.morgan(smiles.parse(text), options)
end

return Fingerprint
