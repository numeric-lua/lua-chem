-- Substructure search: an SMARTS pattern graph matched against a Molecule.
--
-- The matcher is a backtracking subgraph isomorphism (non-induced): every
-- pattern bond must exist in the target, extra target bonds between matched
-- atoms are allowed, and an atom can be used once.  Pattern atoms are ordered
-- by candidate count so the search prunes early.

local SMARTS = require("chem.smarts")

local Substructure = {}

local function find_bond(molecule, i, j)
  for _, bond in ipairs(molecule.bonds) do
    if (bond.i == i and bond.j == j) or (bond.i == j and bond.j == i) then
      return bond
    end
  end
  return nil
end

local function bond_matches(pattern_bond, molecule, target_i, target_j)
  if pattern_bond.any then return true end
  local bond = find_bond(molecule, target_i, target_j)
  if not bond then return false end
  local order = pattern_bond.order
  if order == nil then
    -- The SMARTS default bond matches single and aromatic bonds.
    return bond.order == 1 or bond.aromatic == true
  elseif order == 1.5 then
    return bond.aromatic == true
  elseif order == 1 then
    return bond.order == 1 and bond.aromatic ~= true
  end
  return bond.order == order
end

function Substructure.compile(pattern)
  if type(pattern) == "table" then return pattern end
  return SMARTS.parse(pattern)
end

local function validate_options(opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.substructure: options must be a table", 3)
  end
  opts = opts or {}
  local limit = opts.limit
  if limit == nil then return 1000 end
  if type(limit) ~= "number" or limit ~= math.floor(limit) or limit < 1 then
    error("chem.substructure: limit must be a positive integer", 3)
  end
  return limit
end

-- Returns a list of matches; each match maps pattern atom index -> target
-- atom index (1-based).  opts.limit defaults to 1000 and must be a positive
-- integer.
function Substructure.match(molecule, pattern, opts)
  local limit = validate_options(opts)
  opts = opts or {}
  pattern = Substructure.compile(pattern)

  local candidates = {}
  for p = 1, pattern.n_atoms do
    local list = {}
    for target = 1, molecule.n_atoms do
      if pattern.atoms[p].predicate(molecule:atom(target), molecule, target) then
        list[#list + 1] = target
      end
    end
    if #list == 0 then return {} end
    candidates[p] = list
  end

  local order = {}
  for p = 1, pattern.n_atoms do order[p] = p end
  table.sort(order, function(a, b) return #candidates[a] < #candidates[b] end)

  local mapping, used, results = {}, {}, {}
  local function verify(pattern_atom, target_atom)
    for _, bond in ipairs(pattern.bonds) do
      local other
      if bond.i == pattern_atom then other = bond.j
      elseif bond.j == pattern_atom then other = bond.i end
      if other and mapping[other] then
        if not bond_matches(bond, molecule, target_atom, mapping[other]) then
          return false
        end
      end
    end
    return true
  end

  local function search(depth)
    if #results >= limit then return end
    if depth > pattern.n_atoms then
      local copy = {}
      for p = 1, pattern.n_atoms do copy[p] = mapping[p] end
      results[#results + 1] = copy
      return
    end
    local pattern_atom = order[depth]
    for _, target_atom in ipairs(candidates[pattern_atom]) do
      if not used[target_atom] and verify(pattern_atom, target_atom) then
        mapping[pattern_atom] = target_atom
        used[target_atom] = true
        search(depth + 1)
        used[target_atom] = nil
        mapping[pattern_atom] = nil
      end
    end
  end

  search(1)
  return results
end

function Substructure.contains(molecule, pattern, opts)
  validate_options(opts)
  local options = {}
  for key, value in pairs(opts or {}) do options[key] = value end
  options.limit = 1
  return #Substructure.match(molecule, pattern, options) > 0
end

-- Number of matches, respecting opts.limit (default 1000).
function Substructure.count(molecule, pattern, opts)
  return #Substructure.match(molecule, pattern, opts)
end

-- Matched target atoms for a pattern, deduplicated and sorted.
function Substructure.atoms(molecule, pattern, opts)
  pattern = Substructure.compile(pattern)
  local matches = Substructure.match(molecule, pattern, opts)
  local seen, list = {}, {}
  for _, mapping in ipairs(matches) do
    for p = 1, pattern.n_atoms do
      local atom = mapping[p]
      if not seen[atom] then
        seen[atom] = true
        list[#list + 1] = atom
      end
    end
  end
  table.sort(list)
  return list
end

return Substructure
