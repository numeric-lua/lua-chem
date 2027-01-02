-- Molecular graph: atoms, bonds, implicit hydrogens, rings and bulk
-- properties.  This is the object the SMILES parser produces and the
-- fingerprint/descriptor/substructure code consumes.

local Element = require("chem.element")

local Molecule = {}
Molecule.__index = Molecule

-- Typical valences used to fill implicit hydrogens for organic-subset atoms.
local VALENCE = {
  B = 3, C = 4, N = 3, O = 2, P = 3, S = 2,
  F = 1, Cl = 1, Br = 1, I = 1, H = 1,
}

local AROMATIC_ORDER = 1.5

local function copy_properties(properties)
  if not properties then return nil end
  local copy = {}
  for key, value in pairs(properties) do copy[key] = value end
  return copy
end

function Molecule.new(opts)
  opts = opts or {}
  return setmetatable({
    atoms = {},
    bonds = {},
    n_atoms = 0,
    name = opts.name,
    properties = copy_properties(opts.properties),
  }, Molecule)
end

-- spec: symbol, aromatic, charge, isotope, hydrogens (explicit), wildcard,
-- map, type
function Molecule:add_atom(spec)
  local element = spec.element
  if not element and spec.symbol and spec.symbol ~= "*" then
    element = Element.get(spec.symbol)
    if not element then
      error("chem.molecule: unknown element '" .. tostring(spec.symbol) .. "'", 3)
    end
  end
  self.n_atoms = self.n_atoms + 1
  local atom = {
    index = self.n_atoms,
    element = element,
    symbol = element and element.symbol or "*",
    aromatic = spec.aromatic or false,
    charge = spec.charge or 0,
    isotope = spec.isotope,
    explicit_hydrogens = spec.hydrogens,
    chirality = spec.chirality,
    map = spec.map,
    type = spec.type,
    wildcard = spec.wildcard or false,
  }
  self.atoms[atom.index] = atom
  return atom.index
end

function Molecule:add_bond(i, j, order, aromatic)
  if not self.atoms[i] or not self.atoms[j] then
    error(string.format("chem.molecule: bond (%s, %s) refers to a missing atom",
      tostring(i), tostring(j)), 3)
  end
  if i == j then return nil end
  local bond = {
    i = i, j = j,
    order = order or (aromatic and AROMATIC_ORDER) or 1,
    aromatic = aromatic or (order == AROMATIC_ORDER) or false,
  }
  self.bonds[#self.bonds + 1] = bond
  return bond
end

-- First bond between i and j (either orientation), or nil when disconnected.
function Molecule:bond(i, j)
  if not self.atoms[i] or not self.atoms[j] then
    error(string.format("chem.molecule: bond (%s, %s) refers to a missing atom",
      tostring(i), tostring(j)), 3)
  end
  for _, bond in ipairs(self.bonds) do
    if (bond.i == i and bond.j == j) or (bond.i == j and bond.j == i) then
      return bond
    end
  end
  return nil
end

local function same_bond(bond, target)
  return (bond.i == target.i and bond.j == target.j) or
    (bond.i == target.j and bond.j == target.i)
end

-- Copy with the bond between i and j removed; both atoms stay in the graph.
function Molecule:remove_bond(i, j)
  local target = self:bond(i, j)
  if not target then
    error(string.format("chem.molecule: no bond between %s and %s",
      tostring(i), tostring(j)), 3)
  end
  local copy = self:clone()
  for index, bond in ipairs(copy.bonds) do
    if same_bond(bond, target) then
      table.remove(copy.bonds, index)
      break
    end
  end
  return copy
end

-- Copy with the bond between i and j assigned a new order/aromatic flag.
-- Omitting order with aromatic=true selects order 1.5; a 1.5 order defaults
-- to aromatic unless aromatic is explicitly false.
function Molecule:set_bond_order(i, j, order, aromatic)
  local target = self:bond(i, j)
  if not target then
    error(string.format("chem.molecule: no bond between %s and %s",
      tostring(i), tostring(j)), 3)
  end
  if aromatic ~= nil and type(aromatic) ~= "boolean" then
    error("chem.molecule: bond aromatic flag must be a boolean", 3)
  end
  if order == nil then
    order = (aromatic == true) and AROMATIC_ORDER or 1
  end
  if type(order) ~= "number" or order ~= order or order <= 0 then
    error("chem.molecule: bond order must be positive", 3)
  end
  if aromatic == nil then aromatic = (order == AROMATIC_ORDER) end
  local copy = self:clone()
  for _, bond in ipairs(copy.bonds) do
    if same_bond(bond, target) then
      bond.order = order
      bond.aromatic = aromatic
      break
    end
  end
  return copy
end

-- Copy with only the given atoms (1-based), remapping bonds to the new order
-- and preserving aromaticity, charge, isotope, explicit hydrogens, chirality
-- and wildcard state.  Bonds survive only when both endpoints are kept.
function Molecule:subset(indices)
  if type(indices) ~= "table" then
    error("chem.molecule: subset needs a list of atom indices", 3)
  end
  local copy = Molecule.new({ name = self.name,
    properties = self.properties })
  local map = {}
  for _, old in ipairs(indices) do
    local atom = self.atoms[old]
    if not atom then
      error(string.format("chem.molecule: subset index %s is out of range",
        tostring(old)), 3)
    end
    if map[old] then
      error(string.format("chem.molecule: subset index %s is repeated",
        tostring(old)), 3)
    end
    local wildcard = atom.wildcard or atom.symbol == "*"
    local added = copy:add_atom({
      symbol = wildcard and nil or atom.symbol,
      wildcard = wildcard,
      aromatic = atom.aromatic,
      charge = atom.charge,
      isotope = atom.isotope,
      hydrogens = atom.explicit_hydrogens,
      chirality = atom.chirality,
      map = atom.map,
      type = atom.type,
    })
    if atom._explicit_hydrogens_source ~= nil then
      copy.atoms[added]._explicit_hydrogens_source =
        atom._explicit_hydrogens_source
    end
    map[old] = added
  end
  for _, bond in ipairs(self.bonds) do
    local i, j = map[bond.i], map[bond.j]
    if i and j then
      copy:add_bond(i, j, bond.order, bond.aromatic)
    end
  end
  return copy
end

function Molecule:clone()
  local indices = {}
  for index = 1, self.n_atoms do indices[index] = index end
  return self:subset(indices)
end

-- Copy with the given 1-based atom indices removed; remaining atoms keep
-- their relative order and attributes, and bonds are remapped by subset.
function Molecule:remove_atoms(indices)
  if type(indices) ~= "table" then
    error("chem.molecule: remove_atoms needs a list of atom indices", 3)
  end
  local removed = {}
  for _, index in ipairs(indices) do
    if not self.atoms[index] then
      error(string.format("chem.molecule: remove_atoms index %s is out of range",
        tostring(index)), 3)
    end
    if removed[index] then
      error(string.format("chem.molecule: remove_atoms index %s is repeated",
        tostring(index)), 3)
    end
    removed[index] = true
  end
  local keep = {}
  for index = 1, self.n_atoms do
    if not removed[index] then keep[#keep + 1] = index end
  end
  return self:subset(keep)
end

-- Connected components as independent Molecules, ordered by their lowest
-- atom index; each fragment preserves atom attributes and internal bonds.
function Molecule:fragments()
  local seen = {}
  local result = {}
  for start = 1, self.n_atoms do
    if not seen[start] then
      local indices, stack = {}, { start }
      seen[start] = true
      while #stack > 0 do
        local index = table.remove(stack)
        indices[#indices + 1] = index
        for _, neighbor in ipairs(self:neighbors(index)) do
          if not seen[neighbor.index] then
            seen[neighbor.index] = true
            stack[#stack + 1] = neighbor.index
          end
        end
      end
      table.sort(indices)
      result[#result + 1] = self:subset(indices)
    end
  end
  return result
end

-- New Molecule with self's atoms/bonds followed by other's, preserving all
-- atom attributes and reindexing other's bonds after self.n_atoms.
function Molecule:merge(other)
  if type(other) ~= "table" or not other.atoms or not other.bonds then
    error("chem.molecule: merge needs another Molecule", 3)
  end
  local merged = self:clone()
  local offset = self.n_atoms
  for index = 1, other.n_atoms do
    local atom = other.atoms[index]
    local wildcard = atom.wildcard or atom.symbol == "*"
    merged:add_atom({
      symbol = wildcard and nil or atom.symbol,
      wildcard = wildcard,
      aromatic = atom.aromatic,
      charge = atom.charge,
      isotope = atom.isotope,
      hydrogens = atom.explicit_hydrogens,
      chirality = atom.chirality,
      map = atom.map,
      type = atom.type,
    })
  end
  for _, bond in ipairs(other.bonds) do
    merged:add_bond(offset + bond.i, offset + bond.j, bond.order, bond.aromatic)
  end
  if other.properties then
    merged.properties = merged.properties or {}
    for key, value in pairs(other.properties) do
      merged.properties[key] = value
    end
  end
  return merged
end

function Molecule:atom(index)
  return self.atoms[index]
end

-- list of {index, bond} for atom i
function Molecule:neighbors(i)
  local result = {}
  for _, bond in ipairs(self.bonds) do
    if bond.i == i then
      result[#result + 1] = { index = bond.j, bond = bond }
    elseif bond.j == i then
      result[#result + 1] = { index = bond.i, bond = bond }
    end
  end
  return result
end

function Molecule:degree(i)
  return #self:neighbors(i)
end

function Molecule:hydrogen_count(i)
  local atom = self.atoms[i]
  if not atom then
    error(string.format("chem.molecule: atom %s is out of range", tostring(i)), 3)
  end
  if atom.explicit_hydrogens ~= nil then
    return atom.explicit_hydrogens
  end
  if atom.wildcard or atom.aromatic and atom.symbol == "*" then
    return 0
  end
  local sum = 0
  for _, neighbor in ipairs(self:neighbors(i)) do
    sum = sum + neighbor.bond.order
  end
  local valence = VALENCE[atom.symbol] or 0
  local hydrogens = math.floor(valence - sum + 0.5)
  if hydrogens < 0 then hydrogens = 0 end
  return hydrogens
end

function Molecule:total_hydrogens()
  local total = 0
  for i = 1, self.n_atoms do total = total + self:hydrogen_count(i) end
  return total
end

function Molecule:formula()
  local counts, order = {}, {}
  for i = 1, self.n_atoms do
    local symbol = self.atoms[i].symbol
    if symbol ~= "*" then
      if not counts[symbol] then order[#order + 1] = symbol end
      counts[symbol] = (counts[symbol] or 0) + 1
    end
  end
  local hydrogens = self:total_hydrogens()
  if hydrogens > 0 then
    if not counts.H then order[#order + 1] = "H" end
    counts.H = (counts.H or 0) + hydrogens
  end
  -- Hill order: C, H, then alphabetical.
  local parts = {}
  if counts.C then
    parts[#parts + 1] = "C" .. (counts.C > 1 and counts.C or "")
    counts.C = nil
  end
  if counts.H then
    parts[#parts + 1] = "H" .. (counts.H > 1 and counts.H or "")
    counts.H = nil
  end
  local rest = {}
  for symbol in pairs(counts) do rest[#rest + 1] = symbol end
  table.sort(rest)
  for _, symbol in ipairs(rest) do
    parts[#parts + 1] = symbol .. (counts[symbol] > 1 and counts[symbol] or "")
  end
  return table.concat(parts)
end

function Molecule:molecular_weight()
  local weight = 0
  for i = 1, self.n_atoms do
    local atom = self.atoms[i]
    if atom.element then
      weight = weight + (atom.isotope or atom.element.mass)
    end
    weight = weight + self:hydrogen_count(i) * Element.get("H").mass
  end
  return weight
end

function Molecule:charge()
  local total = 0
  for i = 1, self.n_atoms do total = total + (self.atoms[i].charge or 0) end
  return total
end

function Molecule:components()
  local seen, components = {}, 0
  for start = 1, self.n_atoms do
    if not seen[start] then
      components = components + 1
      local stack = { start }
      seen[start] = true
      while #stack > 0 do
        local index = table.remove(stack)
        for _, neighbor in ipairs(self:neighbors(index)) do
          if not seen[neighbor.index] then
            seen[neighbor.index] = true
            stack[#stack + 1] = neighbor.index
          end
        end
      end
    end
  end
  return components
end

-- Shortest path from `from` to `to` that does not use `skip_bond`.
function Molecule:_shortest_path(from, to, skip_bond)
  local previous, queue, head = {}, { from }, 1
  previous[from] = false
  while head <= #queue do
    local index = queue[head]
    head = head + 1
    if index == to then
      local path = {}
      local cursor = to
      while cursor do
        table.insert(path, 1, cursor)
        cursor = previous[cursor]
      end
      return path
    end
    for _, neighbor in ipairs(self:neighbors(index)) do
      if neighbor.bond ~= skip_bond and previous[neighbor.index] == nil then
        previous[neighbor.index] = index
        queue[#queue + 1] = neighbor.index
      end
    end
  end
  return nil
end

local function validate_path_atom(molecule, index, method)
  if type(index) ~= "number" or index ~= math.floor(index) or
     not molecule.atoms[index] then
    error(string.format("chem.molecule: %s atom %s is out of range",
      method, tostring(index)), 3)
  end
end

-- Shortest atom path (inclusive 1-based indices) or nil when disconnected.
function Molecule:shortest_path(from, to)
  validate_path_atom(self, from, "shortest_path")
  validate_path_atom(self, to, "shortest_path")
  local path = self:_shortest_path(from, to, nil)
  if not path then return nil end
  local copy = {}
  for index = 1, #path do copy[index] = path[index] end
  return copy
end

-- Number of bonds along the shortest path, or nil when disconnected.
function Molecule:topological_distance(from, to)
  validate_path_atom(self, from, "topological_distance")
  validate_path_atom(self, to, "topological_distance")
  local path = self:shortest_path(from, to)
  if not path then return nil end
  return #path - 1
end

-- Smallest set of rings (approximate SSSR): the shortest cycle through each
-- bond, deduplicated, then trimmed to the Euler ring count.
function Molecule:rings()
  if self._rings then return self._rings end
  local cycles, seen = {}, {}
  for _, bond in ipairs(self.bonds) do
    local path = self:_shortest_path(bond.i, bond.j, bond)
    if path then
      local sorted = {}
      for _, index in ipairs(path) do sorted[#sorted + 1] = index end
      table.sort(sorted)
      local key = table.concat(sorted, ",")
      if not seen[key] then
        seen[key] = true
        cycles[#cycles + 1] = path
      end
    end
  end
  table.sort(cycles, function(a, b) return #a < #b end)
  local expected = #self.bonds - self.n_atoms + self:components()
  local result = {}
  for index = 1, math.min(expected, #cycles) do
    result[index] = cycles[index]
  end
  self._rings = result
  return result
end

function Molecule:ring_count()
  return #self:rings()
end

function Molecule:is_in_ring(atom_index)
  for _, ring in ipairs(self:rings()) do
    for _, index in ipairs(ring) do
      if index == atom_index then return true end
    end
  end
  return false
end

-- Ring sizes in ascending order (one entry per smallest-set ring).
function Molecule:ring_sizes()
  local sizes = {}
  for _, ring in ipairs(self:rings()) do sizes[#sizes + 1] = #ring end
  table.sort(sizes)
  return sizes
end

-- Sorted unique atom indices that belong to at least one ring.
function Molecule:ring_atoms()
  local seen, result = {}, {}
  for _, ring in ipairs(self:rings()) do
    for _, index in ipairs(ring) do seen[index] = true end
  end
  for index in pairs(seen) do result[#result + 1] = index end
  table.sort(result)
  return result
end

local function ring_key(i, j)
  if i > j then i, j = j, i end
  return i .. ":" .. j
end

-- Bonds that belong to at least one ring, unique and sorted by atom pair.
function Molecule:ring_bonds()
  local keys = {}
  for _, ring in ipairs(self:rings()) do
    local count = #ring
    for position = 1, count do
      local following = position == count and 1 or position + 1
      keys[ring_key(ring[position], ring[following])] = true
    end
  end
  local result = {}
  for _, bond in ipairs(self.bonds) do
    if keys[ring_key(bond.i, bond.j)] then
      result[#result + 1] = bond
    end
  end
  table.sort(result, function(a, b)
    local ai, aj = a.i, a.j
    if ai > aj then ai, aj = aj, ai end
    local bi, bj = b.i, b.j
    if bi > bj then bi, bj = bj, bi end
    if ai ~= bi then return ai < bi end
    return aj < bj
  end)
  return result
end

function Molecule:is_bond_in_ring(i, j)
  local target = self:bond(i, j)
  if not target then return false end
  for _, ring in ipairs(self:rings()) do
    local count = #ring
    for position = 1, count do
      local following = position == count and 1 or position + 1
      local a, b = ring[position], ring[following]
      if (a == i and b == j) or (a == j and b == i) then return true end
    end
  end
  return false
end

-- Ring atom-index lists containing the given atom (1-based).
function Molecule:atom_rings(atom_index)
  if not self.atoms[atom_index] then
    error(string.format("chem.molecule: atom %s is out of range",
      tostring(atom_index)), 3)
  end
  local result = {}
  for _, ring in ipairs(self:rings()) do
    for _, index in ipairs(ring) do
      if index == atom_index then
        result[#result + 1] = ring
        break
      end
    end
  end
  return result
end

function Molecule:aromatic_atoms()
  local count = 0
  for i = 1, self.n_atoms do
    if self.atoms[i].aromatic then count = count + 1 end
  end
  return count
end

function Molecule:aromatic_rings()
  local count = 0
  for _, ring in ipairs(self:rings()) do
    local aromatic = true
    for _, index in ipairs(ring) do
      if not self.atoms[index].aromatic then aromatic = false; break end
    end
    if aromatic then count = count + 1 end
  end
  return count
end

function Molecule:aromatic_ring_sizes()
  local sizes = {}
  for _, ring in ipairs(self:rings()) do
    local aromatic = true
    for _, index in ipairs(ring) do
      if not self.atoms[index].aromatic then aromatic = false; break end
    end
    if aromatic then sizes[#sizes + 1] = #ring end
  end
  table.sort(sizes)
  return sizes
end

-- Rotatable bonds: single, acyclic, between two atoms that both have at
-- least one other heavy neighbour.
function Molecule:rotatable_bonds()
  local count = 0
  for _, bond in ipairs(self.bonds) do
    if bond.order == 1 and not bond.aromatic then
      local in_ring = false
      for _, ring in ipairs(self:rings()) do
        for position, index in ipairs(ring) do
          local next_index = ring[position % #ring + 1]
          if (index == bond.i and next_index == bond.j) or
             (index == bond.j and next_index == bond.i) then
            in_ring = true
            break
          end
        end
        if in_ring then break end
      end
      if not in_ring then
        local function heavy_degree(atom)
          local degree = 0
          for _, neighbor in ipairs(self:neighbors(atom)) do
            if self.atoms[neighbor.index].symbol ~= "H" then
              degree = degree + 1
            end
          end
          return degree
        end
        if heavy_degree(bond.i) >= 2 and heavy_degree(bond.j) >= 2 then
          count = count + 1
        end
      end
    end
  end
  return count
end

-- Hydrogen-bond donors/acceptors counted the Lipinski way.
function Molecule:hydrogen_bond_donors()
  local count = 0
  for i = 1, self.n_atoms do
    local atom = self.atoms[i]
    if (atom.symbol == "N" or atom.symbol == "O") and
       self:hydrogen_count(i) > 0 then
      count = count + 1
    end
  end
  return count
end

function Molecule:hydrogen_bond_acceptors()
  local count = 0
  for i = 1, self.n_atoms do
    local symbol = self.atoms[i].symbol
    if symbol == "N" or symbol == "O" then count = count + 1 end
  end
  return count
end

function Molecule:hydrogen_bond_donor_atoms()
  local result = {}
  for i = 1, self.n_atoms do
    local symbol = self.atoms[i].symbol
    if (symbol == "N" or symbol == "O") and
       self:hydrogen_count(i) > 0 then
      result[#result + 1] = i
    end
  end
  return result
end

function Molecule:hydrogen_bond_acceptor_atoms()
  local result = {}
  for i = 1, self.n_atoms do
    local symbol = self.atoms[i].symbol
    if symbol == "N" or symbol == "O" then
      result[#result + 1] = i
    end
  end
  return result
end

function Molecule:heavy_atoms()
  local count = 0
  for i = 1, self.n_atoms do
    if self.atoms[i].symbol ~= "H" then count = count + 1 end
  end
  return count
end

function Molecule:to_smiles()
  return require("chem.smiles").write(self)
end

-- Return a copy where every implicit or bracket-declared hydrogen is
-- materialised as an explicit H atom (single bond to its parent atom).
-- Original atoms are left unchanged; the copy marks parent atoms with
-- explicit_hydrogens = 0 so formula/molecular_weight match the input.
function Molecule:add_hydrogens()
  local result = self:clone()
  local counts = {}
  for index = 1, self.n_atoms do
    if self.atoms[index].symbol == "H" then
      counts[index] = 0
    else
      counts[index] = self:hydrogen_count(index)
    end
  end
  for index = 1, self.n_atoms do
    if result.atoms[index]._explicit_hydrogens_source == nil then
      result.atoms[index]._explicit_hydrogens_source =
        self.atoms[index].explicit_hydrogens or false
    end
    result.atoms[index].explicit_hydrogens = 0
    for _ = 1, counts[index] do
      local hydrogen = result:add_atom({ symbol = "H", hydrogens = 0 })
      result:add_bond(index, hydrogen, 1)
    end
  end
  return result
end

-- Return a copy without explicit H atoms (and their bonds).  Hydrogens that
-- were removed from a parent with explicit_hydrogens set are added back to
-- that count so formula/molecular_weight stay unchanged; parents with nil
-- explicit_hydrogens recover them implicitly from the reduced bond valence.
function Molecule:remove_hydrogens()
  local keep, map, sources = {}, {}, {}
  for index = 1, self.n_atoms do
    if self.atoms[index].symbol ~= "H" then
      keep[#keep + 1] = index
      map[index] = #keep
      if self.atoms[index]._explicit_hydrogens_source ~= nil then
        sources[index] = self.atoms[index]._explicit_hydrogens_source
      end
    end
  end
  local result = self:subset(keep)
  local removed = {}
  for _, bond in ipairs(self.bonds) do
    local i_hydrogen = self.atoms[bond.i].symbol == "H"
    local j_hydrogen = self.atoms[bond.j].symbol == "H"
    if i_hydrogen ~= j_hydrogen then
      local parent = i_hydrogen and bond.j or bond.i
      if map[parent] then
        removed[parent] = (removed[parent] or 0) + 1
      end
    end
  end
  for old_parent, count in pairs(removed) do
    local parent = result.atoms[map[old_parent]]
    if parent then
      local original = sources[old_parent]
      if original ~= nil then
        parent.explicit_hydrogens = original or nil
      elseif parent.explicit_hydrogens ~= nil then
        parent.explicit_hydrogens = parent.explicit_hydrogens + count
      end
    end
  end
  return result
end

local function build_molecule(topology, opts)
  local aromatic_atoms = {}
  for _, bond in ipairs(topology.bonds) do
    if bond.aromatic or bond.order == 1.5 then
      aromatic_atoms[bond.i] = true
      aromatic_atoms[bond.j] = true
    end
  end

  local molecule = Molecule.new({ name = opts.name or topology.title,
    properties = topology.properties })
  for index, atom in ipairs(topology.atoms) do
    local wildcard = atom.symbol == "*"
    molecule:add_atom({
      element = (not wildcard) and atom.element or nil,
      symbol = wildcard and nil or atom.symbol,
      wildcard = wildcard,
      aromatic = atom.aromatic or aromatic_atoms[index] or false,
      charge = atom.charge,
      isotope = atom.isotope,
      type = atom.type,
    })
  end
  for _, bond in ipairs(topology.bonds) do
    molecule:add_bond(bond.i, bond.j, bond.order, bond.aromatic)
  end
  return molecule
end

-- Build a Molecule directly from a Topology (and optional selection).
function Molecule.from_topology(topology, opts)
  opts = opts or {}
  if type(topology) ~= "table" or not topology.atoms then
    error("chem.molecule: from_topology needs a Topology", 3)
  end
  if opts.selection then
    local Selection = require("chem.selection")
    local indices = Selection.select(topology, opts.selection)
    if #indices == 0 then
      error("chem.molecule: from_topology selection is empty", 3)
    end
    topology = topology:subset(indices)
  end
  if #topology.atoms == 0 then
    error("chem.molecule: from_topology topology has no atoms", 3)
  end
  return build_molecule(topology, opts)
end

-- Build a Molecule from a System's topology (and optional selection).  Bond
-- order/aromaticity and formal charges are preserved; atoms incident to an
-- aromatic/order-1.5 bond inherit the aromatic flag, because Topology atoms
-- do not carry one.  Coordinates are deliberately not part of Molecule.
function Molecule.from_system(system, opts)
  opts = opts or {}
  if not system or not system.topology or not system.topology.atoms then
    error("chem.molecule: from_system needs a System", 3)
  end
  local topology = system.topology
  if opts.selection then
    local indices = system:select(opts.selection)
    if #indices == 0 then
      error("chem.molecule: from_system selection is empty", 3)
    end
    topology = topology:subset(indices)
  end
  if #topology.atoms == 0 then
    error("chem.molecule: from_system system has no atoms", 3)
  end
  return build_molecule(topology, opts)
end

return Molecule
