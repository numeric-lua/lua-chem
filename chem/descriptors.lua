-- Molecular descriptors computed from the graph.

local Descriptors = {}

local function round(value, digits)
  local factor = 10 ^ (digits or 3)
  return math.floor(value * factor + 0.5) / factor
end

-- Element symbol -> count including implicit hydrogens (wildcards skipped).
function Descriptors.element_counts(molecule)
  local counts = {}
  for index = 1, molecule.n_atoms do
    local symbol = molecule:atom(index).symbol
    if symbol and symbol ~= "*" then
      counts[symbol] = (counts[symbol] or 0) + 1
    end
  end
  local hydrogens = molecule:total_hydrogens()
  if hydrogens > 0 then
    counts.H = (counts.H or 0) + hydrogens
  end
  return counts
end

function Descriptors.ring_sizes(molecule)
  local sizes = molecule:ring_sizes()
  local copy = {}
  for index = 1, #sizes do copy[index] = sizes[index] end
  return copy
end

-- Bond order counts: single, double, triple, aromatic and total.
function Descriptors.bond_counts(molecule)
  if type(molecule) ~= "table" or not molecule.bonds then
    error("chem.descriptors: bond_counts needs a Molecule", 3)
  end
  local counts = { single = 0, double = 0, triple = 0, aromatic = 0, total = 0 }
  for _, bond in ipairs(molecule.bonds) do
    counts.total = counts.total + 1
    if bond.aromatic or bond.order == 1.5 then
      counts.aromatic = counts.aromatic + 1
    elseif bond.order == 2 then
      counts.double = counts.double + 1
    elseif bond.order == 3 then
      counts.triple = counts.triple + 1
    else
      counts.single = counts.single + 1
    end
  end
  return counts
end

local function validate(molecule, name)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.descriptors: " .. name .. " needs a Molecule", 3)
  end
end

-- Fractions relative to heavy atoms (0 for an empty heavy-atom set).
function Descriptors.ring_atom_fraction(molecule)
  validate(molecule, "ring_atom_fraction")
  local heavy = molecule:heavy_atoms()
  if heavy == 0 then return 0 end
  return #molecule:ring_atoms() / heavy
end

function Descriptors.aromatic_atom_fraction(molecule)
  validate(molecule, "aromatic_atom_fraction")
  local heavy = molecule:heavy_atoms()
  if heavy == 0 then return 0 end
  return molecule:aromatic_atoms() / heavy
end

function Descriptors.aromatic_ring_sizes(molecule)
  validate(molecule, "aromatic_ring_sizes")
  local sizes = molecule:aromatic_ring_sizes()
  local copy = {}
  for index = 1, #sizes do copy[index] = sizes[index] end
  return copy
end

function Descriptors.heteroatom_fraction(molecule)
  validate(molecule, "heteroatom_fraction")
  local heavy = molecule:heavy_atoms()
  if heavy == 0 then return 0 end
  local counts = Descriptors.element_counts(molecule)
  local heteroatoms = 0
  for symbol, count in pairs(counts) do
    if symbol ~= "C" and symbol ~= "H" then
      heteroatoms = heteroatoms + count
    end
  end
  return heteroatoms / heavy
end

-- Fractions relative to total bonds (0 for an empty bond set).
function Descriptors.ring_bond_fraction(molecule)
  validate(molecule, "ring_bond_fraction")
  local total = #molecule.bonds
  if total == 0 then return 0 end
  return #molecule:ring_bonds() / total
end

function Descriptors.aromatic_bond_fraction(molecule)
  validate(molecule, "aromatic_bond_fraction")
  local total = #molecule.bonds
  if total == 0 then return 0 end
  return Descriptors.bond_counts(molecule).aromatic / total
end

function Descriptors.calculate(molecule)
  local element_counts = Descriptors.element_counts(molecule)
  local heteroatoms = 0
  for symbol, count in pairs(element_counts) do
    if symbol ~= "C" and symbol ~= "H" then
      heteroatoms = heteroatoms + count
    end
  end
  return {
    formula = molecule:formula(),
    molecular_weight = round(molecule:molecular_weight(), 3),
    heavy_atoms = molecule:heavy_atoms(),
    hydrogens = molecule:total_hydrogens(),
    charge = molecule:charge(),
    rings = molecule:ring_count(),
    ring_sizes = Descriptors.ring_sizes(molecule),
    aromatic_rings = molecule:aromatic_rings(),
    aromatic_ring_sizes = Descriptors.aromatic_ring_sizes(molecule),
    aromatic_atoms = molecule:aromatic_atoms(),
    rotatable_bonds = molecule:rotatable_bonds(),
    hbd = molecule:hydrogen_bond_donors(),
    hba = molecule:hydrogen_bond_acceptors(),
    components = molecule:components(),
    element_counts = element_counts,
    heteroatoms = heteroatoms,
    ring_atom_fraction = Descriptors.ring_atom_fraction(molecule),
    aromatic_atom_fraction = Descriptors.aromatic_atom_fraction(molecule),
    heteroatom_fraction = Descriptors.heteroatom_fraction(molecule),
    ring_bond_fraction = Descriptors.ring_bond_fraction(molecule),
    aromatic_bond_fraction = Descriptors.aromatic_bond_fraction(molecule),
    bond_counts = Descriptors.bond_counts(molecule),
  }
end

-- Lipinski's rule of five: MW <= 500, HBD <= 5, HBA <= 10 and (logP, not
-- computed here) <= 5.  Returns a table of booleans plus `pass` and
-- `violations`, covering the three descriptors this package can compute.
function Descriptors.lipinski(molecule)
  local d = Descriptors.calculate(molecule)
  local result = {
    molecular_weight = d.molecular_weight <= 500,
    hbd = d.hbd <= 5,
    hba = d.hba <= 10,
    descriptors = d,
  }
  result.pass = result.molecular_weight and result.hbd and result.hba
  result.violations = {}
  if not result.molecular_weight then
    result.violations[#result.violations + 1] = "molecular_weight"
  end
  if not result.hbd then result.violations[#result.violations + 1] = "hbd" end
  if not result.hba then result.violations[#result.violations + 1] = "hba" end
  return result
end

return Descriptors
