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
    aromatic_atoms = molecule:aromatic_atoms(),
    rotatable_bonds = molecule:rotatable_bonds(),
    hbd = molecule:hydrogen_bond_donors(),
    hba = molecule:hydrogen_bond_acceptors(),
    components = molecule:components(),
    element_counts = element_counts,
    heteroatoms = heteroatoms,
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
