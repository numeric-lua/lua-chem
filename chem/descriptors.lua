-- Molecular descriptors computed from the graph.

local Descriptors = {}

local function round(value, digits)
  local factor = 10 ^ (digits or 3)
  return math.floor(value * factor + 0.5) / factor
end

function Descriptors.calculate(molecule)
  return {
    formula = molecule:formula(),
    molecular_weight = round(molecule:molecular_weight(), 3),
    heavy_atoms = molecule:heavy_atoms(),
    hydrogens = molecule:total_hydrogens(),
    charge = molecule:charge(),
    rings = molecule:ring_count(),
    aromatic_rings = molecule:aromatic_rings(),
    aromatic_atoms = molecule:aromatic_atoms(),
    rotatable_bonds = molecule:rotatable_bonds(),
    hbd = molecule:hydrogen_bond_donors(),
    hba = molecule:hydrogen_bond_acceptors(),
    components = molecule:components(),
  }
end

-- Lipinski's rule of five: MW <= 500, HBD <= 5, HBA <= 10 and (logP, not
-- computed here) <= 5.  Returns a table of booleans plus `pass`, which
-- covers the three descriptors this package can compute.
function Descriptors.lipinski(molecule)
  local d = Descriptors.calculate(molecule)
  local result = {
    molecular_weight = d.molecular_weight <= 500,
    hbd = d.hbd <= 5,
    hba = d.hba <= 10,
    descriptors = d,
  }
  result.pass = result.molecular_weight and result.hbd and result.hba
  return result
end

return Descriptors
