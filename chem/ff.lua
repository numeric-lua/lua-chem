-- Force-field energy evaluation from Amber prmtop parameters.
--
-- Terms: bonds k*(r-r0)^2, angles k*(theta-theta0)^2, dihedrals
-- (Vn/2)*(1+cos(n*phi-phase)), Lennard-Jones A/r^12 - B/r^6 and Coulomb
-- 332.0716*qi*qj/r.  Bonded 1-2 and 1-3 pairs come from EXCLUDED_ATOMS_LIST;
-- 1-4 pairs are taken from the dihedrals and scaled by SCEE/SCNB (or by the
-- LENNARD_JONES_14 coefficients when the prmtop has them).
--
-- No cutoffs by default (all pairs).  Units are kcal/mol and Angstrom.

local Measure = require("chem.measure")

local FF = {}

local COULOMB = 332.0716

local function atom_index(encoded)
  return math.floor(math.abs(encoded) / 3) + 1
end

local function concatenate(first, second)
  local values = {}
  for _, value in ipairs(first or {}) do values[#values + 1] = value end
  for _, value in ipairs(second or {}) do values[#values + 1] = value end
  return values
end

local function distance(a, b)
  local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
  return math.sqrt(dx * dx + dy * dy + dz * dz)
end

function FF.load(path)
  local topology, sections = require("chem.io.prmtop").read_full(path)
  return { topology = topology, sections = sections, source = path }
end

local function exclusions(sections, atoms)
  local excluded = {}
  local list = sections.EXCLUDED_ATOMS_LIST or {}
  local position = 1
  for atom = 1, atoms do
    local count = list[position] or 0
    position = position + 1
    for _ = 1, count do
      local other = list[position]
      position = position + 1
      if other then
        excluded[atom .. ":" .. other] = true
        excluded[other .. ":" .. atom] = true
      end
    end
  end
  return excluded
end

-- opts.frame (default 1), opts.cutoff (default infinite)
function FF.energy(system, ff, opts)
  opts = opts or {}
  local frame = opts.frame or 1
  local sections = ff.sections
  local atoms = system.topology.n_atoms
  if ff.topology.n_atoms ~= atoms then
    error(string.format(
      "chem.ff: parameters have %d atoms but the system has %d",
      ff.topology.n_atoms, atoms), 3)
  end
  local cutoff = opts.cutoff or math.huge

  local coordinates = {}
  for atom = 1, atoms do
    coordinates[atom] = { system:position(frame, atom) }
  end

  local result = {
    bonds = 0, angles = 0, dihedrals = 0, vdw = 0, electrostatic = 0,
  }

  local bonds = concatenate(sections.BONDS_INC_HYDROGEN,
    sections.BONDS_WITHOUT_HYDROGEN)
  local bond_k = sections.BOND_FORCE_CONSTANT or {}
  local bond_r0 = sections.BOND_EQUIL_VALUE or {}
  for position = 1, #bonds, 3 do
    local i = atom_index(bonds[position])
    local j = atom_index(bonds[position + 1])
    local type = bonds[position + 2]
    local r = distance(coordinates[i], coordinates[j])
    result.bonds = result.bonds + (bond_k[type] or 0) *
      (r - (bond_r0[type] or 0)) ^ 2
  end

  local angles = concatenate(sections.ANGLES_INC_HYDROGEN,
    sections.ANGLES_WITHOUT_HYDROGEN)
  local angle_k = sections.ANGLE_FORCE_CONSTANT or {}
  local angle_t0 = sections.ANGLE_EQUIL_VALUE or {}
  for position = 1, #angles, 4 do
    local i = atom_index(angles[position])
    local j = atom_index(angles[position + 1])
    local k = atom_index(angles[position + 2])
    local type = angles[position + 3]
    local theta = Measure.angle(coordinates[i], coordinates[j], coordinates[k])
    result.angles = result.angles + (angle_k[type] or 0) *
      (theta - (angle_t0[type] or 0)) ^ 2
  end

  local dihedrals = concatenate(sections.DIHEDRALS_INC_HYDROGEN,
    sections.DIHEDRALS_WITHOUT_HYDROGEN)
  local dihedral_k = sections.DIHEDRAL_FORCE_CONSTANT or {}
  local dihedral_phase = sections.DIHEDRAL_PHASE or {}
  local dihedral_n = sections.DIHEDRAL_PERIODICITY or {}
  local scee = sections.SCEE_SCALE_FACTOR or {}
  local scnb = sections.SCNB_SCALE_FACTOR or {}

  local pairs14 = {}
  for position = 1, #dihedrals, 5 do
    local i = atom_index(dihedrals[position])
    local j = atom_index(dihedrals[position + 1])
    local k = atom_index(dihedrals[position + 2])
    local l = atom_index(dihedrals[position + 3])
    local type = dihedrals[position + 4]
    local phi = Measure.dihedral(coordinates[i], coordinates[j],
      coordinates[k], coordinates[l])
    local periodicity = dihedral_n[type] or 2
    local phase = math.rad(dihedral_phase[type] or 180)
    result.dihedrals = result.dihedrals + (dihedral_k[type] or 0) / 2 *
      (1 + math.cos(periodicity * phi - phase))
    local first, second = math.min(i, l), math.max(i, l)
    if first ~= second then
      pairs14[first .. ":" .. second] = {
        scee = scee[type] or 1.2,
        scnb = scnb[type] or 2.0,
      }
    end
  end

  local excluded = exclusions(sections, atoms)
  local types = sections.ATOM_TYPE_INDEX or {}
  local nonbonded = sections.NONBONDED_PARM_INDEX or {}
  local ntypes = sections.POINTERS and sections.POINTERS[2] or 0
  local lj_a = sections.LENNARD_JONES_ACOEF or {}
  local lj_b = sections.LENNARD_JONES_BCOEF or {}
  local lj_a14 = sections.LENNARD_JONES_14_ACOEF
  local lj_b14 = sections.LENNARD_JONES_14_BCOEF
  local charges = sections.CHARGE or {}

  for i = 1, atoms - 1 do
    local xi, yi, zi = coordinates[i][1], coordinates[i][2], coordinates[i][3]
    for j = i + 1, atoms do
      local key = i .. ":" .. j
      if not excluded[key] then
        local xj, yj, zj = coordinates[j][1], coordinates[j][2],
          coordinates[j][3]
        local dx, dy, dz = xj - xi, yj - yi, zj - zi
        local r = math.sqrt(dx * dx + dy * dy + dz * dz)
        if r > 0 and r <= cutoff then
          local scale_electrostatic, scale_vdw = 1, 1
          local pair = pairs14[key]
          if pair then
            scale_electrostatic, scale_vdw = pair.scee, pair.scnb
          end
          local type_i, type_j = types[i] or 1, types[j] or 1
          local index = nonbonded[(type_i - 1) * ntypes + (type_j - 1) + 1]
          if index and index > 0 then
            local a, b = lj_a[index] or 0, lj_b[index] or 0
            if pair and lj_a14 then
              a, b = lj_a14[index] or a, (lj_b14 and lj_b14[index]) or b
            end
            result.vdw = result.vdw +
              (a / r ^ 12 - b / r ^ 6) / scale_vdw
          end
          local qi, qj = charges[i] or 0, charges[j] or 0
          result.electrostatic = result.electrostatic +
            COULOMB * qi * qj / (r * scale_electrostatic)
        end
      end
    end
  end

  result.total = result.bonds + result.angles + result.dihedrals +
    result.vdw + result.electrostatic
  return result
end

return FF
