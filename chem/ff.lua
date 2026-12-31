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

local function image_distance(a, b, box)
  if not box or not box.a then return distance(a, b) end
  local function wrap(delta, length)
    return delta - length * math.floor(delta / length + 0.5)
  end
  local dx = wrap(a[1] - b[1], box.a)
  local dy = wrap(a[2] - b[2], box.b)
  local dz = wrap(a[3] - b[3], box.c)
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

local function energy_options(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.ff: options must be a table", 3)
  end
  opts = opts or {}
  local n_frames = system:n_frames()
  local frame = opts.frame or 1
  if type(frame) ~= "number" or frame ~= math.floor(frame) or
     frame < 1 or frame > n_frames then
    error(string.format("chem.ff: frame %s is out of range (1..%d)",
      tostring(frame), n_frames), 3)
  end
  local cutoff = opts.cutoff
  if cutoff == nil then
    cutoff = math.huge
  elseif type(cutoff) ~= "number" or cutoff ~= cutoff or cutoff < 0 then
    error("chem.ff: cutoff must be a non-negative number", 3)
  end
  if opts.details ~= nil and type(opts.details) ~= "boolean" then
    error("chem.ff: details must be a boolean", 3)
  end
  if opts.minimum_image ~= nil and type(opts.minimum_image) ~= "boolean" then
    error("chem.ff: minimum_image must be a boolean", 3)
  end
  local box
  if opts.minimum_image then
    box = system.boxes[frame] or system.topology.unit_cell
  end
  return opts, frame, cutoff, box
end

-- opts.frame (default 1), opts.cutoff (default infinite)
local function amber_energy(system, ff, opts)
  local frame, cutoff, box
  opts, frame, cutoff, box = energy_options(system, opts)
  local sections = ff.sections
  local atoms = system.topology.n_atoms
  if ff.topology.n_atoms ~= atoms then
    error(string.format(
      "chem.ff: parameters have %d atoms but the system has %d",
      ff.topology.n_atoms, atoms), 3)
  end

  local coordinates = {}
  for atom = 1, atoms do
    coordinates[atom] = { system:position(frame, atom) }
  end

  local result = {
    bonds = 0, angles = 0, dihedrals = 0, vdw = 0, electrostatic = 0,
  }
  local details
  if opts.details then
    details = { bonds = {}, angles = {}, dihedrals = {}, nonbonded = {} }
    result.details = details
  end

  local bonds = concatenate(sections.BONDS_INC_HYDROGEN,
    sections.BONDS_WITHOUT_HYDROGEN)
  local bond_k = sections.BOND_FORCE_CONSTANT or {}
  local bond_r0 = sections.BOND_EQUIL_VALUE or {}
  for position = 1, #bonds, 3 do
    local i = atom_index(bonds[position])
    local j = atom_index(bonds[position + 1])
    local type = bonds[position + 2]
    local r = distance(coordinates[i], coordinates[j])
    local energy = (bond_k[type] or 0) *
      (r - (bond_r0[type] or 0)) ^ 2
    result.bonds = result.bonds + energy
    if details then
      details.bonds[#details.bonds + 1] = { i = i, j = j, energy = energy }
    end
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
    local energy = (angle_k[type] or 0) *
      (theta - (angle_t0[type] or 0)) ^ 2
    result.angles = result.angles + energy
    if details then
      details.angles[#details.angles + 1] = {
        i = i, j = j, k = k, energy = energy,
      }
    end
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
    local energy = (dihedral_k[type] or 0) / 2 *
      (1 + math.cos(periodicity * phi - phase))
    result.dihedrals = result.dihedrals + energy
    if details then
      details.dihedrals[#details.dihedrals + 1] = {
        i = i, j = j, k = k, l = l, energy = energy,
        periodicity = periodicity,
      }
    end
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
    for j = i + 1, atoms do
      local key = i .. ":" .. j
      if not excluded[key] then
        local r = image_distance(coordinates[i], coordinates[j], box)
        if r > 0 and r <= cutoff then
          local scale_electrostatic, scale_vdw = 1, 1
          local pair = pairs14[key]
          if pair then
            scale_electrostatic, scale_vdw = pair.scee, pair.scnb
          end
          local type_i, type_j = types[i] or 1, types[j] or 1
          local index = nonbonded[(type_i - 1) * ntypes + (type_j - 1) + 1]
          local vdw_energy = 0
          if index and index > 0 then
            local a, b = lj_a[index] or 0, lj_b[index] or 0
            if pair and lj_a14 then
              a, b = lj_a14[index] or a, (lj_b14 and lj_b14[index]) or b
            end
            vdw_energy = (a / r ^ 12 - b / r ^ 6) / scale_vdw
            result.vdw = result.vdw + vdw_energy
          end
          local qi, qj = charges[i] or 0, charges[j] or 0
          local electrostatic_energy = COULOMB * qi * qj /
            (r * scale_electrostatic)
          result.electrostatic = result.electrostatic + electrostatic_energy
          if details then
            details.nonbonded[#details.nonbonded + 1] = {
              i = i, j = j, distance = r,
              vdw = vdw_energy, electrostatic = electrostatic_energy,
            }
          end
        end
      end
    end
  end

  result.total = result.bonds + result.angles + result.dihedrals +
    result.vdw + result.electrostatic
  return result
end

local KJ_TO_KCAL = 0.2390057

local function key(i, j)
  if i < j then return i .. ":" .. j end
  return j .. ":" .. i
end

-- GROMACS .top energies.  Bonds and angles are harmonic with 1/2 factors,
-- proper dihedrals are periodic (funct 1: phase, k, multiplicity) and
-- impropers are harmonic (funct 2: xi0, k).  1-2/1-3/1-4 pairs are excluded
-- from the normal non-bonded loop; [ pairs ] re-add the 1-4 interactions with
-- fudgeQQ.  Units are converted to kcal/mol and Angstrom.
local function gromacs_energy(system, ff, opts)
  local frame, cutoff, box
  opts, frame, cutoff, box = energy_options(system, opts)
  local params = ff.gromacs
  local atoms = system.topology.n_atoms
  if ff.topology.n_atoms ~= atoms then
    error(string.format(
      "chem.ff: parameters have %d atoms but the system has %d",
      ff.topology.n_atoms, atoms), 3)
  end

  local coordinates = {}
  for atom = 1, atoms do
    coordinates[atom] = { system:position(frame, atom) }
  end

  local molecules = params.molecules
  if #molecules == 0 then
    local names = {}
    for name in pairs(params.moleculetypes) do names[#names + 1] = name end
    table.sort(names)
    for _, name in ipairs(names) do
      molecules[#molecules + 1] = { name = name, count = 1 }
    end
  end

  local types, charges = {}, {}
  local bonds, angles, dihedrals, pair_list = {}, {}, {}, {}
  local excluded = {}
  local offset = 0
  for _, entry in ipairs(molecules) do
    local moleculetype = params.moleculetypes[entry.name]
    if not moleculetype then
      error("chem.io.top: [ molecules ] names unknown moleculetype '" ..
        entry.name .. "'", 3)
    end
    local nrexcl = moleculetype.nrexcl or 3
    local adjacency = {}
    for _, bond in ipairs(moleculetype.bonds) do
      adjacency[bond.i] = adjacency[bond.i] or {}
      adjacency[bond.j] = adjacency[bond.j] or {}
      table.insert(adjacency[bond.i], bond.j)
      table.insert(adjacency[bond.j], bond.i)
    end
    for _ = 1, entry.count do
      -- nrexcl excludes every pair within that many bonds, so derive the
      -- exclusions from the bond graph rather than only from the listed
      -- angles and dihedrals.
      for start = 1, #moleculetype.atoms do
        local frontier, distance = { start }, 0
        local visited = { [start] = 0 }
        while distance < nrexcl and #frontier > 0 do
          local following = {}
          for _, node in ipairs(frontier) do
            for _, other in ipairs(adjacency[node] or {}) do
              if not visited[other] then
                visited[other] = distance + 1
                following[#following + 1] = other
              end
            end
          end
          frontier, distance = following, distance + 1
        end
        for other in pairs(visited) do
          if other ~= start then
            excluded[key(offset + start, offset + other)] = true
          end
        end
      end
      for _, atom in ipairs(moleculetype.atoms) do
        types[offset + atom.number] = atom.type
        charges[offset + atom.number] = atom.charge or 0
      end
      for _, bond in ipairs(moleculetype.bonds) do
        local i, j = offset + bond.i, offset + bond.j
        bonds[#bonds + 1] = { i = i, j = j, funct = bond.funct,
          params = bond.params }
        excluded[key(i, j)] = true
      end
      for _, angle in ipairs(moleculetype.angles) do
        local i, j, k = offset + angle.i, offset + angle.j, offset + angle.k
        angles[#angles + 1] = { i = i, j = j, k = k, funct = angle.funct,
          params = angle.params }
        excluded[key(i, k)] = true
      end
      for _, dihedral in ipairs(moleculetype.dihedrals) do
        local i, j, k, l = offset + dihedral.i, offset + dihedral.j,
          offset + dihedral.k, offset + dihedral.l
        dihedrals[#dihedrals + 1] = { i = i, j = j, k = k, l = l,
          funct = dihedral.funct, params = dihedral.params }
        if nrexcl >= 3 then excluded[key(i, l)] = true end
      end
      for _, pair in ipairs(moleculetype.pairs) do
        local i, j = offset + pair.i, offset + pair.j
        pair_list[key(i, j)] = { i = i, j = j, funct = pair.funct,
          params = pair.params }
      end
      offset = offset + #moleculetype.atoms
    end
  end

  local result = {
    bonds = 0, angles = 0, dihedrals = 0, vdw = 0, electrostatic = 0,
    unsupported = 0,
  }
  local details
  if opts.details then
    details = { bonds = {}, angles = {}, dihedrals = {}, nonbonded = {} }
    result.details = details
  end

  for _, bond in ipairs(bonds) do
    if bond.funct == 1 and bond.params[2] then
      local k = bond.params[2] * KJ_TO_KCAL / 100
      local b0 = bond.params[1] * 10
      local r = distance(coordinates[bond.i], coordinates[bond.j])
      local energy = 0.5 * k * (r - b0) ^ 2
      result.bonds = result.bonds + energy
      if details then
        details.bonds[#details.bonds + 1] = {
          i = bond.i, j = bond.j, energy = energy,
        }
      end
    else
      result.unsupported = result.unsupported + 1
    end
  end

  for _, angle in ipairs(angles) do
    if angle.funct == 1 and angle.params[2] then
      local k = angle.params[2] * KJ_TO_KCAL
      local theta0 = math.rad(angle.params[1])
      local theta = Measure.angle(coordinates[angle.i], coordinates[angle.j],
        coordinates[angle.k])
      local energy = 0.5 * k * (theta - theta0) ^ 2
      result.angles = result.angles + energy
      if details then
        details.angles[#details.angles + 1] = {
          i = angle.i, j = angle.j, k = angle.k, energy = energy,
        }
      end
    else
      result.unsupported = result.unsupported + 1
    end
  end

  for _, dihedral in ipairs(dihedrals) do
    local phi = Measure.dihedral(coordinates[dihedral.i],
      coordinates[dihedral.j], coordinates[dihedral.k],
      coordinates[dihedral.l])
    if dihedral.funct == 1 and dihedral.params[2] then
      local phase = math.rad(dihedral.params[1])
      local k = dihedral.params[2] * KJ_TO_KCAL
      local n = dihedral.params[3] or 1
      local energy = k * (1 + math.cos(n * phi - phase))
      result.dihedrals = result.dihedrals + energy
      if details then
        details.dihedrals[#details.dihedrals + 1] = {
          i = dihedral.i, j = dihedral.j, k = dihedral.k,
          l = dihedral.l, energy = energy, periodicity = n,
          funct = 1,
        }
      end
    elseif dihedral.funct == 2 and dihedral.params[2] then
      local xi0 = math.rad(dihedral.params[1])
      local k = dihedral.params[2] * KJ_TO_KCAL
      local energy = 0.5 * k * (phi - xi0) ^ 2
      result.dihedrals = result.dihedrals + energy
      if details then
        details.dihedrals[#details.dihedrals + 1] = {
          i = dihedral.i, j = dihedral.j, k = dihedral.k,
          l = dihedral.l, energy = energy, funct = 2,
        }
      end
    else
      result.unsupported = result.unsupported + 1
    end
  end

  local fudge_qq = params.defaults.fudgeQQ or 0.5
  local comb_rule = params.defaults.comb_rule or 1
  local atomtypes = params.atomtypes

  local function lennard_jones(i, j, sigma_override, epsilon_override)
    local sigma, epsilon
    if sigma_override then
      sigma, epsilon = sigma_override * 10, epsilon_override * KJ_TO_KCAL
    else
      local first, second = atomtypes[types[i]], atomtypes[types[j]]
      if not first or not second or not first.sigma or not second.sigma then
        return 0
      end
      sigma = (first.sigma + second.sigma) / 2 * 10
      epsilon = math.sqrt(first.epsilon * second.epsilon) * KJ_TO_KCAL
      if comb_rule == 2 then
        sigma = math.sqrt(first.sigma * second.sigma) * 10
      end
    end
    local r = image_distance(coordinates[i], coordinates[j], box)
    if r == 0 then return 0 end
    return 4 * epsilon * ((sigma / r) ^ 12 - (sigma / r) ^ 6)
  end

  for pair_key, pair in pairs(pair_list) do
    if pair.funct == 1 then
      local r = image_distance(coordinates[pair.i], coordinates[pair.j], box)
      local vdw_energy = lennard_jones(pair.i, pair.j,
        pair.params[1], pair.params[2])
      local electrostatic_energy = COULOMB * (charges[pair.i] or 0) *
        (charges[pair.j] or 0) * fudge_qq / r
      result.vdw = result.vdw + vdw_energy
      result.electrostatic = result.electrostatic + electrostatic_energy
      if details then
        details.nonbonded[#details.nonbonded + 1] = {
          i = pair.i, j = pair.j, distance = r,
          vdw = vdw_energy, electrostatic = electrostatic_energy,
        }
      end
    else
      result.unsupported = result.unsupported + 1
    end
    excluded[pair_key] = true
  end

  for i = 1, atoms - 1 do
    for j = i + 1, atoms do
      local pair_key = key(i, j)
      if not excluded[pair_key] then
        local r = image_distance(coordinates[i], coordinates[j], box)
        if r > 0 and r <= cutoff then
          local vdw_energy = lennard_jones(i, j)
          local electrostatic_energy = COULOMB * (charges[i] or 0) *
            (charges[j] or 0) / r
          result.vdw = result.vdw + vdw_energy
          result.electrostatic = result.electrostatic + electrostatic_energy
          if details then
            details.nonbonded[#details.nonbonded + 1] = {
              i = i, j = j, distance = r,
              vdw = vdw_energy, electrostatic = electrostatic_energy,
            }
          end
        end
      end
    end
  end

  result.total = result.bonds + result.angles + result.dihedrals +
    result.vdw + result.electrostatic
  return result
end

function FF.load_top(path)
  local topology, params = require("chem.io.top").read_full(path)
  return { topology = topology, gromacs = params, source = path }
end

function FF.energy(system, ff, opts)
  if ff.gromacs then
    return gromacs_energy(system, ff, opts)
  end
  return amber_energy(system, ff, opts)
end

-- Per-frame energy series for a trajectory.  Non-frame options (such as
-- cutoff) are forwarded to FF.energy for every frame.  Returns an array of
-- energy tables with `means` (per numeric term) and `n_frames` metadata.
function FF.energy_series(system, ff, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.ff: options must be a table", 3)
  end
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.ff: energy_series needs at least one frame", 3)
  end
  local series = {}
  local sums = {}
  for frame_index = 1, n_frames do
    local frame_opts = {}
    for key, value in pairs(opts) do frame_opts[key] = value end
    frame_opts.frame = frame_index
    local energy = FF.energy(system, ff, frame_opts)
    series[frame_index] = energy
    for key, value in pairs(energy) do
      if type(value) == "number" then
        sums[key] = (sums[key] or 0) + value
      end
    end
  end
  local means = {}
  for key, sum in pairs(sums) do means[key] = sum / n_frames end
  series.means = means
  series.n_frames = n_frames
  return series
end

return FF
