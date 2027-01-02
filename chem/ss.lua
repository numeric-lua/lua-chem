-- Secondary structure assignment (Kabsch-Sander hydrogen bonds).
--
-- The energy uses the DSSP formula
--   E = 0.084 * 332 * (1/rON + 1/rCH - 1/rOH - 1/rCN)
-- in kcal/mol and a bond is counted below -0.5.  Donor hydrogens come from the
-- structure when present; otherwise they are estimated along the previous
-- residue's C->N direction, as DSSP does.
--
-- Assignment is deliberately simpler than full DSSP: i -> i+4 bonds mark an
-- alpha helix, and non-local bridges mark extended strands.  Everything else
-- is coil.  Structures are returned per residue, as a string, and as
-- contiguous segments.

local AMINO = {}
for _, name in ipairs({
  "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
  "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
  "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH",
  "LYN", "MSE", "SEC", "PYL",
}) do
  AMINO[name] = true
end

local SS = {}

local HBOND_THRESHOLD = -0.5

local function distance(a, b)
  local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
  return math.sqrt(dx * dx + dy * dy + dz * dz)
end

local function position(system, frame, atom)
  return { system:position(frame, atom) }
end

-- Atom indices per protein residue: N, CA, C, O and an optional H.
local function residue_table(system)
  local residues, order = {}, {}
  for index = 1, system.topology.n_atoms do
    local atom = system.topology:atom(index)
    if AMINO[(atom.residue_name or ""):upper()] then
      local residue = residues[atom.residue_index]
      if not residue then
        residue = { index = atom.residue_index, name = atom.residue_name }
        residues[atom.residue_index] = residue
        order[#order + 1] = atom.residue_index
      end
      local name = atom.name
      if name == "N" or name == "CA" or name == "C" or name == "O" or
         name == "H" or name == "HN" then
        residue[name == "HN" and "H" or name] = index
      end
    end
  end
  table.sort(order)
  return residues, order
end

-- Places the amide hydrogen from the sp2 geometry of the nitrogen: the H is
-- opposite the bisector of the N-C(previous) and N-CA bonds.  A linear
-- estimate along C(previous)->N is only a fallback (it weakens real sheet
-- bonds by placing the hydrogen too far from the acceptor oxygen).
local function donor_hydrogen(system, frame, residue, previous)
  if residue.H then
    return position(system, frame, residue.H)
  end
  if not residue.N or not previous or not previous.C then
    return nil
  end
  local n = position(system, frame, residue.N)
  local c = position(system, frame, previous.C)
  local ca = residue.CA and position(system, frame, residue.CA)
  local function unit(x, y, z)
    local length = math.sqrt(x * x + y * y + z * z)
    if length == 0 then return nil end
    return x / length, y / length, z / length
  end
  local ax, ay, az = unit(c[1] - n[1], c[2] - n[2], c[3] - n[3])
  if ax and ca then
    local bx, by, bz = unit(ca[1] - n[1], ca[2] - n[2], ca[3] - n[3])
    if bx then
      local sx, sy, sz = unit(ax + bx, ay + by, az + bz)
      if sx then
        return { n[1] - sx * 1.01, n[2] - sy * 1.01, n[3] - sz * 1.01 }
      end
    end
  end
  if not ax then return nil end
  return { n[1] + ax * 1.01, n[2] + ay * 1.01, n[3] + az * 1.01 }
end

-- Kabsch-Sander energy from precomputed N/H (donor) and O/C (acceptor)
-- positions, so the assignment loop does not re-read coordinates per pair.
local function energy_from_positions(donor, acceptor)
  local n, h = donor.npos, donor.hpos
  local o, c = acceptor.opos, acceptor.cpos
  if not n or not h or not o or not c then return nil end
  local r_on = distance(o, n)
  local r_ch = distance(c, h)
  local r_oh = distance(o, h)
  local r_cn = distance(c, n)
  if r_on == 0 or r_ch == 0 or r_oh == 0 or r_cn == 0 then return nil end
  return 0.084 * 332 * (1 / r_on + 1 / r_ch - 1 / r_oh - 1 / r_cn)
end

-- Hydrogen-bond energy between the donor residue and the acceptor residue.
function SS.hbond_energy(system, frame, residues, donor, acceptor)
  if not donor.N or not acceptor.O or not acceptor.C then
    return nil
  end
  local h = donor.hydrogen
  if not h then return nil end
  return energy_from_positions(
    { npos = position(system, frame, donor.N), hpos = h },
    { opos = position(system, frame, acceptor.O),
      cpos = position(system, frame, acceptor.C) })
end

-- opts.frame (default 1), opts.threshold (default -0.5 kcal/mol)
function SS.assign(system, opts)
  opts = opts or {}
  local frame = opts.frame or 1
  local threshold = opts.threshold or HBOND_THRESHOLD
  if type(threshold) ~= "number" or threshold ~= threshold then
    error("chem.ss: assign threshold must be a number", 3)
  end
  local residues, order = residue_table(system)

  local previous
  for _, index in ipairs(order) do
    local residue = residues[index]
    residue.hpos = donor_hydrogen(system, frame, residue, previous)
    residue.hydrogen = residue.hpos
    residue.npos = residue.N and position(system, frame, residue.N) or nil
    residue.opos = residue.O and position(system, frame, residue.O) or nil
    residue.cpos = residue.C and position(system, frame, residue.C) or nil
    previous = residue
  end

  local bonds = {}
  for _, donor_index in ipairs(order) do
    local donor = residues[donor_index]
    for _, acceptor_index in ipairs(order) do
      local acceptor = residues[acceptor_index]
      -- An N-O distance beyond 5 A cannot reach the -0.5 kcal/mol threshold;
      -- rejecting it first turns the all-pairs loop into a local one.
      if donor_index ~= acceptor_index and donor.npos and acceptor.opos and
         distance(acceptor.opos, donor.npos) <= 5.0 then
        local energy = energy_from_positions(donor, acceptor)
        if energy and energy < threshold then
          bonds[donor_index] = bonds[donor_index] or {}
          bonds[donor_index][acceptor_index] = energy
        end
      end
    end
  end

  local function bonded(donor, acceptor)
    return bonds[donor] ~= nil and bonds[donor][acceptor] ~= nil
  end

  local structure = {}
  for _, index in ipairs(order) do structure[index] = "C" end

  -- Alpha helices: the C=O of residue i bonds the N-H of i+4, so the donor
  -- is the later residue.  Two consecutive such bonds define a helix.
  for position_index = 2, #order - 3 do
    local i = order[position_index]
    local before = order[position_index - 1]
    local i3 = order[position_index + 3]
    local i4 = order[position_index + 4]
    if i4 and i3 and bonded(i4, i) and bonded(i3, before) then
      for offset = 0, 3 do
        local index = order[position_index + offset]
        if structure[index] == "C" then structure[index] = "H" end
      end
    end
  end

  -- Strands: non-local bridges.  Antiparallel bridges are mutual hydrogen
  -- bonds; parallel bridges pair i-1 -> j with j -> i+1.  A single bridge is
  -- not a strand: DSSP only calls beta structure where bridges form a ladder,
  -- so a bridge counts only when a diagonal neighbour exists.
  local bridges = {}
  for first_position = 1, #order - 3 do
    for second_position = first_position + 3, #order do
      local first = order[first_position]
      local second = order[second_position]
      local previous = order[first_position - 1]
      local following = order[first_position + 1]
      local antiparallel = bonded(first, second) and bonded(second, first)
      local parallel = previous and following and
        bonded(second, previous) and bonded(following, second)
      if antiparallel or parallel then
        bridges[first_position .. ":" .. second_position] = true
      end
    end
  end
  for key in pairs(bridges) do
    local first_position, second_position = key:match("^(%d+):(%d+)$")
    first_position, second_position = tonumber(first_position),
      tonumber(second_position)
    for _, step in ipairs({ { 1, 1 }, { 1, -1 }, { -1, 1 }, { -1, -1 } }) do
      local neighbour_first = first_position + step[1]
      local neighbour_second = second_position + step[2]
      if bridges[neighbour_first .. ":" .. neighbour_second] then
        for _, position_index in ipairs({ first_position, second_position,
          neighbour_first, neighbour_second }) do
          local residue = order[position_index]
          if residue and structure[residue] == "C" then
            structure[residue] = "E"
          end
        end
      end
    end
  end

  -- Bridges that never found a ladder partner are beta bridges (B), the way
  -- DSSP distinguishes an isolated bridge from an extended strand.
  for key in pairs(bridges) do
    local first_position, second_position = key:match("^(%d+):(%d+)$")
    for _, position_index in ipairs({ tonumber(first_position),
      tonumber(second_position) }) do
      local residue = order[position_index]
      if residue and structure[residue] == "C" then
        structure[residue] = "B"
      end
    end
  end

  local letters = {}
  for position_index, index in ipairs(order) do
    letters[position_index] = structure[index]
  end

  local segments = {}
  local current
  for position_index, index in ipairs(order) do
    local letter = structure[index]
    if not current or current.structure ~= letter then
      current = { structure = letter, start = position_index,
        finish = position_index }
      segments[#segments + 1] = current
    else
      current.finish = position_index
    end
  end

  return {
    string = table.concat(letters),
    residues = structure,
    order = order,
    segments = segments,
    bonds = bonds,
  }
end

-- Secondary structure assignment for every frame.  Returns an array of
-- assignment tables with `n_frames` and `threshold` metadata.
function SS.assign_series(system, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.ss: assign_series options must be a table", 3)
  end
  opts = opts or {}
  local n_frames = system:n_frames()
  if n_frames == 0 then
    error("chem.ss: assign_series needs at least one frame", 3)
  end
  local threshold = opts.threshold or HBOND_THRESHOLD
  if type(threshold) ~= "number" or threshold ~= threshold then
    error("chem.ss: assign threshold must be a number", 3)
  end
  local result = {}
  for frame_index = 1, n_frames do
    local frame_opts = {}
    for key, value in pairs(opts) do
      if key ~= "frame" then frame_opts[key] = value end
    end
    frame_opts.frame = frame_index
    result[frame_index] = SS.assign(system, frame_opts)
  end
  result.n_frames = n_frames
  result.threshold = threshold
  return result
end

-- Counts and fractions of H/E/B/C assignments.  Returns
-- { counts = {H,E,B,C}, fractions = {H,E,B,C}, total, segments }.
function SS.summary(assignment)
  if type(assignment) ~= "table" or type(assignment.residues) ~= "table" then
    error("chem.ss: summary needs an assignment", 3)
  end
  local counts = { H = 0, E = 0, B = 0, C = 0 }
  local total = 0
  for _, letter in pairs(assignment.residues) do
    counts[letter] = (counts[letter] or 0) + 1
    total = total + 1
  end
  local fractions = {}
  for letter, count in pairs(counts) do
    fractions[letter] = total > 0 and count / total or 0
  end
  return {
    counts = counts,
    fractions = fractions,
    total = total,
    segments = type(assignment.segments) == "table" and
      #assignment.segments or 0,
  }
end

-- Summary for every frame in an assign_series result, plus mean fractions
-- averaged over frames.
function SS.summary_series(series)
  if type(series) ~= "table" then
    error("chem.ss: summary_series needs an assignment series", 3)
  end
  local n_frames = #series
  if n_frames == 0 then
    error("chem.ss: summary_series needs at least one frame", 3)
  end
  local result = {}
  local fraction_sums = { H = 0, E = 0, B = 0, C = 0 }
  for frame_index = 1, n_frames do
    local summary = SS.summary(series[frame_index])
    result[frame_index] = summary
    for letter, fraction in pairs(summary.fractions) do
      fraction_sums[letter] = (fraction_sums[letter] or 0) + fraction
    end
  end
  local mean_fractions = {}
  for letter, total in pairs(fraction_sums) do
    mean_fractions[letter] = total / n_frames
  end
  result.mean_fractions = mean_fractions
  result.n_frames = n_frames
  result.threshold = series.threshold
  return result
end

-- Convenience: structure letter for one residue index.
function SS.of(assignment, residue_index)
  return assignment.residues[residue_index] or "C"
end

return SS
