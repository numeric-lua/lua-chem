local chem = require("chem")
local FF = require("chem.ff")

local function system_from(ff, coordinates)
  local system = chem.System.new(ff.topology)
  system:add_frame(coordinates)
  return system
end

local bonded = FF.load(ROOT .. "/tests/fixtures/energy.prmtop")
local bonded_coordinates = {
  { 0, 0, 0 }, { 1.5, 0, 0 }, { 0.75, 1.299, 0 }, { 0.75, 1.299, 1.5 },
}
local bonded_system = system_from(bonded, bonded_coordinates)

test("bond, angle and dihedral terms match the formulas", function()
  local energy = FF.energy(bonded_system, bonded)
  assert_near(energy.bonds, 100 * (1.5 - 1.0) ^ 2, 1e-9)
  local theta = chem.measure.angle(bonded_coordinates[1],
    bonded_coordinates[2], bonded_coordinates[3])
  assert_near(energy.angles, 50 * (theta - 1.91113553) ^ 2, 1e-9)
  local phi = chem.measure.dihedral(bonded_coordinates[1],
    bonded_coordinates[2], bonded_coordinates[3], bonded_coordinates[4])
  assert_near(energy.dihedrals, 10 / 2 * (1 + math.cos(2 * phi - math.pi)),
    1e-9)
  assert_near(energy.total, energy.bonds + energy.angles + energy.dihedrals +
    energy.vdw + energy.electrostatic, 1e-9)
end)

test("bonded pairs are excluded from non-bonded terms", function()
  -- Charges on the bonded pair only: if 1-2 were not excluded the pair would
  -- contribute -221 kcal/mol at 1.5 A.
  bonded.sections.CHARGE[1] = 1
  bonded.sections.CHARGE[2] = -1
  local energy = FF.energy(bonded_system, bonded)
  assert_equal(energy.electrostatic, 0)
  assert_equal(energy.vdw, 0)
  assert_near(energy.bonds, 25, 1e-9)
  bonded.sections.CHARGE[1] = 0
  bonded.sections.CHARGE[2] = 0
end)

test("1-4 pairs use the SCEE and SCNB scales", function()
  local scaled = FF.load(ROOT .. "/tests/fixtures/scaled.prmtop")
  local system = system_from(scaled, bonded_coordinates)
  local energy = FF.energy(system, scaled)
  local r = chem.measure.distance(bonded_coordinates[1],
    bonded_coordinates[4])
  local a, b = 1000000.0, 1000.0
  assert_near(energy.vdw, (a / r ^ 12 - b / r ^ 6) / 2.0, 1e-9)
  assert_near(energy.electrostatic, 332.0716 * -1 / (r * 1.2), 1e-9)
  assert_equal(energy.dihedrals, 0)
  assert_near(energy.total, energy.vdw + energy.electrostatic, 1e-9)
end)

test("the cutoff skips non-bonded pairs", function()
  local scaled = FF.load(ROOT .. "/tests/fixtures/scaled.prmtop")
  local system = system_from(scaled, bonded_coordinates)
  local energy = FF.energy(system, scaled, { cutoff = 2.0 })
  assert_equal(energy.vdw, 0)
  assert_equal(energy.electrostatic, 0)
end)

test("parameters and systems must have the same atoms", function()
  local water = chem.load(ROOT .. "/tests/fixtures/water.gro")
  assert_error(function()
    FF.energy(water, bonded)
  end, "parameters have")
end)

-- GROMACS ------------------------------------------------------------------

local gromacs = FF.load_top(ROOT .. "/tests/fixtures/energy.top")
local gromacs_coordinates = {
  { 0, 0, 0 }, { 1.5, 0, 0 }, { 2.0, 1.0, 0 }, { 2.0, 1.0, 1.5 },
}
local gromacs_system = system_from(gromacs, gromacs_coordinates)

test("GROMACS bonds, angles and dihedrals use the manual formulas", function()
  local energy = FF.energy(gromacs_system, gromacs)
  -- The 1-2 bond is at its 0.15 nm equilibrium length.
  assert_near(energy.bonds, 0, 1e-9)
  local theta = chem.measure.angle(gromacs_coordinates[1],
    gromacs_coordinates[2], gromacs_coordinates[3])
  local k_angle = 500 * 0.2390057
  assert_near(energy.angles,
    0.5 * k_angle * (theta - math.rad(109.5)) ^ 2, 1e-9)
  local phi = chem.measure.dihedral(gromacs_coordinates[1],
    gromacs_coordinates[2], gromacs_coordinates[3],
    gromacs_coordinates[4])
  assert_near(energy.dihedrals,
    10 * 0.2390057 * (1 + math.cos(2 * phi - math.pi)), 1e-9)
  assert_equal(energy.unsupported, 0)
end)

test("GROMACS 1-4 pairs use the pair parameters and fudgeQQ", function()
  local energy = FF.energy(gromacs_system, gromacs)
  local r = chem.measure.distance(gromacs_coordinates[1],
    gromacs_coordinates[4])
  local sigma, epsilon = 3.0, 1.0 * 0.2390057
  assert_near(energy.vdw,
    4 * epsilon * ((sigma / r) ^ 12 - (sigma / r) ^ 6), 1e-9)
  assert_near(energy.electrostatic, 332.0716 * -0.25 * 0.5 / r, 1e-9)
  assert_near(energy.total, energy.bonds + energy.angles + energy.dihedrals +
    energy.vdw + energy.electrostatic, 1e-9)
end)

test("GROMACS nrexcl excludes pairs within three bonds", function()
  -- Atoms 2 and 4 are two bonds apart; their LJ would dominate if the
  -- exclusion graph were not applied.
  local energy = FF.energy(gromacs_system, gromacs)
  assert_near(energy.vdw, 1.669742, 1e-6)
end)

test("GROMACS reports unsupported interaction functions", function()
  local path = os.tmpname()
  local handle = assert(io.open(path, "wb"))
  handle:write([[
[ atomtypes ]
C 6 12.011 0.0 A 0.30 1.0
[ moleculetype ]
MOL 3
[ atoms ]
1 C 1 MOL C1 1 0.0 12.011
2 C 1 MOL C2 1 0.0 12.011
3 C 1 MOL C3 1 0.0 12.011
[ bonds ]
1 2 1 0.15 0.0
2 3 1 0.15 0.0
[ dihedrals ]
1 2 3 1 3 0.0 0.0 0.0 0.0 0.0 0.0
[ molecules ]
MOL 1
]])
  handle:close()
  local parameters = FF.load_top(path)
  local system = system_from(parameters, { { 0, 0, 0 }, { 1.5, 0, 0 },
    { 3, 0, 0 } })
  local energy = FF.energy(system, parameters)
  assert_equal(energy.unsupported, 1)
  os.remove(path)
end)

test("energy details expose per-interaction contributions", function()
  local plain = FF.energy(bonded_system, bonded)
  assert_equal(plain.details, nil)
  local amber = FF.energy(bonded_system, bonded, { details = true })
  local details = amber.details
  assert_true(details ~= nil)
  local function sum(list, field)
    local total = 0
    for _, entry in ipairs(list) do total = total + entry[field] end
    return total
  end
  assert_near(sum(details.bonds, "energy"), amber.bonds, 1e-9)
  assert_near(sum(details.angles, "energy"), amber.angles, 1e-9)
  assert_near(sum(details.dihedrals, "energy"), amber.dihedrals, 1e-9)
  assert_near(sum(details.nonbonded, "vdw"), amber.vdw, 1e-9)
  assert_near(sum(details.nonbonded, "electrostatic"), amber.electrostatic,
    1e-9)
  assert_true(#details.bonds > 0)
  assert_true(#details.angles > 0)
  assert_true(#details.nonbonded > 0)
  for _, entry in ipairs(details.bonds) do
    assert_true(entry.i >= 1 and entry.j <= 4)
  end

  local gromacs_energy = FF.energy(gromacs_system, gromacs,
    { details = true })
  local gd = gromacs_energy.details
  assert_true(gd ~= nil)
  assert_near(sum(gd.bonds, "energy"), gromacs_energy.bonds, 1e-9)
  assert_near(sum(gd.angles, "energy"), gromacs_energy.angles, 1e-9)
  assert_near(sum(gd.dihedrals, "energy"), gromacs_energy.dihedrals, 1e-9)
  assert_near(sum(gd.nonbonded, "vdw"), gromacs_energy.vdw, 1e-9)
  assert_near(sum(gd.nonbonded, "electrostatic"),
    gromacs_energy.electrostatic, 1e-9)
  assert_true(#gd.bonds > 0)
  assert_true(#gd.angles > 0)
  assert_true(#gd.dihedrals > 0)
  assert_true(#gd.nonbonded > 0)
end)

test("energy options are validated", function()
  assert_error(function()
    FF.energy(bonded_system, bonded, "bad")
  end, "options")
  assert_error(function()
    FF.energy(bonded_system, bonded, { frame = 0 })
  end, "frame")
  assert_error(function()
    FF.energy(bonded_system, bonded, { frame = 2 })
  end, "frame")
  assert_error(function()
    FF.energy(bonded_system, bonded, { cutoff = -1 })
  end, "cutoff")
  assert_error(function()
    FF.energy(bonded_system, bonded, { details = "yes" })
  end, "details")
  local infinite = FF.energy(bonded_system, bonded,
    { cutoff = math.huge, details = false })
  assert_near(infinite.total, FF.energy(bonded_system, bonded).total, 1e-12)
  assert_error(function()
    FF.energy(gromacs_system, gromacs, { frame = 2 })
  end, "frame")
  assert_error(function()
    FF.energy_series(bonded_system, bonded, "bad")
  end, "options")
end)

test("minimum-image nonbonded energies wrap through the box", function()
  local scaled = FF.load(ROOT .. "/tests/fixtures/scaled.prmtop")
  local box = { a = 2.0, b = 2.0, c = 2.0, alpha = 90, beta = 90, gamma = 90 }
  local system = chem.System.new(scaled.topology)
  system:add_frame(bonded_coordinates, { box = box })
  local raw = FF.energy(system, scaled)
  local wrapped = FF.energy(system, scaled, { minimum_image = true })
  local r = chem.analysis.minimum_image_distance(bonded_coordinates[1],
    bonded_coordinates[4], box)
  local a, b = 1000000.0, 1000.0
  assert_near(wrapped.vdw, (a / r ^ 12 - b / r ^ 6) / 2.0, 1e-9)
  assert_near(wrapped.electrostatic, 332.0716 * -1 / (r * 1.2), 1e-9)
  assert_true(math.abs(wrapped.total - raw.total) > 1e-6)

  local large = chem.System.new(scaled.topology)
  large:add_frame(bonded_coordinates, {
    box = { a = 100, b = 100, c = 100 },
  })
  assert_near(FF.energy(large, scaled, { minimum_image = true }).total,
    FF.energy(large, scaled).total, 1e-9)

  local gsmall = chem.System.new(gromacs.topology)
  gsmall:add_frame(gromacs_coordinates, {
    box = { a = 2, b = 2, c = 2, alpha = 90, beta = 90, gamma = 90 },
  })
  local wrapped_g = FF.energy(gsmall, gromacs,
    { minimum_image = true, details = true })
  assert_true(#wrapped_g.details.nonbonded > 0)
  for _, entry in ipairs(wrapped_g.details.nonbonded) do
    assert_true(entry.distance <= math.sqrt(3) + 1e-9)
  end
  assert_true(math.abs(wrapped_g.total - FF.energy(gromacs_system, gromacs).total)
    > 1e-6)
  assert_error(function()
    FF.energy(system, scaled, { minimum_image = "yes" })
  end, "minimum_image")
end)

test("energy_series evaluates each frame and averages terms", function()
  local trajectory = chem.System.new(bonded.topology)
  trajectory:add_frame(bonded_coordinates)
  local moved = {
    { 0, 0, 0 }, { 1.6, 0, 0 }, { 0.8, 1.299, 0 }, { 0.8, 1.299, 1.5 },
  }
  trajectory:add_frame(moved)
  local first = FF.energy(trajectory, bonded, { frame = 1 })
  local second = FF.energy(trajectory, bonded, { frame = 2 })
  local series = FF.energy_series(trajectory, bonded)
  assert_equal(#series, 2)
  assert_equal(series.n_frames, 2)
  assert_near(series[1].total, first.total, 1e-9)
  assert_near(series[2].total, second.total, 1e-9)
  assert_near(series.means.total, (first.total + second.total) / 2, 1e-9)
  assert_near(series.means.bonds, (first.bonds + second.bonds) / 2, 1e-9)
  assert_near(series.means.angles, (first.angles + second.angles) / 2, 1e-9)
  assert_near(chem.energy_series(trajectory, bonded, { cutoff = 1e6 })[2].total,
    second.total, 1e-6)

  local gromacs_series = FF.energy_series(gromacs_system, gromacs)
  assert_equal(#gromacs_series, 1)
  assert_near(gromacs_series.means.total,
    FF.energy(gromacs_system, gromacs).total, 1e-9)

  local empty = chem.System.new(bonded.topology)
  assert_error(function() FF.energy_series(empty, bonded) end,
    "at least one frame")
end)
