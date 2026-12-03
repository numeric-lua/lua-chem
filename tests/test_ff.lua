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
