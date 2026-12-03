local chem = require("chem")

local ATOMS = 5547

-- A placeholder topology is enough: both formats carry coordinates only.
local function topology(count)
  local top = chem.Topology.new()
  for index = 1, count do
    top:add_atom({
      name = "C" .. index,
      element = "C",
      residue_name = "MOL",
      chain = "A",
      resseq = 1,
    })
  end
  return top
end

local shared = topology(ATOMS)
local xtc = chem.io.xtc.read(ROOT .. "/tests/fixtures/md_frame.xtc",
  { topology = shared })
local trr = chem.io.trr.read(ROOT .. "/tests/fixtures/md_frame.trr",
  { topology = shared })

test("XTC reads a real GROMACS frame", function()
  assert_equal(xtc:n_atoms(), ATOMS)
  assert_equal(xtc:n_frames(), 2)
  assert_near(xtc.times[1], 0, 1e-9)
  assert_near(xtc.times[2], 20, 1e-6)
  assert_equal(xtc.steps[1], 0)
  assert_equal(xtc.steps[2], 10000)
  local box = xtc.boxes[1]
  assert_near(box.a, 80.92, 0.01)
  assert_near(box.b, 80.92, 0.01)
  assert_near(box.c, 96.52, 0.01)
  assert_near(box.alpha, 90, 1e-4)
end)

test("XTC coordinates are finite and inside the box", function()
  local x, y, z = xtc:position(1, 1)
  assert_near(x, 37.97, 0.02)
  assert_near(y, 45.62, 0.02)
  assert_near(z, 7.55, 0.02)
  for atom = 1, ATOMS, 97 do
    local px, py, pz = xtc:position(1, atom)
    assert_true(px == px and py == py and pz == pz, "NaN coordinate")
    assert_true(px > -10 and px < 110, "x outside the box")
    assert_true(pz > -10 and pz < 110, "z outside the box")
  end
end)

test("TRR reads the same frame", function()
  assert_equal(trr:n_atoms(), ATOMS)
  assert_equal(trr:n_frames(), 2)
  assert_near(trr.times[1], 0, 1e-9)
  assert_near(trr.times[2], 20, 1e-6)
  assert_equal(trr.steps[2], 10000)
  local box = trr.boxes[1]
  assert_near(box.a, 80.92, 0.01)
  assert_near(box.c, 96.52, 0.01)
end)

test("XTC and TRR agree atom by atom on both frames", function()
  -- XTC is lossy (0.001 nm precision), so allow a small tolerance.
  for frame = 1, 2 do
    for atom = 1, ATOMS, 7 do
      local ax, ay, az = xtc:position(frame, atom)
      local bx, by, bz = trr:position(frame, atom)
      assert_near(ax, bx, 0.05, "frame " .. frame .. " atom " .. atom .. " x")
      assert_near(ay, by, 0.05, "frame " .. frame .. " atom " .. atom .. " y")
      assert_near(az, bz, 0.05, "frame " .. frame .. " atom " .. atom .. " z")
    end
  end
end)

test("XTC and TRR agree on the frame-to-frame RMSD", function()
  local xtc_rmsd = xtc:rmsd(xtc, 2, 1)
  local trr_rmsd = trr:rmsd(trr, 2, 1)
  assert_near(xtc_rmsd, trr_rmsd, 0.02)
  assert_true(xtc_rmsd > 0.5 and xtc_rmsd < 3,
    "expected a plausible MD displacement")
end)

test("XTC and TRR require a matching topology", function()
  assert_error(function()
    chem.io.xtc.read(ROOT .. "/tests/fixtures/md_frame.xtc")
  end, "no topology")
  assert_error(function()
    chem.io.trr.read(ROOT .. "/tests/fixtures/md_frame.trr")
  end, "no topology")
  local small = chem.load(ROOT .. "/tests/fixtures/water.gro")
  assert_error(function()
    chem.io.xtc.read(ROOT .. "/tests/fixtures/md_frame.xtc",
      { topology = small })
  end, "topology has")
  assert_error(function()
    chem.io.trr.read(ROOT .. "/tests/fixtures/md_frame.trr",
      { topology = small })
  end, "topology has")
end)

test("XTC and TRR reject foreign data", function()
  assert_error(function() chem.io.xtc.parse("short", {}) end, "too short")
  assert_error(function() chem.io.trr.parse("short", {}) end, "too short")
  local fake = string.rep("\0", 200)
  assert_error(function()
    chem.io.xtc.parse(fake, { topology = shared })
  end, "magic")
  assert_error(function()
    chem.io.trr.parse(fake, { topology = shared })
  end, "magic")
end)

test("chem.load dispatches to XTC and TRR", function()
  local via_loader = chem.load(ROOT .. "/tests/fixtures/md_frame.xtc",
    { topology = shared })
  assert_equal(via_loader:n_frames(), 2)
end)
