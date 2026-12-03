-- Dependency-free test runner for lua-chem.
--
--   luajit tests/run.lua              # everything
--   luajit tests/run.lua selection    # files whose name matches

local source = debug.getinfo(1, "S").source
local root = source:match("^@?(.*)/tests/[^/]+$") or "."
package.path = root .. "/?.lua;" .. root .. "/?/init.lua;" .. package.path

local chem = require("chem")

local files = {
  "test_analysis",
  "test_chemistry",
  "test_dcd",
  "test_depict",
  "test_element",
  "test_ff",
  "test_measure",
  "test_mmcif",
  "test_mol2",
  "test_netcdf",
  "test_pdb",
  "test_prmtop",
  "test_release",
  "test_psf",
  "test_scene",
  "test_selection",
  "test_smarts",
  "test_surface",
  "test_ss",
  "test_trajectory",
  "test_top",
  "test_sdf",
  "test_gro",
  "test_layout",
  "test_xtc",
  "test_xyz",
}

local passed, failed = 0, 0
local failures = {}

function test(name, fn)
  local ok, err = pcall(fn)
  if ok then
    passed = passed + 1
    io.write(".")
  else
    failed = failed + 1
    failures[#failures + 1] = string.format("[%s] %s\n  %s", current_file, name,
      tostring(err):gsub("\n", "\n  "))
    io.write("F")
  end
  io.flush()
end

function assert_true(value, message)
  if not value then
    error(message or "expected a true value", 2)
  end
end

function assert_equal(actual, expected, message)
  if actual ~= expected then
    error(string.format("%s: expected %s, got %s", message or "assert_equal",
      tostring(expected), tostring(actual)), 2)
  end
end

local function near(actual, expected, tolerance)
  return type(actual) == "number" and type(expected) == "number" and
    math.abs(actual - expected) <= tolerance
end

function assert_near(actual, expected, tolerance, message)
  tolerance = tolerance or 1e-6
  if not near(actual, expected, tolerance) then
    error(string.format("%s: expected %.12g, got %.12g (tolerance %g)",
      message or "assert_near", expected, actual, tolerance), 2)
  end
end

function assert_error(fn, pattern)
  local ok, err = pcall(fn)
  if ok then
    error("expected an error" .. (pattern and (" matching " .. pattern) or ""), 2)
  end
  if pattern and not tostring(err):find(pattern) then
    error(string.format("error %q does not match %q", tostring(err), pattern), 2)
  end
end

ROOT = root

local filter = arg and arg[1]
for _, name in ipairs(files) do
  if not filter or name:find(filter, 1, true) then
    current_file = name
    dofile(root .. "/tests/" .. name .. ".lua")
  end
end

print()
if failed > 0 then
  print("\nFAILURES\n")
  for _, failure in ipairs(failures) do print(failure) end
end
print(string.format("%d passed, %d failed", passed, failed))
os.exit(failed == 0 and 0 or 1)
