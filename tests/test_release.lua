local chem = require("chem")

local function read(path)
  local handle, open_error = io.open(ROOT .. "/" .. path, "rb")
  assert_true(handle ~= nil, "cannot read " .. path .. ": " .. tostring(open_error))
  local data = handle:read("*a")
  handle:close()
  return data
end

local function exists(path)
  local handle = io.open(ROOT .. "/" .. path, "rb")
  if handle then handle:close() end
  return handle ~= nil
end

local modules = {
  "chem/init.lua",
  "chem/element.lua",
  "chem/ff.lua",
  "chem/structure.lua",
  "chem/selection.lua",
  "chem/measure.lua",
  "chem/analysis.lua",
  "chem/molecule.lua",
  "chem/smiles.lua",
  "chem/fingerprint.lua",
  "chem/descriptors.lua",
  "chem/smarts.lua",
  "chem/substructure.lua",
  "chem/layout.lua",
  "chem/depict.lua",
  "chem/scene.lua",
  "chem/ss.lua",
  "chem/surface.lua",
  "chem/io/pdb.lua",
  "chem/io/xyz.lua",
  "chem/io/mmcif.lua",
  "chem/io/mol2.lua",
  "chem/io/sdf.lua",
  "chem/io/gro.lua",
  "chem/io/dcd.lua",
  "chem/io/prmtop.lua",
  "chem/io/inpcrd.lua",
  "chem/io/psf.lua",
  "chem/io/top.lua",
  "chem/io/binary.lua",
  "chem/io/netcdf.lua",
  "chem/io/xtc.lua",
  "chem/io/trr.lua",
}

test("VERSION matches the rockspec filename and tag", function()
  local version = chem._VERSION
  local rockspec = read("lua-chem-" .. version .. "-1.rockspec")
  assert_true(rockspec:find('version = "' .. version .. '-1"', 1, true) ~= nil,
    "rockspec version does not match chem._VERSION")
  assert_true(rockspec:find('tag = "v' .. version .. '"', 1, true) ~= nil,
    "rockspec tag does not match chem._VERSION")
end)

test("the rockspec packages every module", function()
  local rockspec = read("lua-chem-" .. chem._VERSION .. "-1.rockspec")
  for _, path in ipairs(modules) do
    assert_true(exists(path), "missing module " .. path)
    assert_true(rockspec:find('"' .. path .. '"', 1, true) ~= nil,
      "rockspec does not package " .. path)
  end
end)

test("changelog and docs name the release", function()
  local changelog = read("CHANGELOG.md")
  assert_true(changelog:find("## [" .. chem._VERSION .. "] —", 1, true) ~= nil,
    "CHANGELOG has no section for " .. chem._VERSION)
  local api = read("docs/api.md")
  assert_true(api:find("Version `" .. chem._VERSION .. "`", 1, true) ~= nil,
    "docs/api.md does not name " .. chem._VERSION)
  local readme = read("README.md")
  assert_true(readme:find("`" .. chem._VERSION .. "`", 1, true) ~= nil,
    "README.md does not name " .. chem._VERSION)
end)

test("the release workflow targets this repository", function()
  local workflow = read(".github/workflows/release.yml")
  assert_true(workflow:find("package: lua-chem", 1, true) ~= nil)
  assert_true(workflow:find('rockspec: "lua-chem-*.rockspec"', 1, true) ~= nil)
  assert_true(workflow:find('version_file: "chem/init.lua"', 1, true) ~= nil)
end)
