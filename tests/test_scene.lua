local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/alanine_traj.pdb")
local default = chem.scene.build(system)

local function serialisable(value, path)
  local kind = type(value)
  if kind == "table" then
    assert_true(getmetatable(value) == nil, path .. " has a metatable")
    for key, child in pairs(value) do
      assert_true(type(key) == "string" or type(key) == "number",
        path .. " has a " .. type(key) .. " key")
      serialisable(child, path .. "." .. tostring(key))
    end
  else
    assert_true(kind == "number" or kind == "string" or kind == "boolean",
      path .. " is a " .. kind)
    if kind == "number" then
      assert_true(value == value, path .. " is NaN")
    end
  end
end

test("scene describes the whole frame", function()
  assert_equal(default.type, "molecule")
  assert_equal(default.version, 1)
  assert_equal(default.n_atoms, 15)
  assert_equal(#default.atoms, 15)
  assert_equal(#default.bonds, 2)
  assert_equal(default.n_frames, 2)
  assert_equal(default.frame, 1)
end)

test("scene atoms carry element data and coordinates", function()
  local first = default.atoms[1]
  assert_equal(first.element, "N")
  assert_equal(first.name, "N")
  assert_equal(first.residue, "ALA")
  assert_equal(first.chain, "A")
  assert_near(first.x, -1.2, 1e-9)
  assert_near(first.radius, 1.55, 1e-9)
  assert_near(first.color[1], 0x30 / 255, 0.01)
end)

test("scene selection filters atoms and bonds", function()
  local protein = chem.scene.build(system, { selection = "protein" })
  assert_equal(protein.n_atoms, 14)
  assert_equal(#protein.bonds, 2)
  local water = chem.scene.build(system, { selection = "water" })
  assert_equal(water.n_atoms, 1)
  assert_equal(#water.bonds, 0)
end)

test("scene representations keep their own selections", function()
  local scene = chem.scene.build(system, {
    representations = {
      { kind = "ball-and-stick", selection = "protein" },
      { kind = "licorice", selection = "hetero" },
      { kind = "spacefill", selection = "name CA" },
    },
  })
  assert_equal(#scene.representations, 3)
  assert_equal(#scene.representations[1].atoms, 14)
  assert_equal(#scene.representations[2].atoms, 1)
  assert_equal(#scene.representations[3].atoms, 3)
  assert_near(scene.representations[2].radius, 0.12, 1e-9)
  assert_near(scene.representations[3].radius, 1.0, 1e-9)
end)

test("scene colouring modes differ", function()
  local by_chain = chem.scene.build(system, { color_by = "chain" })
  assert_true(by_chain.atoms[1].color[1] ~= by_chain.atoms[15].color[1])
  local by_residue = chem.scene.build(system, { color_by = "residue" })
  -- Atoms 1 and 6 are in different residues (ALA and GLY).
  assert_true(by_residue.atoms[1].color[2] ~= by_residue.atoms[6].color[2] or
    by_residue.atoms[1].color[3] ~= by_residue.atoms[6].color[3])
end)

test("scene camera matches the atoms", function()
  local cx, cy, cz = 0, 0, 0
  for _, atom in ipairs(default.atoms) do
    cx, cy, cz = cx + atom.x, cy + atom.y, cz + atom.z
  end
  cx, cy, cz = cx / default.n_atoms, cy / default.n_atoms, cz / default.n_atoms
  assert_near(default.center[1], cx, 1e-9)
  assert_true(default.radius > 0)
  assert_true(default.radius > math.abs(cx))
end)

test("scene carries the unit cell of the frame", function()
  assert_true(default.cell ~= nil)
  assert_near(default.cell.a, 20, 1e-9)
  assert_near(default.cell.gamma, 90, 1e-9)
end)

test("scene is JSON-friendly", function()
  serialisable(default, "scene")
  serialisable(chem.scene.build(system, { color_by = "chain" }), "scene")
  local cell = chem.scene.cell(system)
  assert_true(cell.scene ~= nil)
  serialisable(cell, "cell")
end)

test("scene errors are explicit", function()
  assert_error(function() chem.scene.build(nil) end, "needs a System")
  assert_error(function()
    chem.scene.build(system, { representations = { { kind = "nope" } } })
  end, "unknown representation")
  assert_error(function()
    chem.scene.build(system, { color_by = "element_name" })
  end, "unknown color_by")
end)

test("scene title falls back to the frame comment", function()
  local source = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } },
    { title = "topology title" })
  source:add_frame({ { 1, 0, 0 } }, { comment = "frame comment" })
  assert_equal(chem.scene.build(source).title, "topology title")
  assert_equal(chem.scene.build(source, { frame = 2 }).title, "frame comment")
  assert_equal(chem.scene.build(source, { frame = 2, title = "override" }).title,
    "override")
end)

test("scene selections use the requested frame", function()
  local source = chem.system({
    { name = "C1", element = "C" },
    { name = "C2", element = "C" },
  }, { { 0, 0, 0 }, { 1, 0, 0 } })
  source:add_frame({ { 0, 0, 0 }, { 5, 0, 0 } })
  local first = chem.scene.build(source,
    { selection = "within 2 of (index 1)" })
  assert_equal(first.n_atoms, 2)
  local second = chem.scene.build(source, {
    frame = 2, selection = "within 2 of (index 1)",
  })
  assert_equal(second.n_atoms, 1)
  local represented = chem.scene.build(source, {
    frame = 2,
    representations = {
      { kind = "ball-and-stick", selection = "within 2 of (index 1)" },
    },
  })
  assert_equal(#represented.representations[1].atoms, 1)
  assert_error(function() chem.scene.build(source, "bad") end, "options")
  assert_error(function()
    chem.scene.build(source, { frame = 3 })
  end, "out of range")
  assert_error(function()
    chem.scene.build(source, { representations = "bad" })
  end, "list")
end)

test("scene carries frame time and prefers the frame box", function()
  local source = chem.system(
    { { name = "C1", element = "C" } }, { { 0, 0, 0 } })
  source:add_frame({ { 1, 0, 0 } }, {
    time = 2.5,
    box = { a = 30, b = 31, c = 32, alpha = 90, beta = 90, gamma = 90 },
  })
  source:add_frame({ { 2, 0, 0 } }, {
    time = 5.0,
    box = { a = 40, b = 41, c = 42, alpha = 80, beta = 85, gamma = 90 },
  })
  source.topology.unit_cell = {
    a = 10, b = 10, c = 10, alpha = 90, beta = 90, gamma = 90,
  }
  local first = chem.scene.build(source)
  assert_equal(first.time, nil)
  assert_near(first.cell.a, 10, 1e-9)
  local second = chem.scene.build(source, { frame = 2 })
  assert_near(second.time, 2.5, 1e-9)
  assert_near(second.cell.a, 30, 1e-9)
  assert_near(second.cell.b, 31, 1e-9)
  local third = chem.scene.build(source, { frame = 3 })
  assert_near(third.time, 5.0, 1e-9)
  assert_near(third.cell.a, 40, 1e-9)
  assert_near(third.cell.alpha, 80, 1e-9)
  assert_near(third.cell.beta, 85, 1e-9)
  serialisable(third, "scene")
end)
