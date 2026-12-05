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
