local chem = require("chem")

local system = chem.load(ROOT .. "/tests/fixtures/water.xyz")

test("XYZ parses atoms and elements", function()
  assert_equal(system:n_atoms(), 3)
  assert_equal(system:n_frames(), 2)
  assert_equal(system.topology:atom(1).symbol, "O")
  assert_equal(system.topology:atom(2).symbol, "H")
  assert_equal(system.topology.title, "water")
end)

test("XYZ geometry", function()
  assert_near(system:distance(1, 2), 0.957, 1e-9)
  local angle = chem.measure.degrees(system:angle(2, 1, 3))
  assert_near(angle, 104.5, 1.0)
end)

test("XYZ frames stay independent", function()
  local x = system:position(2, 1)
  assert_near(x, 1.0, 1e-9)
  assert_near(system:rmsd(system, 2, 1), 1.0, 1e-9)
end)

test("unknown formats and malformed input raise", function()
  assert_error(function() chem.load("molecule.abc") end, "no reader")
  assert_error(function() chem.parse("5\nonly one\nH 0 0 0\n", "xyz") end, "truncated")
  assert_error(function() chem.parse("0\n", "xyz") end, "no atoms")
end)

test("in-memory PDB parsing works", function()
  local text = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
  local parsed = chem.parse(text, "pdb")
  assert_equal(parsed:n_atoms(), 1)
  assert_equal(parsed.topology:atom(1).residue_name, "ALA")
end)

test("XYZ writer round-trips a multi-frame system", function()
  local path = os.tmpname() .. ".xyz"
  local returned = chem.save(path, system, { title = "copied water" })
  assert_equal(returned, path)
  local copy = chem.load(path)
  os.remove(path)
  assert_equal(copy:n_atoms(), system:n_atoms())
  assert_equal(copy:n_frames(), system:n_frames())
  assert_equal(copy.topology.title, "copied water")
  assert_equal(copy.topology:atom(1).symbol, "O")
  assert_equal(copy.topology:atom(2).symbol, "H")
  assert_near(copy:position(2, 1), 1.0, 1e-6)
  assert_near(copy:rmsd(system, 2, 1), 1.0, 1e-6)
end)

test("XYZ preserves per-frame comments", function()
  assert_equal(system.frame_comments[1], "water")
  assert_equal(system.frame_comments[2], "water shifted")
  local custom = chem.system(
    { { name = "O", element = "O" } }, { { 0, 0, 0 } },
    { title = "first comment" })
  custom:add_frame({ { 1, 0, 0 } }, { comment = "second comment" })
  local path = os.tmpname() .. ".xyz"
  chem.save(path, custom)
  local copy = chem.load(path)
  assert_equal(copy.topology.title, "first comment")
  assert_equal(copy.frame_comments[1], "first comment")
  assert_equal(copy.frame_comments[2], "second comment")

  chem.save(path, custom, { title = "override" })
  local overridden = chem.load(path)
  os.remove(path)
  assert_equal(overridden.frame_comments[1], "override")
  assert_equal(overridden.frame_comments[2], "override")

  local subset = copy:subset({ 1 })
  assert_equal(subset.frame_comments[2], "second comment")
  local moved = copy:transformed({
    rotation = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } },
    translation = { 1, 0, 0 },
  })
  assert_equal(moved.frame_comments[1], "first comment")
end)

test("XYZ multi-block helpers handle differing atom counts", function()
  local text = "1\nfirst\nO 0 0 0\n\n2\nsecond\nC 0 0 0\nH 1 0 0\n"
  local systems = chem.io.xyz.parse_all(text)
  assert_equal(#systems, 2)
  assert_equal(systems[1]:n_atoms(), 1)
  assert_equal(systems[2]:n_atoms(), 2)
  assert_equal(systems[1].frame_comments[1], "first")
  assert_equal(systems[2].topology:atom(2).symbol, "H")

  local path = os.tmpname() .. ".xyz"
  local returned = chem.io.xyz.write_molecules(path, {
    { molecule = chem.from_smiles("CCO"), title = "ethanol" },
    chem.from_smiles("c1ccccc1"),
  })
  assert_equal(returned, path)
  local all = chem.io.xyz.read_all(path)
  local molecules = chem.io.xyz.read_molecules(path)
  os.remove(path)
  assert_equal(#all, 2)
  assert_equal(all[1]:n_atoms(), 3)
  assert_equal(all[2]:n_atoms(), 6)
  assert_equal(all[1].frame_comments[1], "ethanol")
  assert_equal(molecules[1].n_atoms, 3)
  assert_equal(molecules[1]:atom(3).symbol, "O")
  assert_equal(molecules[2].n_atoms, 6)

  assert_error(function() chem.io.xyz.parse_all("") end, "no atoms")
  assert_error(function()
    chem.io.xyz.parse("1\nx\nO 0 nope 0\n")
  end, "non%-numeric coordinates")
  assert_error(function()
    chem.io.xyz.write_molecules(path, {})
  end, "non%-empty")
  assert_error(function()
    chem.io.xyz.write_molecules(path, { chem.from_smiles("C"), {} })
  end, "record 2")
end)

test("XYZ molecule helpers round-trip elements and coordinates", function()
  local molecule = chem.from_smiles("CCO")
  local path = os.tmpname() .. ".xyz"
  local returned = chem.io.xyz.write_molecule(path, molecule, nil,
    { title = "ethanol" })
  assert_equal(returned, path)
  local copy = chem.io.xyz.read_molecule(path)
  local system = chem.load(path)
  os.remove(path)
  assert_equal(copy.n_atoms, 3)
  assert_equal(copy.name, "ethanol")
  assert_equal(copy:atom(1).symbol, "C")
  assert_equal(copy:atom(3).symbol, "O")
  assert_equal(system:n_frames(), 1)
  assert_equal(system.topology:atom(1).symbol, "C")
  assert_equal(system.frame_comments[1], "ethanol")

  assert_error(function()
    chem.io.xyz.write_molecule(path, chem.molecule.new())
  end, "no atoms")
  assert_error(function()
    chem.io.xyz.write_molecule(path, molecule, "bad")
  end, "coordinates must be a list")
  assert_error(function()
    chem.io.xyz.write_molecule(path, molecule, {})
  end, "missing atom 1")
end)

test("XYZ writer rejects empty systems and unknown writers", function()
  local path = os.tmpname() .. ".xyz"
  local empty = chem.System.new(chem.Topology.new())
  assert_error(function() chem.save(path, empty) end, "no frames")
  empty:add_frame({})
  assert_error(function() chem.save(path, empty) end, "no atoms")
  assert_error(function() chem.save(path .. ".mol", system) end, "no writer")
end)

test("chem.save accepts an explicit format", function()
  local path = os.tmpname()
  chem.save(path, system, { format = "xyz", title = "no extension" })
  local copy = chem.load(path, { format = "xyz" })
  os.remove(path)
  assert_equal(copy:n_frames(), 2)
  assert_equal(copy.topology.title, "no extension")
end)
