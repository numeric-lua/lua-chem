local chem = require("chem")

local function svg(smiles, opts)
  local molecule = chem.from_smiles(smiles)
  return chem.depict.svg(molecule, chem.layout.compute(molecule), opts)
end

test("depiction produces a standalone SVG", function()
  local drawing = svg("CCO", { title = "ethanol" })
  assert_true(drawing:sub(1, 4) == "<svg")
  assert_true(drawing:sub(-7) == "</svg>\n")
  assert_true(drawing:find("ethanol", 1, true) ~= nil)
  assert_equal(select(2, drawing:gsub("<line", "")), 2)
  assert_true(drawing:find(">O</text>", 1, true) ~= nil)
end)

test("aromatic bonds get an inner dashed line", function()
  local drawing = svg("c1ccccc1")
  assert_equal(select(2, drawing:gsub("stroke%-dasharray", "")), 6)
  assert_equal(select(2, drawing:gsub("<line", "")), 12)
end)

test("charges are drawn and titles are escaped", function()
  local drawing = svg("[NH4+]", { title = "<bad & title>" })
  assert_true(drawing:find("+</text>", 1, true) ~= nil)
  assert_true(drawing:find("&lt;bad &amp; title&gt;", 1, true) ~= nil)
  assert_true(drawing:find("<bad", 1, true) == nil)
end)

test("depiction is deterministic", function()
  assert_equal(svg("CC(=O)Oc1ccccc1C(=O)O"), svg("CC(=O)Oc1ccccc1C(=O)O"))
end)

test("depict.write creates the file", function()
  local path = os.tmpname() .. ".svg"
  local molecule = chem.from_smiles("CCO")
  chem.depict.write(path, molecule, chem.layout.compute(molecule))
  local handle = io.open(path, "rb")
  local text = handle:read("*a")
  handle:close()
  os.remove(path)
  assert_true(text:find("<svg", 1, true) == 1)
end)

test("depiction can hide hydrogens and label carbons", function()
  local molecule = chem.from_smiles("CCO"):add_hydrogens()
  local coords = chem.layout.compute(molecule)
  local full = chem.depict.svg(molecule, coords)
  assert_true(full:find(">H</text>", 1, true) ~= nil)
  assert_true(full:find(">C</text>", 1, true) == nil)
  local hidden = chem.depict.svg(molecule, coords,
    { show_hydrogens = false })
  assert_true(hidden:find(">H</text>", 1, true) == nil)
  assert_equal(select(2, hidden:gsub("<line", "")), 2)

  local labelled = svg("CCO", { show_carbons = true })
  assert_equal(select(2, labelled:gsub(">C</text>", "")), 2)
  assert_true(labelled:find(">O</text>", 1, true) ~= nil)
  local both = chem.depict.svg(molecule, coords,
    { show_hydrogens = false, show_carbons = true })
  assert_equal(select(2, both:gsub(">C</text>", "")), 2)
  assert_true(both:find(">H</text>", 1, true) == nil)
end)
