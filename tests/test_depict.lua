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
