-- Cheminformatics: SMILES, descriptors, fingerprints, substructure, depiction.
--
--   luajit examples/chemistry.lua

local source = debug.getinfo(1, "S").source
local root = source:match("^@?(.*)/examples/[^/]+$") or "."
package.path = root .. "/?.lua;" .. root .. "/?/init.lua;" .. package.path

local chem = require("chem")

local aspirin = chem.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print("aspirin:", aspirin:formula(),
  string.format("%.2f g/mol", aspirin:molecular_weight()))
print("rings:", aspirin:ring_count(), "rotatable:", aspirin:rotatable_bonds())

local d = chem.descriptors.calculate(aspirin)
print(string.format("HBD %d  HBA %d  heavy atoms %d", d.hbd, d.hba, d.heavy_atoms))
print("Lipinski pass:", chem.descriptors.lipinski(aspirin).pass)

print("has carboxylic acid:", chem.match(aspirin, "C(=O)O"))
print("has pyridine:", chem.match(aspirin, "n1ccccc1"))

local benzene = chem.fingerprint.from_smiles("c1ccccc1")
local toluene = chem.fingerprint.from_smiles("Cc1ccccc1")
print(string.format("Tanimoto benzene/toluene: %.2f",
  chem.fingerprint.tanimoto(benzene, toluene)))

local coords = chem.layout.compute(aspirin)
local svg = chem.depict.svg(aspirin, coords, { title = "aspirin" })
os.execute("mkdir -p " .. root .. "/examples/output")
local handle = assert(io.open(root .. "/examples/output/aspirin.svg", "wb"))
handle:write(svg)
handle:close()
chem.io.sdf.write_molecule(root .. "/examples/output/aspirin.sdf", aspirin, coords)
print("wrote examples/output/aspirin.svg and aspirin.sdf")
