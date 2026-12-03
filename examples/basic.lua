-- Minimal lua-chem example.
--
--   luajit examples/basic.lua

local source = debug.getinfo(1, "S").source
local root = source:match("^@?(.*)/examples/[^/]+$") or "."
package.path = root .. "/?.lua;" .. root .. "/?/init.lua;" .. package.path

local chem = require("chem")

local system = chem.load(root .. "/tests/fixtures/alanine.pdb")
print("structure:", system:summary())
print("chains:", table.concat(system.topology:chain_ids(), ","))
print("mass: " .. string.format("%.2f u", system:mass()))

local ca = system:select("name CA and protein")
print("CA atoms:", #ca)
print("CA1-CA2 distance: " .. string.format("%.2f A", system:distance(2, 7)))
print("N-CA-C angle: " .. string.format("%.1f deg",
  chem.measure.degrees(system:angle(1, 2, 3))))

local fit = chem.measure.superpose(system:frame(1), system:frame(1))
print("self-superposition RMSD: " .. string.format("%.3f A", fit.rmsd))
