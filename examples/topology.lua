-- Amber topology + coordinates, selections and geometry.
--
--   luajit examples/topology.lua

local source = debug.getinfo(1, "S").source
local root = source:match("^@?(.*)/examples/[^/]+$") or "."
package.path = root .. "/?.lua;" .. root .. "/?/init.lua;" .. package.path

local chem = require("chem")

local system = chem.load_complex(root .. "/tests/fixtures/complex.prmtop",
  root .. "/tests/fixtures/complex.inpcrd")
print("system:", system:summary())
print(string.format("total charge: %.3f e", system:charge()))

for _, atom in ipairs(system.topology.atoms) do
  print(string.format("  %d %-3s %-4s chain %s res %d charge %+.3f",
    atom.index, atom.name, atom.residue_name, atom.chain or "-", atom.resseq,
    atom.charge))
end

print(string.format("N-CA distance: %.3f A", system:distance(1, 2)))
local protein = system:selected("protein")
print("protein atoms:", protein:n_atoms())

local scene = chem.scene.build(system, {
  representations = { { kind = "ball-and-stick" } },
})
print(string.format("scene: %d atoms, %d bonds, radius %.1f A",
  scene.n_atoms, #scene.bonds, scene.radius))
