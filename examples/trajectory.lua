-- Trajectory analysis: RMSD, RMSF, contacts and SASA.
--
--   luajit examples/trajectory.lua

local source = debug.getinfo(1, "S").source
local root = source:match("^@?(.*)/examples/[^/]+$") or "."
package.path = root .. "/?.lua;" .. root .. "/?/init.lua;" .. package.path

local chem = require("chem")

local system = chem.load(root .. "/tests/fixtures/alanine_traj.pdb")
print("system:", system:summary())

print(string.format("RMSD frame 2 vs 1: %.3f A", system:rmsd(system, 2, 1)))

local fit = system:superpose_to(system, 2, 1)
print(string.format("superposed RMSD:   %.3f A", fit.rmsd))

local rmsf = chem.analysis.rmsf(system)
print(string.format("aligned RMSF mean: %.3f A", rmsf.mean))

local contacts = chem.analysis.contact_pairs(system, 4.0,
  { selection1 = "name CA", selection2 = "name CA" })
print("CA contacts under 4 A:", #contacts)
for _, pair in ipairs(contacts) do
  print(string.format("  %d-%d  min %.2f A", pair.i, pair.j, pair.min))
end

local areas = chem.analysis.sasa(system)
print(string.format("SASA total: %.1f A^2", areas.total))
