-- lua-chem public surface.
--
--   local chem = require("chem")
--   local system = chem.load("protein.pdb")
--   print(system:summary())
--   local ca = system:select("name CA and protein")
--
-- The package is dependency-free: only LuaJIT and the standard library are
-- required.  Coordinates are plain Lua tables and every index is 1-based.

local Structure = require("chem.structure")
local Element = require("chem.element")
local Selection = require("chem.selection")
local Measure = require("chem.measure")
local PDB = require("chem.io.pdb")
local XYZ = require("chem.io.xyz")
local CIF = require("chem.io.mmcif")
local MOL2 = require("chem.io.mol2")
local SDF = require("chem.io.sdf")
local GRO = require("chem.io.gro")
local DCD = require("chem.io.dcd")
local PRMTOP = require("chem.io.prmtop")
local INPCRD = require("chem.io.inpcrd")
local PSF = require("chem.io.psf")
local TOP = require("chem.io.top")
local NETCDF = require("chem.io.netcdf")
local XTC = require("chem.io.xtc")
local TRR = require("chem.io.trr")
local Molecule = require("chem.molecule")
local SMILES = require("chem.smiles")
local Fingerprint = require("chem.fingerprint")
local Descriptors = require("chem.descriptors")
local SMARTS = require("chem.smarts")
local Substructure = require("chem.substructure")
local Layout = require("chem.layout")
local Depict = require("chem.depict")
local Scene = require("chem.scene")
local SS = require("chem.ss")
local FF = require("chem.ff")
local Surface = require("chem.surface")
local Analysis = require("chem.analysis")

local chem = {
  _NAME = "lua-chem",
  _VERSION = "1.0.0",
}

chem.Topology = Structure.Topology
chem.System = Structure.System
chem.element = Element
chem.selection = Selection
chem.measure = Measure
chem.analysis = Analysis
chem.molecule = Molecule
chem.smiles = SMILES
chem.fingerprint = Fingerprint
chem.descriptors = Descriptors
chem.smarts = SMARTS
chem.substructure = Substructure
chem.layout = Layout
chem.depict = Depict
chem.scene = Scene
chem.ss = SS
chem.ff = FF
chem.surface = Surface
chem.energy = function(system, parameters, opts)
  return FF.energy(system, parameters, opts)
end
chem.energy_series = function(system, parameters, opts)
  return FF.energy_series(system, parameters, opts)
end

function chem.from_smiles(text)
  return SMILES.parse(text)
end

function chem.from_system(system, opts)
  return Molecule.from_system(system, opts)
end

function chem.from_topology(topology, opts)
  return Molecule.from_topology(topology, opts)
end

-- Substructure test with an SMARTS pattern.
function chem.match(molecule, pattern)
  return Substructure.contains(molecule, pattern)
end
chem.io = { pdb = PDB, xyz = XYZ, mmcif = CIF, mol2 = MOL2, sdf = SDF,
  gro = GRO, dcd = DCD, prmtop = PRMTOP, inpcrd = INPCRD, psf = PSF,
  top = TOP, netcdf = NETCDF, xtc = XTC, trr = TRR }

local System = Structure.System

-- Selected atom indices (1-based) for the first frame by default; opts.frame
-- chooses another frame for coordinate-based predicates, with that frame's
-- box passed to `within image`.
function System:select(expr, opts)
  if opts ~= nil and type(opts) ~= "table" then
    error("chem: select options must be a table", 3)
  end
  opts = opts or {}
  local frame_index = opts.frame
  if frame_index == nil then
    frame_index = 1
  elseif type(frame_index) ~= "number" or
         frame_index ~= math.floor(frame_index) or
         frame_index < 1 or frame_index > self:n_frames() then
    error(string.format("chem: select frame %s is out of range",
      tostring(frame_index)), 3)
  end
  local box = self.boxes and self.boxes[frame_index] or self.topology.unit_cell
  return Selection.select(self.topology, expr, self.frames[frame_index], box)
end

-- A new System with only the selected atoms.
function System:selected(expr, opts)
  return self:subset(self:select(expr, opts))
end

-- Coordinates only, as an array of {x, y, z} tables.
function System:coordinates(frame)
  return self:frame(frame)
end

local function point(system, frame, index)
  local x, y, z = system:position(frame, index)
  return { x, y, z }
end

function System:distance(i, j, frame)
  return Measure.distance(point(self, frame, i), point(self, frame, j))
end

function System:angle(i, j, k, frame)
  return Measure.angle(point(self, frame, i), point(self, frame, j),
    point(self, frame, k))
end

function System:dihedral(i, j, k, l, frame)
  return Measure.dihedral(point(self, frame, i), point(self, frame, j),
    point(self, frame, k), point(self, frame, l))
end

-- RMSD against another System without superposition.  frame and other_frame
-- default to 1; use (other, 2, 1) to compare frames of the same trajectory.
function System:rmsd(other, frame, other_frame, indices)
  if other:n_atoms() ~= self:n_atoms() then
    error("chem: rmsd needs systems with the same atom count", 3)
  end
  frame = frame or 1
  other_frame = other_frame or frame
  return Measure.rmsd(self:frame(frame), other:frame(other_frame), indices)
end

-- Superpose this system onto another; returns {rotation, translation, rmsd}.
function System:superpose_to(other, frame, other_frame, indices)
  if other:n_atoms() ~= self:n_atoms() then
    error("chem: superpose_to needs systems with the same atom count", 3)
  end
  frame = frame or 1
  other_frame = other_frame or frame
  return Measure.superpose(self:frame(frame), other:frame(other_frame), indices)
end

function System:centroid(frame, indices)
  return Measure.centroid(self:frame(frame), indices)
end

function System:center_of_mass(frame, indices)
  local masses = {}
  for index, atom in ipairs(self.topology.atoms) do
    masses[index] = atom.mass
  end
  return Measure.center_of_mass(self:frame(frame), masses, indices)
end

function System:radius_of_gyration(frame, indices)
  local masses = {}
  for index, atom in ipairs(self.topology.atoms) do
    masses[index] = atom.mass
  end
  return Measure.radius_of_gyration(self:frame(frame), masses, indices)
end

function System:mass()
  return self.topology:mass()
end

function System:charge()
  return self.topology:charge()
end

function System:summary()
  return self.topology:summary() ..
    string.format(", %d frame%s", self:n_frames(), self:n_frames() == 1 and "" or "s")
end

local readers = {
  pdb = PDB.read,
  ent = PDB.read,
  xyz = XYZ.read,
  cif = CIF.read,
  mmcif = CIF.read,
  mol2 = MOL2.read,
  mol = SDF.read,
  sdf = SDF.read,
  gro = GRO.read,
  dcd = DCD.read,
  inpcrd = INPCRD.read,
  nc = NETCDF.read,
  ncdf = NETCDF.read,
  netcdf = NETCDF.read,
  xtc = XTC.read,
  trr = TRR.read,
}

local function format_of(path)
  local extension = path:match("%.([%a%d]+)$")
  return extension and extension:lower()
end

-- Load a structure or trajectory from disk.  The format is inferred from the
-- extension unless opts.format says otherwise.
function chem.load(path, opts)
  opts = opts or {}
  local format = (opts.format or format_of(path) or ""):lower()
  local reader = readers[format]
  if not reader then
    local supported = {}
    for name in pairs(readers) do supported[#supported + 1] = name end
    table.sort(supported)
    error(string.format("chem.load: no reader for '%s' (supported: %s)",
      tostring(path), table.concat(supported, ", ")), 3)
  end
  return reader(path, opts)
end

-- Read a topology-only format (Amber prmtop, CHARMM PSF, GROMACS top).
function chem.load_topology(path, opts)
  opts = opts or {}
  local extension = (format_of(path) or ""):lower()
  if extension == "prmtop" or extension == "parm7" then
    return PRMTOP.read(path, opts)
  end
  if extension == "psf" then
    return PSF.read(path, opts)
  end
  if extension == "top" or extension == "itp" then
    return TOP.read(path, opts)
  end
  local system = chem.load(path, opts)
  return system.topology
end

-- Load a topology and its coordinates together (prmtop + inpcrd).
function chem.load_complex(topology_path, coordinates_path, opts)
  opts = opts or {}
  local topology = chem.load_topology(topology_path, opts)
  return INPCRD.read(coordinates_path, { topology = topology })
end

-- Write a System to disk: PDB/ENT keep the topology, XYZ keeps coordinates.
function chem.save(path, system, opts)
  opts = opts or {}
  local writers = { pdb = PDB.write, ent = PDB.write, xyz = XYZ.write,
    gro = GRO.write, cif = CIF.write, mmcif = CIF.write, mol2 = MOL2.write,
    sdf = SDF.write, inpcrd = INPCRD.write, psf = PSF.write,
    top = TOP.write, itp = TOP.write }
  local format = (opts.format or format_of(path) or "pdb"):lower()
  local writer = writers[format]
  if not writer then
    local supported = {}
    for name in pairs(writers) do supported[#supported + 1] = name end
    table.sort(supported)
    error(string.format("chem.save: no writer for '%s' (supported: %s)",
      tostring(path), table.concat(supported, ", ")), 3)
  end
  return writer(path, system, opts)
end

function chem.parse(text, format, opts)
  opts = opts or {}
  format = (format or "pdb"):lower()
  local parser = ({ pdb = PDB.parse, ent = PDB.parse, xyz = XYZ.parse,
    cif = CIF.parse, mmcif = CIF.parse, mol2 = MOL2.parse, mol = SDF.parse,
    sdf = SDF.parse, gro = GRO.parse, inpcrd = INPCRD.parse,
    prmtop = PRMTOP.parse, psf = PSF.parse, top = TOP.parse })[format]
  if not parser then
    error("chem.parse: unsupported format '" .. tostring(format) .. "'", 3)
  end
  return parser(text, opts)
end

-- Convenience constructor for tests and small systems.
function chem.system(atoms, coordinates, opts)
  local topology = Structure.Topology.new(opts)
  for _, atom in ipairs(atoms) do topology:add_atom(atom) end
  local system = Structure.System.new(topology)
  if coordinates then system:add_frame(coordinates) end
  return system
end

return chem
