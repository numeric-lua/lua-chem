-- Molecular structure model: Topology (atoms/bonds/residues) + System
-- (topology plus one or more coordinate frames).
--
-- Everything is 1-based: atom indices, residue indices, frame indices.
-- Coordinates are plain {x, y, z} tables in Angstrom.

local Element = require("chem.element")
local Measure = require("chem.measure")

local Topology = {}
Topology.__index = Topology

local System = {}
System.__index = System

local function key_for(chain, resseq, insertion)
  return tostring(chain or "") .. "|" .. tostring(resseq or 0) .. "|" ..
    tostring(insertion or "")
end

local function copy_properties(properties)
  if not properties then return nil end
  local copy = {}
  for key, value in pairs(properties) do copy[key] = value end
  return copy
end

local function copy_list(values)
  if not values then return nil end
  local copy = {}
  for index, value in ipairs(values) do copy[index] = value end
  return copy
end

function Topology.new(opts)
  opts = opts or {}
  return setmetatable({
    atoms = {},
    bonds = {},
    residues = {},
    residue_map = {},
    n_atoms = 0,
    title = opts.title,
    header = opts.header,
    remarks = copy_list(opts.remarks),
    unit_cell = opts.unit_cell,
    source = opts.source,
    format = opts.format,
    properties = copy_properties(opts.properties),
  }, Topology)
end

-- opts: name, element (string or Element entry), residue_name, chain,
-- resseq, insertion, mass, charge, segid, type, hetero, altloc, occupancy,
-- bfactor, residue_name.
function Topology:add_atom(opts)
  local element = opts.element
  if type(element) == "string" then
    element = Element.get(element)
  end
  if not element then
    element = Element.from_atom_name(opts.name)
  end
  local mass = opts.mass
  if mass == nil and element then
    mass = element.mass
  end

  local chain = opts.chain and opts.chain:gsub("%s+$", "") or ""
  if chain == "" then chain = nil end
  local resseq = opts.resseq
  local insertion = opts.insertion
  if insertion == "" or insertion == " " then insertion = nil end

  local residue = self.residue_map[key_for(chain, resseq, insertion)]
  if not residue or residue.name ~= (opts.residue_name or "") then
    residue = {
      index = #self.residues + 1,
      name = opts.residue_name or "UNK",
      chain = chain,
      resseq = resseq or (#self.residues + 1),
      insertion = insertion,
      hetero = opts.hetero or false,
      atoms = {},
    }
    self.residues[#self.residues + 1] = residue
    self.residue_map[key_for(chain, resseq, insertion)] = residue
  end

  self.n_atoms = self.n_atoms + 1
  local atom = {
    index = self.n_atoms,
    name = opts.name or "?",
    element = element,
    symbol = element and element.symbol or "X",
    mass = mass or 0,
    charge = opts.charge or 0,
    residue_name = residue.name,
    residue_index = residue.index,
    chain = chain,
    resseq = residue.resseq,
    insertion = insertion,
    segid = opts.segid,
    type = opts.type,
    hetero = opts.hetero or false,
    altloc = opts.altloc,
    occupancy = opts.occupancy,
    bfactor = opts.bfactor,
  }
  self.atoms[atom.index] = atom
  residue.atoms[#residue.atoms + 1] = atom.index
  return atom
end

function Topology:add_bond(i, j, order)
  if not self.atoms[i] or not self.atoms[j] then
    error(string.format("chem: bond (%d, %d) refers to a missing atom", i, j), 3)
  end
  if i == j then
    return nil
  end
  self.bonds[#self.bonds + 1] = { i = i, j = j, order = order or 1 }
  return self.bonds[#self.bonds]
end

local function check_atom(topology, index)
  if not topology.atoms[index] then
    error(string.format("chem.topology: atom %s is out of range",
      tostring(index)), 3)
  end
end

-- First bond between i and j (either orientation), or nil when disconnected.
function Topology:bond(i, j)
  check_atom(self, i)
  check_atom(self, j)
  if i == j then return nil end
  for _, bond in ipairs(self.bonds) do
    if (bond.i == i and bond.j == j) or (bond.i == j and bond.j == i) then
      return bond
    end
  end
  return nil
end

function Topology:is_bonded(i, j)
  return self:bond(i, j) ~= nil
end

-- Bond records incident to an atom, in topology.bonds order.
function Topology:bonds_of(atom_index)
  check_atom(self, atom_index)
  local result = {}
  for _, bond in ipairs(self.bonds) do
    if bond.i == atom_index or bond.j == atom_index then
      result[#result + 1] = bond
    end
  end
  return result
end

-- Unique bonded atom indices for an atom, sorted ascending.
function Topology:neighbors(atom_index)
  check_atom(self, atom_index)
  local seen, result = {}, {}
  for _, bond in ipairs(self.bonds) do
    local other
    if bond.i == atom_index then
      other = bond.j
    elseif bond.j == atom_index then
      other = bond.i
    end
    if other and not seen[other] then
      seen[other] = true
      result[#result + 1] = other
    end
  end
  table.sort(result)
  return result
end

function Topology:atom(index)
  return self.atoms[index]
end

function Topology:atom_by_name(name, residue_index)
  for _, atom in ipairs(self.atoms) do
    if atom.name == name and (not residue_index or atom.residue_index == residue_index) then
      return atom
    end
  end
  return nil
end

function Topology:residue(index)
  return self.residues[index]
end

local function check_residue(topology, index)
  if not topology.residues[index] then
    error(string.format("chem.topology: residue %s is out of range",
      tostring(index)), 3)
  end
end

-- Residue record containing a validated atom index.
function Topology:residue_of(atom_index)
  check_atom(self, atom_index)
  return self.residues[self.atoms[atom_index].residue_index]
end

-- Copy of a residue's 1-based atom indices.
function Topology:residue_atoms(residue_index)
  check_residue(self, residue_index)
  local result = {}
  for position, atom_index in ipairs(self.residues[residue_index].atoms) do
    result[position] = atom_index
  end
  return result
end

-- Residue lookup by chain identifier, sequence number and insertion code.
function Topology:residue_by_id(chain, resseq, insertion)
  return self.residue_map[key_for(chain, resseq, insertion)]
end

function Topology:chain_ids()
  local seen, order = {}, {}
  for _, residue in ipairs(self.residues) do
    local id = residue.chain or ""
    if not seen[id] then
      seen[id] = true
      order[#order + 1] = id
    end
  end
  return order
end

function Topology:chains()
  local result, index = {}, {}
  for _, residue in ipairs(self.residues) do
    local id = residue.chain or ""
    local chain = index[id]
    if not chain then
      chain = { id = id, residues = {}, n_atoms = 0 }
      index[id] = chain
      result[#result + 1] = chain
    end
    chain.residues[#chain.residues + 1] = residue
    chain.n_atoms = chain.n_atoms + #residue.atoms
  end
  return result
end

function Topology:mass()
  local total = 0
  for _, atom in ipairs(self.atoms) do
    total = total + atom.mass
  end
  return total
end

function Topology:charge()
  local total = 0
  for _, atom in ipairs(self.atoms) do
    total = total + (atom.charge or 0)
  end
  return total
end

-- Copy with only the given atoms (1-based).  Residues are rebuilt from the
-- kept atoms and bonds are kept only when both ends survive.
function Topology:subset(indices)
  local copy = Topology.new({ title = self.title, header = self.header,
    remarks = self.remarks, unit_cell = self.unit_cell,
    source = self.source, format = self.format,
    properties = self.properties })
  local map = {}
  for _, old in ipairs(indices) do
    local atom = self.atoms[old]
    if not atom then
      error(string.format("chem: subset index %s is out of range", tostring(old)), 3)
    end
    local added = copy:add_atom({
      name = atom.name,
      element = atom.element,
      residue_name = atom.residue_name,
      chain = atom.chain,
      resseq = atom.resseq,
      insertion = atom.insertion,
      mass = atom.mass,
      charge = atom.charge,
      segid = atom.segid,
      type = atom.type,
      hetero = atom.hetero,
      altloc = atom.altloc,
    })
    map[old] = added.index
  end
  for _, bond in ipairs(self.bonds) do
    local i, j = map[bond.i], map[bond.j]
    if i and j then
      local added = copy:add_bond(i, j, bond.order)
      if added and bond.conn_type then added.conn_type = bond.conn_type end
    end
  end
  return copy
end

function Topology:summary()
  local elements = {}
  for _, atom in ipairs(self.atoms) do
    elements[atom.symbol] = (elements[atom.symbol] or 0) + 1
  end
  local symbols = {}
  for symbol in pairs(elements) do symbols[#symbols + 1] = symbol end
  table.sort(symbols)
  local parts = {}
  for _, symbol in ipairs(symbols) do
    parts[#parts + 1] = symbol .. elements[symbol]
  end
  return string.format("%d atoms, %d residues, %d chains, %d bonds [%s]",
    self.n_atoms, #self.residues, #self:chains(), #self.bonds,
    table.concat(parts, " "))
end

function Topology:clone()
  return self:subset((function()
    local indices = {}
    for i = 1, self.n_atoms do indices[i] = i end
    return indices
  end)())
end

-- ---------------------------------------------------------------------------
-- System: topology + frames
-- ---------------------------------------------------------------------------

function System.new(topology)
  assert(getmetatable(topology) == Topology, "chem: System.new expects a Topology")
  return setmetatable({
    topology = topology,
    frames = {},
    times = {},
    boxes = {},
    frame_comments = {},
  }, System)
end

-- coordinates: either a flat table {x1,y1,z1,x2,y2,z2,...} or an array of
-- {x,y,z} tables.  Returns the frame index.
function System:add_frame(coordinates, opts)
  opts = opts or {}
  local n = self.topology.n_atoms
  local frame = {}
  if #coordinates == n * 3 and type(coordinates[1]) == "number" then
    for i = 1, n do
      frame[i] = { coordinates[3 * i - 2], coordinates[3 * i - 1], coordinates[3 * i] }
    end
  else
    if #coordinates ~= n then
      error(string.format("chem: frame has %d coordinates for %d atoms",
        #coordinates, n), 3)
    end
    for i = 1, n do
      local p = coordinates[i]
      frame[i] = { p[1], p[2], p[3] }
    end
  end
  self.frames[#self.frames + 1] = frame
  self.times[#self.frames] = opts.time
  self.boxes[#self.frames] = opts.box
  self.frame_comments[#self.frames] = opts.comment
  return #self.frames
end

function System:n_frames()
  return #self.frames
end

function System:n_atoms()
  return self.topology.n_atoms
end

function System:xyz(frame)
  frame = frame or 1
  local data = self.frames[frame]
  if not data then
    error(string.format("chem: frame %s is out of range", tostring(frame)), 3)
  end
  local flat = {}
  for i = 1, #data do
    local p = data[i]
    flat[3 * i - 2], flat[3 * i - 1], flat[3 * i] = p[1], p[2], p[3]
  end
  return flat
end

function System:position(frame, atom)
  frame = frame or 1
  local data = self.frames[frame]
  if not data then
    error(string.format("chem: frame %s is out of range", tostring(frame)), 3)
  end
  local p = data[atom]
  if not p then
    error(string.format("chem: atom %s is out of range", tostring(atom)), 3)
  end
  return p[1], p[2], p[3]
end

function System:frame(index)
  index = index or 1
  local data = self.frames[index]
  if not data then
    error(string.format("chem: frame %s is out of range", tostring(index)), 3)
  end
  return data
end

function System:subset(indices)
  local system = System.new(self.topology:subset(indices))
  for f = 1, #self.frames do
    local frame = {}
    for new, old in ipairs(indices) do
      frame[new] = self.frames[f][old]
    end
    system:add_frame(frame, { time = self.times[f], box = self.boxes[f],
      comment = self.frame_comments and self.frame_comments[f] })
  end
  return system
end

local function validate_fit(fit)
  local message = "chem: transformed needs a fit with a 3x3 rotation and 3-value translation"
  if type(fit) ~= "table" or type(fit.rotation) ~= "table" or
     type(fit.translation) ~= "table" or #fit.rotation ~= 3 or
     #fit.translation ~= 3 then
    error(message, 3)
  end
  for row = 1, 3 do
    if type(fit.rotation[row]) ~= "table" or #fit.rotation[row] ~= 3 then
      error(message, 3)
    end
    for column = 1, 3 do
      if type(fit.rotation[row][column]) ~= "number" then
        error(message, 3)
      end
    end
  end
  for axis = 1, 3 do
    if type(fit.translation[axis]) ~= "number" then error(message, 3) end
  end
end

-- New System with a cloned topology and every frame transformed by a fit
-- returned from Measure.superpose/System:superpose_to; times and boxes stay
-- attached to their frames.  The original System is not modified.
function System:transformed(fit)
  validate_fit(fit)
  local system = System.new(self.topology:clone())
  for frame_index = 1, #self.frames do
    local moved = Measure.transform(self.frames[frame_index], fit)
    system:add_frame(moved, { time = self.times[frame_index],
      box = self.boxes[frame_index],
      comment = self.frame_comments and self.frame_comments[frame_index] })
  end
  return system
end

function System:summary()
  return self.topology:summary() ..
    string.format(", %d frame%s", #self.frames, #self.frames == 1 and "" or "s")
end

return {
  Topology = Topology,
  System = System,
}
