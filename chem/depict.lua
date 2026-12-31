-- Minimal 2-D depiction: molecule + coordinates -> standalone SVG.
--
-- Bonds are lines (double bonds get a parallel offset line, aromatic bonds a
-- dashed inner line), heteroatoms are labelled with their element colour and
-- charge, and carbon vertices stay unlabelled unless opts.show_carbons is
-- true.  opts.show_hydrogens = false omits H atoms and their bonds.  The SVG
-- is self-contained: no scripts, no external references.

local Depict = {}

local function hex(color)
  local function channel(value)
    local scaled = math.floor((value or 0.5) * 255 + 0.5)
    if scaled < 0 then scaled = 0 elseif scaled > 255 then scaled = 255 end
    return string.format("%02x", scaled)
  end
  return "#" .. channel(color[1]) .. channel(color[2]) .. channel(color[3])
end

local function escape(text)
  return (tostring(text):gsub("&", "&amp;"):gsub("<", "&lt;"):gsub(">", "&gt;")
    :gsub('"', "&quot;"):gsub("'", "&#39;"))
end

local function charge_label(charge)
  if charge == 0 then return "" end
  local magnitude = math.abs(charge)
  local sign = charge > 0 and "+" or "-"
  if magnitude == 1 then return sign end
  return tostring(magnitude) .. sign
end

function Depict.svg(molecule, coords, opts)
  if type(molecule) ~= "table" or not molecule.atoms then
    error("chem.depict: svg needs a Molecule", 3)
  end
  local n_atoms = molecule.n_atoms or #molecule.atoms
  if n_atoms == 0 then
    error("chem.depict: molecule has no atoms", 3)
  end
  if type(coords) ~= "table" then
    error("chem.depict: coordinates must be a list", 3)
  end
  if opts ~= nil and type(opts) ~= "table" then
    error("chem.depict: options must be a table", 3)
  end
  opts = opts or {}
  local scale = opts.scale or 40
  if type(scale) ~= "number" or scale ~= scale or scale <= 0 then
    error("chem.depict: scale must be positive", 3)
  end
  local margin = opts.margin or 40
  if type(margin) ~= "number" or margin ~= margin or margin < 0 then
    error("chem.depict: margin must be non-negative", 3)
  end
  local title = opts.title
  local show_hydrogens = opts.show_hydrogens ~= false
  local show_carbons = opts.show_carbons == true
  local labels = opts.labels
  if labels ~= nil then
    if type(labels) ~= "table" then
      error("chem.depict: labels must be a table", 3)
    end
    for index in pairs(labels) do
      if type(index) ~= "number" or index ~= math.floor(index) or
         index < 1 or index > n_atoms then
        error(string.format("chem.depict: label index %s is out of range",
          tostring(index)), 3)
      end
    end
  end
  for index = 1, n_atoms do
    local point = coords[index]
    if type(point) ~= "table" or type(point[1]) ~= "number" or
       type(point[2]) ~= "number" then
      error(string.format("chem.depict: coordinates are missing atom %d",
        index), 3)
    end
  end
  local function visible(index)
    if show_hydrogens then return true end
    return molecule:atom(index).symbol ~= "H"
  end

  local minx, miny = math.huge, math.huge
  local maxx, maxy = -math.huge, -math.huge
  for index = 1, n_atoms do
    if visible(index) then
      local point = coords[index]
      minx = math.min(minx, point[1]); maxx = math.max(maxx, point[1])
      miny = math.min(miny, point[2]); maxy = math.max(maxy, point[2])
    end
  end
  if minx == math.huge then
    minx, miny, maxx, maxy = 0, 0, 0, 0
  end

  local top = title and 24 or 0
  local width = math.ceil((maxx - minx) * scale + 2 * margin)
  local height = math.ceil((maxy - miny) * scale + 2 * margin + top)
  local function project(point)
    return margin + (point[1] - minx) * scale,
      height - margin - (point[2] - miny) * scale
  end

  local out = {}
  local function add(line) out[#out + 1] = line end

  add(string.format(
    '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">',
    width, height, width, height))
  add('<rect width="100%" height="100%" fill="#ffffff"/>')
  if title then
    add(string.format(
      '<text x="%d" y="18" font-family="sans-serif" font-size="14" fill="#333">%s</text>',
      margin, escape(title)))
  end

  -- Bonds first so atom labels sit on top.
  for _, bond in ipairs(molecule.bonds) do
    if visible(bond.i) and visible(bond.j) then
      local x1, y1 = project(coords[bond.i])
      local x2, y2 = project(coords[bond.j])
      local dx, dy = x2 - x1, y2 - y1
      local length = math.sqrt(dx * dx + dy * dy)
      if length > 0 then
        local nx, ny = -dy / length, dx / length
        add(string.format(
          '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#222" stroke-width="2" stroke-linecap="round"/>',
          x1, y1, x2, y2))
        local offset = 3.2
        if bond.aromatic then
          add(string.format(
            '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#222" stroke-width="1.4" stroke-dasharray="4 4"/>',
            x1 + nx * offset, y1 + ny * offset, x2 + nx * offset, y2 + ny * offset))
        elseif bond.order and bond.order >= 2 then
          add(string.format(
            '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#222" stroke-width="2" stroke-linecap="round"/>',
            x1 + nx * offset, y1 + ny * offset, x2 + nx * offset, y2 + ny * offset))
        end
      end
    end
  end

  for index = 1, n_atoms do
    if visible(index) then
      local atom = molecule:atom(index)
      local charge = atom.charge or 0
      local custom = labels and labels[index]
      if custom ~= nil or atom.symbol ~= "C" or charge ~= 0 or show_carbons then
        local x, y = project(coords[index])
        local color = atom.element and atom.element.color or { 0.2, 0.2, 0.2 }
        add(string.format(
          '<circle cx="%.2f" cy="%.2f" r="%.2f" fill="#ffffff" fill-opacity="0.9"/>',
          x, y, scale * 0.34))
        local text
        if custom ~= nil then
          text = escape(custom)
        else
          text = atom.symbol .. charge_label(charge)
        end
        add(string.format(
          '<text x="%.2f" y="%.2f" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="%.1f" fill="%s">%s</text>',
          x, y, scale * 0.46, hex(color), text))
      end
    end
  end

  add("</svg>")
  return table.concat(out, "\n") .. "\n"
end

function Depict.write(path, molecule, coords, opts)
  if not coords then
    coords = require("chem.layout").compute(molecule)
  end
  local handle, open_error = io.open(path, "wb")
  if not handle then
    error("chem.depict: cannot write " .. path .. ": " .. tostring(open_error), 3)
  end
  handle:write(Depict.svg(molecule, coords, opts))
  handle:close()
  return path
end

return Depict
