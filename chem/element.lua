-- Periodic table data for lua-chem.
--
-- Masses are IUPAC standard atomic weights in u; for elements without a
-- stable isotope the mass number of the longest-lived isotope is used and
-- the value is approximate.  Covalent radii are Cordero et al. (2008) in
-- Angstrom.  Van der Waals radii are Bondi (1964) where available and
-- Alvarez (2013) otherwise, also in Angstrom.  Colours are the CPK/Jmol
-- palette.  Elements without an entry fall back to DEFAULT.

local DATA = [[
H Hydrogen 1.008
He Helium 4.0026
Li Lithium 6.94
Be Beryllium 9.0122
B Boron 10.81
C Carbon 12.011
N Nitrogen 14.007
O Oxygen 15.999
F Fluorine 18.998
Ne Neon 20.180
Na Sodium 22.990
Mg Magnesium 24.305
Al Aluminium 26.982
Si Silicon 28.085
P Phosphorus 30.974
S Sulfur 32.06
Cl Chlorine 35.45
Ar Argon 39.948
K Potassium 39.098
Ca Calcium 40.078
Sc Scandium 44.956
Ti Titanium 47.867
V Vanadium 50.942
Cr Chromium 51.996
Mn Manganese 54.938
Fe Iron 55.845
Co Cobalt 58.933
Ni Nickel 58.693
Cu Copper 63.546
Zn Zinc 65.38
Ga Gallium 69.723
Ge Germanium 72.630
As Arsenic 74.922
Se Selenium 78.971
Br Bromine 79.904
Kr Krypton 83.798
Rb Rubidium 85.468
Sr Strontium 87.62
Y Yttrium 88.906
Zr Zirconium 91.224
Nb Niobium 92.906
Mo Molybdenum 95.95
Tc Technetium 98
Ru Ruthenium 101.07
Rh Rhodium 102.91
Pd Palladium 106.42
Ag Silver 107.87
Cd Cadmium 112.41
In Indium 114.82
Sn Tin 118.71
Sb Antimony 121.76
Te Tellurium 127.60
I Iodine 126.90
Xe Xenon 131.29
Cs Caesium 132.91
Ba Barium 137.33
La Lanthanum 138.91
Ce Cerium 140.12
Pr Praseodymium 140.91
Nd Neodymium 144.24
Pm Promethium 145
Sm Samarium 150.36
Eu Europium 151.96
Gd Gadolinium 157.25
Tb Terbium 158.93
Dy Dysprosium 162.50
Ho Holmium 164.93
Er Erbium 167.26
Tm Thulium 168.93
Yb Ytterbium 173.05
Lu Lutetium 174.97
Hf Hafnium 178.49
Ta Tantalum 180.95
W Tungsten 183.84
Re Rhenium 186.21
Os Osmium 190.23
Ir Iridium 192.22
Pt Platinum 195.08
Au Gold 196.97
Hg Mercury 200.59
Tl Thallium 204.38
Pb Lead 207.2
Bi Bismuth 208.98
Po Polonium 209
At Astatine 210
Rn Radon 222
Fr Francium 223
Ra Radium 226
Ac Actinium 227
Th Thorium 232.04
Pa Protactinium 231.04
U Uranium 238.03
Np Neptunium 237
Pu Plutonium 244
Am Americium 243
Cm Curium 247
Bk Berkelium 247
Cf Californium 251
Es Einsteinium 252
Fm Fermium 257
Md Mendelevium 258
No Nobelium 259
Lr Lawrencium 266
Rf Rutherfordium 267
Db Dubnium 268
Sg Seaborgium 269
Bh Bohrium 270
Hs Hassium 269
Mt Meitnerium 278
Ds Darmstadtium 281
Rg Roentgenium 282
Cn Copernicium 285
Nh Nihonium 286
Fl Flerovium 289
Mc Moscovium 290
Lv Livermorium 293
Ts Tennessine 294
Og Oganesson 294
]]

-- symbol = { covalent radius, van der Waals radius, colour }
local RADII = {
  H = { 0.31, 1.20, "#ffffff" }, He = { 0.28, 1.40, "#d9ffff" },
  Li = { 1.28, 1.82, "#cc80ff" }, Be = { 0.96, 1.53, "#c2ff00" },
  B  = { 0.84, 1.92, "#ffb5b5" }, C  = { 0.76, 1.70, "#909090" },
  N  = { 0.71, 1.55, "#3050f8" }, O  = { 0.66, 1.52, "#ff0d0d" },
  F  = { 0.57, 1.47, "#90e050" }, Ne = { 0.58, 1.54, "#b3e3f5" },
  Na = { 1.66, 2.27, "#ab5cf2" }, Mg = { 1.41, 1.73, "#8aff00" },
  Al = { 1.21, 1.84, "#bfa6a6" }, Si = { 1.11, 2.10, "#f0c8a0" },
  P  = { 1.07, 1.80, "#ff8000" }, S  = { 1.05, 1.80, "#ffff30" },
  Cl = { 1.02, 1.75, "#1ff01f" }, Ar = { 1.06, 1.88, "#80d1e3" },
  K  = { 2.03, 2.75, "#8f40d4" }, Ca = { 1.76, 2.31, "#3dff00" },
  Sc = { 1.70, 2.15, "#e6e6e6" }, Ti = { 1.60, 2.11, "#bfc2c7" },
  V  = { 1.53, 2.07, "#a6a6ab" }, Cr = { 1.39, 2.06, "#8a99c7" },
  Mn = { 1.39, 2.05, "#9c7ac7" }, Fe = { 1.32, 2.04, "#e06633" },
  Co = { 1.26, 2.00, "#f090a0" }, Ni = { 1.24, 1.97, "#50d050" },
  Cu = { 1.32, 1.96, "#c88033" }, Zn = { 1.22, 2.01, "#7d80b0" },
  Ga = { 1.22, 1.87, "#c28f8f" }, Ge = { 1.20, 2.11, "#668f8f" },
  As = { 1.19, 1.85, "#bd80e3" }, Se = { 1.20, 1.90, "#ffa100" },
  Br = { 1.20, 1.85, "#a62929" }, Kr = { 1.16, 2.02, "#5cb8d1" },
  Rb = { 2.20, 3.03, "#702eb0" }, Sr = { 1.95, 2.49, "#00ff00" },
  Y  = { 1.90, 2.32, "#94ffff" }, Zr = { 1.75, 2.23, "#94e0e0" },
  Nb = { 1.64, 2.18, "#73c2c9" }, Mo = { 1.54, 2.17, "#54b5b5" },
  Tc = { 1.47, 2.16, "#3b9e9e" }, Ru = { 1.46, 2.13, "#248f8f" },
  Rh = { 1.42, 2.10, "#0a7d8c" }, Pd = { 1.39, 2.05, "#006985" },
  Ag = { 1.45, 2.03, "#c0c0c0" }, Cd = { 1.44, 2.18, "#ffd98f" },
  In = { 1.42, 1.93, "#a67573" }, Sn = { 1.39, 2.17, "#668080" },
  Sb = { 1.39, 2.06, "#9e63b5" }, Te = { 1.38, 2.06, "#d47a00" },
  I  = { 1.39, 1.98, "#940094" }, Xe = { 1.40, 2.16, "#429eb0" },
  Cs = { 2.44, 3.43, "#57178f" }, Ba = { 2.15, 2.68, "#00c900" },
  La = { 2.07, 2.40, "#70d4ff" }, Ce = { 2.04, 2.35, "#ffffc7" },
  Gd = { 1.96, 2.33, "#45ffc7" }, Lu = { 1.87, 2.26, "#00ab24" },
  Hf = { 1.75, 2.23, "#4dc2ff" }, Ta = { 1.70, 2.22, "#4da6ff" },
  W  = { 1.62, 2.21, "#2194d6" }, Re = { 1.51, 2.16, "#267dab" },
  Os = { 1.44, 2.16, "#266696" }, Ir = { 1.41, 2.20, "#175487" },
  Pt = { 1.36, 2.13, "#d0d0e0" }, Au = { 1.36, 2.14, "#ffd123" },
  Hg = { 1.32, 2.23, "#b8b8d0" }, Tl = { 1.45, 1.96, "#a6544d" },
  Pb = { 1.46, 2.02, "#575961" }, Bi = { 1.48, 2.07, "#9e4fb5" },
  U  = { 1.96, 2.41, "#008fff" },
}

local DEFAULT = { 1.50, 1.80, "#d3d3d3" }

local Element = {}

Element.list = {}

local function hex_to_rgb(hex)
  return tonumber(hex:sub(2, 3), 16) / 255,
         tonumber(hex:sub(4, 5), 16) / 255,
         tonumber(hex:sub(6, 7), 16) / 255
end

for symbol, name, mass in DATA:gmatch("(%a%a?)%s+(%a+)%s+([%d%.]+)") do
  local radii = RADII[symbol] or DEFAULT
  local r, g, b = hex_to_rgb(radii[3])
  local entry = {
    symbol = symbol,
    name = name,
    number = #Element.list + 1,
    mass = tonumber(mass),
    covalent_radius = radii[1],
    vdw_radius = radii[2],
    color = { r, g, b },
    color_hex = radii[3],
  }
  Element.list[entry.number] = entry
  Element[symbol] = entry
end

function Element.get(key)
  if type(key) == "number" then
    return Element.list[key]
  end
  if type(key) ~= "string" then
    return nil
  end
  if Element[key] then
    return Element[key]
  end
  local upper = key:sub(1, 1):upper() .. key:sub(2):lower()
  return Element[upper]
end

-- Resolve an element from a PDB atom name: columns 77-78 when present,
-- otherwise the leading letters of the name ("CA" is carbon in a protein,
-- "CA" is calcium only when the element field says so).
function Element.from_atom_name(name, element_field, raw_field)
  if element_field and element_field ~= "" then
    element_field = element_field:gsub("%s", "")
    if element_field ~= "" then
      local direct = Element.get(element_field)
      if direct then
        return direct
      end
    end
  end
  if not name then
    return nil
  end
  local stripped = name:gsub("^%d+", ""):gsub("%s", "")
  -- PDB alignment rule: a name field that starts with a space is a one-letter
  -- element right-justified (" CA " is carbon); a name that starts in the
  -- first column may be a two-letter element ("FE  " is iron, "CA  " calcium).
  if raw_field and raw_field ~= "" then
    if raw_field:sub(1, 1) ~= " " then
      local two = raw_field:sub(1, 2):gsub("%s", "")
      if #two == 2 then
        local capitalized = two:sub(1, 1):upper() .. two:sub(2):lower()
        local element = Element.get(capitalized)
        if element then
          return element
        end
      end
    end
    return Element.get(stripped:sub(1, 1))
  end
  local two = stripped:sub(1, 2)
  if two:match("^%u%l$") and Element.get(two) then
    return Element.get(two)
  end
  return Element.get(stripped:sub(1, 1))
end

function Element.count()
  return #Element.list
end

-- Element from a molecular-dynamics atom name (GRO/PSF), where the format has
-- no element column.  Protein atom names win over two-letter symbols, ion
-- residues name their element, and water keeps O/H.
local MD_PROTEIN_NAMES = {
  N = true, CA = true, C = true, O = true, CB = true, CG = true, CD = true,
  CE = true, CZ = true, CH = true, ND = true, NE = true, NH = true, NZ = true,
  OD = true, OE = true, OG = true, OH = true, SD = true, SG = true,
  OXT = true, OT1 = true, OT2 = true, H = true, HA = true, HB = true,
}

function Element.from_md_name(name, resname)
  if not name or name == "" then return nil end
  local stripped = name:gsub("%d", "")
  if stripped == "" then return nil end
  if stripped == "OW" or stripped:match("^HW") or stripped:match("^OW") then
    return Element.get(stripped:sub(1, 1))
  end
  local upper = stripped:upper()
  -- An ion residue names its element; check this before protein names so
  -- calcium in a "CA" residue is not mistaken for an alpha carbon.
  if #upper <= 2 and upper == tostring(resname or ""):upper() then
    local element = Element.get(upper:sub(1, 1) .. upper:sub(2, 2):lower())
    if element then return element end
  end
  if MD_PROTEIN_NAMES[stripped] then
    return Element.get(stripped:sub(1, 1))
  end
  if #stripped == 2 and stripped:match("^%u%u$") then
    local element = Element.get(stripped:sub(1, 1) .. stripped:sub(2, 2):lower())
    if element and element.number > 2 then return element end
  end
  return Element.get(stripped:sub(1, 1))
end

return Element
