-- Geometry and superposition primitives.
--
-- Coordinates are {x, y, z} tables in Angstrom.  Angles are returned in
-- radians; the dihedral follows the IUPAC sign convention (positive when the
-- fourth point is clockwise looking from the second to the third).

local Measure = {}

local sqrt, atan2, abs = math.sqrt, math.atan2, math.abs
local DEG = 180 / math.pi

local function sub(a, b)
  return { a[1] - b[1], a[2] - b[2], a[3] - b[3] }
end

local function cross(a, b)
  return {
    a[2] * b[3] - a[3] * b[2],
    a[3] * b[1] - a[1] * b[3],
    a[1] * b[2] - a[2] * b[1],
  }
end

local function dot(a, b)
  return a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
end

local function norm(a)
  return sqrt(dot(a, a))
end

local function scale(a, s)
  return { a[1] * s, a[2] * s, a[3] * s }
end

local function normalize(a)
  local length = norm(a)
  if length == 0 then
    return { 0, 0, 0 }
  end
  return scale(a, 1 / length)
end

function Measure.distance(a, b)
  local dx, dy, dz = a[1] - b[1], a[2] - b[2], a[3] - b[3]
  return sqrt(dx * dx + dy * dy + dz * dz)
end

-- Angle a-b-c at b, in radians.
function Measure.angle(a, b, c)
  local u, v = sub(a, b), sub(c, b)
  local denominator = norm(u) * norm(v)
  if denominator == 0 then
    return 0
  end
  local cosine = dot(u, v) / denominator
  if cosine > 1 then cosine = 1 elseif cosine < -1 then cosine = -1 end
  return math.acos(cosine)
end

-- Dihedral a-b-c-d in radians, IUPAC sign.
function Measure.dihedral(a, b, c, d)
  local b1, b2, b3 = sub(b, a), sub(c, b), sub(d, c)
  local n1, n2 = cross(b1, b2), cross(b2, b3)
  local m1 = cross(n1, normalize(b2))
  local x, y = dot(n1, n2), dot(m1, n2)
  return atan2(y, x)
end

function Measure.centroid(points, indices)
  local cx, cy, cz, count = 0, 0, 0, 0
  if indices then
    for _, index in ipairs(indices) do
      local p = points[index]
      cx, cy, cz, count = cx + p[1], cy + p[2], cz + p[3], count + 1
    end
  else
    for _, p in ipairs(points) do
      cx, cy, cz, count = cx + p[1], cy + p[2], cz + p[3], count + 1
    end
  end
  if count == 0 then
    error("chem.measure: centroid of an empty selection", 3)
  end
  return { cx / count, cy / count, cz / count }
end

function Measure.center_of_mass(points, masses, indices)
  local cx, cy, cz, total = 0, 0, 0, 0
  local function add(index)
    local p, m = points[index], masses[index] or 1
    cx, cy, cz, total = cx + p[1] * m, cy + p[2] * m, cz + p[3] * m, total + m
  end
  if indices then
    for _, index in ipairs(indices) do add(index) end
  else
    for index = 1, #points do add(index) end
  end
  if total == 0 then
    error("chem.measure: center of mass of zero total mass", 3)
  end
  return { cx / total, cy / total, cz / total }
end

function Measure.radius_of_gyration(points, masses, indices)
  local com = Measure.center_of_mass(points, masses, indices)
  local sum, total = 0, 0
  local function add(index)
    local p, m = points[index], (masses and masses[index]) or 1
    local dx, dy, dz = p[1] - com[1], p[2] - com[2], p[3] - com[3]
    sum = sum + m * (dx * dx + dy * dy + dz * dz)
    total = total + m
  end
  if indices then
    for _, index in ipairs(indices) do add(index) end
  else
    for index = 1, #points do add(index) end
  end
  return sqrt(sum / total)
end

-- Root-mean-square deviation without superposition.  Optional weights are
-- keyed by 1-based point index (missing entries default to 1).
function Measure.rmsd(a, b, indices, weights)
  if not indices and #a ~= #b then
    error(string.format(
      "chem.measure: rmsd needs points with the same count (%d and %d)",
      #a, #b), 3)
  end
  if weights ~= nil and type(weights) ~= "table" then
    error("chem.measure: rmsd weights must be a table", 3)
  end
  local sum, weight_total, count = 0, 0, 0
  local function add(index)
    local weight = weights and weights[index] or 1
    if type(weight) ~= "number" or weight ~= weight or weight < 0 then
      error("chem.measure: rmsd weights must be non-negative numbers", 3)
    end
    local dx, dy, dz = a[index][1] - b[index][1],
      a[index][2] - b[index][2], a[index][3] - b[index][3]
    sum = sum + weight * (dx * dx + dy * dy + dz * dz)
    weight_total = weight_total + weight
    count = count + 1
  end
  if indices then
    for _, index in ipairs(indices) do add(index) end
  else
    for index = 1, #a do add(index) end
  end
  if count == 0 then
    error("chem.measure: rmsd of an empty selection", 3)
  end
  if weight_total <= 0 then
    error("chem.measure: rmsd total weight must be positive", 3)
  end
  return sqrt(sum / weight_total)
end

-- Jacobi eigenvalues of a symmetric n x n matrix.  Returns eigenvalues and
-- eigenvectors (columns: eigenvectors[i][j] is component i of vector j).
local function jacobi(matrix, iterations)
  local n = #matrix
  local a = {}
  for i = 1, n do
    a[i] = {}
    for j = 1, n do a[i][j] = matrix[i][j] end
  end
  local v = {}
  for i = 1, n do
    v[i] = {}
    for j = 1, n do v[i][j] = (i == j) and 1 or 0 end
  end

  for _ = 1, iterations or 100 do
    local off = 0
    for i = 1, n do
      for j = i + 1, n do off = off + a[i][j] * a[i][j] end
    end
    if off < 1e-30 then break end
    for p = 1, n - 1 do
      for q = p + 1, n do
        if abs(a[p][q]) > 1e-18 then
          local theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
          local t = (theta >= 0 and 1 or -1) /
            (abs(theta) + sqrt(theta * theta + 1))
          local c = 1 / sqrt(t * t + 1)
          local s = t * c
          for k = 1, n do
            local akp, akq = a[k][p], a[k][q]
            a[k][p] = c * akp - s * akq
            a[k][q] = s * akp + c * akq
          end
          for k = 1, n do
            local apk, aqk = a[p][k], a[q][k]
            a[p][k] = c * apk - s * aqk
            a[q][k] = s * apk + c * aqk
          end
          for k = 1, n do
            local vkp, vkq = v[k][p], v[k][q]
            v[k][p] = c * vkp - s * vkq
            v[k][q] = s * vkp + c * vkq
          end
        end
      end
    end
  end

  local values = {}
  for i = 1, n do values[i] = a[i][i] end
  return values, v
end

Measure._jacobi = jacobi

-- Best-fit plane through points (least squares covariance normal).
-- Returns { centroid, normal, rmsd, max_deviation }; the normal is a unit
-- vector with a deterministic sign and rmsd/max_deviation are distances in
-- Angstrom from the plane.
function Measure.plane(points, indices)
  local selected = {}
  if indices then
    for _, index in ipairs(indices) do
      local point = points[index]
      if not point then
        error(string.format(
          "chem.measure: plane point index %s is out of range",
          tostring(index)), 3)
      end
      selected[#selected + 1] = point
    end
  else
    for index = 1, #points do selected[#selected + 1] = points[index] end
  end
  if #selected < 3 then
    error("chem.measure: plane needs at least three points", 3)
  end

  local cx, cy, cz = 0, 0, 0
  for _, point in ipairs(selected) do
    cx, cy, cz = cx + point[1], cy + point[2], cz + point[3]
  end
  cx, cy, cz = cx / #selected, cy / #selected, cz / #selected

  local covariance = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } }
  for _, point in ipairs(selected) do
    local delta = { point[1] - cx, point[2] - cy, point[3] - cz }
    for i = 1, 3 do
      for j = 1, 3 do
        covariance[i][j] = covariance[i][j] + delta[i] * delta[j]
      end
    end
  end
  local values, vectors = jacobi(covariance, 100)
  local smallest = 1
  for i = 2, 3 do
    if values[i] < values[smallest] then smallest = i end
  end
  local nx, ny, nz = vectors[1][smallest], vectors[2][smallest],
    vectors[3][smallest]
  local length = sqrt(nx * nx + ny * ny + nz * nz)
  if length == 0 then
    nx, ny, nz = 0, 0, 1
  else
    nx, ny, nz = nx / length, ny / length, nz / length
  end
  local tolerance = 1e-15
  if nx < -tolerance or
     (abs(nx) <= tolerance and ny < -tolerance) or
     (abs(nx) <= tolerance and abs(ny) <= tolerance and nz < 0) then
    nx, ny, nz = -nx, -ny, -nz
  end

  local sum, max_deviation = 0, 0
  for _, point in ipairs(selected) do
    local deviation = (point[1] - cx) * nx + (point[2] - cy) * ny +
      (point[3] - cz) * nz
    sum = sum + deviation * deviation
    if abs(deviation) > max_deviation then
      max_deviation = abs(deviation)
    end
  end
  return {
    centroid = { cx, cy, cz },
    normal = { nx, ny, nz },
    rmsd = sqrt(sum / #selected),
    max_deviation = max_deviation,
  }
end

-- Horn quaternion superposition: returns rotation (3x3), translation, and
-- the RMSD after fitting mobile onto reference.
function Measure.superpose(mobile, reference, indices)
  if not indices and #mobile ~= #reference then
    error(string.format(
      "chem.measure: superposition needs points with the same count (%d and %d)",
      #mobile, #reference), 3)
  end
  local n = #mobile
  local count = 0
  local cm, cr = { 0, 0, 0 }, { 0, 0, 0 }
  if indices then
    for _, index in ipairs(indices) do
      local a, b = mobile[index], reference[index]
      for k = 1, 3 do cm[k] = cm[k] + a[k]; cr[k] = cr[k] + b[k] end
      count = count + 1
    end
  else
    for index = 1, n do
      local a, b = mobile[index], reference[index]
      for k = 1, 3 do cm[k] = cm[k] + a[k]; cr[k] = cr[k] + b[k] end
      count = count + 1
    end
  end
  if count < 3 then
    error("chem.measure: superposition needs at least three points", 3)
  end
  for k = 1, 3 do cm[k], cr[k] = cm[k] / count, cr[k] / count end

  local s = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } }
  local function accumulate(index)
    local a, b = mobile[index], reference[index]
    local ax, ay, az = a[1] - cm[1], a[2] - cm[2], a[3] - cm[3]
    local bx, by, bz = b[1] - cr[1], b[2] - cr[2], b[3] - cr[3]
    s[1][1] = s[1][1] + ax * bx; s[1][2] = s[1][2] + ax * by; s[1][3] = s[1][3] + ax * bz
    s[2][1] = s[2][1] + ay * bx; s[2][2] = s[2][2] + ay * by; s[2][3] = s[2][3] + ay * bz
    s[3][1] = s[3][1] + az * bx; s[3][2] = s[3][2] + az * by; s[3][3] = s[3][3] + az * bz
  end
  if indices then
    for _, index in ipairs(indices) do accumulate(index) end
  else
    for index = 1, n do accumulate(index) end
  end

  local xx, xy, xz = s[1][1], s[1][2], s[1][3]
  local yx, yy, yz = s[2][1], s[2][2], s[2][3]
  local zx, zy, zz = s[3][1], s[3][2], s[3][3]
  local N = {
    { xx + yy + zz, yz - zy, zx - xz, xy - yx },
    { yz - zy, xx - yy - zz, xy + yx, zx + xz },
    { zx - xz, xy + yx, -xx + yy - zz, yz + zy },
    { xy - yx, zx + xz, yz + zy, -xx - yy + zz },
  }
  local values, vectors = jacobi(N)
  local best = 1
  for i = 2, 4 do
    if values[i] > values[best] then best = i end
  end
  local w = vectors[1][best]
  local x = vectors[2][best]
  local y = vectors[3][best]
  local z = vectors[4][best]
  local length = sqrt(w * w + x * x + y * y + z * z)
  w, x, y, z = w / length, x / length, y / length, z / length

  local r = {
    { 1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y) },
    { 2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x) },
    { 2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y) },
  }

  local function rotate(p)
    return {
      r[1][1] * p[1] + r[1][2] * p[2] + r[1][3] * p[3],
      r[2][1] * p[1] + r[2][2] * p[2] + r[2][3] * p[3],
      r[3][1] * p[1] + r[3][2] * p[2] + r[3][3] * p[3],
    }
  end

  local rotated_center = rotate(cm)
  local t = {
    cr[1] - rotated_center[1],
    cr[2] - rotated_center[2],
    cr[3] - rotated_center[3],
  }

  local sum = 0
  local function residual(index)
    local p = rotate(mobile[index])
    local dx = p[1] + t[1] - reference[index][1]
    local dy = p[2] + t[2] - reference[index][2]
    local dz = p[3] + t[3] - reference[index][3]
    sum = sum + dx * dx + dy * dy + dz * dz
  end
  if indices then
    for _, index in ipairs(indices) do residual(index) end
  else
    for index = 1, n do residual(index) end
  end

  return {
    rotation = r,
    translation = t,
    rmsd = sqrt(sum / count),
    quaternion = { w, x, y, z },
  }
end

function Measure.transform(points, fit)
  local r, t = fit.rotation, fit.translation
  local out = {}
  for i = 1, #points do
    local p = points[i]
    out[i] = {
      r[1][1] * p[1] + r[1][2] * p[2] + r[1][3] * p[3] + t[1],
      r[2][1] * p[1] + r[2][2] * p[2] + r[2][3] * p[3] + t[2],
      r[3][1] * p[1] + r[3][2] * p[2] + r[3][3] * p[3] + t[3],
    }
  end
  return out
end

function Measure.degrees(radians)
  return radians * DEG
end

-- Inertia tensor about the center of mass.  masses may be nil for unit
-- masses; returns { tensor, center, total_mass }.
function Measure.inertia_tensor(points, masses, indices)
  if masses ~= nil and type(masses) ~= "table" then
    error("chem.measure: inertia_tensor masses must be a table", 3)
  end
  local selected = {}
  if indices then
    for _, index in ipairs(indices) do
      local point = points[index]
      if type(point) ~= "table" then
        error(string.format(
          "chem.measure: inertia_tensor point index %s is out of range",
          tostring(index)), 3)
      end
      selected[#selected + 1] = index
    end
  else
    for index = 1, #points do selected[index] = index end
  end
  if #selected == 0 then
    error("chem.measure: inertia_tensor of an empty selection", 3)
  end
  local function weighted(index)
    local point = points[index]
    local mass = masses and masses[index] or 1
    if type(mass) ~= "number" or mass ~= mass or mass < 0 then
      error("chem.measure: inertia_tensor masses must be non-negative numbers",
        3)
    end
    return point, mass
  end
  local cx, cy, cz, total = 0, 0, 0, 0
  for _, index in ipairs(selected) do
    local point, mass = weighted(index)
    cx, cy, cz = cx + point[1] * mass, cy + point[2] * mass,
      cz + point[3] * mass
    total = total + mass
  end
  if total <= 0 then
    error("chem.measure: inertia_tensor requires positive total mass", 3)
  end
  cx, cy, cz = cx / total, cy / total, cz / total
  local xx, yy, zz, xy, xz, yz = 0, 0, 0, 0, 0, 0
  for _, index in ipairs(selected) do
    local point, mass = weighted(index)
    local dx, dy, dz = point[1] - cx, point[2] - cy, point[3] - cz
    local r2 = dx * dx + dy * dy + dz * dz
    xx = xx + mass * (r2 - dx * dx)
    yy = yy + mass * (r2 - dy * dy)
    zz = zz + mass * (r2 - dz * dz)
    xy = xy - mass * dx * dy
    xz = xz - mass * dx * dz
    yz = yz - mass * dy * dz
  end
  return {
    tensor = {
      { xx, xy, xz },
      { xy, yy, yz },
      { xz, yz, zz },
    },
    center = { cx, cy, cz },
    total_mass = total,
  }
end

-- Principal moments of inertia (ascending) and deterministic unit axes.
function Measure.principal_moments(points, masses, indices)
  local result = Measure.inertia_tensor(points, masses, indices)
  local values, vectors = jacobi(result.tensor, 100)
  local order = { 1, 2, 3 }
  table.sort(order, function(a, b)
    if values[a] ~= values[b] then return values[a] < values[b] end
    return a < b
  end)
  local moments, axes = {}, {}
  for position, column in ipairs(order) do
    local value = values[column]
    if value < 0 and value > -1e-9 then value = 0 end
    moments[position] = value
    local axis = { vectors[1][column], vectors[2][column],
      vectors[3][column] }
    local largest = 1
    for component = 2, 3 do
      if abs(axis[component]) > abs(axis[largest]) then
        largest = component
      end
    end
    if axis[largest] < 0 then
      axis[1], axis[2], axis[3] = -axis[1], -axis[2], -axis[3]
    end
    axes[position] = axis
  end
  return {
    moments = moments,
    axes = axes,
    tensor = result.tensor,
    center = result.center,
    total_mass = result.total_mass,
  }
end

-- Axis-aligned bounding box: { min, max, center, size }.
function Measure.bounding_box(points, indices)
  if type(points) ~= "table" then
    error("chem.measure: bounding_box needs points", 3)
  end
  local selected = {}
  if indices then
    for _, index in ipairs(indices) do
      if type(points[index]) ~= "table" then
        error(string.format(
          "chem.measure: bounding_box point index %s is out of range",
          tostring(index)), 3)
      end
      selected[#selected + 1] = index
    end
  else
    for index = 1, #points do selected[index] = index end
  end
  if #selected == 0 then
    error("chem.measure: bounding_box of an empty selection", 3)
  end
  local minx, miny, minz = math.huge, math.huge, math.huge
  local maxx, maxy, maxz = -math.huge, -math.huge, -math.huge
  for _, index in ipairs(selected) do
    local point = points[index]
    for axis = 1, 3 do
      if type(point[axis]) ~= "number" or point[axis] ~= point[axis] then
        error("chem.measure: bounding_box points must have numeric coordinates",
          3)
      end
    end
    minx, maxx = math.min(minx, point[1]), math.max(maxx, point[1])
    miny, maxy = math.min(miny, point[2]), math.max(maxy, point[2])
    minz, maxz = math.min(minz, point[3]), math.max(maxz, point[3])
  end
  return {
    min = { minx, miny, minz },
    max = { maxx, maxy, maxz },
    center = { (minx + maxx) / 2, (miny + maxy) / 2, (minz + maxz) / 2 },
    size = { maxx - minx, maxy - miny, maxz - minz },
  }
end

return Measure
