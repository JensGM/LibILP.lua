-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/qpvector.hpp, HiGHS 1.16.0. MIT licence.
--
-- QpVector: a vector of dimension dim, held as a full array of values (value)
-- and the list of the positions of its nonzeros (index, the first num_nz
-- entries). index and value are vectors of src/util/HighsVec.lua.
--
-- Calling conventions of this file:
--   QpVector.new(d)              QpVector(HighsInt d)
--   v:copy()                     the copy constructor
--   v:assign(other)              operator=: copies other into v, which keeps its identity
--   QpVector.unit(dim, u, target)    static QpVector& unit(dim, u, target)
--   QpVector.unit(dim, u)            static QpVector unit(dim, u): a new vector
--   v:saxpy(a, x) and v:saxpy(a, b, x), told apart by the type of the second argument
--   v:dot(other) and v:dot(idx, val, nnz), told apart by the number of arguments
--   v + w, v - w, -v, v * d (a scaled copy), v * w (the dot product)    the operators, as metamethods
--   v:addAssign(w)               operator+=
--   v:mulAssign(d)               operator*=
local H = LibILP.highs

local vecNew, vecCopy = H.vecNew, H.vecCopy
local abs = math.abs
local type, setmetatable = type, setmetatable

local QpVector = {}
QpVector.__index = QpVector
H.QpVector = QpVector

function QpVector.new(d)
    return setmetatable({
        num_nz = 0,
        dim = d,
        index = vecNew(d, 0),
        value = vecNew(d, 0.0),
    }, QpVector)
end

function QpVector:copy()
    return setmetatable({
        num_nz = self.num_nz,
        dim = self.dim,
        index = vecCopy(self.index),
        value = vecCopy(self.value),
    }, QpVector)
end

function QpVector:reset()
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        value[index[i]] = 0
        index[i] = 0
    end
    self.num_nz = 0
end

function QpVector:repopulate(other)
    self:reset()
    local index, value = self.index, self.value
    for i = 0, other.num_nz - 1 do
        index[i] = other.index[i]
        value[index[i]] = other.value[index[i]]
    end
    self.num_nz = other.num_nz
    return self
end

-- operator=
function QpVector:assign(other)
    self.num_nz = other.num_nz
    self.dim = other.dim
    self.index = vecCopy(other.index)
    self.value = vecCopy(other.value)
    return self
end

-- static QpVector& unit(HighsInt dim, HighsInt u, QpVector& target)
-- static QpVector unit(HighsInt dim, HighsInt u)
function QpVector.unit(dim, u, target)
    if target then
        target:reset()
        target.index[0] = u
        target.value[u] = 1.0
        target.num_nz = 1
        return target
    end
    local vec = QpVector.new(dim)
    vec.index[0] = u
    vec.value[u] = 1.0
    vec.num_nz = 1
    return vec
end

-- (prints the vector in HiGHS; the port has no output)
function QpVector:report(name) end

function QpVector:norm2()
    local val = 0.0
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        val = val + value[index[i]] * value[index[i]]
    end
    return val
end

function QpVector:sanitize(threshold)
    if threshold == nil then threshold = 1e-14 end
    local new_idx = 0
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        if abs(value[index[i]]) > threshold then
            index[new_idx] = index[i]
            new_idx = new_idx + 1
        else
            value[index[i]] = 0.0
            index[i] = 0
        end
    end
    self.num_nz = new_idx
end

function QpVector:resparsify()
    local num_nz = 0
    local index, value = self.index, self.value
    for i = 0, self.dim - 1 do
        if value[i] ~= 0.0 then
            index[num_nz] = i
            num_nz = num_nz + 1
        end
    end
    self.num_nz = num_nz
end

function QpVector:scale(a)
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        value[index[i]] = value[index[i]] * a
    end
    return self
end

-- QpVector& saxpy(double a, double b, const QpVector& x)
-- QpVector& saxpy(double a, const QpVector& x)
function QpVector:saxpy(a, b, x)
    if type(b) == "number" then
        self:scale(a)
        self:saxpy(b, x)
        return self
    end
    x = b
    self:sanitize(0.0)
    local index, value = self.index, self.value
    local x_index, x_value = x.index, x.value
    for i = 0, x.num_nz - 1 do
        if value[x_index[i]] == 0.0 then
            index[self.num_nz] = x_index[i]
            self.num_nz = self.num_nz + 1
        end
        value[x_index[i]] = value[x_index[i]] + a * x_value[x_index[i]]
    end
    self:resparsify()
    -- sanitize(0.0);
    return self
end

-- operator+
function QpVector.__add(self, other)
    local result = QpVector.new(self.dim)
    local value, other_value = self.value, other.value
    for i = 0, self.dim - 1 do
        result.value[i] = value[i] + other_value[i]
        if result.value[i] ~= 0.0 then
            result.index[result.num_nz] = i
            result.num_nz = result.num_nz + 1
        end
    end
    return result
end

-- operator- (binary)
function QpVector.__sub(self, other)
    local result = QpVector.new(self.dim)
    local value, other_value = self.value, other.value
    for i = 0, self.dim - 1 do
        result.value[i] = value[i] - other_value[i]
        if result.value[i] ~= 0.0 then
            result.index[result.num_nz] = i
            result.num_nz = result.num_nz + 1
        end
    end
    return result
end

-- operator- (unary)
function QpVector.__unm(self)
    local result = QpVector.new(self.dim)
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        result.index[i] = index[i]
        result.value[index[i]] = -value[index[i]]
    end
    result.num_nz = self.num_nz
    return result
end

-- double dot(const QpVector& other) const
-- double dot(const HighsInt* idx, const double* val, HighsInt nnz) const
function QpVector:dot(other, val, nnz)
    local dot = 0.0
    local index, value = self.index, self.value
    if val ~= nil then
        local idx = other
        for i = 0, nnz - 1 do
            dot = dot + value[idx[i]] * val[i]
        end
        return dot
    end
    local other_value = other.value
    for i = 0, self.num_nz - 1 do
        dot = dot + value[index[i]] * other_value[index[i]]
    end
    return dot
end

-- QpVector operator*(const double d) const, and double operator*(const QpVector& other) const (the dot product)
function QpVector.__mul(self, other)
    if type(other) ~= "number" then return self:dot(other) end
    local d = other
    local result = QpVector.new(self.dim)
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        result.index[i] = index[i]
        result.value[index[i]] = d * value[index[i]]
    end
    result.num_nz = self.num_nz
    return result
end

-- operator+=
function QpVector:addAssign(other)
    -- sanitize();
    local value = self.value
    local other_index, other_value = other.index, other.value
    for i = 0, other.num_nz - 1 do
        -- if (value[other.index[i]] == 0.0) {
        --    index[num_nz++] = other.index[i];
        -- }
        value[other_index[i]] = value[other_index[i]] + other_value[other_index[i]]
    end
    self:resparsify()
    return self
end

-- operator*=
function QpVector:mulAssign(d)
    local index, value = self.index, self.value
    for i = 0, self.num_nz - 1 do
        value[index[i]] = value[index[i]] * d
    end
    return self
end
