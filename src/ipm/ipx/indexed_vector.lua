-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/indexed_vector.cc and indexed_vector.h, HiGHS 1.16.0. MIT licence.
--
-- IndexedVector stores a vector and optionally the indices of its nonzero
-- entries (its pattern).
--
--   local v = H.Ipx.IndexedVector.new(dim)
--   v.elements_[i]          v[i] (operator[] by value or reference)
--   v:elements(), v:pattern()   the underlying arrays (vectors)
--   H.Ipx.for_each_nonzero(v, function(i, x) ... end)
--
-- The loop iterates with indirect addressing over the nonzero entries if the
-- pattern is known and sparse, and with direct addressing over the whole vector
-- otherwise.
--
-- When modifying the vector changes its pattern (e.g. by writing to v[i] for an
-- arbitrary index i), you have to invalidate the pattern or provide the new one.
-- Needs ipx_internal and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local vecNew = H.vecNew
local kHypersparseThreshold = Ipx.kHypersparseThreshold

local IndexedVector = {}
IndexedVector.__index = IndexedVector
Ipx.IndexedVector = IndexedVector

-- Constructs a vector of dimension @dim. Entries are initialized to zero
-- and pattern becomes empty.
function IndexedVector.new(dim)
    dim = dim or 0
    return setmetatable({
        elements_ = vecNew(dim, 0.0),
        pattern_ = vecNew(dim, 0),
        -- If nnz_ >= 0, then pattern_[0..nnz_-1] are the indices of (possible)
        -- nonzeros in elements_. If nnz_ < 0, then the pattern is unknown.
        nnz_ = 0,
    }, IndexedVector)
end

-- The copy assignment (v = w)
function IndexedVector:assign(other)
    self.elements_ = H.vecCopy(other.elements_)
    self.pattern_ = H.vecCopy(other.pattern_)
    self.nnz_ = other.nnz_
    return self
end

function IndexedVector:dim() return self.elements_.n end

-- Returns true if pattern is known and sparse.
function IndexedVector:sparse()
    local nnz = self.nnz_
    return nnz >= 0 and nnz <= kHypersparseThreshold * self.elements_.n
end

-- Returns # nonzeros, or a negative value if the pattern is unknown.
function IndexedVector:nnz() return self.nnz_ end

-- Invalidates the pattern.
function IndexedVector:InvalidatePattern() self.nnz_ = -1 end

-- Changes the # indices in the pattern to new_nnz <= dim(). A negative
-- value invalidates the pattern.
function IndexedVector:set_nnz(new_nnz) self.nnz_ = new_nnz end

-- Returns the underlying array that stores the vector.
function IndexedVector:elements() return self.elements_ end

-- Returns the underlying array that stores the pattern.
function IndexedVector:pattern() return self.pattern_ end

-- Sets all entries to zero and the pattern to empty.
function IndexedVector:set_to_zero()
    local elements_ = self.elements_
    if self:sparse() then
        local pattern_ = self.pattern_
        for p = 0, self.nnz_ - 1 do elements_[pattern_[p]] = 0.0 end
    else
        for i = 0, elements_.n - 1 do elements_[i] = 0.0 end
    end
    self.nnz_ = 0
end

function Ipx.for_each_nonzero(v, c)
    local elements = v.elements_
    if v:sparse() then
        local pattern = v.pattern_
        local nnz = v.nnz_
        for p = 0, nnz - 1 do
            local i = pattern[p]
            c(i, elements[i])
        end
    else
        local dim = elements.n
        for i = 0, dim - 1 do c(i, elements[i]) end
    end
end
local for_each_nonzero = Ipx.for_each_nonzero

-- double Dot(const IndexedVector& x, const Vector& y), in front of Dot(x, y) for vectors
function Ipx.IndexedDot(x, y)
    local d = 0.0
    for_each_nonzero(x, function(p, f) d = d + y[p] * f end)
    return d
end

local VectorDot = Ipx.VectorDot
function Ipx.Dot(x, y)
    if getmetatable(x) == IndexedVector then return Ipx.IndexedDot(x, y) end
    return VectorDot(x, y)
end
