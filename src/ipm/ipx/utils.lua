-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/utils.cc and utils.h, HiGHS 1.16.0. MIT licence.
--
-- Vectors (ipx::Vector, std::vector<Int>) are vectors of src/util/HighsVec.lua.
-- Onenorm and Infnorm of a SparseMatrix are in sparse_matrix.lua, under the
-- same names: H.Ipx.Onenorm(x) and H.Ipx.Infnorm(x) look at what they are given.
--
-- Sortperm sorts with table.sort where HiGHS uses pdqsort; the order is the
-- same, since (value, index) pairs are all different.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local abs, sqrt, huge = math.abs, math.sqrt, math.huge
local table_sort = table.sort

local function isfinite(x) return x == x and x ~= huge and x ~= -huge end
Ipx.isfinite = isfinite

-- std::max and std::min, which return the first argument unless the second is
-- larger (smaller): not the same as math.max and math.min when one is NaN.
local function max(a, b) if a < b then return b end return a end
local function min(a, b) if b < a then return b end return a end
Ipx.max, Ipx.min = max, min

function Ipx.AllFinite(x)
    for i = 0, x.n - 1 do
        if not isfinite(x[i]) then return false end
    end
    return true
end

-- The overloads for a SparseMatrix are put in front of these by sparse_matrix.lua.
function Ipx.VectorOnenorm(x)
    local norm = 0.0
    for i = 0, x.n - 1 do norm = norm + abs(x[i]) end
    return norm
end

function Ipx.Twonorm(x)
    local norm = 0.0
    for i = 0, x.n - 1 do
        local xi = x[i]
        norm = norm + xi * xi
    end
    return sqrt(norm)
end

function Ipx.VectorInfnorm(x)
    local norm = 0.0
    for i = 0, x.n - 1 do norm = max(norm, abs(x[i])) end
    return norm
end
Ipx.Onenorm = Ipx.VectorOnenorm
Ipx.Infnorm = Ipx.VectorInfnorm

-- The overload for an IndexedVector is put in front of this by indexed_vector.lua.
function Ipx.VectorDot(x, y)
    local d = 0.0
    for i = 0, x.n - 1 do d = d + x[i] * y[i] end
    return d
end
Ipx.Dot = Ipx.VectorDot

-- Returns the index of an entry of maximum absolute value.
function Ipx.FindMaxAbs(x)
    local xmax = 0.0
    local imax = 0
    for i = 0, x.n - 1 do
        if abs(x[i]) > xmax then
            xmax = abs(x[i])
            imax = i
        end
    end
    return imax
end

-- lhs[permuted_index] = rhs
function Ipx.Permute(permuted_index, rhs, lhs)
    for i = 0, permuted_index.n - 1 do lhs[permuted_index[i]] = rhs[i] end
end

-- lhs = rhs[permuted_index]
function Ipx.PermuteBack(permuted_index, rhs, lhs)
    for i = 0, permuted_index.n - 1 do lhs[i] = rhs[permuted_index[i]] end
end

-- Returns the inverse permutation to @perm.
function Ipx.InversePerm(perm)
    local n = perm.n
    local invperm = H.vecNew(n, 0)
    -- at() throws an exception if the index is out of range
    for i = 0, n - 1 do
        local p = perm[i]
        if p < 0 or p >= n then error("vector::_M_range_check") end
        invperm[p] = i
    end
    return invperm
end

-- Returns the permutation that puts values[0..m-1] in increasing (if reverse is
-- false) or in decreasing (if reverse is true) order. If values==NULL, returns
-- the identity permutation. (values_offset: values is the array from that
-- index on, for a pointer into an array.)
function Ipx.Sortperm(m, values, reverse, values_offset)
    local perm = H.vecNew(m, 0)
    for i = 0, m - 1 do perm[i] = i end
    if not values then return perm end
    local off = values_offset or 0

    local list = {}
    for i = 0, m - 1 do list[i + 1] = i end
    if reverse then
        table_sort(list, function(i, j)
            local vi, vj = values[off + i], values[off + j]
            if vi ~= vj then return vi > vj end
            return i > j
        end)
    else
        table_sort(list, function(i, j)
            local vi, vj = values[off + i], values[off + j]
            if vi ~= vj then return vi < vj end
            return i < j
        end)
    end
    for i = 0, m - 1 do perm[i] = list[i + 1] end
    return perm
end
