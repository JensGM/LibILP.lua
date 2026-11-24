-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/linalg.cc and linalg.hpp, HiGHS 1.16.0. MIT licence.
--
-- The namespace linalg of HiPDLP: H.linalg. Vectors are those of
-- src/util/HighsVec.lua.
--   vectorNorm(vec [, p]) and vectorNorm(values, size [, p], off): the
--   pointer overload takes the array, the size, p and the offset of the
--   first value (C++ passes &value_[start]); it is told apart by its second
--   argument being the size and named vectorNormPointer.
-- A size mismatch, which throws std::invalid_argument in C++, raises an error.
local H = LibILP.highs

local linalg = {}
H.linalg = linalg

local vecNew = H.vecNew
local math_abs, math_sqrt, math_max, math_min = math.abs, math.sqrt, math.max, math.min
local INFINITY = math.huge

local function isinf(p) return p == INFINITY or p == -INFINITY end
local function isfinite(v) return v == v and v ~= INFINITY and v ~= -INFINITY end
-- std::max / std::min: the first argument unless the second is greater / less
local function stdmax(a, b) if a < b then return b end return a end
local function stdmin(a, b) if b < a then return b end return a end

function linalg.projectBox(x, l, u)
    return stdmax(l, stdmin(x, u))
end

function linalg.projectNonNegative(x) return stdmax(0.0, x) end

function linalg.projectBounds(lp, x)
    local col_lower, col_upper = lp.col_lower_, lp.col_upper_
    for i = 0, lp.num_col_ - 1 do
        -- Project to upper bound
        if x[i] > col_upper[i] then x[i] = col_upper[i] end
        -- Project to lower bound
        if x[i] < col_lower[i] then x[i] = col_lower[i] end
    end
end

function linalg.ax(lp, x, result)
    for i = 0, result.n - 1 do result[i] = 0.0 end
    local start, index, value = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_
    -- Assumes column-wise matrix format
    for col = 0, lp.num_col_ - 1 do
        local xcol = x[col]
        for i = start[col], start[col + 1] - 1 do
            local row = index[i]
            result[row] = result[row] + value[i] * xcol
        end
    end
end

function linalg.aTy(lp, y, result)
    for i = 0, result.n - 1 do result[i] = 0.0 end
    local start, index, value = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_
    -- Assumes column-wise matrix format. For each column `col` of A,
    -- this loop calculates Dot(column_col, y) and adds it to result[col].
    for col = 0, lp.num_col_ - 1 do
        local sum = result[col]
        for i = start[col], start[col + 1] - 1 do
            sum = sum + value[i] * y[index[i]]
        end
        result[col] = sum
    end
end

function linalg.dot(a, b)
    if a.n ~= b.n then error("Vectors must be of the same size for Dot product.") end
    local result = 0.0
    for i = 0, a.n - 1 do
        result = result + a[i] * b[i]
    end
    return result
end

-- =================================================================
-- Norm Functions
-- =================================================================

function linalg.norm2(vec) return math_sqrt(linalg.dot(vec, vec)) end

function linalg.vectorNormSquared(vec) return linalg.dot(vec, vec) end

-- double vectorNorm(const double* values, size_t size, double p)
function linalg.vectorNormPointer(values, size, p, off)
    p = p or 2.0
    off = off or 0
    if isinf(p) then -- Infinity norm
        local max_val = 0.0
        for i = off, off + size - 1 do
            max_val = stdmax(max_val, math_abs(values[i]))
        end
        return max_val
    end
    if p == 1.0 then -- L1 norm
        local sum = 0.0
        for i = off, off + size - 1 do
            sum = sum + math_abs(values[i])
        end
        return sum
    end
    -- General p-norm (including L2)
    local sum = 0.0
    for i = off, off + size - 1 do
        sum = sum + math_abs(values[i]) ^ p
    end
    return sum ^ (1.0 / p)
end

-- double vectorNorm(const std::vector<double>& vec, double p = 2.0)
function linalg.vectorNorm(vec, p)
    p = p or 2.0
    -- For L2 norm, call the optimized Norm2 to avoid pow()
    if p == 2.0 then return linalg.norm2(vec) end
    return linalg.vectorNormPointer(vec, vec.n, p)
end

-- =================================================================
-- Vector Operations
-- =================================================================

function linalg.scale(vec, factor)
    for i = 0, vec.n - 1 do vec[i] = vec[i] * factor end
end

function linalg.normalize(vec)
    local norm = linalg.norm2(vec)
    if norm > 1e-9 then -- Use a small tolerance
        linalg.scale(vec, 1.0 / norm)
    end
end

function linalg.diffTwoNorm(v1, v2)
    if v1.n ~= v2.n then error("Vectors must have the same dimension.") end
    local norm_sq = 0.0
    for i = 0, v1.n - 1 do
        local diff = v1[i] - v2[i]
        norm_sq = norm_sq + diff * diff
    end
    return math_sqrt(norm_sq)
end

-- =================================================================
-- LP-related Norm Computations
-- =================================================================

function linalg.computeCostNorm(lp, p)
    return linalg.vectorNorm(lp.col_cost_, p or 2.0)
end

function linalg.computeRhsNorm(lp, p)
    p = p or 2.0
    local row_lower = lp.row_lower_
    if isinf(p) then
        local max_val = 0.0
        for i = 0, row_lower.n - 1 do
            local val = row_lower[i]
            if isfinite(val) then max_val = stdmax(max_val, math_abs(val)) end
        end
        return max_val
    end

    local sum = 0.0
    for i = 0, row_lower.n - 1 do
        local val = row_lower[i]
        if isfinite(val) then
            if p == 1.0 then
                sum = sum + math_abs(val)
            else
                sum = sum + math_abs(val) ^ p
            end
        end
    end

    if p == 2.0 then return math_sqrt(sum) end
    if p == 1.0 then return sum end
    return sum ^ (1.0 / p)
end

function linalg.computeColumnNorms(lp, p)
    p = p or INFINITY
    local col_norms = vecNew(lp.num_col_, 0.0)
    local start = lp.a_matrix_.start_
    for col = 0, lp.num_col_ - 1 do
        local s = start[col]
        local e = start[col + 1]
        if s < e then
            col_norms[col] = linalg.vectorNormPointer(lp.a_matrix_.value_, e - s, p, s)
        end
    end
    return col_norms
end

function linalg.computeRowNorms(lp, p)
    p = p or INFINITY
    local row_norms = vecNew(lp.num_row_, 0.0)
    local start, index, value = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_
    for col = 0, lp.num_col_ - 1 do
        for i = start[col], start[col + 1] - 1 do
            local row = index[i]
            local abs_val = math_abs(value[i])
            if isinf(p) then
                row_norms[row] = stdmax(row_norms[row], abs_val)
            elseif p == 1.0 then
                row_norms[row] = row_norms[row] + abs_val
            else
                row_norms[row] = row_norms[row] + abs_val ^ p
            end
        end
    end

    if p ~= 1.0 and not isinf(p) then
        local p_inv = 1.0 / p
        for row = 0, lp.num_row_ - 1 do
            row_norms[row] = row_norms[row] ^ p_inv
        end
    end
    return row_norms
end

function linalg.vectorSubtract(a, b)
    if a.n ~= b.n then error("Vectors must be of the same size for subtraction.") end
    local result = vecNew(a.n, 0.0)
    for i = 0, a.n - 1 do
        result[i] = a[i] - b[i]
    end
    return result
end
