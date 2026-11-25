-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsLpAggregator.cpp and HighsLpAggregator.h, HiGHS 1.16.0. MIT licence.
--
-- Helper class to compute single-row relaxations from the current LP
-- relaxation by substituting bounds and aggregating rows.
--
-- lprelaxation:getRow(row) is read as returning len, inds, vals and,
-- optionally, the position of the row's first entry in inds and vals (the
-- C++ returns pointers into the middle of an array; 0 if not returned).
local H = LibILP.highs

local type = type

-- (std::numeric_limits<double>::min)(), as in HighsSparseVectorSum.lua
local kDoubleMin = 2.2250738585072014e-308
local math_abs = math.abs
local stdmax = H.stdmax

local HighsLpAggregator = {}
HighsLpAggregator.__index = HighsLpAggregator
H.HighsLpAggregator = HighsLpAggregator

function HighsLpAggregator.new(lprelaxation)
    local self = setmetatable({ lprelaxation = lprelaxation, vectorsum = H.HighsSparseVectorSum.new() }, HighsLpAggregator)
    self.vectorsum:setDimension(lprelaxation:getLp().num_row_ + lprelaxation:getLp().num_col_)
    return self
end

-- add an LP row to the aggregation using the given weight
function HighsLpAggregator:addRow(row, weight)
    local len, inds, vals, start = self.lprelaxation:getRow(row)
    start = start or 0

    local vectorsum = self.vectorsum
    if type(weight) == "number" then
        -- vectorsum.add(inds[i], weight * vals[i]), written out: the double
        -- overload of HighsSparseVectorSum::add, with HighsCDouble's += and
        -- operator=(double) done on the entry's two fields
        local values, nonzeroinds = vectorsum.values, vectorsum.nonzeroinds
        for i = 0, len - 1 do
            local index = inds[start + i]
            local value = weight * vals[start + i]
            local entry = values[index]
            local hi, lo = entry.hi, entry.lo
            if hi + lo ~= 0.0 then
                local x = value + hi
                local z = x - value
                hi, lo = x, lo + ((value - (x - z)) + (hi - z))
            else
                hi, lo = value, 0.0
                nonzeroinds[nonzeroinds.n] = index
                nonzeroinds.n = nonzeroinds.n + 1
            end
            if hi + lo == 0.0 then hi, lo = kDoubleMin, 0.0 end
            entry.hi, entry.lo = hi, lo
        end
    else
        for i = 0, len - 1 do vectorsum:add(inds[start + i], weight * vals[start + i]) end
    end

    vectorsum:add(self.lprelaxation:getLp().num_col_ + row, -weight)
end

-- returns the current aggregation of LP rows. The aggregation includes slack
-- variables so that it is always an equation with right hand side 0.
function HighsLpAggregator:getCurrentAggregation(inds, vals, negate)
    local lprelaxation = self.lprelaxation
    local droptol = lprelaxation:getMipSolver().options_mip_.small_matrix_value
    local domain = lprelaxation:getMipSolver().mipdata_:getDomain()
    local numCol = lprelaxation:numCols()
    local vectorsum = self.vectorsum
    -- vectorsum.cleanup([&](HighsInt col, double val) {
    --     return col < numCol && termIsZero(val, domain.col_lower_[col], domain.col_upper_[col], droptol); })
    -- only drop values for columns and not for slack variables of rows as the
    -- former are the only ones which might be subject to numerical error. The
    -- values for row slack variables are exact copies of the weights used
    -- (assuming that separators only add each row once). Also all the
    -- separators will only allow rows that do have meaningful coefficient
    -- contributions with the used weight
    -- (HighsSparseVectorSum.cleanup, the lambda and H.termIsZero written out:
    -- the same tests in the same order; the bounds are read only where
    -- termIsZero would use them)
    do
        local values, nonzeroinds = vectorsum.values, vectorsum.nonzeroinds
        local col_lower, col_upper = domain.col_lower_, domain.col_upper_
        local numNz = nonzeroinds.n
        for i = numNz - 1, 0, -1 do
            local pos = nonzeroinds[i]
            local entry = values[pos]
            local val = entry.hi + entry.lo
            local isZero = false
            if pos < numCol then
                local absVal = math_abs(val)
                if absVal <= kDoubleMin then
                    isZero = true
                else
                    isZero = absVal <= droptol and
                        absVal * stdmax(math_abs(col_lower[pos]), math_abs(col_upper[pos])) <= droptol
                end
            end
            if isZero then
                entry.hi, entry.lo = 0.0, 0.0 -- values[pos] = 0.0
                numNz = numNz - 1
                nonzeroinds[numNz], nonzeroinds[i] = nonzeroinds[i], nonzeroinds[numNz]
            end
        end
        nonzeroinds.n = numNz -- nonzeroinds.resize(numNz): a shrink
    end

    -- inds = vectorsum.getNonzeros(): a copy into the caller's vector
    local nonzeros = vectorsum:getNonzeros()
    local len = nonzeros.n
    for i = 0, len - 1 do inds[i] = nonzeros[i] end
    inds.n = len
    H.vecResize(vals, len, 0.0)

    -- (vectorsum:getValue(index) written out: entry.hi + entry.lo)
    local values = vectorsum.values
    if negate then
        for i = 0, len - 1 do
            local entry = values[inds[i]]
            vals[i] = -(entry.hi + entry.lo)
        end
    else
        for i = 0, len - 1 do
            local entry = values[inds[i]]
            vals[i] = entry.hi + entry.lo
        end
    end
end

-- clear the current aggregation
function HighsLpAggregator:clear() self.vectorsum:clear() end

-- checks whether the current aggregation is empty
function HighsLpAggregator:isEmpty() return self.vectorsum.nonzeroinds.n == 0 end
