-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsSparseVectorSum.h, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--   H.HighsSparseVectorSum.new()            HighsSparseVectorSum() = default
--   H.HighsSparseVectorSum.new(dimension)   HighsSparseVectorSum(HighsInt dimension)
--   sum:add(index, value)                   value a number or a HighsCDouble (the two overloads)
--   sum:getValue(index)                     getValue<double>(index): a number
--   sum:getValueCDouble(index)              getValue<HighsCDouble>(index): a new HighsCDouble
--   sum:partition(pred)                     pred(index); the number of indices that satisfy it
--   sum:cleanup(isZero)                     isZero(pos, val)
-- `values` is a vector of HighsCDouble, one object for each entry, made when
-- the entry is first added to: an entry that is nil is zero (HighsCDouble()).
-- Most entries of a sum over a whole LP are never touched, and C++'s zeros
-- cost nothing to make where a table each costs an allocation here.
local H = LibILP.highs

local HighsCDouble = H.HighsCDouble
local pairAdd, pairAddNum = HighsCDouble.pairAdd, HighsCDouble.pairAddNum
local vec, vecClear, vecResize = H.vec, H.vecClear, H.vecResize
local setmetatable, type, rawequal = setmetatable, type, rawequal

-- (std::numeric_limits<double>::min)()
local kDoubleMin = 2.2250738585072014e-308

local HighsSparseVectorSum = {}
HighsSparseVectorSum.__index = HighsSparseVectorSum
H.HighsSparseVectorSum = HighsSparseVectorSum

function HighsSparseVectorSum.new(dimension)
    local self = setmetatable({ values = vec(), nonzeroinds = vec() }, HighsSparseVectorSum)
    if dimension ~= nil then self:setDimension(dimension) end
    return self
end

function HighsSparseVectorSum:setDimension(dimension)
    -- values.resize(dimension): new entries are HighsCDouble() (zero), here
    -- nil (an entry left over from a longer life is dropped)
    local values = self.values
    for index = values.n, dimension - 1 do
        if values[index] ~= nil then values[index] = nil end
    end
    values.n = dimension
    -- nonzeroinds.reserve(dimension): nothing to do
end

-- void add(HighsInt index, double value); void add(HighsInt index, HighsCDouble value);
function HighsSparseVectorSum:add(index, value)
    local values = self.values
    local entry = values[index]
    if entry == nil then
        -- (an entry not yet made is zero: values[index] = value)
        entry = HighsCDouble.new(value)
        values[index] = entry
        local nonzeroinds = self.nonzeroinds
        nonzeroinds[nonzeroinds.n] = index
        nonzeroinds.n = nonzeroinds.n + 1
    elseif entry.hi + entry.lo ~= 0.0 then
        -- entry:add(value), written out on the entry's fields (the method itself
        -- where value is the entry: x:add(x) reads x.lo after changing it)
        if type(value) == "number" then
            entry.hi, entry.lo = pairAddNum(entry.hi, entry.lo, value)
        elseif not rawequal(value, entry) then -- (identity: == on two HighsCDouble compares values)
            entry.hi, entry.lo = pairAdd(entry.hi, entry.lo, value.hi, value.lo)
        else
            entry:add(value)
        end
    else
        entry:set(value)
        local nonzeroinds = self.nonzeroinds
        nonzeroinds[nonzeroinds.n] = index
        nonzeroinds.n = nonzeroinds.n + 1
    end
    if entry.hi + entry.lo == 0.0 then entry:set(kDoubleMin) end
end

function HighsSparseVectorSum:getNonzeros() return self.nonzeroinds end

-- template <typename T = double> T getValue(HighsInt index) const
function HighsSparseVectorSum:getValue(index)
    local entry = self.values[index]
    if entry == nil then return 0.0 end -- (HighsCDouble() is 0.0 + 0.0)
    return entry.hi + entry.lo
end

function HighsSparseVectorSum:getValueCDouble(index) return HighsCDouble.new(self.values[index]) end

function HighsSparseVectorSum:clear()
    local values, nonzeroinds = self.values, self.nonzeroinds
    -- (entry:set(0.0) written out: entry.hi, entry.lo = 0.0, 0.0)
    if 10 * nonzeroinds.n < 3 * values.n then
        for k = 0, nonzeroinds.n - 1 do
            local entry = values[nonzeroinds[k]]
            entry.hi, entry.lo = 0.0, 0.0
        end
    else
        -- values.assign(values.size(), false)
        for index = 0, values.n - 1 do
            local entry = values[index]
            if entry ~= nil then entry.hi, entry.lo = 0.0, 0.0 end
        end
    end
    vecClear(nonzeroinds)
end

-- std::partition(nonzeroinds.begin(), nonzeroinds.end(), pred) - nonzeroinds.begin(), with the
-- algorithm of the standard library for bidirectional iterators, so that the order is the same
function HighsSparseVectorSum:partition(pred)
    local nonzeroinds = self.nonzeroinds
    local first, last = 0, nonzeroinds.n
    while true do
        while true do
            if first == last then
                return first
            elseif pred(nonzeroinds[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then
                return first
            elseif not pred(nonzeroinds[last]) then
                last = last - 1
            else
                break
            end
        end
        nonzeroinds[first], nonzeroinds[last] = nonzeroinds[last], nonzeroinds[first]
        first = first + 1
    end
end

function HighsSparseVectorSum:cleanup(isZero)
    local values, nonzeroinds = self.values, self.nonzeroinds
    local numNz = nonzeroinds.n
    for i = numNz - 1, 0, -1 do
        local pos = nonzeroinds[i]
        local val = values[pos].hi + values[pos].lo
        if isZero(pos, val) then
            values[pos]:set(0.0)
            numNz = numNz - 1
            nonzeroinds[numNz], nonzeroinds[i] = nonzeroinds[i], nonzeroinds[numNz]
        end
    end
    vecResize(nonzeroinds, numNz)
end
