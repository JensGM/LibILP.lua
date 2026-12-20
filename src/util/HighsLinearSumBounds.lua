-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsLinearSumBounds.cpp and HighsLinearSumBounds.h, HiGHS 1.16.0. MIT licence.
--
-- Data structure to compute and update bounds on a linear sum of variables
-- with finite or infinite bounds.
--
--   H.HighsLinearSumBounds.new()
--   bounds:setBoundArrays(varLower, varUpper, implVarLower, implVarUpper,
--                         implVarLowerSource, implVarUpperSource)
--       six vectors, kept by reference as the C++ keeps the pointers: the
--       caller changes them in place and tells the bounds (updatedVarUpper, ...)
--   getSumLower(sum [, offset]) and the like: offset a number or a
--       H.HighsCDouble (the template parameter T), 0 when left out
--   getResidualSumLower(sum, var, coefficient [, boundVar [, boundVarCoefficient [, boundVarValue]]])
--       and the like, with HiGHS's defaults -1, -kHighsInf, -kHighsInf
--
-- The private overloads have names of their own here, being local functions:
-- getImplVarUpper(sum, myVarUpper, myImplVarUpper, myImplVarUpperSource) is
-- implVarUpperOf, update(numInfs, activity, oldBound, newBound, coefficient)
-- is updateBound, and the private updatedImplVarUpper with six arguments is
-- updatedImplVarUpperFrom (likewise for Lower). update returns numInfs (a
-- HighsInt&) and changes the HighsCDouble activity in place.
local H = LibILP.highs

local HighsCDouble = H.HighsCDouble
local pairPlusNum, pairPlus = HighsCDouble.pairPlusNum, HighsCDouble.pairPlus
local factor = 134217729 -- (HighsCDouble's split factor, double((1 << 27) + 1))
local type = type
local kHighsInf = H.kHighsInf or math.huge
local stdmax, stdmin = H.stdmax, H.stdmin
local setmetatable = setmetatable

local HighsLinearSumBounds = {}
HighsLinearSumBounds.__index = HighsLinearSumBounds
H.HighsLinearSumBounds = HighsLinearSumBounds

local function cdoubleVec() return { n = 0 } end

-- std::vector<HighsCDouble>::resize: new entries are zero, each its own table
local function resizeCDouble(v, n)
    for k = v.n, n - 1 do
        if k % 512 == 511 then H.tick() end -- (the port's yield point)
        v[k] = HighsCDouble.new(0.0)
    end
    v.n = n
end

local function resizeInt(v, n)
    for k = v.n, n - 1 do v[k] = 0 end
    v.n = n
end

function HighsLinearSumBounds.new()
    return setmetatable({
        sumLowerOrig = cdoubleVec(),
        sumUpperOrig = cdoubleVec(),
        numInfSumLowerOrig = { n = 0 },
        numInfSumUpperOrig = { n = 0 },
        sumLower = cdoubleVec(),
        sumUpper = cdoubleVec(),
        numInfSumLower = { n = 0 },
        numInfSumUpper = { n = 0 },
        varLower = nil,
        varUpper = nil,
        implVarLower = nil,
        implVarUpper = nil,
        implVarLowerSource = nil,
        implVarUpperSource = nil,
    }, HighsLinearSumBounds)
end

function HighsLinearSumBounds:setNumSums(numSums)
    resizeInt(self.numInfSumLower, numSums)
    resizeInt(self.numInfSumUpper, numSums)
    resizeCDouble(self.sumLower, numSums)
    resizeCDouble(self.sumUpper, numSums)
    resizeInt(self.numInfSumLowerOrig, numSums)
    resizeInt(self.numInfSumUpperOrig, numSums)
    resizeCDouble(self.sumLowerOrig, numSums)
    resizeCDouble(self.sumUpperOrig, numSums)
end

function HighsLinearSumBounds:setBoundArrays(varLower, varUpper, implVarLower, implVarUpper, implVarLowerSource,
                                             implVarUpperSource)
    self.varLower = varLower
    self.varUpper = varUpper
    self.implVarLower = implVarLower
    self.implVarUpper = implVarUpper
    self.implVarLowerSource = implVarLowerSource
    self.implVarUpperSource = implVarUpperSource
end

-- (std::swap of two entries swaps the tables)
function HighsLinearSumBounds:sumScaled(sum, scale)
    self.sumLowerOrig[sum]:mul(scale)
    self.sumUpperOrig[sum]:mul(scale)
    self.sumLower[sum]:mul(scale)
    self.sumUpper[sum]:mul(scale)

    if scale < 0 then
        self.sumLower[sum], self.sumUpper[sum] = self.sumUpper[sum], self.sumLower[sum]
        self.sumLowerOrig[sum], self.sumUpperOrig[sum] = self.sumUpperOrig[sum], self.sumLowerOrig[sum]
        self.numInfSumLower[sum], self.numInfSumUpper[sum] = self.numInfSumUpper[sum], self.numInfSumLower[sum]
        self.numInfSumLowerOrig[sum], self.numInfSumUpperOrig[sum] =
            self.numInfSumUpperOrig[sum], self.numInfSumLowerOrig[sum]
    end
end

--------------------------------------------------------------------------
-- private
--------------------------------------------------------------------------

-- double getImplVarUpper(HighsInt sum, double myVarUpper, double myImplVarUpper,
--                        HighsInt myImplVarUpperSource) const
local function implVarUpperOf(sum, myVarUpper, myImplVarUpper, myImplVarUpperSource)
    if myImplVarUpperSource == sum then return myVarUpper end
    return stdmin(myImplVarUpper, myVarUpper)
end

local function implVarLowerOf(sum, myVarLower, myImplVarLower, myImplVarLowerSource)
    if myImplVarLowerSource == sum then return myVarLower end
    return stdmax(myImplVarLower, myVarLower)
end

-- void update(HighsInt& numInfs, HighsCDouble& activity, HighsInt direction,
--             double bound, double coefficient) const, on numInfVec[sum] and
-- the HighsCDouble sumVec[sum] in place
-- (std::abs(bound) != kHighsInf is written as two comparisons with the
-- infinities: the same answer for every number, a NaN included, in the game
-- as under IEEE comparisons)
local function updateAt(numInfVec, sumVec, sum, direction, bound, coefficient)
    if bound ~= kHighsInf and bound ~= -kHighsInf then
        local activity = sumVec[sum]
        -- activity:add(direction * HighsCDouble.new(bound) * coefficient) on pairs:
        -- direction * CD(bound) is times(CD(bound), direction), then times(., coefficient)
        -- (direction is 1 or -1, coefficient a double: every caller has compared it with 0)
        -- written out: hi, lo = pairTimesNum(bound, 0.0, direction)
        local v = direction
        local hi = bound * v
        local s = factor * bound
        local a1 = s - (s - bound)
        local a2 = bound - a1
        s = factor * v
        local b1 = s - (s - v)
        local b2 = v - b1
        local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        local c = 0.0 * v
        local x = c + hi
        local z = x - c
        local ahi, alo = x, lo + ((c - (x - z)) + (hi - z))
        -- hi, lo = pairTimesNum(ahi, alo, coefficient)
        v = coefficient
        hi = ahi * v
        s = factor * ahi
        a1 = s - (s - ahi)
        a2 = ahi - a1
        s = factor * v
        b1 = s - (s - v)
        b2 = v - b1
        lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        c = alo * v
        x = c + hi
        z = x - c
        hi, lo = x, lo + ((c - (x - z)) + (hi - z))
        -- activity.hi, activity.lo = pairAdd(activity.hi, activity.lo, hi, lo)
        local h0 = activity.hi
        x = hi + h0
        z = x - hi
        activity.hi, activity.lo = x, (activity.lo + ((hi - (x - z)) + (h0 - z))) + lo
    else
        numInfVec[sum] = numInfVec[sum] + direction
    end
end

-- update with the activity as two numbers: returns numInfs, hi, lo
-- (the pairTimesNum, pairTimesNum, pairAdd calls written out as in updateAt)
local function updatePair(numInfs, ahi, alo, direction, bound, coefficient)
    if bound ~= kHighsInf and bound ~= -kHighsInf then
        -- h, l = pairTimesNum(bound, 0.0, direction)
        local v = direction
        local hi = bound * v
        local s = factor * bound
        local a1 = s - (s - bound)
        local a2 = bound - a1
        s = factor * v
        local b1 = s - (s - v)
        local b2 = v - b1
        local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        local c = 0.0 * v
        local x = c + hi
        local z = x - c
        local thi, tlo = x, lo + ((c - (x - z)) + (hi - z))
        -- h, l = pairTimesNum(h, l, coefficient)
        v = coefficient
        hi = thi * v
        s = factor * thi
        a1 = s - (s - thi)
        a2 = thi - a1
        s = factor * v
        b1 = s - (s - v)
        b2 = v - b1
        lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        c = tlo * v
        x = c + hi
        z = x - c
        hi, lo = x, lo + ((c - (x - z)) + (hi - z))
        -- ahi, alo = pairAdd(ahi, alo, hi, lo)
        x = hi + ahi
        z = x - hi
        return numInfs, x, (alo + ((hi - (x - z)) + (ahi - z))) + lo
    end
    return numInfs + direction, ahi, alo
end

-- void update(HighsInt& numInfs, HighsCDouble& activity, double oldBound,
--             double newBound, double coefficient) const: returns numInfs, hi, lo
-- (the activity as two numbers)
local function updateBoundPair(numInfs, hi, lo, oldBound, newBound, coefficient)
    if oldBound == newBound then return numInfs, hi, lo end
    numInfs, hi, lo = updatePair(numInfs, hi, lo, -1, oldBound, coefficient)
    numInfs, hi, lo = updatePair(numInfs, hi, lo, 1, newBound, coefficient)
    return numInfs, hi, lo
end

-- void residual(HighsInt& numInfs, HighsCDouble& activity, double varBound,
--               double coefficient, HighsInt boundVar = -1, double boundVarCoefficient = kHighsInf,
--               double oldBoundVarBound = kHighsInf, double newBoundVarBound = kHighsInf) const
-- (the activity as two numbers: returns numInfs, hi, lo)
local function residualPair(numInfs, hi, lo, varBound, coefficient, boundVar, boundVarCoefficient, oldBoundVarBound,
                            newBoundVarBound)
    -- remove contribution of 'var'
    numInfs, hi, lo = updatePair(numInfs, hi, lo, -1, varBound, coefficient)
    -- update contribution of 'boundVar'
    if boundVar ~= -1 then
        numInfs, hi, lo = updateBoundPair(numInfs, hi, lo, oldBoundVarBound, newBoundVarBound, boundVarCoefficient)
    end
    return numInfs, hi, lo
end

-- handleVarUpper(sum, coefficient, myVarUpper, direction) and the other three
-- handlers are written out where they are called: each is one updateAt on
-- the sum its branch on the sign of the coefficient picks
--   handleVarUpper:     coefficient > 0: numInfSumUpperOrig, sumUpperOrig; else the LowerOrig pair
--   handleVarLower:     coefficient > 0: numInfSumLowerOrig, sumLowerOrig; else the UpperOrig pair
--   handleImplVarUpper: coefficient > 0: numInfSumUpper, sumUpper; else the Lower pair
--   handleImplVarLower: coefficient > 0: numInfSumLower, sumLower; else the Upper pair
-- and getImplVarUpper(sum, var) (implVarUpperOf with std::min) is written out
-- as implUpperAt, with stdmin's NaN tests in the game-safe form of H.isnan.

-- getImplVarUpper(sum, var): implVarUpperOf(sum, varUpper[var], implVarUpper[var], implVarUpperSource[var])
local function implUpperAt(self, sum, var)
    local myVarUpper = self.varUpper[var]
    if self.implVarUpperSource[var] == sum then return myVarUpper end
    -- stdmin(implVarUpper[var], myVarUpper)
    local a = self.implVarUpper[var]
    if a ~= a or (a == 0 and a == 1) or myVarUpper ~= myVarUpper or (myVarUpper == 0 and myVarUpper == 1) then
        return a
    end
    if myVarUpper < a then return myVarUpper end
    return a
end

-- getImplVarLower(sum, var): implVarLowerOf(sum, varLower[var], implVarLower[var], implVarLowerSource[var])
local function implLowerAt(self, sum, var)
    local myVarLower = self.varLower[var]
    if self.implVarLowerSource[var] == sum then return myVarLower end
    -- stdmax(implVarLower[var], myVarLower)
    local a = self.implVarLower[var]
    if a ~= a or (a == 0 and a == 1) or myVarLower ~= myVarLower or (myVarLower == 0 and myVarLower == 1) then
        return a
    end
    if a < myVarLower then return myVarLower end
    return a
end

-- void updatedImplVarUpper(HighsInt sum, HighsInt var, double coefficient, double oldVarUpper,
--                          double oldImplVarUpper, HighsInt oldImplVarUpperSource)
local function updatedImplVarUpperFrom(self, sum, var, coefficient, oldVarUpper, oldImplVarUpper,
                                       oldImplVarUpperSource)
    local oldVUpper = implVarUpperOf(sum, oldVarUpper, oldImplVarUpper, oldImplVarUpperSource)
    local vUpper = implUpperAt(self, sum, var)

    if vUpper == oldVUpper then return end

    -- handleImplVarUpper(sum, coefficient, oldVUpper, -1), then (vUpper, 1)
    if coefficient > 0 then
        local numInfVec, sumVec = self.numInfSumUpper, self.sumUpper
        updateAt(numInfVec, sumVec, sum, -1, oldVUpper, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, vUpper, coefficient)
    else
        local numInfVec, sumVec = self.numInfSumLower, self.sumLower
        updateAt(numInfVec, sumVec, sum, -1, oldVUpper, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, vUpper, coefficient)
    end
end

local function updatedImplVarLowerFrom(self, sum, var, coefficient, oldVarLower, oldImplVarLower,
                                       oldImplVarLowerSource)
    local oldVLower = implVarLowerOf(sum, oldVarLower, oldImplVarLower, oldImplVarLowerSource)
    local vLower = implLowerAt(self, sum, var)

    if vLower == oldVLower then return end

    -- handleImplVarLower(sum, coefficient, oldVLower, -1), then (vLower, 1)
    if coefficient > 0 then
        local numInfVec, sumVec = self.numInfSumLower, self.sumLower
        updateAt(numInfVec, sumVec, sum, -1, oldVLower, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, vLower, coefficient)
    else
        local numInfVec, sumVec = self.numInfSumUpper, self.sumUpper
        updateAt(numInfVec, sumVec, sum, -1, oldVLower, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, vLower, coefficient)
    end
end

--------------------------------------------------------------------------
-- public
--------------------------------------------------------------------------

-- add and remove: handleVarUpper, handleVarLower, handleImplVarUpper,
-- handleImplVarLower in this order (each changes a sum of its own)
function HighsLinearSumBounds:add(sum, var, coefficient)
    local myVarUpper, myVarLower = self.varUpper[var], self.varLower[var]
    local implUpper, implLower = implUpperAt(self, sum, var), implLowerAt(self, sum, var)
    if coefficient > 0 then
        updateAt(self.numInfSumUpperOrig, self.sumUpperOrig, sum, 1, myVarUpper, coefficient)
        updateAt(self.numInfSumLowerOrig, self.sumLowerOrig, sum, 1, myVarLower, coefficient)
        updateAt(self.numInfSumUpper, self.sumUpper, sum, 1, implUpper, coefficient)
        updateAt(self.numInfSumLower, self.sumLower, sum, 1, implLower, coefficient)
    else
        updateAt(self.numInfSumLowerOrig, self.sumLowerOrig, sum, 1, myVarUpper, coefficient)
        updateAt(self.numInfSumUpperOrig, self.sumUpperOrig, sum, 1, myVarLower, coefficient)
        updateAt(self.numInfSumLower, self.sumLower, sum, 1, implUpper, coefficient)
        updateAt(self.numInfSumUpper, self.sumUpper, sum, 1, implLower, coefficient)
    end
end

function HighsLinearSumBounds:remove(sum, var, coefficient)
    local myVarUpper, myVarLower = self.varUpper[var], self.varLower[var]
    local implUpper, implLower = implUpperAt(self, sum, var), implLowerAt(self, sum, var)
    if coefficient > 0 then
        updateAt(self.numInfSumUpperOrig, self.sumUpperOrig, sum, -1, myVarUpper, coefficient)
        updateAt(self.numInfSumLowerOrig, self.sumLowerOrig, sum, -1, myVarLower, coefficient)
        updateAt(self.numInfSumUpper, self.sumUpper, sum, -1, implUpper, coefficient)
        updateAt(self.numInfSumLower, self.sumLower, sum, -1, implLower, coefficient)
    else
        updateAt(self.numInfSumLowerOrig, self.sumLowerOrig, sum, -1, myVarUpper, coefficient)
        updateAt(self.numInfSumUpperOrig, self.sumUpperOrig, sum, -1, myVarLower, coefficient)
        updateAt(self.numInfSumLower, self.sumLower, sum, -1, implUpper, coefficient)
        updateAt(self.numInfSumUpper, self.sumUpper, sum, -1, implLower, coefficient)
    end
end

-- handleVarUpper(sum, coefficient, oldVarUpper, -1), then (varUpper[var], 1)
function HighsLinearSumBounds:updatedVarUpper(sum, var, coefficient, oldVarUpper)
    if coefficient > 0 then
        local numInfVec, sumVec = self.numInfSumUpperOrig, self.sumUpperOrig
        updateAt(numInfVec, sumVec, sum, -1, oldVarUpper, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, self.varUpper[var], coefficient)
    else
        local numInfVec, sumVec = self.numInfSumLowerOrig, self.sumLowerOrig
        updateAt(numInfVec, sumVec, sum, -1, oldVarUpper, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, self.varUpper[var], coefficient)
    end
    updatedImplVarUpperFrom(self, sum, var, coefficient, oldVarUpper, self.implVarUpper[var],
        self.implVarUpperSource[var])
end

-- handleVarLower(sum, coefficient, oldVarLower, -1), then (varLower[var], 1)
function HighsLinearSumBounds:updatedVarLower(sum, var, coefficient, oldVarLower)
    if coefficient > 0 then
        local numInfVec, sumVec = self.numInfSumLowerOrig, self.sumLowerOrig
        updateAt(numInfVec, sumVec, sum, -1, oldVarLower, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, self.varLower[var], coefficient)
    else
        local numInfVec, sumVec = self.numInfSumUpperOrig, self.sumUpperOrig
        updateAt(numInfVec, sumVec, sum, -1, oldVarLower, coefficient)
        updateAt(numInfVec, sumVec, sum, 1, self.varLower[var], coefficient)
    end
    updatedImplVarLowerFrom(self, sum, var, coefficient, oldVarLower, self.implVarLower[var],
        self.implVarLowerSource[var])
end

function HighsLinearSumBounds:updatedImplVarUpper(sum, var, coefficient, oldImplVarUpper, oldImplVarUpperSource)
    updatedImplVarUpperFrom(self, sum, var, coefficient, self.varUpper[var], oldImplVarUpper, oldImplVarUpperSource)
end

function HighsLinearSumBounds:updatedImplVarLower(sum, var, coefficient, oldImplVarLower, oldImplVarLowerSource)
    updatedImplVarLowerFrom(self, sum, var, coefficient, self.varLower[var], oldImplVarLower, oldImplVarLowerSource)
end

function HighsLinearSumBounds:getResidualSumLower(sum, var, coefficient, boundVar, boundVarCoefficient, boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local s = self.sumLower[sum]
    local hi, lo = s.hi, s.lo -- activity = HighsCDouble.new(self.sumLower[sum])
    local numInfs = self.numInfSumLower[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient > 0 then oldBoundVarBound = implLowerAt(self, sum, boundVar)
        else oldBoundVarBound = implUpperAt(self, sum, boundVar) end
    end
    local varBound
    if coefficient > 0 then varBound = implLowerAt(self, sum, var) else varBound = implUpperAt(self, sum, var) end
    if boundVar == -1 then -- (residual without a boundVar is the one update)
        numInfs, hi, lo = updatePair(numInfs, hi, lo, -1, varBound, coefficient)
    else
        numInfs, hi, lo = residualPair(numInfs, hi, lo, varBound, coefficient, boundVar, boundVarCoefficient,
            oldBoundVarBound, boundVarValue)
    end
    if numInfs == 0 then return hi + lo end
    return -kHighsInf
end

function HighsLinearSumBounds:getResidualSumUpper(sum, var, coefficient, boundVar, boundVarCoefficient, boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local s = self.sumUpper[sum]
    local hi, lo = s.hi, s.lo -- activity = HighsCDouble.new(self.sumUpper[sum])
    local numInfs = self.numInfSumUpper[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient < 0 then oldBoundVarBound = implLowerAt(self, sum, boundVar)
        else oldBoundVarBound = implUpperAt(self, sum, boundVar) end
    end
    local varBound
    if coefficient < 0 then varBound = implLowerAt(self, sum, var) else varBound = implUpperAt(self, sum, var) end
    if boundVar == -1 then -- (residual without a boundVar is the one update)
        numInfs, hi, lo = updatePair(numInfs, hi, lo, -1, varBound, coefficient)
    else
        numInfs, hi, lo = residualPair(numInfs, hi, lo, varBound, coefficient, boundVar, boundVarCoefficient,
            oldBoundVarBound, boundVarValue)
    end
    if numInfs == 0 then return hi + lo end
    return kHighsInf
end

function HighsLinearSumBounds:getResidualSumLowerOrig(sum, var, coefficient, boundVar, boundVarCoefficient,
                                                      boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local varLower, varUpper = self.varLower, self.varUpper
    local s = self.sumLowerOrig[sum]
    local hi, lo = s.hi, s.lo -- activity = HighsCDouble.new(self.sumLowerOrig[sum])
    local numInfs = self.numInfSumLowerOrig[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient > 0 then oldBoundVarBound = varLower[boundVar]
        else oldBoundVarBound = varUpper[boundVar] end
    end
    local varBound
    if coefficient > 0 then varBound = varLower[var] else varBound = varUpper[var] end
    if boundVar == -1 then -- (residual without a boundVar is the one update)
        numInfs, hi, lo = updatePair(numInfs, hi, lo, -1, varBound, coefficient)
    else
        numInfs, hi, lo = residualPair(numInfs, hi, lo, varBound, coefficient, boundVar, boundVarCoefficient,
            oldBoundVarBound, boundVarValue)
    end
    if numInfs == 0 then return hi + lo end
    return -kHighsInf
end

function HighsLinearSumBounds:getResidualSumUpperOrig(sum, var, coefficient, boundVar, boundVarCoefficient,
                                                      boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local varLower, varUpper = self.varLower, self.varUpper
    local s = self.sumUpperOrig[sum]
    local hi, lo = s.hi, s.lo -- activity = HighsCDouble.new(self.sumUpperOrig[sum])
    local numInfs = self.numInfSumUpperOrig[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient < 0 then oldBoundVarBound = varLower[boundVar]
        else oldBoundVarBound = varUpper[boundVar] end
    end
    local varBound
    if coefficient < 0 then varBound = varLower[var] else varBound = varUpper[var] end
    if boundVar == -1 then -- (residual without a boundVar is the one update)
        numInfs, hi, lo = updatePair(numInfs, hi, lo, -1, varBound, coefficient)
    else
        numInfs, hi, lo = residualPair(numInfs, hi, lo, varBound, coefficient, boundVar, boundVarCoefficient,
            oldBoundVarBound, boundVarValue)
    end
    if numInfs == 0 then return hi + lo end
    return kHighsInf
end

-- (s + offset):double(), s a HighsCDouble, offset a number or a HighsCDouble (on pairs)
local function plusDouble(s, offset)
    local hi, lo
    if type(offset) == "number" then
        hi, lo = pairPlusNum(s.hi, s.lo, offset)
    else
        hi, lo = pairPlus(s.hi, s.lo, offset.hi, offset.lo)
    end
    return hi + lo
end

-- template <typename T = double> double getSumLowerOrig(HighsInt sum, T offset = T()) const
function HighsLinearSumBounds:getSumLowerOrig(sum, offset)
    if self.numInfSumLowerOrig[sum] == 0 then return plusDouble(self.sumLowerOrig[sum], offset or 0.0) end
    return -kHighsInf
end

function HighsLinearSumBounds:getSumUpperOrig(sum, offset)
    if self.numInfSumUpperOrig[sum] == 0 then return plusDouble(self.sumUpperOrig[sum], offset or 0.0) end
    return kHighsInf
end

function HighsLinearSumBounds:getSumLower(sum, offset)
    if self.numInfSumLower[sum] == 0 then return plusDouble(self.sumLower[sum], offset or 0.0) end
    return -kHighsInf
end

function HighsLinearSumBounds:getSumUpper(sum, offset)
    if self.numInfSumUpper[sum] == 0 then return plusDouble(self.sumUpper[sum], offset or 0.0) end
    return kHighsInf
end

function HighsLinearSumBounds:getNumInfSumLower(sum) return self.numInfSumLower[sum] end

function HighsLinearSumBounds:getNumInfSumUpper(sum) return self.numInfSumUpper[sum] end

function HighsLinearSumBounds:getNumInfSumLowerOrig(sum) return self.numInfSumLowerOrig[sum] end

function HighsLinearSumBounds:getNumInfSumUpperOrig(sum) return self.numInfSumUpperOrig[sum] end

function HighsLinearSumBounds:shrink(newIndices, newSize)
    local sumLower, sumUpper = self.sumLower, self.sumUpper
    local numInfSumLower, numInfSumUpper = self.numInfSumLower, self.numInfSumUpper
    local sumLowerOrig, sumUpperOrig = self.sumLowerOrig, self.sumUpperOrig
    local numInfSumLowerOrig, numInfSumUpperOrig = self.numInfSumLowerOrig, self.numInfSumUpperOrig
    for i = 0, newIndices.n - 1 do
        local j = newIndices[i]
        if j ~= -1 then
            -- (HighsCDouble assignment copies the value: :set, so no two entries share a table)
            sumLower[j]:set(sumLower[i])
            sumUpper[j]:set(sumUpper[i])
            numInfSumLower[j] = numInfSumLower[i]
            numInfSumUpper[j] = numInfSumUpper[i]
            sumLowerOrig[j]:set(sumLowerOrig[i])
            sumUpperOrig[j]:set(sumUpperOrig[i])
            numInfSumLowerOrig[j] = numInfSumLowerOrig[i]
            numInfSumUpperOrig[j] = numInfSumUpperOrig[i]
        end
    end

    resizeCDouble(sumLower, newSize)
    resizeCDouble(sumUpper, newSize)
    resizeInt(numInfSumLower, newSize)
    resizeInt(numInfSumUpper, newSize)
    resizeCDouble(sumLowerOrig, newSize)
    resizeCDouble(sumUpperOrig, newSize)
    resizeInt(numInfSumLowerOrig, newSize)
    resizeInt(numInfSumUpperOrig, newSize)
end

-- double getImplVarUpper(HighsInt sum, HighsInt var) const
function HighsLinearSumBounds:getImplVarUpper(sum, var)
    return implVarUpperOf(sum, self.varUpper[var], self.implVarUpper[var], self.implVarUpperSource[var])
end

function HighsLinearSumBounds:getImplVarLower(sum, var)
    return implVarLowerOf(sum, self.varLower[var], self.implVarLower[var], self.implVarLowerSource[var])
end

function HighsLinearSumBounds:implBndsValidAfterCoefChange(sum, var, oldCoef, newCoef)
    local oldNumInfLower = self.numInfSumLower[sum]
    -- (the copies HighsCDouble oldSumLower, oldSumUpper are only compared: their double values)
    local s = self.sumLower[sum]
    local oldSumLower = s.hi + s.lo
    local oldNumInfUpper = self.numInfSumUpper[sum]
    s = self.sumUpper[sum]
    local oldSumUpper = s.hi + s.lo

    if oldCoef ~= 0.0 then self:remove(sum, var, oldCoef) end
    if newCoef ~= 0.0 then self:add(sum, var, newCoef) end

    local sl, su = self.sumLower[sum], self.sumUpper[sum]
    -- (sumLower[sum]:ge(oldSumLower), sumUpper[sum]:le(oldSumUpper))
    return self.numInfSumLower[sum] <= oldNumInfLower and
        sl.hi + sl.lo >= oldSumLower and
        self.numInfSumUpper[sum] <= oldNumInfUpper and su.hi + su.lo <= oldSumUpper
end
