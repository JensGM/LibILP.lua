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
local kHighsInf = H.kHighsInf or math.huge
local math_abs = math.abs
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
--             double bound, double coefficient) const: returns numInfs
---@param activity HighsCDouble
---@param direction integer
---@param bound number
---@param coefficient number
---@return integer numInfs
local function update(numInfs, activity, direction, bound, coefficient)
    if math_abs(bound) ~= kHighsInf then
        activity:add(direction * HighsCDouble.new(bound) * coefficient)
    else
        numInfs = numInfs + direction
    end
    return numInfs
end

-- void update(HighsInt& numInfs, HighsCDouble& activity, double oldBound,
--             double newBound, double coefficient) const: returns numInfs
local function updateBound(numInfs, activity, oldBound, newBound, coefficient)
    if oldBound == newBound then return numInfs end
    numInfs = update(numInfs, activity, -1, oldBound, coefficient)
    numInfs = update(numInfs, activity, 1, newBound, coefficient)
    return numInfs
end

-- void residual(HighsInt& numInfs, HighsCDouble& activity, double varBound,
--               double coefficient, HighsInt boundVar = -1, double boundVarCoefficient = kHighsInf,
--               double oldBoundVarBound = kHighsInf, double newBoundVarBound = kHighsInf) const
local function residual(numInfs, activity, varBound, coefficient, boundVar, boundVarCoefficient, oldBoundVarBound,
                        newBoundVarBound)
    -- remove contribution of 'var'
    numInfs = update(numInfs, activity, -1, varBound, coefficient)
    -- update contribution of 'boundVar'
    if boundVar ~= -1 then
        numInfs = updateBound(numInfs, activity, oldBoundVarBound, newBoundVarBound, boundVarCoefficient)
    end
    return numInfs
end

local function handleVarUpper(self, sum, coefficient, myVarUpper, direction)
    if coefficient > 0 then
        self.numInfSumUpperOrig[sum] =
            update(self.numInfSumUpperOrig[sum], self.sumUpperOrig[sum], direction, myVarUpper, coefficient)
    else
        self.numInfSumLowerOrig[sum] =
            update(self.numInfSumLowerOrig[sum], self.sumLowerOrig[sum], direction, myVarUpper, coefficient)
    end
end

local function handleVarLower(self, sum, coefficient, myVarLower, direction)
    if coefficient > 0 then
        self.numInfSumLowerOrig[sum] =
            update(self.numInfSumLowerOrig[sum], self.sumLowerOrig[sum], direction, myVarLower, coefficient)
    else
        self.numInfSumUpperOrig[sum] =
            update(self.numInfSumUpperOrig[sum], self.sumUpperOrig[sum], direction, myVarLower, coefficient)
    end
end

local function handleImplVarUpper(self, sum, coefficient, myImplVarUpper, direction)
    if coefficient > 0 then
        self.numInfSumUpper[sum] =
            update(self.numInfSumUpper[sum], self.sumUpper[sum], direction, myImplVarUpper, coefficient)
    else
        self.numInfSumLower[sum] =
            update(self.numInfSumLower[sum], self.sumLower[sum], direction, myImplVarUpper, coefficient)
    end
end

local function handleImplVarLower(self, sum, coefficient, myImplVarLower, direction)
    if coefficient > 0 then
        self.numInfSumLower[sum] =
            update(self.numInfSumLower[sum], self.sumLower[sum], direction, myImplVarLower, coefficient)
    else
        self.numInfSumUpper[sum] =
            update(self.numInfSumUpper[sum], self.sumUpper[sum], direction, myImplVarLower, coefficient)
    end
end

-- void updatedImplVarUpper(HighsInt sum, HighsInt var, double coefficient, double oldVarUpper,
--                          double oldImplVarUpper, HighsInt oldImplVarUpperSource)
local function updatedImplVarUpperFrom(self, sum, var, coefficient, oldVarUpper, oldImplVarUpper,
                                       oldImplVarUpperSource)
    local oldVUpper = implVarUpperOf(sum, oldVarUpper, oldImplVarUpper, oldImplVarUpperSource)
    local vUpper = self:getImplVarUpper(sum, var)

    if vUpper == oldVUpper then return end

    handleImplVarUpper(self, sum, coefficient, oldVUpper, -1)
    handleImplVarUpper(self, sum, coefficient, vUpper, 1)
end

local function updatedImplVarLowerFrom(self, sum, var, coefficient, oldVarLower, oldImplVarLower,
                                       oldImplVarLowerSource)
    local oldVLower = implVarLowerOf(sum, oldVarLower, oldImplVarLower, oldImplVarLowerSource)
    local vLower = self:getImplVarLower(sum, var)

    if vLower == oldVLower then return end

    handleImplVarLower(self, sum, coefficient, oldVLower, -1)
    handleImplVarLower(self, sum, coefficient, vLower, 1)
end

--------------------------------------------------------------------------
-- public
--------------------------------------------------------------------------

function HighsLinearSumBounds:add(sum, var, coefficient)
    handleVarUpper(self, sum, coefficient, self.varUpper[var], 1)
    handleVarLower(self, sum, coefficient, self.varLower[var], 1)
    handleImplVarUpper(self, sum, coefficient, self:getImplVarUpper(sum, var), 1)
    handleImplVarLower(self, sum, coefficient, self:getImplVarLower(sum, var), 1)
end

function HighsLinearSumBounds:remove(sum, var, coefficient)
    handleVarUpper(self, sum, coefficient, self.varUpper[var], -1)
    handleVarLower(self, sum, coefficient, self.varLower[var], -1)
    handleImplVarUpper(self, sum, coefficient, self:getImplVarUpper(sum, var), -1)
    handleImplVarLower(self, sum, coefficient, self:getImplVarLower(sum, var), -1)
end

function HighsLinearSumBounds:updatedVarUpper(sum, var, coefficient, oldVarUpper)
    handleVarUpper(self, sum, coefficient, oldVarUpper, -1)
    handleVarUpper(self, sum, coefficient, self.varUpper[var], 1)
    updatedImplVarUpperFrom(self, sum, var, coefficient, oldVarUpper, self.implVarUpper[var],
        self.implVarUpperSource[var])
end

function HighsLinearSumBounds:updatedVarLower(sum, var, coefficient, oldVarLower)
    handleVarLower(self, sum, coefficient, oldVarLower, -1)
    handleVarLower(self, sum, coefficient, self.varLower[var], 1)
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
    local activity = HighsCDouble.new(self.sumLower[sum])
    local numInfs = self.numInfSumLower[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient > 0 then oldBoundVarBound = self:getImplVarLower(sum, boundVar)
        else oldBoundVarBound = self:getImplVarUpper(sum, boundVar) end
    end
    numInfs = residual(numInfs, activity,
        (coefficient > 0 and self:getImplVarLower(sum, var) or self:getImplVarUpper(sum, var)),
        coefficient, boundVar, boundVarCoefficient, oldBoundVarBound, boundVarValue)
    if numInfs == 0 then return activity:double() end
    return -kHighsInf
end

function HighsLinearSumBounds:getResidualSumUpper(sum, var, coefficient, boundVar, boundVarCoefficient, boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local activity = HighsCDouble.new(self.sumUpper[sum])
    local numInfs = self.numInfSumUpper[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient < 0 then oldBoundVarBound = self:getImplVarLower(sum, boundVar)
        else oldBoundVarBound = self:getImplVarUpper(sum, boundVar) end
    end
    numInfs = residual(numInfs, activity,
        (coefficient < 0 and self:getImplVarLower(sum, var) or self:getImplVarUpper(sum, var)),
        coefficient, boundVar, boundVarCoefficient, oldBoundVarBound, boundVarValue)
    if numInfs == 0 then return activity:double() end
    return kHighsInf
end

function HighsLinearSumBounds:getResidualSumLowerOrig(sum, var, coefficient, boundVar, boundVarCoefficient,
                                                      boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local varLower, varUpper = self.varLower, self.varUpper
    local activity = HighsCDouble.new(self.sumLowerOrig[sum])
    local numInfs = self.numInfSumLowerOrig[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient > 0 then oldBoundVarBound = varLower[boundVar]
        else oldBoundVarBound = varUpper[boundVar] end
    end
    local varBound
    if coefficient > 0 then varBound = varLower[var] else varBound = varUpper[var] end
    numInfs = residual(numInfs, activity, varBound, coefficient, boundVar, boundVarCoefficient, oldBoundVarBound,
        boundVarValue)
    if numInfs == 0 then return activity:double() end
    return -kHighsInf
end

function HighsLinearSumBounds:getResidualSumUpperOrig(sum, var, coefficient, boundVar, boundVarCoefficient,
                                                      boundVarValue)
    if boundVar == nil then boundVar = -1 end
    if boundVarCoefficient == nil then boundVarCoefficient = -kHighsInf end
    if boundVarValue == nil then boundVarValue = -kHighsInf end
    local varLower, varUpper = self.varLower, self.varUpper
    local activity = HighsCDouble.new(self.sumUpperOrig[sum])
    local numInfs = self.numInfSumUpperOrig[sum]
    local oldBoundVarBound = kHighsInf
    if boundVar ~= -1 then
        if boundVarCoefficient < 0 then oldBoundVarBound = varLower[boundVar]
        else oldBoundVarBound = varUpper[boundVar] end
    end
    local varBound
    if coefficient < 0 then varBound = varLower[var] else varBound = varUpper[var] end
    numInfs = residual(numInfs, activity, varBound, coefficient, boundVar, boundVarCoefficient, oldBoundVarBound,
        boundVarValue)
    if numInfs == 0 then return activity:double() end
    return kHighsInf
end

-- template <typename T = double> double getSumLowerOrig(HighsInt sum, T offset = T()) const
function HighsLinearSumBounds:getSumLowerOrig(sum, offset)
    if self.numInfSumLowerOrig[sum] == 0 then return (self.sumLowerOrig[sum] + (offset or 0.0)):double() end
    return -kHighsInf
end

function HighsLinearSumBounds:getSumUpperOrig(sum, offset)
    if self.numInfSumUpperOrig[sum] == 0 then return (self.sumUpperOrig[sum] + (offset or 0.0)):double() end
    return kHighsInf
end

function HighsLinearSumBounds:getSumLower(sum, offset)
    if self.numInfSumLower[sum] == 0 then return (self.sumLower[sum] + (offset or 0.0)):double() end
    return -kHighsInf
end

function HighsLinearSumBounds:getSumUpper(sum, offset)
    if self.numInfSumUpper[sum] == 0 then return (self.sumUpper[sum] + (offset or 0.0)):double() end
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
    local oldSumLower = HighsCDouble.new(self.sumLower[sum])
    local oldNumInfUpper = self.numInfSumUpper[sum]
    local oldSumUpper = HighsCDouble.new(self.sumUpper[sum])

    if oldCoef ~= 0.0 then self:remove(sum, var, oldCoef) end
    if newCoef ~= 0.0 then self:add(sum, var, newCoef) end

    return self.numInfSumLower[sum] <= oldNumInfLower and
        self.sumLower[sum]:ge(oldSumLower) and
        self.numInfSumUpper[sum] <= oldNumInfUpper and self.sumUpper[sum]:le(oldSumUpper)
end
