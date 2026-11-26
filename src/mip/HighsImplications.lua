-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsImplications.cpp and HighsImplications.h, HiGHS 1.16.0. MIT licence.
--
-- Implications found by probing binary columns, variable upper and lower
-- bounds (x <= coef * y + constant, y binary) and the substitutions found on
-- the way.
--
-- How the C++ is carried over:
--   * ImplIdx{col, val} is the number 2 * col + val (its operator size_t).
--   * Implication { lb, ub } and VarBound { coef, constant, origin } are tables
--     (H.HighsImplications.Implication.new(), H.HighsImplications.VarBound.new(coef, constant, origin));
--     VarBound has minValue() and maxValue(). The hash trees hold the tables:
--     getVubs(col):for_each(function(vubCol, vub) ... end) gives the VarBound itself.
--   * std::pair<HighsInt, VarBound> that getBestVub / getBestVlb return is two
--     values, then the out-parameter: `vubCol, vub, bestUb = implications:getBestVub(col, lpSolution, bestUb, globaldom)`.
--   * runProbing(col, numReductions) returns the result and the new numReductions.
--   * cleanupVlb / cleanupVub change the VarBound in place and return redundant, infeasible.
--   * addVUB / addVLB: one function each, told apart by the number of arguments
--     (col, vubcol, coef, constant [, origin]) or (col, vubcol, coef, constant, bound, isintegral [, origin]).
--   * storeLiftingOpportunity is a field holding a function (or nil):
--     f(row, col, val, value).
--   * mipsolver.profiling_ (timers) is left out; so are the checks of
--     HighsDebugSol, as in a HiGHS built without HIGHS_DEBUGSOL.
--   * pdqsort is H.pdqsort (HiGHS's own, ties in HiGHS's order);
--     std::partition is libstdc++'s algorithm.
local H = LibILP.highs

local vec, vecPush, vecClear, vecResize = H.vec, H.vecPush, H.vecClear, H.vecResize
local HighsHashTree = H.HighsHashTree
local HighsCDouble = H.HighsCDouble
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local kHighsTiny = H.kHighsTiny
local setmetatable = setmetatable
local math_floor, math_abs, math_max, math_min = math.floor, math.abs, math.max, math.min
local stdmax, stdmin = H.stdmax, H.stdmin
-- (the port's yield point in addImplication, addVUB and addVLB: the calls
-- since the last one)
local yieldWork = 0

-- pdqsort(v.begin() + first, v.begin() + last, comp): see HighsCliqueTable.lua
local function sortRange(v, first, last, comp) H.pdqsort(v, first, last, comp) end

-- std::partition(v.begin() + first, v.begin() + last, pred): the position returned
local function partition(v, first, last, pred)
    while true do
        while true do
            if first == last then
                return first
            elseif pred(v[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then
                return first
            elseif not pred(v[last]) then
                last = last - 1
            else
                break
            end
        end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

-- v.erase(v.begin() + first, v.begin() + last)
local function eraseRange(v, first, last)
    local count = last - first
    if count <= 0 then return end
    for i = first, v.n - count - 1 do v[i] = v[i + count] end
    for i = v.n - count, v.n - 1 do v[i] = nil end
    v.n = v.n - count
end

local HighsImplications = {}
HighsImplications.__index = HighsImplications
H.HighsImplications = HighsImplications

-- struct Implication { double lb = -kHighsInf; double ub = kHighsInf; }
local Implication = {}
Implication.__index = Implication
HighsImplications.Implication = Implication

function Implication.new(lb, ub) return setmetatable({ lb = lb or -kHighsInf, ub = ub or kHighsInf }, Implication) end

function Implication:copy() return Implication.new(self.lb, self.ub) end

-- struct VarBound { double coef; double constant; HighsInt origin; }
local VarBound = {}
VarBound.__index = VarBound
HighsImplications.VarBound = VarBound

-- VarBound{coef, constant, origin}; VarBound() is zeros here
function VarBound.new(coef, constant, origin)
    return setmetatable({ coef = coef or 0.0, constant = constant or 0.0, origin = origin or 0 }, VarBound)
end

function VarBound:copy() return VarBound.new(self.coef, self.constant, self.origin) end

-- (HighsCDouble.new(c) + m):double() written out on numbers: plus(CD(c), m) is
-- two_sum(c, m) = x, y and lo = y + 0.0; the value is x + lo
local function cdPlusDouble(c, m)
    local x = c + m
    local z = x - c
    return x + (((c - (x - z)) + (m - z)) + 0.0)
end

function VarBound:minValue()
    local m = stdmin(self.coef, 0.0)
    if math_abs(self.constant) >= kHighsInf or math_abs(m) >= kHighsInf then return self.constant + m end
    return cdPlusDouble(self.constant, m)
end

function VarBound:maxValue()
    local m = stdmax(self.coef, 0.0)
    if math_abs(self.constant) >= kHighsInf or math_abs(m) >= kHighsInf then return self.constant + m end
    return cdPlusDouble(self.constant, m)
end

-- struct TentativeFixing
local Undecided, FixLower, FixUpper = 0, 1, 2
local TentativeFixing = {}
TentativeFixing.__index = TentativeFixing
HighsImplications.TentativeFixing = TentativeFixing
TentativeFixing.Undecided = Undecided
TentativeFixing.FixLower = FixLower
TentativeFixing.FixUpper = FixUpper

function TentativeFixing.new() return setmetatable({ downProbe = Undecided, upProbe = Undecided }, TentativeFixing) end

function TentativeFixing:isUndecided() return self.downProbe == Undecided and self.upProbe == Undecided end

function TentativeFixing:record(upProbing, boundtype)
    local probe = upProbing and self.upProbe or self.downProbe
    if probe ~= Undecided then return end
    local value = boundtype == H.HighsBoundType.kLower and FixUpper or FixLower
    if upProbing then self.upProbe = value else self.downProbe = value end
end

function TentativeFixing:clear()
    self.downProbe = Undecided
    self.upProbe = Undecided
end

-- a vector of n new hash trees
local function treeVec(v, n)
    for i = 0, n - 1 do
        if i % 1024 == 1023 then H.tick() end -- (the port's yield point)
        v[i] = HighsHashTree.new()
    end
    for i = n, v.n - 1 do v[i] = nil end
    v.n = n
    return v
end

-- vector.resize(n) of hash trees: new trees at the end
local function resizeTrees(v, n)
    for i = v.n, n - 1 do v[i] = HighsHashTree.new() end
    for i = n, v.n - 1 do v[i] = nil end
    v.n = n
end

function HighsImplications.new(mipsolver)
    local self = setmetatable({
        nextCleanupCall = 0,
        implicationsDown = vec(),
        implicationsUp = vec(),
        implications = vec(),
        reverseImplications = vec(),
        hasProbed = vec(),
        numImplications = 0,
        numVarBounds = 0,
        maxVarBounds = 0,
        vubs = vec(),
        vlbs = vec(),
        dualFixProbingBinInds_ = vec(),
        dualFixProbingBinFlags_ = vec(),
        rowToVarBounds = vec(),
        mipsolver = mipsolver,
        substitutions = vec(),
        colsubstituted = vec(),
        storeLiftingOpportunity = nil,
    }, HighsImplications)
    self.nextCleanupCall = mipsolver:numNonzero()
    self.numImplications = 0
    self.numVarBounds = 0
    self:resize(mipsolver:numCol(), mipsolver:numRow())
    return self
end

function HighsImplications:reset()
    vecClear(self.colsubstituted)
    treeVec(self.implications, 0)
    vecClear(self.hasProbed)
    treeVec(self.reverseImplications, 0)
    self.numImplications = 0
    treeVec(self.vubs, 0)
    treeVec(self.vlbs, 0)
    vecClear(self.dualFixProbingBinInds_)
    treeVec(self.rowToVarBounds, 0)
    self:resize(self.mipsolver:numCol(), self.mipsolver:numRow())
    self.numVarBounds = 0
    self.nextCleanupCall = self.mipsolver:numNonzero()
end

function HighsImplications:resize(ncols, nrows)
    resizeTrees(self.implications, 2 * ncols)
    vecResize(self.hasProbed, 2 * ncols, false)
    resizeTrees(self.reverseImplications, ncols)
    vecResize(self.colsubstituted, ncols, false)
    resizeTrees(self.vubs, ncols)
    resizeTrees(self.vlbs, ncols)
    resizeTrees(self.rowToVarBounds, nrows)
    self.maxVarBounds = HighsImplications.calcMaxVarBounds(ncols)
    -- dualFixProbingBinInds_.reserve(ncols);
    local flags = self.dualFixProbingBinFlags_
    for i = 0, ncols - 1 do flags[i] = TentativeFixing.new() end
    for i = ncols, flags.n - 1 do flags[i] = nil end
    flags.n = ncols
end

function HighsImplications.calcMaxVarBounds(numcol) return 5000000 + 10 * numcol end

function HighsImplications:getNumImplications() return self.numImplications end

function HighsImplications:probedBefore(col, val) return self.hasProbed[2 * col + (val and val ~= 0 and 1 or 0)] end

function HighsImplications:tooManyVarBounds() return self.numVarBounds >= self.maxVarBounds end

function HighsImplications:getVlbs(col) return self.vlbs[col] end

function HighsImplications:getVubs(col) return self.vubs[col] end

function HighsImplications:getRowVarBounds(row) return self.rowToVarBounds[row] end

function HighsImplications:columnTransformed(col, scale, constant)
    -- Update implications affected by transformation
    local implications = self.implications
    local changeImplications = function(binCol)
        for val = 0, 1 do
            local entry = implications[2 * binCol + val]:find(col)
            if entry then
                local implic = entry.value_
                if scale < 0 then implic.lb, implic.ub = implic.ub, implic.lb end
                implic.lb = implic.lb - constant
                implic.lb = implic.lb / scale
                implic.ub = implic.ub - constant
                implic.ub = implic.ub / scale
            end
        end
    end
    self.reverseImplications[col]:for_each(changeImplications)

    -- Update variable bounds affected by transformation
    if scale < 0 then self.vubs[col], self.vlbs[col] = self.vlbs[col], self.vubs[col] end

    local transformVbd = function(_, vbd)
        vbd.constant = vbd.constant - constant
        vbd.constant = vbd.constant / scale
        vbd.coef = vbd.coef / scale
    end

    self.vlbs[col]:for_each(transformVbd)
    self.vubs[col]:for_each(transformVbd)

    -- Update substitutions affected by transformation
    local substitutions = self.substitutions
    for i = 0, substitutions.n - 1 do
        local substitution = substitutions[i]
        if substitution.substcol == col then
            substitution.offset = substitution.offset - constant
            substitution.offset = substitution.offset / scale
            substitution.scale = substitution.scale / scale
        end
    end
end

function HighsImplications:recordTentativeCliques(val, domchg)
    local col = domchg.column
    local fixing = self.dualFixProbingBinFlags_[col]
    if fixing:isUndecided() then vecPush(self.dualFixProbingBinInds_, col) end
    fixing:record(val == 1 or val == true, domchg.boundtype)
end

function HighsImplications:clearTentativeCliques()
    local inds = self.dualFixProbingBinInds_
    for k = 0, inds.n - 1 do self.dualFixProbingBinFlags_[inds[k]]:clear() end
    vecClear(inds)
end

function HighsImplications:computeImplications(col, val)
    if val == true then val = 1 elseif val == false then val = 0 end
    local mipsolver = self.mipsolver
    local globaldomain = mipsolver.mipdata_:getDomain()
    local cliquetable = mipsolver.mipdata_.cliquetable
    local HighsBoundType = H.HighsBoundType
    globaldomain:propagate()
    if globaldomain:infeasible() or globaldomain:isFixed(col) then return true end

    -- record redundant rows for lifting
    if self.storeLiftingOpportunity ~= nil then globaldomain:setRecordRedundantRows(true) end

    local domchgstack = globaldomain:getDomainChangeStack()
    local domchgreason = globaldomain:getDomainChangeReason()
    local changedend = globaldomain:getChangedCols().n

    local dualFixProbingActive = globaldomain:getDualFixProbingActive()
    if dualFixProbingActive then globaldomain:getDualFixProbingPropagation():beginProbing() end

    local stackimplicstart = domchgstack.n + 1
    local numImplications = -stackimplicstart
    if val ~= 0 then
        globaldomain:changeBound(HighsBoundType.kLower, col, 1)
    else
        globaldomain:changeBound(HighsBoundType.kUpper, col, 0)
    end

    local storeLiftingOpportunities = function(col, val)
        -- use callback to store lifting opportunities
        if self.storeLiftingOpportunity ~= nil then
            for elm in globaldomain:getRedundantRows():iter() do
                self.storeLiftingOpportunity(elm:key(), col, val ~= 0 and 1 or 0,
                    (val ~= 0 and -1 or 1) * globaldomain:getRedundantRowValue(elm:key()))
            end
            globaldomain:clearRedundantRows()
            globaldomain:setRecordRedundantRows(false)
        end
    end

    if dualFixProbingActive and self.storeLiftingOpportunity ~= nil then
        globaldomain:getDualFixProbingPropagation().storeLiftingOpportunity = function()
            storeLiftingOpportunities(col, val)
        end
    end

    local doBacktrack = function(changedend)
        globaldomain:backtrack()
        globaldomain:clearChangedCols(changedend)
    end

    local isInfeasible = function(col, val)
        if not globaldomain:infeasible() then return false end
        if dualFixProbingActive then globaldomain:getDualFixProbingPropagation():endProbing() end
        storeLiftingOpportunities(col, val)
        doBacktrack(changedend)
        cliquetable:vertexInfeasible(globaldomain, col, val)
        return true
    end

    if isInfeasible(col, val) then return true end

    globaldomain:propagate()
    if dualFixProbingActive then globaldomain:getDualFixProbingPropagation():endProbing() end

    if isInfeasible(col, val) then return true end

    local stackimplicend = domchgstack.n
    numImplications = numImplications + stackimplicend
    mipsolver.mipdata_:getPseudoCost():addInferenceObservation(col, numImplications, val ~= 0)

    local origStackCopy = vec()
    if dualFixProbingActive then
        for i = stackimplicstart, stackimplicend - 1 do vecPush(origStackCopy, domchgstack[i]:copy()) end
    end

    local implics = val ~= 0 and self.implicationsUp or self.implicationsDown
    vecClear(implics)

    local numEntries = mipsolver.mipdata_.cliquetable:getNumEntries()
    local maxEntries = 100000 + mipsolver:numNonzero()

    local unsafeStackStart = dualFixProbingActive and
        globaldomain:getDualFixProbingPropagation():getZeroCostFixingPosition() or stackimplicend
    local safeImplicsEnd = 0

    local kCliqueTable = H.HighsDomain.Reason.kCliqueTable
    for i = stackimplicstart, stackimplicend - 1 do
        if (i - stackimplicstart) % 256 == 255 then H.tick() end -- (the port's yield point)
        if not (domchgreason[i].type == kCliqueTable and
                (math_floor(domchgreason[i].index / 2) == col or numEntries >= maxEntries)) then
            vecPush(implics, domchgstack[i]:copy())
            if i < unsafeStackStart then safeImplicsEnd = safeImplicsEnd + 1 end
        end
    end

    -- inform caller about lifting opportunities
    storeLiftingOpportunities(col, val)

    -- backtrack
    doBacktrack(changedend)

    for k = 0, origStackCopy.n - 1 do
        if k % 64 == 63 then H.tick() end -- (the port's yield point)
        local implic = origStackCopy[k]
        if globaldomain:isBinary(implic.column) then self:recordTentativeCliques(val, implic) end
    end

    local notBinary = function(a) return not globaldomain:isBinary(a.column) end
    if safeImplicsEnd < implics.n then
        local binstart = partition(implics, safeImplicsEnd, implics.n, notBinary)
        eraseRange(implics, binstart, implics.n)
    end

    -- add the implications of binary variables to the clique table
    local binstart = partition(implics, 0, safeImplicsEnd, notBinary)

    local CliqueVar = H.HighsCliqueTable.CliqueVar
    local clique = vec(CliqueVar.new(0, 0), CliqueVar.new(0, 0))
    clique[0] = CliqueVar.new(col, val)

    for i = binstart, safeImplicsEnd - 1 do
        if (i - binstart) % 16 == 15 then H.tick() end -- (the port's yield point)
        if implics[i].boundtype == HighsBoundType.kLower then
            clique[1] = CliqueVar.new(implics[i].column, 0)
        else
            clique[1] = CliqueVar.new(implics[i].column, 1)
        end

        cliquetable:addClique(mipsolver, clique, 2)
        if globaldomain:infeasible() or globaldomain:isFixed(col) then return true end
    end

    local numErasedBinaries = safeImplicsEnd - binstart
    eraseRange(implics, binstart, safeImplicsEnd)
    safeImplicsEnd = safeImplicsEnd - numErasedBinaries

    -- store variable bounds derived from implications
    for i = 0, safeImplicsEnd - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local implic = implics[i]
        if implic.boundtype == HighsBoundType.kLower then
            if val == 1 then
                if globaldomain.col_lower_[implic.column] ~= -kHighsInf then
                    self:addVLB(implic.column, col, implic.boundval - globaldomain.col_lower_[implic.column],
                        globaldomain.col_lower_[implic.column])
                end
            else
                -- in case the lower bound is infinite the varbound can
                -- still be tightened as soon as a finite upper bound is
                -- known because the offset is finite
                self:addVLB(implic.column, col, globaldomain.col_lower_[implic.column] - implic.boundval,
                    implic.boundval)
            end
        else
            if val == 1 then
                if globaldomain.col_upper_[implic.column] ~= kHighsInf then
                    self:addVUB(implic.column, col, implic.boundval - globaldomain.col_upper_[implic.column],
                        globaldomain.col_upper_[implic.column])
                end
            else
                -- in case the upper bound is infinite the varbound can
                -- still be tightened as soon as a finite upper bound is
                -- known because the offset is finite
                self:addVUB(implic.column, col, globaldomain.col_upper_[implic.column] - implic.boundval,
                    implic.boundval)
            end
        end
    end

    local idx = 2 * col + val
    self.hasProbed[idx] = true
    for i = 0, safeImplicsEnd - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local implic = implics[i]
        local implication = Implication.new()
        if implic.boundtype == HighsBoundType.kLower then
            implication.lb = implic.boundval
        else
            implication.ub = implic.boundval
        end
        self:addImplication(idx, implic.column, implication)
    end

    sortRange(implics, 0, implics.n, function(a, b) return a.column < b.column end)

    return false
end

local kSkipBadVbds = true
local kUseDualsForBreakingTies = true

-- std::pair<HighsInt, VarBound> getBestVub(HighsInt col, const HighsSolution& lpSolution, double& bestUb,
--                                          const HighsDomain& globaldom) const: returns vubCol, vub, bestUb
function HighsImplications:getBestVub(col, lpSolution, bestUb, globaldom)
    local mipdata = self.mipsolver.mipdata_
    local feastol = mipdata.feastol
    local bestVubFirst, bestVubSecond = -1, VarBound.new(0.0, kHighsInf, -1)
    local minbestUb = bestUb
    local bestUbDist = kHighsInf
    local bestvubnodes = 0
    local col_value, col_dual = lpSolution.col_value, lpSolution.col_dual
    -- (the lambda isVubBetter, called at once, is written out below; the
    -- best variable bound is held by reference while the loop runs and
    -- copied once at the end: nothing in the loop changes a variable bound,
    -- so the copy C++ makes at each improvement holds the same values)
    local improved = false

    local scale = globaldom.col_upper_[col] - globaldom.col_lower_[col]
    if scale == kHighsInf then
        scale = 1.0
    else
        scale = 1.0 / scale
    end

    self.vubs[col]:for_each(function(vubCol, vub)
        yieldWork = yieldWork + 1
        if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)
        if vub.coef == kHighsInf then return end
        if globaldom:isFixed(vubCol) then return end
        local vubval = col_value[vubCol] * vub.coef + vub.constant
        local ubDist = stdmax(0.0, vubval - col_value[col])

        local yDist = feastol + (vub.coef > 0 and 1 - col_value[vubCol] or col_value[vubCol])
        -- skip variable bound if the distance towards the variable bound constraint
        -- is larger than the distance to the point where the binary column is
        -- relaxed to it's weakest bound, i.e. 1 if its coefficient is positive.
        -- The variable bound constraint has the form x <= ay + b with y binary and
        -- hence the norm is sqrt(1 + a^2) and the distance of the variable bound
        -- constraint is ay + b - x evaluated at the solution values of x and y
        -- divided by the norm.
        local norm2 = 1.0 + vub.coef * vub.coef
        if kSkipBadVbds and ubDist * ubDist > yDist * yDist * norm2 then return end

        ubDist = ubDist * scale
        if ubDist <= bestUbDist + feastol then
            local minvubval = vub:minValue()
            local vubnodes
            if vub.coef > 0 then
                vubnodes = mipdata.nodequeue:numNodesDown(vubCol)
            else
                vubnodes = mipdata.nodequeue:numNodesUp(vubCol)
            end

            -- isVubBetter(ubDist, vubnodes, minvubval, vubCol, vub)
            local better
            if ubDist < bestUbDist - feastol then
                better = true
            elseif vubnodes > bestvubnodes then
                better = true
            elseif vubnodes < bestvubnodes then
                better = false
            elseif minvubval < minbestUb - feastol then
                better = true
            else
                better = false
                if kUseDualsForBreakingTies then
                    if minvubval > minbestUb + feastol then
                        better = false
                    elseif col_dual[vubCol] / vub.coef - col_dual[bestVubFirst] / bestVubSecond.coef > feastol then
                        better = true
                    end
                end
            end
            if better then
                bestUb = vubval
                minbestUb = minvubval
                -- std::make_pair(vubCol, vub): copied once, at the end
                bestVubFirst, bestVubSecond = vubCol, vub
                improved = true
                bestvubnodes = vubnodes
                bestUbDist = ubDist
            end
        end
    end)

    if improved then bestVubSecond = bestVubSecond:copy() end
    return bestVubFirst, bestVubSecond, bestUb
end

-- returns vlbCol, vlb, bestLb
function HighsImplications:getBestVlb(col, lpSolution, bestLb, globaldom)
    local mipdata = self.mipsolver.mipdata_
    local feastol = mipdata.feastol
    local bestVlbFirst, bestVlbSecond = -1, VarBound.new(0.0, -kHighsInf, -1)
    local maxbestlb = bestLb
    local bestLbDist = kHighsInf
    local bestvlbnodes = 0
    local col_value, col_dual = lpSolution.col_value, lpSolution.col_dual
    -- (isVlbBetter written out and the best bound copied once, as in getBestVub)
    local improved = false

    local scale = globaldom.col_upper_[col] - globaldom.col_lower_[col]
    if scale == kHighsInf then
        scale = 1.0
    else
        scale = 1.0 / scale
    end

    self.vlbs[col]:for_each(function(vlbCol, vlb)
        yieldWork = yieldWork + 1
        if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)
        if vlb.coef == -kHighsInf then return end
        if globaldom:isFixed(vlbCol) then return end
        local vlbval = col_value[vlbCol] * vlb.coef + vlb.constant
        local lbDist = stdmax(0.0, col_value[col] - vlbval)

        local yDist = feastol + (vlb.coef > 0 and col_value[vlbCol] or 1 - col_value[vlbCol])

        local norm2 = 1.0 + vlb.coef * vlb.coef
        if kSkipBadVbds and lbDist * lbDist > yDist * yDist * norm2 then return end

        -- scale the distance as if the bounded column was scaled to have ub-lb=1
        lbDist = lbDist * scale
        if lbDist <= bestLbDist + feastol then
            local maxvlbval = vlb:maxValue()
            local vlbnodes
            if vlb.coef > 0 then
                vlbnodes = mipdata.nodequeue:numNodesUp(vlbCol)
            else
                vlbnodes = mipdata.nodequeue:numNodesDown(vlbCol)
            end

            -- isVlbBetter(lbDist, vlbnodes, maxvlbval, vlbCol, vlb)
            local better
            if lbDist < bestLbDist - feastol then
                better = true
            elseif vlbnodes > bestvlbnodes then
                better = true
            elseif vlbnodes < bestvlbnodes then
                better = false
            elseif maxvlbval > maxbestlb + feastol then
                better = true
            else
                better = false
                if kUseDualsForBreakingTies then
                    if maxvlbval < maxbestlb - feastol then
                        better = false
                    elseif col_dual[vlbCol] / vlb.coef - col_dual[bestVlbFirst] / bestVlbSecond.coef < -feastol then
                        better = true
                    end
                end
            end
            if better then
                bestLb = vlbval
                maxbestlb = maxvlbval
                bestVlbFirst, bestVlbSecond = vlbCol, vlb -- (copied once, at the end)
                improved = true
                bestvlbnodes = vlbnodes
                bestLbDist = lbDist
            end
        end
    end)

    if improved then bestVlbSecond = bestVlbSecond:copy() end
    return bestVlbFirst, bestVlbSecond, bestLb
end

-- bool runProbing(HighsInt col, HighsInt& numReductions): returns the result, numReductions
function HighsImplications:runProbing(col, numReductions)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local globaldomain = mipdata:getDomain()
    if globaldomain:isBinary(col) and not self:probedBefore(col, 1) and not self:probedBefore(col, 0) and
        mipdata.cliquetable:getSubstitution(col) == nil then
        local dualFixProbingActive = globaldomain:getDualFixProbingActive()
        if dualFixProbingActive then
            self:clearTentativeCliques()
            globaldomain:getDualFixProbingPropagation():setZeroCostFixingPosition(kHighsIInf)
        end

        local infeasible = self:computeImplications(col, 1)
        if globaldomain:infeasible() then return true, numReductions end
        if infeasible then return true, numReductions end
        if mipdata.cliquetable:getSubstitution(col) ~= nil then return true, numReductions end

        infeasible = self:computeImplications(col, 0)
        if globaldomain:infeasible() then return true, numReductions end
        if infeasible then return true, numReductions end
        if mipdata.cliquetable:getSubstitution(col) ~= nil then return true, numReductions end

        if dualFixProbingActive and self.dualFixProbingBinInds_.n ~= 0 then
            local cliquetable = mipdata.cliquetable
            local CliqueVar = H.HighsCliqueTable.CliqueVar
            local clique = vec(CliqueVar.new(0, 0), CliqueVar.new(0, 0))
            local inds = self.dualFixProbingBinInds_
            for n = 0, inds.n - 1 do
                local k = inds[n]
                if globaldomain:isBinary(k) and not self.colsubstituted[k] then
                    if globaldomain:infeasible() then return true, numReductions end
                    local f = self.dualFixProbingBinFlags_[k]
                    if not f:isUndecided() then
                        if f.downProbe == FixLower and f.upProbe == FixLower then
                            globaldomain:fixCol(k, globaldomain.col_lower_[k])
                        elseif f.downProbe == FixUpper and f.upProbe == FixUpper then
                            globaldomain:fixCol(k, globaldomain.col_upper_[k])
                        elseif f.downProbe == FixUpper and f.upProbe == FixLower and not cliquetable:isFull() then
                            clique[0] = CliqueVar.new(col, 1)
                            clique[1] = CliqueVar.new(k, 1)
                            cliquetable:addClique(mipsolver, clique, 2)
                            clique[0] = CliqueVar.new(col, 0)
                            clique[1] = CliqueVar.new(k, 0)
                            cliquetable:addClique(mipsolver, clique, 2)
                        elseif f.downProbe == FixLower and f.upProbe == FixUpper and not cliquetable:isFull() then
                            clique[0] = CliqueVar.new(col, 1)
                            clique[1] = CliqueVar.new(k, 0)
                            cliquetable:addClique(mipsolver, clique, 2)
                            clique[0] = CliqueVar.new(col, 0)
                            clique[1] = CliqueVar.new(k, 1)
                            cliquetable:addClique(mipsolver, clique, 2)
                        end
                        if globaldomain:infeasible() then return true, numReductions end
                    end
                end
            end

            self:clearTentativeCliques()
        end

        local implicationsDown, implicationsUp = self.implicationsDown, self.implicationsUp
        local nimplicsdown = implicationsDown.n
        local nimplicsup = implicationsUp.n
        local u = 0
        local d = 0
        local HighsBoundType = H.HighsBoundType

        while u < nimplicsup and d < nimplicsdown do
            if implicationsUp[u].column < implicationsDown[d].column then
                u = u + 1
            elseif implicationsDown[d].column < implicationsUp[u].column then
                d = d + 1
            else
                local implcol = implicationsUp[u].column
                local lbDown = globaldomain.col_lower_[implcol]
                local ubDown = globaldomain.col_upper_[implcol]
                local lbUp = lbDown
                local ubUp = ubDown

                repeat
                    if implicationsDown[d].boundtype == HighsBoundType.kLower then
                        lbDown = stdmax(lbDown, implicationsDown[d].boundval)
                    else
                        ubDown = stdmin(ubDown, implicationsDown[d].boundval)
                    end
                    d = d + 1
                until not (d < nimplicsdown and implicationsDown[d].column == implcol)

                repeat
                    if implicationsUp[u].boundtype == HighsBoundType.kLower then
                        lbUp = stdmax(lbUp, implicationsUp[u].boundval)
                    else
                        ubUp = stdmin(ubUp, implicationsUp[u].boundval)
                    end
                    u = u + 1
                until not (u < nimplicsup and implicationsUp[u].column == implcol)

                if not (self.colsubstituted[implcol] or globaldomain:isFixed(implcol)) then
                    if lbDown == ubDown and lbUp == ubUp and math_abs(lbDown - lbUp) > mipdata.feastol then
                        local substitution = H.HighsSubstitution.new()
                        substitution.substcol = implcol
                        substitution.staycol = col
                        substitution.offset = lbDown
                        substitution.scale = lbUp - lbDown
                        vecPush(self.substitutions, substitution)
                        self.colsubstituted[implcol] = true
                        numReductions = numReductions + 1
                    elseif not mipdata:parallelLockActive() then
                        local lb = stdmin(lbDown, lbUp)
                        local ub = stdmax(ubDown, ubUp)

                        if lb > globaldomain.col_lower_[implcol] then
                            globaldomain:changeBound(HighsBoundType.kLower, implcol, lb,
                                H.HighsDomain.Reason.unspecified())
                            numReductions = numReductions + 1
                            if globaldomain:infeasible() then return true, numReductions end
                        end

                        if ub < globaldomain.col_upper_[implcol] then
                            globaldomain:changeBound(HighsBoundType.kUpper, implcol, ub,
                                H.HighsDomain.Reason.unspecified())
                            numReductions = numReductions + 1
                            if globaldomain:infeasible() then return true, numReductions end
                        end
                    end
                end
            end
        end

        self.hasProbed[2 * col] = true
        self.hasProbed[2 * col + 1] = true
        return true, numReductions
    end

    return false, numReductions
end

-- void addImplication(ImplIdx idx, HighsInt implCol, Implication implic): idx is 2 * col + val
function HighsImplications:addImplication(idx, implCol, implic)
    yieldWork = yieldWork + 1
    if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)
    local entry, inserted = self.implications[idx]:insert_or_get(implCol, implic:copy())

    if not inserted then
        local current = entry.value_
        if current.lb == -kHighsInf and implic.lb ~= -kHighsInf then self.numImplications = self.numImplications + 1 end
        if current.ub == kHighsInf and implic.ub ~= kHighsInf then self.numImplications = self.numImplications + 1 end
        current.lb = stdmax(implic.lb, current.lb)
        current.ub = stdmin(implic.ub, current.ub)
    else
        if implic.lb ~= -kHighsInf then self.numImplications = self.numImplications + 1 end
        if implic.ub ~= kHighsInf then self.numImplications = self.numImplications + 1 end
    end

    -- reverseImplications[implCol].insert_or_get(idx.col)
    self.reverseImplications[implCol]:insert_or_get(math_floor(idx / 2))
end

-- void strengthenVarBound(VarBound& vbnd, HighsInt multiplier) const: vbnd is changed in place
function HighsImplications:strengthenVarBound(vbnd, multiplier)
    -- try to strengthen variable bound constraint x + a * y <= b by computing
    -- MIR cut. since x is a general-integer variable (with integral bounds) and
    -- its coefficient is 1.0, it is not shifted (or complemented). similarly,
    -- since y is a binary variable (i.e., its lower bound is 0.0), it does not
    -- need to be shifted, and we also do not try to complement it.
    if math_abs(vbnd.coef) == kHighsInf or math_abs(vbnd.constant) == kHighsInf then return end
    local f0min = 0.005
    local f0max = 0.995
    local downrhs = math_floor(multiplier * vbnd.constant)
    local f0 = multiplier * vbnd.constant - downrhs
    if f0 < f0min or f0 > f0max then return end
    local downaj = math_floor(-multiplier * vbnd.coef + kHighsTiny)
    local fj = -multiplier * vbnd.coef - downaj
    vbnd.constant = multiplier * downrhs
    vbnd.coef = -multiplier * (downaj + stdmax(fj - f0, 0.0) / (1.0 - f0))
end

function HighsImplications:rowModified(row)
    local vlbs, vubs = self.vlbs, self.vubs
    self.rowToVarBounds[row]:for_each(function(col, binaryCol)
        local vb = vlbs[col]:find(binaryCol)
        if vb and vb.value_.origin == row then vb.value_.origin = -1 end
        vb = vubs[col]:find(binaryCol)
        if vb and vb.value_.origin == row then vb.value_.origin = -1 end
    end)
    self.rowToVarBounds[row]:clear()
end

-- void addVUB(HighsInt col, HighsInt vubcol, double vubcoef, double vubconstant, HighsInt origin = -1)
-- void addVUB(HighsInt col, HighsInt vubcol, double vubcoef, double vubconstant, double colupperbound,
--             bool colisintegral, HighsInt origin = -1)
function HighsImplications:addVUB(col, vubcol, vubcoef, vubconstant, colupperbound, colisintegral, origin)
    if colisintegral == nil then
        origin = colupperbound
        if origin == nil then origin = -1 end
        return self:addVUB(col, vubcol, vubcoef, vubconstant, self.mipsolver.mipdata_:getDomain().col_upper_[col],
            self.mipsolver:isColIntegral(col), origin)
    end
    if origin == nil then origin = -1 end
    -- assume that VUBs do not have infinite coefficients and infinite constant
    -- terms since such VUBs effectively evaluate to NaN.
    if self:tooManyVarBounds() then return end
    yieldWork = yieldWork + 1
    if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)

    local vub = VarBound.new(vubcoef, vubconstant, origin)

    if colisintegral then
        -- try to strengthen VUB
        self:strengthenVarBound(vub, 1)
        if vub.coef == 0.0 then return end
    end

    -- mipsolver.mipdata_->debugSolution.checkVub(col, vubcol, vubcoef, vubconstant);

    local feastol = self.mipsolver.mipdata_.feastol
    local minBound = vub:minValue()
    if minBound >= colupperbound - feastol then return end

    local entry, inserted = self.vubs[col]:insert_or_get(vubcol, vub)

    if not inserted then
        local currentvub = entry.value_
        local currentMinBound = currentvub:minValue()
        if minBound < currentMinBound - feastol then
            currentvub.coef = vub.coef
            currentvub.constant = vub.constant
            currentvub.origin = vub.origin
        end
    else
        self.numVarBounds = self.numVarBounds + 1
    end

    if origin >= 0 then self.rowToVarBounds[origin]:insert(col, vubcol) end
end

function HighsImplications:addVLB(col, vlbcol, vlbcoef, vlbconstant, collowerbound, colisintegral, origin)
    if colisintegral == nil then
        origin = collowerbound
        if origin == nil then origin = -1 end
        return self:addVLB(col, vlbcol, vlbcoef, vlbconstant, self.mipsolver.mipdata_:getDomain().col_lower_[col],
            self.mipsolver:isColIntegral(col), origin)
    end
    if origin == nil then origin = -1 end
    -- assume that VLBs do not have infinite coefficients and infinite constant
    -- terms since such VLBs effectively evaluate to NaN.
    if self:tooManyVarBounds() then return end
    yieldWork = yieldWork + 1
    if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)

    local vlb = VarBound.new(vlbcoef, vlbconstant, origin)

    if colisintegral then
        -- try to strengthen VLB
        self:strengthenVarBound(vlb, -1)
        if vlb.coef == 0.0 then return end
    end

    -- mipsolver.mipdata_->debugSolution.checkVlb(col, vlbcol, vlbcoef, vlbconstant);

    local feastol = self.mipsolver.mipdata_.feastol
    local maxBound = vlb:maxValue()
    if maxBound <= collowerbound + feastol then return end

    local entry, inserted = self.vlbs[col]:insert_or_get(vlbcol, vlb)

    if not inserted then
        local currentvlb = entry.value_

        local currentMaxBound = currentvlb:maxValue()
        if maxBound > currentMaxBound + feastol then
            currentvlb.coef = vlb.coef
            currentvlb.constant = vlb.constant
            currentvlb.origin = vlb.origin
        end
    else
        self.numVarBounds = self.numVarBounds + 1
    end

    if origin >= 0 then self.rowToVarBounds[origin]:insert(col, vlbcol) end
end

function HighsImplications:reindexRows(nrows, newRowIndex)
    treeVec(self.rowToVarBounds, nrows)
    local rowToVarBounds = self.rowToVarBounds

    for col = 0, self.vlbs.n - 1 do
        if col % 16 == 15 then H.tick() end -- (the port's yield point)
        self.vlbs[col]:for_each(function(vlbCol, vlb)
            if vlb.origin >= 0 then
                vlb.origin = newRowIndex[vlb.origin]
                if vlb.origin >= 0 then rowToVarBounds[vlb.origin]:insert(col, vlbCol) end
            end
        end)
        self.vubs[col]:for_each(function(vubCol, vub)
            if vub.origin >= 0 then
                vub.origin = newRowIndex[vub.origin]
                if vub.origin >= 0 then rowToVarBounds[vub.origin]:insert(col, vubCol) end
            end
        end)
    end
end

function HighsImplications:rebuild(ncols, orig2reducedcol, orig2reducedrow)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local oldvlbs = self.vlbs
    local oldvubs = self.vubs
    self.vlbs = vec()
    self.vubs = vec()

    local oldimplications = self.implications
    self.implications = vec()

    vecClear(self.colsubstituted)
    vecClear(self.hasProbed)
    treeVec(self.reverseImplications, 0)

    treeVec(self.implications, 2 * ncols)
    vecResize(self.hasProbed, 2 * ncols, false)
    treeVec(self.reverseImplications, ncols)
    vecResize(self.colsubstituted, ncols, false)
    vecClear(self.substitutions)
    treeVec(self.vubs, ncols)
    treeVec(self.vlbs, ncols)
    vecClear(self.dualFixProbingBinInds_)
    local flags = self.dualFixProbingBinFlags_
    for i = 0, ncols - 1 do
        if i % 1024 == 1023 then H.tick() end -- (the port's yield point)
        flags[i] = TentativeFixing.new()
    end
    for i = ncols, flags.n - 1 do flags[i] = nil end
    flags.n = ncols
    treeVec(self.rowToVarBounds, mipsolver:numRow())
    self.numImplications = 0
    self.numVarBounds = 0
    local oldncols = oldvubs.n

    self.nextCleanupCall = mipsolver:numNonzero()

    for i = 0, oldncols - 1 do
        if i % 4 == 3 then H.tick() end -- (the port's yield point)
        local newi = orig2reducedcol[i]

        if newi ~= -1 and mipdata.postSolveStack:isColLinearlyTransformable(newi) then
            oldvubs[i]:for_each(function(vubCol, vub)
                local newVubCol = orig2reducedcol[vubCol]
                if newVubCol == -1 then return end

                if not mipdata:getDomain():isBinary(newVubCol) or
                    not mipdata.postSolveStack:isColLinearlyTransformable(newVubCol) then
                    return
                end

                self:addVUB(newi, newVubCol, vub.coef, vub.constant,
                    vub.origin >= 0 and orig2reducedrow[vub.origin] or -1)
            end)

            oldvlbs[i]:for_each(function(vlbCol, vlb)
                local newVlbCol = orig2reducedcol[vlbCol]
                if newVlbCol == -1 then return end

                if not mipdata:getDomain():isBinary(newVlbCol) or
                    not mipdata.postSolveStack:isColLinearlyTransformable(newVlbCol) then
                    return
                end

                self:addVLB(newi, newVlbCol, vlb.coef, vlb.constant,
                    vlb.origin >= 0 and orig2reducedrow[vlb.origin] or -1)
            end)

            if mipdata:getDomain():isBinary(newi) then
                for val = 0, 1 do
                    oldimplications[2 * i + val]:for_each(function(implCol, impl)
                        local newImplCol = orig2reducedcol[implCol]
                        if newImplCol == -1 or not mipdata.postSolveStack:isColLinearlyTransformable(newImplCol) then
                            return
                        end
                        self:addImplication(2 * newi + val, newImplCol, impl)
                    end)
                end
            end
        end
    end
end

function HighsImplications:buildFrom(init)
    -- todo check if this should be done
    local mipdata = self.mipsolver.mipdata_
    local numcol = self.mipsolver:numCol()

    for i = 0, numcol - 1 do
        if i % 4 == 3 then H.tick() end -- (the port's yield point)
        init.vubs[i]:for_each(function(vubCol, vub)
            if not mipdata:getDomain():isBinary(vubCol) then return end
            self:addVUB(i, vubCol, vub.coef, vub.constant, vub.origin)
        end)

        init.vlbs[i]:for_each(function(vlbCol, vlb)
            if not mipdata:getDomain():isBinary(vlbCol) then return end
            self:addVLB(i, vlbCol, vlb.coef, vlb.constant, vlb.origin)
        end)

        if mipdata:getDomain():isBinary(i) then
            for val = 0, 1 do
                init.implications[2 * i + val]:for_each(function(implCol, implic)
                    self:addImplication(2 * i + val, implCol, implic)
                end)
            end
        end
    end
end

function HighsImplications:separateImpliedBounds(lpRelaxation, sol, cutpool, feastol, globaldom, thread_safe)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local inds = vec(0, 0)
    local vals = vec(0.0, 0.0)
    local rhs

    local numboundchgs = 0

    -- first do probing on all candidates that have not been probed yet
    if not mipdata.cliquetable:isFull() and not thread_safe then
        local oldNumQueries = mipdata.cliquetable.numNeighbourhoodQueries
        local oldNumEntries = mipdata.cliquetable:getNumEntries()

        local fracints = lpRelaxation:getFractionalIntegers()
        for k = 0, fracints.n - 1 do
            H.tick() -- (the port's yield point)
            local col = fracints[k].first
            if not (globaldom.col_lower_[col] ~= 0.0 or globaldom.col_upper_[col] ~= 1.0 or
                    (self:probedBefore(col, 0) and self:probedBefore(col, 1))) then
                -- mipsolver.profiling_->start(kMipClockProbingImplications);
                local probing_result
                probing_result, numboundchgs = self:runProbing(col, numboundchgs)
                -- mipsolver.profiling_->stop(kMipClockProbingImplications);
                if probing_result then
                    if globaldom:infeasible() then return end
                end

                if mipdata.cliquetable:isFull() then break end
            end
        end

        local numNewEntries = mipdata.cliquetable:getNumEntries() - oldNumEntries

        self.nextCleanupCall = self.nextCleanupCall - math_max(0, numNewEntries)

        if self.nextCleanupCall < 0 then
            if not mipdata:parallelLockActive() then mipdata.cliquetable:runCliqueMerging(globaldom) end

            self.nextCleanupCall = math_min(mipdata.numCliqueEntriesAfterFirstPresolve,
                mipdata.cliquetable:getNumEntries())
        end

        if not mipdata:parallelLockActive() then mipdata.cliquetable.numNeighbourhoodQueries = oldNumQueries end
    end

    local tryAddCut = function(implCol)
        local viol = sol[inds[0]] * vals[0] + sol[inds[1]] * vals[1] - rhs
        if viol > feastol then
            cutpool:addCut(mipsolver, inds, vals, 2, rhs, not mipsolver:isColContinuous(implCol), false, false, false)
        end
    end

    local fracints = lpRelaxation:getFractionalIntegers()
    for k = 0, fracints.n - 1 do
        if k % 8 == 7 then H.tick() end -- (the port's yield point)
        local col = fracints[k].first
        -- skip non binary variables
        if not (globaldom.col_lower_[col] ~= 0.0 or globaldom.col_upper_[col] ~= 1.0) then
            for val = 0, 1 do
                self.implications[2 * col + val]:for_each(function(implCol, implic)
                    if val == 1 then
                        if implic.ub + feastol < globaldom.col_upper_[implCol] then
                            vals[0] = 1.0
                            inds[0] = implCol
                            vals[1] = globaldom.col_upper_[implCol] - implic.ub
                            inds[1] = col
                            rhs = globaldom.col_upper_[implCol]
                            tryAddCut(implCol)
                        end
                        if implic.lb - feastol > globaldom.col_lower_[implCol] then
                            vals[0] = -1.0
                            inds[0] = implCol
                            vals[1] = implic.lb - globaldom.col_lower_[implCol]
                            inds[1] = col
                            rhs = -globaldom.col_lower_[implCol]
                            tryAddCut(implCol)
                        end
                    else
                        if implic.ub + feastol < globaldom.col_upper_[implCol] then
                            vals[0] = 1.0
                            inds[0] = implCol
                            vals[1] = implic.ub - globaldom.col_upper_[implCol]
                            inds[1] = col
                            rhs = implic.ub
                            tryAddCut(implCol)
                        end
                        if implic.lb - feastol > globaldom.col_lower_[implCol] then
                            vals[0] = -1.0
                            inds[0] = implCol
                            vals[1] = globaldom.col_lower_[implCol] - implic.lb
                            inds[1] = col
                            rhs = -implic.lb
                            tryAddCut(implCol)
                        end
                    end
                end)
            end
        end
    end
end

function HighsImplications:cleanupVarbounds(col)
    local domain = self.mipsolver.mipdata_:getDomain()
    local ub = domain.col_upper_[col]
    local lb = domain.col_lower_[col]

    if ub == lb then
        local numVubs = 0
        self.vubs[col]:for_each(function() numVubs = numVubs + 1 end)
        local numVlbs = 0
        self.vlbs[col]:for_each(function() numVlbs = numVlbs + 1 end)
        self.numVarBounds = self.numVarBounds - (numVubs + numVlbs)
        self.vlbs[col]:clear()
        self.vubs[col]:clear()
        return
    end

    local delVbds = vec()

    self.vubs[col]:for_each(function(vubCol, vub)
        yieldWork = yieldWork + 1
        if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local redundant, infeasible = self:cleanupVub(col, vubCol, vub, ub)
        if redundant then vecPush(delVbds, vubCol) end
        if infeasible then return end
    end)

    for k = 0, delVbds.n - 1 do self.vubs[col]:erase(delVbds[k]) end
    self.numVarBounds = self.numVarBounds - delVbds.n
    vecClear(delVbds)

    self.vlbs[col]:for_each(function(vlbCol, vlb)
        yieldWork = yieldWork + 1
        if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local redundant, infeasible = self:cleanupVlb(col, vlbCol, vlb, lb)
        if redundant then vecPush(delVbds, vlbCol) end
        if infeasible then return end
    end)

    for k = 0, delVbds.n - 1 do self.vlbs[col]:erase(delVbds[k]) end
    self.numVarBounds = self.numVarBounds - delVbds.n
end

function HighsImplications:redundantVlb(vlb, lb) return vlb:maxValue() <= lb + self.mipsolver.mipdata_.feastol end

function HighsImplications:redundantVub(vub, ub) return vub:minValue() >= ub - self.mipsolver.mipdata_.feastol end

-- bool tightenVlb(VarBound& vlb, double lb) const: vlb is changed in place
function HighsImplications:tightenVlb(vlb, lb)
    if self:redundantVlb(vlb, lb) or vlb:minValue() >= lb - self.mipsolver.mipdata_.epsilon then return false end
    local newcoef = (lb - HighsCDouble.new(vlb:maxValue())):double()
    if vlb.coef < 0 then
        vlb.coef = newcoef
    else
        vlb.constant = lb
        vlb.coef = -newcoef
    end
    return true
end

function HighsImplications:tightenVub(vub, ub)
    if self:redundantVub(vub, ub) or vub:maxValue() <= ub + self.mipsolver.mipdata_.epsilon then return false end
    local newcoef = (ub - HighsCDouble.new(vub:minValue())):double()
    if vub.coef > 0 then
        vub.coef = newcoef
    else
        vub.constant = ub
        vub.coef = -newcoef
    end
    return true
end

-- void cleanupVlb(HighsInt col, HighsInt vlbCol, VarBound& vlb, double lb, bool& redundant, bool& infeasible,
--                 bool allowBoundChanges = true) const: returns redundant, infeasible
function HighsImplications:cleanupVlb(col, vlbCol, vlb, lb, allowBoundChanges)
    if allowBoundChanges == nil then allowBoundChanges = true end
    -- initialize
    local redundant = false
    local infeasible = false

    -- return if there is no variable bound
    if vlbCol == -1 then return redundant, infeasible end

    -- check variable lower bound
    -- mipsolver.mipdata_->debugSolution.checkVlb(col, vlbCol, vlb.coef, vlb.constant);

    local mipdata = self.mipsolver.mipdata_
    if self:redundantVlb(vlb, lb) then
        -- variable bound is redundant
        redundant = true
    elseif self:tightenVlb(vlb, lb) then
        -- coefficient can be tightened
        -- check tightened variable lower bound
        -- mipsolver.mipdata_->debugSolution.checkVlb(col, vlbCol, vlb.coef, vlb.constant);
    elseif allowBoundChanges and vlb:minValue() > lb + mipdata.epsilon then
        mipdata:getDomain():changeBound(H.HighsBoundType.kLower, col, vlb:minValue(),
            H.HighsDomain.Reason.unspecified())
        infeasible = mipdata:getDomain():infeasible()
    end
    return redundant, infeasible
end

function HighsImplications:cleanupVub(col, vubCol, vub, ub, allowBoundChanges)
    if allowBoundChanges == nil then allowBoundChanges = true end
    -- initialize
    local redundant = false
    local infeasible = false

    -- return if there is no variable bound
    if vubCol == -1 then return redundant, infeasible end

    -- check variable upper bound
    -- mipsolver.mipdata_->debugSolution.checkVub(col, vubCol, vub.coef, vub.constant);

    local mipdata = self.mipsolver.mipdata_
    if self:redundantVub(vub, ub) then
        -- variable bound is redundant
        redundant = true
    elseif self:tightenVub(vub, ub) then
        -- coefficient can be tightened
        -- check tightened variable upper bound
        -- mipsolver.mipdata_->debugSolution.checkVub(col, vubCol, vub.coef, vub.constant);
    elseif allowBoundChanges and vub:maxValue() < ub - mipdata.epsilon then
        mipdata:getDomain():changeBound(H.HighsBoundType.kUpper, col, vub:maxValue(),
            H.HighsDomain.Reason.unspecified())
        infeasible = mipdata:getDomain():infeasible()
    end
    return redundant, infeasible
end

function HighsImplications:applyImplications(domain, col, val)
    local HighsBoundType = H.HighsBoundType
    local Reason = H.HighsDomain.Reason
    local kContinuous = H.HighsVarType.kContinuous
    local visited = 0 -- (passes since the last yield point)
    -- domain is the HighsDomain whose changeBound calls this (its only
    -- caller): its isFixed, infeasible, feastol and variableType are read as
    -- their bodies, feastol() once (mipdata_.feastol, which nothing here
    -- changes); variableType goes to mipsolver:variableType as it does
    local feastol = domain:feastol()
    local mipsolver = domain.mipsolver
    local col_lower_, col_upper_ = domain.col_lower_, domain.col_upper_
    -- Reason::cliqueTable(col, val), the same for every change below: one
    -- table for them all (a Reason is never changed after it is made)
    local reason = Reason.cliqueTable(col, val)
    local checkImplication = function(implcol, implic)
        visited = visited + 1
        if visited % 16 == 0 then H.tick() end -- (the port's yield point)
        if col_lower_[implcol] == col_upper_[implcol] then return false end -- domain:isFixed(implcol)
        local isint = mipsolver:variableType(implcol) ~= kContinuous
        -- Directly change bounds on all integer columns. Only change continuous
        -- columns that fix the column, as changing their domains risks
        -- suppressing further bound changes found in propagation, e.g.,
        -- change [0, 100] -> [0, 50], propagation could tighten to [0, 48], but
        -- such a tightening would not be applied due to min boundRange improvement.
        if (not isint and implic.lb > col_upper_[implcol] - feastol) or
            (isint and implic.lb > col_lower_[implcol] + feastol) then
            domain:changeBound(HighsBoundType.kLower, implcol, implic.lb, reason)
            if domain.infeasible_ then return true end
        end
        if (not isint and implic.ub < col_lower_[implcol] + feastol) or
            (isint and implic.ub < col_upper_[implcol] - feastol) then
            domain:changeBound(HighsBoundType.kUpper, implcol, implic.ub, reason)
        end
        return domain.infeasible_
    end

    self.implications[2 * col + val]:for_each(checkImplication)
end
