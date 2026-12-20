-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkDualRHS.h and HEkkDualRHS.cpp, HiGHS 1.16.0. MIT licence.
--
-- The class HEkkDualRHS: the primal values of the basic variables in the dual
-- simplex, their infeasibilities and the choice of the row to leave the basis
-- (CHUZR).
--
--   local dual_rhs = H.HEkkDualRHS.new(ekk)
--
-- How the port carries the C++ over:
--
--   * The row a choice finds, which the C++ writes through a pointer, is
--     returned (PORTING.md): `row_out = dual_rhs:chooseNormal()`. The choice
--     of several rows fills the vector chIndex in place and returns the count:
--     `chCount = dual_rhs:chooseMultiGlobal(chIndex, chLimit)`, and the same
--     for chooseMultiHyperGraphAuto and chooseMultiHyperGraphPart.
--   * workMark (std::vector<HighsBool>) holds booleans.
--   * pdqsort on pairs is a sort by first, then second; the pairs are
--     distinct, so any sort gives HiGHS's order. nth_element is a sort of the
--     range: its result is one that nth_element may give, and the value at
--     the nth place, the only one read, is the same for every such result.
--   * The timers and the report of assessOptimality are dropped (PORTING.md,
--     "No output").
local H = LibILP.highs

local vecResize, vecAssign = H.vecResize, H.vecAssign
local abs, floor = math.abs, math.floor
local stdmax, stdmin = H.stdmax, H.stdmin

local kHighsZero = H.kHighsZero
local kExcessivePrimalValue = H.kExcessivePrimalValue

local function pairLess(a, b)
    return a.first < b.first or (a.first == b.first and a.second < b.second)
end

local HEkkDualRHS = {}
HEkkDualRHS.__index = HEkkDualRHS
H.HEkkDualRHS = HEkkDualRHS

function HEkkDualRHS.new(simplex)
    return setmetatable({
        ekk_instance_ = simplex,

        workCutoff = 0, -- Limit for row to be in list with greatest primal infeasibilities
        workCount = 0, -- Number of rows in list with greatest primal infeasibilities
        workMark = H.vec(), -- Flag set if row is in list of those with greatest primal infeasibilities
        workIndex = H.vec(), -- List of rows with greatest primal infeasibilities
        work_infeasibility = H.vec(),

        partNum = 0,
        partNumRow = 0,
        partNumCol = 0,
        partNumCut = 0,
        partSwitch = 0,
        workPartition = H.vec(),
        analysis = nil,
    }, HEkkDualRHS)
end

function HEkkDualRHS:setup()
    local ekk_instance_ = self.ekk_instance_
    local numRow = ekk_instance_.lp_.num_row_
    vecResize(self.workMark, numRow, false)
    vecResize(self.workIndex, numRow)
    vecResize(self.work_infeasibility, numRow)
    self.partNum = 0
    self.partSwitch = 0
    self.analysis = ekk_instance_.analysis_
end

-- chIndex = dual_rhs:chooseNormal()
function HEkkDualRHS:chooseNormal()
    -- Moved the following to the top to avoid starting the clock for a trivial
    -- call. NB Must still call HighsInt to maintain sequence of random numbers
    -- for code reproducibility!! Never mind if we're not timing the random number
    -- call!!
    -- HighsInt random = ekk_instance_.random_.integer();
    local workCount = self.workCount
    if workCount == 0 then return -1 end

    -- (HiGHS starts the clock ChuzrDualClock unless it is running)
    local ekk_instance_ = self.ekk_instance_
    local work_infeasibility = self.work_infeasibility
    local edge_weight = ekk_instance_.dual_edge_weight_
    local chIndex
    if workCount < 0 then
        -- DENSE mode
        local numRow = -workCount
        local randomStart = ekk_instance_.random_:integer(numRow)
        local bestMerit = 0
        local bestIndex = -1
        for section = 0, 1 do
            local start = (section == 0) and randomStart or 0
            local end_ = (section == 0) and numRow or randomStart
            for iRow = start, end_ - 1 do
                if work_infeasibility[iRow] > kHighsZero then
                    local myInfeas = work_infeasibility[iRow]
                    local myWeight = edge_weight[iRow]
                    if bestMerit * myWeight < myInfeas then
                        bestMerit = myInfeas / myWeight
                        bestIndex = iRow
                    end
                end
            end
        end
        chIndex = bestIndex
    else
        -- SPARSE mode
        local randomStart = ekk_instance_.random_:integer(workCount)
        local bestMerit = 0
        local bestIndex = -1
        local workIndex = self.workIndex
        for section = 0, 1 do
            local start = (section == 0) and randomStart or 0
            local end_ = (section == 0) and workCount or randomStart
            for i = start, end_ - 1 do
                local iRow = workIndex[i]
                if work_infeasibility[iRow] > kHighsZero then
                    local myInfeas = work_infeasibility[iRow]
                    local myWeight = edge_weight[iRow]
                    if bestMerit * myWeight < myInfeas then
                        bestMerit = myInfeas / myWeight
                        bestIndex = iRow
                    end
                end
            end
        end

        local createListAgain = false
        if bestIndex == -1 then
            createListAgain = self.workCutoff > 0
        elseif bestMerit <= self.workCutoff * 0.99 then
            createListAgain = true
        end
        if createListAgain then
            self:createInfeasList(0)
            bestIndex = self:chooseNormal()
        end
        chIndex = bestIndex
    end
    -- (HiGHS stops the clock if it started it)
    return chIndex
end

-- chCount = dual_rhs:chooseMultiGlobal(chIndex, chLimit)
function HEkkDualRHS:chooseMultiGlobal(chIndex, chLimit)
    local ekk_instance_ = self.ekk_instance_
    for i = 0, chLimit - 1 do chIndex[i] = -1 end

    local chooseCHECK = chLimit * 2
    -- vector<pair<double, HighsInt>> setP, as a list of { first = , second = } from 1
    local setP = {}

    local work_infeasibility = self.work_infeasibility
    local edge_weight = ekk_instance_.dual_edge_weight_
    local workCount = self.workCount
    local function consider(iRow, cutoffMerit)
        if work_infeasibility[iRow] > kHighsZero then
            local myInfeas = work_infeasibility[iRow]
            local myWeight = edge_weight[iRow]
            if cutoffMerit * myWeight < myInfeas then
                -- Save
                setP[#setP + 1] = { first = -myInfeas / myWeight, second = iRow }
                -- Shrink
                if #setP >= chooseCHECK then
                    table.sort(setP, pairLess)
                    for k = #setP, chLimit + 1, -1 do setP[k] = nil end
                    cutoffMerit = -setP[#setP].first
                end
            end
        end
        return cutoffMerit
    end
    if workCount < 0 then
        -- DENSE mode
        local numRow = -workCount
        local randomStart = ekk_instance_.random_:integer(numRow)
        local cutoffMerit = 0
        -- Now
        for section = 0, 1 do
            local start = (section == 0) and randomStart or 0
            local end_ = (section == 0) and numRow or randomStart
            for iRow = start, end_ - 1 do
                -- Was
                --    for (HighsInt iRow = 0; iRow < numRow; iRow++) {
                -- Continue
                cutoffMerit = consider(iRow, cutoffMerit)
            end
        end
    else
        -- SPARSE Mode
        local randomStart
        if workCount ~= 0 then
            randomStart = ekk_instance_.random_:integer(workCount)
        else
            -- workCount = 0
            randomStart = 0
        end
        local cutoffMerit = 0
        local workIndex = self.workIndex
        -- Now
        for section = 0, 1 do
            local start = (section == 0) and randomStart or 0
            local end_ = (section == 0) and workCount or randomStart
            for i = start, end_ - 1 do
                -- Was
                --    for (HighsInt i = 0; i < workCount; i++) {
                -- Continue
                cutoffMerit = consider(workIndex[i], cutoffMerit)
            end
        end
    end

    -- Store the setP
    table.sort(setP, pairLess)
    for k = #setP, chLimit + 1, -1 do setP[k] = nil end
    local chCount = #setP
    for i = 0, #setP - 1 do chIndex[i] = setP[i + 1].second end
    return chCount
end

-- chCount = dual_rhs:chooseMultiHyperGraphAuto(chIndex, chLimit)
function HEkkDualRHS:chooseMultiHyperGraphAuto(chIndex, chLimit)
    -- Automatically decide to use partition or not
    if self.partSwitch ~= 0 then
        return self:chooseMultiHyperGraphPart(chIndex, chLimit)
    else
        return self:chooseMultiGlobal(chIndex, chLimit)
    end
end

-- chCount = dual_rhs:chooseMultiHyperGraphPart(chIndex, chLimit)
function HEkkDualRHS:chooseMultiHyperGraphPart(chIndex, chLimit)
    local ekk_instance_ = self.ekk_instance_
    -- Force to use partition method, unless doesn't exist
    if self.partNum ~= chLimit then
        local chCount = self:chooseMultiGlobal(chIndex, chLimit)
        self.partSwitch = 0
        return chCount
    end

    -- Initialise
    for i = 0, chLimit - 1 do chIndex[i] = -1 end
    local chCount = 0

    local work_infeasibility = self.work_infeasibility
    local workPartition = self.workPartition
    local edge_weight = ekk_instance_.dual_edge_weight_
    local workCount = self.workCount
    if workCount < 0 then
        -- DENSE mode
        local numRow = -workCount
        local randomStart = ekk_instance_.random_:integer(numRow)
        local bestMerit = H.vecNew(chLimit, 0)
        local bestIndex = H.vecNew(chLimit, -1)
        for section = 0, 1 do
            local start = (section == 0) and randomStart or 0
            local end_ = (section == 0) and numRow or randomStart
            for iRow = start, end_ - 1 do
                if work_infeasibility[iRow] > kHighsZero then
                    local iPart = workPartition[iRow]
                    local myInfeas = work_infeasibility[iRow]
                    local myWeight = edge_weight[iRow]
                    if bestMerit[iPart] * myWeight < myInfeas then
                        bestMerit[iPart] = myInfeas / myWeight
                        bestIndex[iPart] = iRow
                    end
                end
            end
        end
        local count = 0
        for i = 0, chLimit - 1 do
            if bestIndex[i] ~= -1 then
                chIndex[count] = bestIndex[i]
                count = count + 1
            end
        end
        chCount = count
    else
        -- SPARSE mode
        if workCount == 0 then return chCount end

        local randomStart = ekk_instance_.random_:integer(workCount)
        local bestMerit = H.vecNew(chLimit, 0)
        local bestIndex = H.vecNew(chLimit, -1)
        local workIndex = self.workIndex
        for section = 0, 1 do
            local start = (section == 0) and randomStart or 0
            local end_ = (section == 0) and workCount or randomStart
            for i = start, end_ - 1 do
                local iRow = workIndex[i]
                if work_infeasibility[iRow] > kHighsZero then
                    local iPart = workPartition[iRow]
                    local myInfeas = work_infeasibility[iRow]
                    local myWeight = edge_weight[iRow]
                    if bestMerit[iPart] * myWeight < myInfeas then
                        bestMerit[iPart] = myInfeas / myWeight
                        bestIndex[iPart] = iRow
                    end
                end
            end
        end
        local count = 0
        for i = 0, chLimit - 1 do
            if bestIndex[i] ~= -1 then
                chIndex[count] = bestIndex[i]
                count = count + 1
            end
        end
        chCount = count
    end
    return chCount
end

function HEkkDualRHS:updatePrimal(column, theta)
    local ekk_instance_ = self.ekk_instance_
    local info_ = ekk_instance_.info_
    local numRow = ekk_instance_.lp_.num_row_
    local columnCount = column.count
    local variable_index = column.index
    local columnArray = column.array

    local baseLower = info_.baseLower_
    local baseUpper = info_.baseUpper_
    local Tp = ekk_instance_.options_.primal_feasibility_tolerance
    local baseValue = info_.baseValue_
    local work_infeasibility = self.work_infeasibility
    local store_squared = info_.store_squared_primal_infeasibility

    local num_excessive_primal = 0
    local updatePrimal_inDense = columnCount < 0 or columnCount > 0.4 * numRow

    local to_entry = updatePrimal_inDense and numRow or columnCount
    for iEntry = 0, to_entry - 1 do
        local iRow = updatePrimal_inDense and iEntry or variable_index[iEntry]
        baseValue[iRow] = baseValue[iRow] - theta * columnArray[iRow]
        -- @primal_infeasibility calculation
        local value = baseValue[iRow]
        local lower = baseLower[iRow]
        local upper = baseUpper[iRow]
        local primal_infeasibility = 0
        if value < lower - Tp then
            primal_infeasibility = lower - value
        elseif value > upper + Tp then
            primal_infeasibility = value - upper
        end
        if store_squared then
            work_infeasibility[iRow] = primal_infeasibility * primal_infeasibility
        else
            work_infeasibility[iRow] = abs(primal_infeasibility)
        end
        if baseValue[iRow] <= -kExcessivePrimalValue or baseValue[iRow] >= kExcessivePrimalValue then
            num_excessive_primal = num_excessive_primal + 1
        end
    end
    -- Flag detection of excessive values in return
    if num_excessive_primal ~= 0 then return false end
    return true
end

function HEkkDualRHS:updatePivots(iRow, value)
    -- Update the primal value for the row (iRow) where the basis change
    -- has occurred, and set the corresponding primal infeasibility
    -- value in work_infeasibility
    --
    local ekk_instance_ = self.ekk_instance_
    local info_ = ekk_instance_.info_
    local Tp = ekk_instance_.options_.primal_feasibility_tolerance
    info_.baseValue_[iRow] = value
    -- @primal_infeasibility calculation
    local lower = info_.baseLower_[iRow]
    local upper = info_.baseUpper_[iRow]
    local primal_infeasibility = 0
    if value < lower - Tp then
        primal_infeasibility = lower - value
    elseif value > upper + Tp then
        primal_infeasibility = value - upper
    end
    if info_.store_squared_primal_infeasibility then
        self.work_infeasibility[iRow] = primal_infeasibility * primal_infeasibility
    else
        self.work_infeasibility[iRow] = abs(primal_infeasibility)
    end
end

function HEkkDualRHS:updateInfeasList(column)
    local columnCount = column.count
    local variable_index = column.index

    -- DENSE mode: disabled
    local workCount = self.workCount
    if workCount < 0 then return end

    local edge_weight = self.ekk_instance_.dual_edge_weight_
    local workMark, workIndex, work_infeasibility = self.workMark, self.workIndex, self.work_infeasibility
    if self.workCutoff <= 0 then
        -- The regular sparse way
        for i = 0, columnCount - 1 do
            local iRow = variable_index[i]
            if not workMark[iRow] then
                if work_infeasibility[iRow] ~= 0 then
                    workIndex[workCount] = iRow
                    workCount = workCount + 1
                    workMark[iRow] = true
                end
            end
        end
    else
        -- The hyper sparse way
        local workCutoff = self.workCutoff
        for i = 0, columnCount - 1 do
            local iRow = variable_index[i]
            if not workMark[iRow] then
                if work_infeasibility[iRow] > edge_weight[iRow] * workCutoff then
                    workIndex[workCount] = iRow
                    workCount = workCount + 1
                    workMark[iRow] = true
                end
            end
        end
    end
    self.workCount = workCount
end

function HEkkDualRHS:createArrayOfPrimalInfeasibilities()
    local ekk_instance_ = self.ekk_instance_
    local info_ = ekk_instance_.info_
    local numRow = ekk_instance_.lp_.num_row_
    local baseValue = info_.baseValue_
    local baseLower = info_.baseLower_
    local baseUpper = info_.baseUpper_
    local Tp = ekk_instance_.options_.primal_feasibility_tolerance
    local work_infeasibility = self.work_infeasibility
    local store_squared = info_.store_squared_primal_infeasibility
    for i = 0, numRow - 1 do
        -- @primal_infeasibility calculation
        local value = baseValue[i]
        local lower = baseLower[i]
        local upper = baseUpper[i]
        local primal_infeasibility = 0
        if value < lower - Tp then
            primal_infeasibility = lower - value
        elseif value > upper + Tp then
            primal_infeasibility = value - upper
        end
        if store_squared then
            work_infeasibility[i] = primal_infeasibility * primal_infeasibility
        else
            work_infeasibility[i] = abs(primal_infeasibility)
        end
    end
end

function HEkkDualRHS:createInfeasList(columnDensity)
    local ekk_instance_ = self.ekk_instance_
    local numRow = ekk_instance_.lp_.num_row_
    local dwork = ekk_instance_.scattered_dual_edge_weight_
    local workMark, workIndex, work_infeasibility = self.workMark, self.workIndex, self.work_infeasibility

    -- 1. Build the full list
    for iRow = 0, numRow - 1 do workMark[iRow] = false end
    local workCount = 0
    self.workCutoff = 0
    for iRow = 0, numRow - 1 do
        if work_infeasibility[iRow] ~= 0 then
            workMark[iRow] = true
            workIndex[workCount] = iRow
            workCount = workCount + 1
        end
    end

    -- 2. See if it worth to try to go sparse
    --    (Many candidates, really sparse RHS)
    local edge_weight = ekk_instance_.dual_edge_weight_
    if workCount > stdmax(numRow * 0.01, 500.0) and columnDensity < 0.05 then
        local icutoff = floor(stdmax(workCount * 0.001, 500.0))
        local maxMerit = 0
        local iPut = 0
        for iRow = 0, numRow - 1 do
            if workMark[iRow] then
                local myMerit = work_infeasibility[iRow] / edge_weight[iRow]
                if maxMerit < myMerit then maxMerit = myMerit end
                dwork[iPut] = -myMerit
                iPut = iPut + 1
            end
        end
        -- nth_element(dwork, dwork + icutoff, dwork + workCount): the range is sorted
        do
            local buffer = {}
            for i = 0, workCount - 1 do buffer[i + 1] = dwork[i] end
            table.sort(buffer)
            for i = 0, workCount - 1 do dwork[i] = buffer[i + 1] end
        end
        local cutMerit = -dwork[icutoff]
        self.workCutoff = stdmin(maxMerit * 0.99999, cutMerit * 1.00001)
        local workCutoff = self.workCutoff

        -- Create again
        for iRow = 0, numRow - 1 do workMark[iRow] = false end
        workCount = 0
        for iRow = 0, numRow - 1 do
            if work_infeasibility[iRow] >= edge_weight[iRow] * workCutoff then
                workIndex[workCount] = iRow
                workCount = workCount + 1
                workMark[iRow] = true
            end
        end

        -- Reduce by drop smaller
        if workCount > icutoff * 1.5 then
            -- Firstly take up "icutoff" number of elements
            local fullCount = workCount
            workCount = icutoff
            for i = icutoff, fullCount - 1 do
                local iRow = workIndex[i]
                if work_infeasibility[iRow] > edge_weight[iRow] * cutMerit then
                    workIndex[workCount] = iRow
                    workCount = workCount + 1
                else
                    workMark[iRow] = false
                end
            end
        end
    end

    -- 3. If there are still too many candidates: disable them
    if workCount > 0.2 * numRow then
        workCount = -numRow
        self.workCutoff = 0
    end
    self.workCount = workCount
end

function HEkkDualRHS:assessOptimality()
    local ekk_instance_ = self.ekk_instance_
    local num_work_infeasibilities = 0
    local max_work_infeasibility = 0
    local num_row = ekk_instance_.lp_.num_row_
    local work_infeasibility = self.work_infeasibility
    for iRow = 0, num_row - 1 do
        if work_infeasibility[iRow] > kHighsZero then
            num_work_infeasibilities = num_work_infeasibilities + 1
            max_work_infeasibility = stdmax(work_infeasibility[iRow], max_work_infeasibility)
        end
    end
    ekk_instance_:computeSimplexPrimalInfeasible()
    -- (HiGHS reports the infeasibilities here when there are work infeasibilities but no primal ones)
end
