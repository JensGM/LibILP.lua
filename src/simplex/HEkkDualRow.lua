-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkDualRow.h and HEkkDualRow.cpp, HiGHS 1.16.0. MIT licence.
--
-- The class HEkkDualRow: the pivotal row of the dual simplex, packed, and the
-- (bound-flipping) ratio test that chooses the variable to enter the basis.
--
--   local dual_row = H.HEkkDualRow.new(ekk)
--
-- How the port carries the C++ over:
--
--   * The pointers into HEkk (workMove, workDual, workRange, work_devex_index,
--     workNumTotPermutation) are the vectors of HEkk themselves, which HEkk
--     never replaces (simplex/HEkk.lua), so they stay valid when HEkk resizes
--     them; analysis is HEkk's analysis_.
--   * workData, original_workData and sorted_workData are vectors of pairs
--     { first = iCol, second = value } (PORTING.md, std::pair). Each slot holds
--     its own table: a swap exchanges the tables, make_pair into a slot sets
--     its fields.
--   * freeList, a std::set<HighsInt>, is a table with the members as keys and
--     their number in `size`: clear, insert, erase, count and empty are its
--     methods. Nothing that iterates over it depends on the order.
--   * chooseFinalLargeAlpha returns breakIndex, breakGroup (its reference
--     arguments, PORTING.md); the others keep their signatures.
--   * pdqsort on the pairs is H.pdqsort, by first, then second (the pairs
--     are distinct, so any sort gives HiGHS's order).
--   * The timers and the reports that only print (debugReportBfrtVar, the
--     debugDualChuzcFail* calls of HSimplexDebug) are dropped (PORTING.md,
--     "No output"); assert() is not carried over.
local H = LibILP.highs

local HighsCDouble = H.HighsCDouble
local vecResize, vecPush, vecClear, vecAssign = H.vecResize, H.vecPush, H.vecClear, H.vecAssign
local abs, max, min = math.abs, math.max, math.min
local stdmax, stdmin = H.stdmax, H.stdmin
local highs_isInfinity = H.highs_isInfinity

local kHighsInf = H.kHighsInf

-- HEkkDualRow.h
H.kInitialTotalChange = 1e-12
H.kInitialRemainTheta = 1e100
H.kMaxSelectTheta = 1e18
local kInitialTotalChange = H.kInitialTotalChange
local kInitialRemainTheta = H.kInitialRemainTheta
local kMaxSelectTheta = H.kMaxSelectTheta

-- std::set<HighsInt>
local IntSet = {}
IntSet.__index = IntSet
local function newIntSet() return setmetatable({ member = {}, size = 0 }, IntSet) end
function IntSet:clear()
    self.member = {}
    self.size = 0
end
function IntSet:empty() return self.size == 0 end
function IntSet:count(i) return self.member[i] and 1 or 0 end
function IntSet:insert(i)
    if not self.member[i] then
        self.member[i] = true
        self.size = self.size + 1
    end
end
function IntSet:erase(i)
    if self.member[i] then
        self.member[i] = nil
        self.size = self.size - 1
    end
end

-- A vector of pairs resized to n, every slot with a table of its own
local function resizePairs(v, n)
    for i = v.n, n - 1 do
        if i % 1024 == 1023 then H.tick() end -- (the port's yield point)
        if v[i] == nil then v[i] = { first = 0, second = 0 } end
    end
    v.n = n
end

-- v = w for vectors of pairs: copies of the pairs
local function assignPairs(v, w)
    resizePairs(v, w.n)
    for i = 0, w.n - 1 do
        v[i].first = w[i].first
        v[i].second = w[i].second
    end
end

-- pdqsort(v.begin(), v.begin() + count): H.pdqsort, which yields while it sorts
local function sortPairs(v, count) H.pdqsort(v, 0, count) end

local HEkkDualRow = {}
HEkkDualRow.__index = HEkkDualRow
H.HEkkDualRow = HEkkDualRow

function HEkkDualRow.new(simplex)
    return setmetatable({
        ekk_instance_ = simplex,

        workSize = -1, -- Size of the HEkkDualRow slice: Initialise it
        workNumTotPermutation = nil, -- ekk_instance_.info_.numTotPermutation_
        workMove = nil, -- ekk_instance_.basis_.nonbasicMove_
        workDual = nil, -- ekk_instance_.info_.workDual_
        workRange = nil, -- ekk_instance_.info_.workRange_
        work_devex_index = nil, -- ekk_instance_.info_.devex_index_

        freeList = newIntSet(), -- Freelist itself

        packCount = 0, -- number of packed indices/values
        packIndex = H.vec(), -- Packed indices
        packValue = H.vec(), -- Packed values

        computed_edge_weight = 0.,

        workDelta = 0., -- Local copy of dual.delta_primal
        workAlpha = 0., -- Original copy of pivotal computed row-wise
        workTheta = 0., -- Original copy of dual step workDual[workPivot] / workAlpha
        workPivot = 0, -- Index of the column entering the basis
        workCount = 0, -- Number of BFRT flips

        workData = H.vec(), -- Index-Value pairs for ratio test
        workGroup = H.vec(), -- Pointers into workData for degenerate nodes in BFRT

        alt_workCount = 0,
        original_workData = H.vec(),
        sorted_workData = H.vec(),
        alt_workGroup = H.vec(),

        analysis = nil,
    }, HEkkDualRow)
end

function HEkkDualRow:setupSlice(size)
    local ekk_instance_ = self.ekk_instance_
    self.workSize = size
    self.workMove = ekk_instance_.basis_.nonbasicMove_
    self.workDual = ekk_instance_.info_.workDual_
    self.workRange = ekk_instance_.info_.workRange_
    self.work_devex_index = ekk_instance_.info_.devex_index_

    -- Allocate spaces
    self.packCount = 0
    vecResize(self.packIndex, self.workSize)
    vecResize(self.packValue, self.workSize)

    self.workCount = 0
    resizePairs(self.workData, self.workSize)
    self.analysis = ekk_instance_.analysis_
end

function HEkkDualRow:setup()
    -- Setup common vectors
    local ekk_instance_ = self.ekk_instance_
    local numTot = ekk_instance_.lp_.num_col_ + ekk_instance_.lp_.num_row_
    self:setupSlice(numTot)
    self.workNumTotPermutation = ekk_instance_.info_.numTotPermutation_

    -- deleteFreelist() is being called in Phase 1 and Phase 2 since
    -- it's in updatePivots(), but create_Freelist() is only called in
    -- Phase 2. Hence freeList is not initialised when freeList.empty()
    -- is used in deleteFreelist(), clear freeList now.
    self.freeList:clear()
end

function HEkkDualRow:clear()
    self.packCount = 0
    self.workCount = 0
end

function HEkkDualRow:chooseMakepack(row, offset)
    -- Pack the indices and values for the row
    --
    -- Offset of numCol is used when packing row_ep
    local rowCount = row.count
    local rowIndex = row.index
    local rowArray = row.array
    local packIndex, packValue = self.packIndex, self.packValue
    local packCount = self.packCount
    for i = 0, rowCount - 1 do
        if i % 512 == 511 then H.tick() end -- (the port's yield point)
        local index = rowIndex[i]
        local value = rowArray[index]
        packIndex[packCount] = index + offset
        packValue[packCount] = value
        packCount = packCount + 1
    end
    self.packCount = packCount
end

function HEkkDualRow:choosePossible()
    -- Determine the possible variables - candidates for CHUZC
    -- TODO: Check with Qi what this is doing
    local ekk_instance_ = self.ekk_instance_
    local update_count = ekk_instance_.info_.update_count
    local Ta = update_count < 10 and 1e-9 or (update_count < 20 and 3e-8 or 1e-6)
    local Td = ekk_instance_.options_.dual_feasibility_tolerance
    local move_out = self.workDelta < 0 and -1 or 1
    local workTheta = kHighsInf
    local workCount = 0
    local packIndex, packValue = self.packIndex, self.packValue
    local workMove, workDual, workData = self.workMove, self.workDual, self.workData

    for i = 0, self.packCount - 1 do
        if i % 512 == 511 then H.tick() end -- (the port's yield point)
        local iCol = packIndex[i]
        local move = workMove[iCol]
        local alpha = packValue[i] * move_out * move
        if alpha > Ta then
            local pair = workData[workCount]
            pair.first = iCol
            pair.second = alpha
            workCount = workCount + 1
            local relax = workDual[iCol] * move + Td
            if workTheta * alpha > relax then workTheta = relax / alpha end
        end
    end
    self.workTheta = workTheta
    self.workCount = workCount
end

function HEkkDualRow:chooseJoinpack(otherRow)
    -- Join pack of possible candidates in this row with possible
    -- candidates in otherRow
    local otherCount = otherRow.workCount
    local otherData = otherRow.workData
    local workData = self.workData
    local workCount = self.workCount
    for i = 0, otherCount - 1 do
        local pair = workData[workCount + i]
        pair.first = otherData[i].first
        pair.second = otherData[i].second
    end
    self.workCount = workCount + otherCount
    self.workTheta = stdmin(self.workTheta, otherRow.workTheta)
end

function HEkkDualRow:chooseFinal()
    -- Chooses the entering variable via BFRT and EXPAND
    --
    -- It will
    -- (1) reduce the candidates as a small collection
    -- (2) choose by BFRT by going over break points
    -- (3) choose final by alpha
    -- (4) determine final flip variables
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local workData, workMove, workDual, workRange = self.workData, self.workMove, self.workDual, self.workRange

    -- 1. Reduce by large step BFRT
    local fullCount = self.workCount
    local workCount = 0
    local totalChange = 0
    local totalDelta = abs(self.workDelta)
    local selectTheta = 10 * self.workTheta + 1e-7
    while true do
        H.tick() -- (the port's yield point)
        for i = workCount, fullCount - 1 do
            local iCol = workData[i].first
            local alpha = workData[i].second
            local tight = workMove[iCol] * workDual[iCol]
            if alpha * selectTheta >= tight then
                workData[workCount], workData[i] = workData[i], workData[workCount]
                workCount = workCount + 1
                totalChange = totalChange + workRange[iCol] * alpha
            end
        end
        selectTheta = selectTheta * 10
        if totalChange >= totalDelta or workCount == fullCount then break end
    end
    self.workCount = workCount
    -- 2. Choose by small step BFRT

    local use_quad_sort = false
    local use_heap_sort = false
    -- Use the quadratic cost sort for smaller values of workCount,
    -- otherwise use the heap-based sort
    use_quad_sort = true -- workCount < 100;
    use_heap_sort = not use_quad_sort
    if use_quad_sort then
        analysis.num_quad_chuzc = analysis.num_quad_chuzc + 1
        analysis.sum_quad_chuzc_size = analysis.sum_quad_chuzc_size + self.workCount
        analysis.max_quad_chuzc_size = max(self.workCount, analysis.max_quad_chuzc_size)
    else
        analysis.num_heap_chuzc = analysis.num_heap_chuzc + 1
        analysis.sum_heap_chuzc_size = analysis.sum_heap_chuzc_size + self.workCount
        analysis.max_heap_chuzc_size = max(self.workCount, analysis.max_heap_chuzc_size)
    end

    if use_heap_sort then
        -- (HiGHS prints "CHUZC: Using heap sort")
        -- Take a copy of workData and workCount for the independent
        -- heap-based code
        assignPairs(self.original_workData, workData)
        self.alt_workCount = self.workCount
    end
    local choose_ok = false
    if use_quad_sort then
        -- Use the O(n^2) quadratic sort for the candidates
        choose_ok = self:chooseFinalWorkGroupQuad()
        --    if (!choose_ok) {
        --  choose_ok = quadChooseFinalWorkGroupQuad();
        --    }
    end
    if use_heap_sort then
        -- Use the O(n log n) heap sort for the candidates
        choose_ok = self:chooseFinalWorkGroupHeap()
    end
    if not choose_ok then return -1 end
    -- Make sure that there is at least one group according to sorting procedure

    -- 3. Choose large alpha
    local breakIndex = -1
    local breakGroup = -1
    local alt_breakIndex = -1
    local alt_breakGroup = -1
    if use_quad_sort then
        breakIndex, breakGroup = self:chooseFinalLargeAlpha(breakIndex, breakGroup, self.workCount, workData,
            self.workGroup)
    end
    if use_heap_sort then
        alt_breakIndex, alt_breakGroup = self:chooseFinalLargeAlpha(alt_breakIndex, alt_breakGroup,
            self.alt_workCount, self.sorted_workData, self.alt_workGroup)
    end

    if not use_quad_sort then
        -- If the quadratic sort is not being used, revert to the heap
        -- sort results
        breakIndex = alt_breakIndex
        breakGroup = alt_breakGroup
    end

    local move_out = self.workDelta < 0 and -1 or 1
    local workPivot
    if use_quad_sort then
        workPivot = workData[breakIndex].first
        self.workAlpha = workData[breakIndex].second * move_out * workMove[workPivot]
    else
        workPivot = self.sorted_workData[breakIndex].first
        self.workAlpha = self.sorted_workData[breakIndex].second * move_out * workMove[workPivot]
    end
    self.workPivot = workPivot
    if workDual[workPivot] * workMove[workPivot] > 0 then
        self.workTheta = workDual[workPivot] / self.workAlpha
    else
        self.workTheta = 0
    end

    -- 4. Determine BFRT flip index: flip all
    fullCount = breakIndex -- Not used
    workCount = 0
    if use_quad_sort then
        local workGroup = self.workGroup
        for i = 0, workGroup[breakGroup] - 1 do
            local iCol = workData[i].first
            local move = workMove[iCol]
            local pair = workData[workCount]
            pair.first = iCol
            pair.second = move * workRange[iCol]
            workCount = workCount + 1
        end
        -- (HiGHS reports the entries of the final group here when report_bfrt)
    else
        -- (HiGHS prints "DebugHeapSortCHUZC" and reports each variable here)
        local sorted_workData, alt_workGroup = self.sorted_workData, self.alt_workGroup
        for i = 0, alt_workGroup[breakGroup] - 1 do
            local iCol = sorted_workData[i].first
            local move = workMove[iCol]
            local pair = workData[workCount]
            pair.first = iCol
            pair.second = move * workRange[iCol]
            workCount = workCount + 1
        end
        -- Look at all entries of final group to see what dual
        -- infeasibilities might be created
        local to_i = alt_workGroup[breakGroup + 1]
        --    HighsInt num_infeasibility = 0;
        local Td = ekk_instance_.options_.dual_feasibility_tolerance
        for i = alt_workGroup[breakGroup], to_i - 1 do
            local iCol = sorted_workData[i].first
            local value = sorted_workData[i].second
            local move = workMove[iCol]
            local dual = workDual[iCol]
            local new_dual = dual - move_out * move * self.workTheta * value
            local new_dual_infeasibility = move * new_dual
            local infeasible = new_dual_infeasibility < -Td
            if infeasible then
                --	num_infeasibility++;
                local pair = workData[workCount]
                pair.first = iCol
                pair.second = move * workRange[iCol]
                workCount = workCount + 1
            end
        end
    end
    if self.workTheta == 0 then workCount = 0 end
    self.workCount = workCount

    -- Sort workData by .first (iCol) so that columns of A are accessed in order?
    sortPairs(workData, workCount)

    return 0
end

function HEkkDualRow:chooseFinalWorkGroupQuad()
    local ekk_instance_ = self.ekk_instance_
    local Td = ekk_instance_.options_.dual_feasibility_tolerance
    local workData, workMove, workDual, workRange = self.workData, self.workMove, self.workDual, self.workRange
    local fullCount = self.workCount
    local workCount = 0
    local totalChange = kInitialTotalChange
    local selectTheta = self.workTheta
    local totalDelta = abs(self.workDelta)
    local workGroup = self.workGroup
    vecClear(workGroup)
    vecPush(workGroup, 0)
    local prev_workCount = workCount
    local prev_remainTheta = kInitialRemainTheta
    local prev_selectTheta = selectTheta

    while selectTheta < kMaxSelectTheta do
        H.tick() -- (the port's yield point)
        local remainTheta = kInitialRemainTheta
        for i = workCount, fullCount - 1 do
            local iCol = workData[i].first
            local value = workData[i].second
            local dual = workMove[iCol] * workDual[iCol]
            -- Tight satisfy
            if dual <= selectTheta * value then
                workData[workCount], workData[i] = workData[i], workData[workCount]
                workCount = workCount + 1
                totalChange = totalChange + value * (workRange[iCol])
            elseif dual + Td < remainTheta * value then
                remainTheta = (dual + Td) / value
            end
        end
        vecPush(workGroup, workCount)

        -- Update selectTheta with the value of remainTheta;
        selectTheta = remainTheta
        -- Check for no change in this loop - to prevent infinite loop
        if workCount == prev_workCount and prev_selectTheta == selectTheta and prev_remainTheta == remainTheta then
            -- (HiGHS reports with debugDualChuzcFailQuad0)
            self.workCount = workCount
            return false
        end
        -- Record the initial values of workCount, remainTheta and selectTheta for
        -- the next pass through the loop - to check for infinite loop condition
        prev_workCount = workCount
        prev_remainTheta = remainTheta
        prev_selectTheta = selectTheta
        if totalChange >= totalDelta or workCount == fullCount then break end
    end
    self.workCount = workCount
    -- Check that at least one group has been identified
    if workGroup.n <= 1 then
        -- (HiGHS reports with debugDualChuzcFailQuad1)
        return false
    end
    return true
end

function HEkkDualRow:quadChooseFinalWorkGroupQuad()
    local ekk_instance_ = self.ekk_instance_
    local Td = HighsCDouble.new(ekk_instance_.options_.dual_feasibility_tolerance)
    local workData, workMove, workDual, workRange = self.workData, self.workMove, self.workDual, self.workRange
    local fullCount = self.workCount
    local workCount = 0
    local totalChange = HighsCDouble.new(kInitialTotalChange)
    local selectTheta = HighsCDouble.new(self.workTheta)
    local totalDelta = HighsCDouble.new(abs(self.workDelta))
    local workGroup = self.workGroup
    vecClear(workGroup)
    vecPush(workGroup, 0)
    local prev_workCount = workCount
    local prev_remainTheta = HighsCDouble.new(kInitialRemainTheta)
    local prev_selectTheta = selectTheta

    while selectTheta < HighsCDouble.new(kMaxSelectTheta) do
        local remainTheta = HighsCDouble.new(kInitialRemainTheta)
        for i = workCount, fullCount - 1 do
            local iCol = workData[i].first
            local value = HighsCDouble.new(workData[i].second)
            local dual = HighsCDouble.new(workMove[iCol] * workDual[iCol])
            -- Tight satisfy
            if dual <= selectTheta * value then
                workData[workCount], workData[i] = workData[i], workData[workCount]
                workCount = workCount + 1
                totalChange = totalChange + value * (workRange[iCol])
            elseif dual + Td < remainTheta * value then
                remainTheta = (dual + Td) / value
            end
        end
        vecPush(workGroup, workCount)

        -- Update selectTheta with the value of remainTheta;
        selectTheta = remainTheta
        -- Check for no change in this loop - to prevent infinite loop
        if workCount == prev_workCount and prev_selectTheta == selectTheta and prev_remainTheta == remainTheta then
            -- (HiGHS reports with debugDualChuzcFailQuad0)
            self.workCount = workCount
            return false
        end
        -- Record the initial values of workCount, remainTheta and selectTheta for
        -- the next pass through the loop - to check for infinite loop condition
        prev_workCount = workCount
        prev_remainTheta = remainTheta
        prev_selectTheta = selectTheta
        if totalChange >= totalDelta or workCount == fullCount then break end
    end
    self.workCount = workCount
    -- Check that at least one group has been identified
    if workGroup.n <= 1 then
        -- (HiGHS reports with debugDualChuzcFailQuad1)
        return false
    end
    return true
end

function HEkkDualRow:chooseFinalWorkGroupHeap()
    local ekk_instance_ = self.ekk_instance_
    local Td = ekk_instance_.options_.dual_feasibility_tolerance
    local workMove, workDual, workRange = self.workMove, self.workDual, self.workRange
    local original_workData = self.original_workData
    local fullCount = self.alt_workCount
    local totalChange = kInitialTotalChange
    local selectTheta = self.workTheta
    local totalDelta = abs(self.workDelta)
    local heap_num_en = 0
    local heap_i = H.vecNew(fullCount + 1, 0)
    local heap_v = H.vecNew(fullCount + 1, 0)
    for i = 0, fullCount - 1 do
        local iCol = original_workData[i].first
        local value = original_workData[i].second
        local dual = workMove[iCol] * workDual[iCol]
        local ratio = dual / value
        if ratio < kMaxSelectTheta then
            heap_num_en = heap_num_en + 1
            heap_i[heap_num_en] = i
            heap_v[heap_num_en] = ratio
        end
    end
    H.maxheapsort(heap_v, heap_i, heap_num_en)

    local alt_workCount = 0
    local alt_workGroup = self.alt_workGroup
    vecClear(alt_workGroup)
    vecPush(alt_workGroup, alt_workCount)
    if heap_num_en <= 0 then
        -- No entries in heap = > failure
        -- (HiGHS reports with debugDualChuzcFailHeap)
        self.alt_workCount = alt_workCount
        return false
    end
    local this_group_first_entry = alt_workCount
    local sorted_workData = self.sorted_workData
    resizePairs(sorted_workData, heap_num_en)
    for en = 1, heap_num_en do
        local i = heap_i[en]
        local iCol = original_workData[i].first
        local value = original_workData[i].second
        local dual = workMove[iCol] * workDual[iCol]
        if dual > selectTheta * value then
            -- Breakpoint is in the next group, so record the pointer to its
            -- first entry
            vecPush(alt_workGroup, alt_workCount)
            this_group_first_entry = alt_workCount
            selectTheta = (dual + Td) / value
            -- End loop if all permitted groups have been identified
            if totalChange >= totalDelta then break end
        end
        -- Store the breakpoint
        sorted_workData[alt_workCount].first = iCol
        sorted_workData[alt_workCount].second = value
        totalChange = totalChange + value * (workRange[iCol])
        alt_workCount = alt_workCount + 1
    end
    if alt_workCount > this_group_first_entry then vecPush(alt_workGroup, alt_workCount) end
    self.alt_workCount = alt_workCount
    return true
end

-- breakIndex, breakGroup = dual_row:chooseFinalLargeAlpha(breakIndex, breakGroup, pass_workCount,
--                                                         pass_workData, pass_workGroup)
function HEkkDualRow:chooseFinalLargeAlpha(breakIndex, breakGroup, pass_workCount, pass_workData, pass_workGroup)
    local workNumTotPermutation = self.workNumTotPermutation
    local finalCompare = 0
    for i = 0, pass_workCount - 1 do finalCompare = stdmax(finalCompare, pass_workData[i].second) end
    finalCompare = stdmin(0.1 * finalCompare, 1.0)
    local countGroup = pass_workGroup.n - 1
    breakGroup = -1
    breakIndex = -1
    for iGroup = countGroup - 1, 0, -1 do
        local dMaxFinal = 0
        local iMaxFinal = -1
        for i = pass_workGroup[iGroup], pass_workGroup[iGroup + 1] - 1 do
            if dMaxFinal < pass_workData[i].second then
                dMaxFinal = pass_workData[i].second
                iMaxFinal = i
            elseif dMaxFinal == pass_workData[i].second then
                local jCol = pass_workData[iMaxFinal].first
                local iCol = pass_workData[i].first
                if workNumTotPermutation[iCol] < workNumTotPermutation[jCol] then iMaxFinal = i end
            end
        end

        if pass_workData[iMaxFinal].second > finalCompare then
            breakIndex = iMaxFinal
            breakGroup = iGroup
            break
        end
    end
    return breakIndex, breakGroup
end

-- (reportWorkDataAndGroup and compareWorkDataAndGroup are declared in HEkkDualRow.h but defined
-- nowhere in HiGHS 1.16.0, so they are not here)

function HEkkDualRow:updateFlip(bfrtColumn)
    local ekk_instance_ = self.ekk_instance_
    local workDual = ekk_instance_.info_.workDual_
    local a_matrix = ekk_instance_.lp_.a_matrix_
    local cost_scale_ = ekk_instance_.cost_scale_
    local workData = self.workData
    local dual_objective_value_change = 0
    bfrtColumn:clear()
    for i = 0, self.workCount - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        local iCol = workData[i].first
        local change = workData[i].second
        local local_dual_objective_change = change * workDual[iCol]
        local_dual_objective_change = local_dual_objective_change * cost_scale_
        dual_objective_value_change = dual_objective_value_change + local_dual_objective_change
        ekk_instance_:flipBound(iCol)
        a_matrix:collectAj(bfrtColumn, iCol, change)
    end
    ekk_instance_.info_.updated_dual_objective_value = ekk_instance_.info_.updated_dual_objective_value +
        dual_objective_value_change
end

function HEkkDualRow:updateDual(theta)
    local ekk_instance_ = self.ekk_instance_
    local info_ = ekk_instance_.info_
    local workDual = info_.workDual_
    local workValue = info_.workValue_
    local nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_
    local cost_scale_ = ekk_instance_.cost_scale_
    local packIndex, packValue = self.packIndex, self.packValue
    local dual_objective_value_change = 0
    for i = 0, self.packCount - 1 do
        if i % 512 == 511 then H.tick() end -- (the port's yield point)
        workDual[packIndex[i]] = workDual[packIndex[i]] - theta * packValue[i]
        -- Identify the change to the dual objective
        local iCol = packIndex[i]
        local delta_dual = theta * packValue[i]
        local local_value = workValue[iCol]
        local local_dual_objective_change = nonbasicFlag[iCol] * (-local_value * delta_dual)
        local_dual_objective_change = local_dual_objective_change * cost_scale_
        dual_objective_value_change = dual_objective_value_change + local_dual_objective_change
    end
    info_.updated_dual_objective_value = info_.updated_dual_objective_value + dual_objective_value_change
end

function HEkkDualRow:createFreelist()
    local ekk_instance_ = self.ekk_instance_
    local nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_
    local workLower, workUpper = ekk_instance_.info_.workLower_, ekk_instance_.info_.workUpper_
    local freeList = self.freeList
    freeList:clear()
    for i = 0, ekk_instance_.lp_.num_col_ + ekk_instance_.lp_.num_row_ - 1 do
        if i % 512 == 511 then H.tick() end -- (the port's yield point)
        if nonbasicFlag[i] ~= 0 and highs_isInfinity(-workLower[i]) and highs_isInfinity(workUpper[i]) then
            freeList:insert(i)
        end
    end
    --  debugFreeListNumEntries(ekk_instance_, freeList);
end

function HEkkDualRow:createFreemove(row_ep)
    -- TODO: Check with Qi what this is doing and why it's expensive
    local freeList = self.freeList
    if not freeList:empty() then
        local ekk_instance_ = self.ekk_instance_
        local update_count = ekk_instance_.info_.update_count
        local Ta = update_count < 10 and 1e-9 or (update_count < 20 and 3e-8 or 1e-6)
        local move_out = self.workDelta < 0 and -1 or 1
        local a_matrix = ekk_instance_.lp_.a_matrix_
        local nonbasicMove = ekk_instance_.basis_.nonbasicMove_
        local visited = 0 -- (passes since the last yield point)
        for iVar in pairs(freeList.member) do
            visited = visited + 1
            if visited % 64 == 0 then H.tick() end -- (the port's yield point)
            local alpha = a_matrix:computeDot(row_ep, iVar)
            if abs(alpha) > Ta then
                if alpha * move_out > 0 then
                    nonbasicMove[iVar] = 1
                else
                    nonbasicMove[iVar] = -1
                end
            end
        end
    end
end

function HEkkDualRow:deleteFreemove()
    local freeList = self.freeList
    if not freeList:empty() then
        local nonbasicMove = self.ekk_instance_.basis_.nonbasicMove_
        for iVar in pairs(freeList.member) do nonbasicMove[iVar] = 0 end
    end
end

function HEkkDualRow:deleteFreelist(iVar)
    local freeList = self.freeList
    if not freeList:empty() then
        if freeList:count(iVar) ~= 0 then freeList:erase(iVar) end
    end
end

function HEkkDualRow:computeDevexWeight(slice)
    if slice == nil then slice = -1 end
    local nonbasicFlag = self.ekk_instance_.basis_.nonbasicFlag_
    local work_devex_index = self.work_devex_index
    local packIndex, packValue = self.packIndex, self.packValue
    local computed_edge_weight = 0
    for el_n = 0, self.packCount - 1 do
        if el_n % 512 == 511 then H.tick() end -- (the port's yield point)
        local vr_n = packIndex[el_n]
        if nonbasicFlag[vr_n] ~= 0 then
            local pv = work_devex_index[vr_n] * packValue[el_n]
            if pv ~= 0 then computed_edge_weight = computed_edge_weight + pv * pv end
        end
    end
    self.computed_edge_weight = computed_edge_weight
    -- (HiGHS can report the weight of a slice here: rp_computed_edge_weight is false)
end

function HEkkDualRow:debugFindInWorkData(iCol, count, workData_)
    for Ix = 0, count - 1 do
        if workData_[Ix].first == iCol then return Ix end
    end
    return -1
end

function HEkkDualRow:debugChooseColumnInfeasibilities()
    local ekk_instance_ = self.ekk_instance_
    local num_infeasibility = 0
    if ekk_instance_.options_.highs_debug_level < H.kHighsDebugLevelCheap then return num_infeasibility end
    local lp = ekk_instance_.lp_
    local unpack_value = H.vecNew(lp.num_col_ + lp.num_row_, 0)
    for ix = 0, self.packCount - 1 do unpack_value[self.packIndex[ix]] = self.packValue[ix] end
    local Td = ekk_instance_.options_.dual_feasibility_tolerance
    local workData, workMove, workDual = self.workData, self.workMove, self.workDual
    for i = 0, self.workCount - 1 do
        local iCol = workData[i].first
        local value = unpack_value[iCol]
        local move = workMove[iCol]
        local dual = workDual[iCol]
        local new_dual = dual - self.workTheta * value
        local infeasibility_after_flip = -move * new_dual
        local infeasible = infeasibility_after_flip < -Td
        if infeasible then
            -- (HiGHS prints the infeasibility)
            num_infeasibility = num_infeasibility + 1
        end
    end
    return num_infeasibility
end

-- a report only
function HEkkDualRow:debugReportBfrtVar(ix, pass_workData) end
