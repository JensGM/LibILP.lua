-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkDualMulti.cpp, HiGHS 1.16.0. MIT licence.
--
-- The PAMI methods of the class HEkkDual (simplex/HEkkDual.lua): the dual simplex with
-- multiple choice of the leaving rows (major iterations) and minor iterations on them.
--
-- How the port carries the C++ over: as in simplex/HEkkDual.lua. HiGHS runs the BTRANs, the
-- FTRANs and the updates of rows as parallel tasks over independent vectors: here they are plain
-- loops (PORTING.md, one thread). The local arrays of kSimplexConcurrencyLimit entries are
-- zero-based tables. The pointer to the HVector of a choice is the HVector itself.
local H = LibILP.highs

local HEkkDual = H.HEkkDual

local vec, vecNew, vecPush, vecClear = H.vec, H.vecNew, H.vecPush, H.vecClear
local abs = math.abs
local stdmax = H.stdmax

local EdgeWeightMode = H.EdgeWeightMode
local kHighsTiny = H.kHighsTiny
local kNoRowChosen = H.kNoRowChosen
local kMinDualSteepestEdgeWeight = H.kMinDualSteepestEdgeWeight

function HEkkDual:iterateMulti()
    self.slice_PRICE = 1

    -- Report candidate
    self:majorChooseRow()
    self:minorChooseRow()
    if self.row_out == kNoRowChosen then
        self.rebuild_reason = H.kRebuildReasonPossiblyOptimal
        return
    end

    -- Assign the slice_row_ep, skip if possible
    if 1.0 * self.multi_finish[self.multi_nFinish].row_ep.count / self.solver_num_row < 0.01 then
        self.slice_PRICE = 0
    end

    if self.slice_PRICE ~= 0 then
        -- #pragma omp parallel
        -- #pragma omp single
        self:chooseColumnSlice(self.multi_finish[self.multi_nFinish].row_ep)
    else
        self:chooseColumn(self.multi_finish[self.multi_nFinish].row_ep)
    end
    -- If we failed.
    if self.rebuild_reason ~= 0 then
        if self.multi_nFinish ~= 0 then
            self:majorUpdate()
        else
            -- (HiGHS logs "PAMI skipping majorUpdate() due to multi_nFinish = 0")
        end
        return
    end

    self:minorUpdate()
    self:majorUpdate()
end

function HEkkDual:majorChooseRow()
    local ekk_instance_ = self.ekk_instance_
    local dualRHS = self.dualRHS
    local multi_choice = self.multi_choice
    local multi_num = self.multi_num
    --
    -- 0. Initial check to see if we need to do it again
    --
    if ekk_instance_.info_.update_count == 0 then self.multi_chooseAgain = 1 end
    if self.multi_chooseAgain == 0 then return end
    self.multi_chooseAgain = 0
    self.multi_iteration = self.multi_iteration + 1
    --
    -- Major loop:
    --     repeat 1-5, until we found a good sets of choices
    --
    local choiceIndex = vecNew(multi_num, 0)
    local edge_weight = ekk_instance_.dual_edge_weight_
    while true do
        -- 1. Multiple CHUZR
        local initialCount = 0

        -- Call the hyper-graph method, but partSwitch=0 so just uses
        -- choose_multi_global
        initialCount = dualRHS:chooseMultiHyperGraphAuto(choiceIndex, multi_num)
        -- dualRHS.chooseMultiGlobal(choiceIndex.data(), &initialCount, multi_num);
        if initialCount == 0 and dualRHS.workCutoff == 0 then
            -- OPTIMAL
            return
        end

        -- 2. Shrink the size by cutoff
        local choiceCount = 0
        for i = 0, initialCount - 1 do
            local iRow = choiceIndex[i]
            if dualRHS.work_infeasibility[iRow] / edge_weight[iRow] >= dualRHS.workCutoff then
                choiceIndex[choiceCount] = iRow
                choiceCount = choiceCount + 1
            end
        end

        if initialCount == 0 or choiceCount <= math.floor(initialCount / 3) then
            -- Need to do the list again
            dualRHS:createInfeasList(ekk_instance_.info_.col_aq_density)
        else
            -- 3. Store the choiceIndex to buffer
            for ich = 0, multi_num - 1 do multi_choice[ich].row_out = kNoRowChosen end
            for ich = 0, choiceCount - 1 do multi_choice[ich].row_out = choiceIndex[ich] end

            -- 4. Parallel BTRAN and compute weight
            self:majorChooseRowBtran()

            -- 5. Update row densities
            for ich = 0, multi_num - 1 do
                if multi_choice[ich].row_out >= 0 then
                    local local_row_ep_density = multi_choice[ich].row_ep.count / self.solver_num_row
                    ekk_instance_.info_.row_ep_density = ekk_instance_:updateOperationResultDensity(
                        local_row_ep_density, ekk_instance_.info_.row_ep_density)
                end
            end

            if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
                -- 6. Check updated and computed weight - just for dual steepest edge
                local countWrongEdWt = 0
                for i = 0, multi_num - 1 do
                    local iRow = multi_choice[i].row_out
                    if iRow >= 0 then
                        local updated_edge_weight = edge_weight[iRow]
                        edge_weight[iRow] = multi_choice[i].infeasEdWt
                        self.computed_edge_weight = edge_weight[iRow]
                        --      if (updated_edge_weight < 0.25 * computed_edge_weight) {
                        if not self:acceptDualSteepestEdgeWeight(updated_edge_weight) then
                            multi_choice[i].row_out = kNoRowChosen
                            countWrongEdWt = countWrongEdWt + 1
                        end
                    end
                end
                if countWrongEdWt <= math.floor(choiceCount / 3) then break end
            else
                -- No checking required if not using dual steepest edge so break
                break
            end
        end
    end

    -- 6. Take other info associated with choices
    self.multi_chosen = 0
    local kPamiCutoff = 0.95
    local baseValue, baseLower, baseUpper = self.baseValue, self.baseLower, self.baseUpper
    for i = 0, multi_num - 1 do
        local choice = multi_choice[i]
        local iRow = choice.row_out
        if iRow >= 0 then
            self.multi_chosen = self.multi_chosen + 1
            -- Other info
            choice.baseValue = baseValue[iRow]
            choice.baseLower = baseLower[iRow]
            choice.baseUpper = baseUpper[iRow]
            choice.infeasValue = dualRHS.work_infeasibility[iRow]
            choice.infeasEdWt = edge_weight[iRow]
            choice.infeasLimit = dualRHS.work_infeasibility[iRow] / edge_weight[iRow]
            choice.infeasLimit = choice.infeasLimit * kPamiCutoff
        end
    end

    -- 6. Finish count
    self.multi_nFinish = 0
end

function HEkkDual:majorChooseRowBtran()
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local multi_choice = self.multi_choice

    -- 4.1. Prepare BTRAN buffer
    local multi_ntasks = 0
    local multi_iRow = {}
    local multi_iwhich = {}
    local multi_EdWt = {}
    local multi_vector = {}
    for ich = 0, self.multi_num - 1 do
        if multi_choice[ich].row_out >= 0 then
            multi_iRow[multi_ntasks] = multi_choice[ich].row_out
            multi_vector[multi_ntasks] = multi_choice[ich].row_ep
            multi_iwhich[multi_ntasks] = ich
            multi_ntasks = multi_ntasks + 1
        end
    end

    if analysis.analyse_simplex_summary_data then
        for i = 0, multi_ntasks - 1 do
            analysis:operationRecordBefore(H.kSimplexNlaBtranEp, 1, ekk_instance_.info_.row_ep_density)
        end
    end
    local edge_weight = ekk_instance_.dual_edge_weight_
    -- 4.2 Perform BTRAN
    -- highs::parallel::for_each(0, multi_ntasks, ...): a plain loop
    for i = 0, multi_ntasks - 1 do
        local iRow = multi_iRow[i]
        local work_ep = multi_vector[i]
        work_ep:clear()
        work_ep.count = 1
        work_ep.index[0] = iRow
        work_ep.array[iRow] = 1
        work_ep.packFlag = true
        local factor_timer_clock_pointer = analysis:getThreadFactorTimerClockPointer()
        ekk_instance_.simplex_nla_:btran(work_ep, ekk_instance_.info_.row_ep_density, factor_timer_clock_pointer)
        if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
            -- For Dual steepest edge we know the exact weight as the 2-norm of
            -- work_ep
            multi_EdWt[i] = work_ep:norm2()
        else
            -- For Devex (and Dantzig) we take the updated edge weight
            multi_EdWt[i] = edge_weight[iRow]
        end
    end

    if analysis.analyse_simplex_summary_data then
        for i = 0, multi_ntasks - 1 do
            analysis:operationRecordAfter(H.kSimplexNlaBtranEp, multi_vector[i].count)
        end
    end
    -- 4.3 Put back edge weights: the edge weights for the chosen rows
    -- are stored in multi_choice[*].infeasEdWt
    for i = 0, multi_ntasks - 1 do multi_choice[multi_iwhich[i]].infeasEdWt = multi_EdWt[i] end
end

function HEkkDual:minorChooseRow()
    local multi_choice = self.multi_choice
    --
    -- 1. Find which to go out
    --        Because we had other checking code
    --        We know current best is OK to be used
    --
    self.multi_iChoice = -1
    local bestMerit = 0
    for ich = 0, self.multi_num - 1 do
        local iRow = multi_choice[ich].row_out
        if iRow >= 0 then
            local infeasValue = multi_choice[ich].infeasValue
            local infeasEdWt = multi_choice[ich].infeasEdWt
            local infeasMerit = infeasValue / infeasEdWt
            if bestMerit < infeasMerit then
                bestMerit = infeasMerit
                self.multi_iChoice = ich
            end
        end
    end

    --
    -- 2. Obtain other info for current sub-optimization choice
    --
    self.row_out = kNoRowChosen
    if self.multi_iChoice ~= -1 then
        local workChoice = multi_choice[self.multi_iChoice]

        -- Assign useful variables
        self.row_out = workChoice.row_out
        self.variable_out = self.ekk_instance_.basis_.basicIndex_[self.row_out]
        local valueOut = workChoice.baseValue
        local lowerOut = workChoice.baseLower
        local upperOut = workChoice.baseUpper
        self.delta_primal = valueOut - (valueOut < lowerOut and lowerOut or upperOut)
        self.move_out = self.delta_primal < 0 and -1 or 1

        -- Assign buffers
        local finish = self.multi_finish[self.multi_nFinish]
        finish.row_out = self.row_out
        finish.variable_out = self.variable_out
        finish.row_ep = workChoice.row_ep
        finish.col_aq = workChoice.col_aq
        finish.col_BFRT = workChoice.col_BFRT
        -- Save the edge weight - over-written later when using Devex
        finish.EdWt = workChoice.infeasEdWt

        -- Disable current row
        workChoice.row_out = kNoRowChosen
    end
end

function HEkkDual:minorUpdate()
    local ekk_instance_ = self.ekk_instance_
    local dualRow = self.dualRow
    -- Minor update - store roll back data
    local finish = self.multi_finish[self.multi_nFinish]
    finish.move_in = ekk_instance_.basis_.nonbasicMove_[self.variable_in]
    finish.shiftOut = ekk_instance_.info_.workShift_[self.variable_out]
    vecClear(finish.flipList)
    for i = 0, dualRow.workCount - 1 do vecPush(finish.flipList, dualRow.workData[i].first) end

    -- Minor update - key parts
    self:minorUpdateDual()
    self:minorUpdatePrimal()
    self:minorUpdatePivots()
    self:minorUpdateRows()
    if self.minor_new_devex_framework then
        --[[
        printf("Iter %7" HIGHSINT_FORMAT " (Major %7" HIGHSINT_FORMAT "): Minor new
        Devex framework\n", ekk_instance_.iteration_count_,
               multi_iteration);
        --]]
        self:minorInitialiseDevexFramework()
    end
    self.multi_nFinish = self.multi_nFinish + 1
    -- Analyse the iteration: possibly report; possibly switch strategy
    self:iterationAnalysisMinor()

    -- Minor update - check for the next iteration
    local countRemain = 0
    local multi_choice = self.multi_choice
    for i = 0, self.multi_num - 1 do
        local iRow = multi_choice[i].row_out
        if iRow >= 0 then
            local myInfeas = multi_choice[i].infeasValue
            local myWeight = multi_choice[i].infeasEdWt
            if myInfeas / myWeight > multi_choice[i].infeasLimit then countRemain = countRemain + 1 end
        end
    end
    if countRemain == 0 then self.multi_chooseAgain = 1 end
end

function HEkkDual:minorUpdateDual()
    local dualRow = self.dualRow
    local workDual = self.workDual
    local multi_choice = self.multi_choice
    --
    -- 1. Update the dual solution
    --    XXX Data parallel (depends on the ap partition before)
    --
    if self.theta_dual == 0 then
        self:shiftCost(self.variable_in, -workDual[self.variable_in])
    else
        dualRow:updateDual(self.theta_dual)
        if self.slice_PRICE ~= 0 then
            for i = 0, self.slice_num - 1 do self.slice_dualRow[i]:updateDual(self.theta_dual) end
        end
    end
    workDual[self.variable_in] = 0
    workDual[self.variable_out] = -self.theta_dual
    self:shiftBack(self.variable_out)

    --
    -- 2. Apply global bound flip
    --
    dualRow:updateFlip(self.multi_finish[self.multi_nFinish].col_BFRT)

    --
    -- 3. Apply local bound flips
    --
    for ich = 0, self.multi_num - 1 do
        if ich == self.multi_iChoice or multi_choice[ich].row_out >= 0 then
            local this_ep = multi_choice[ich].row_ep
            for i = 0, dualRow.workCount - 1 do
                local dot = self.a_matrix:computeDot(this_ep, dualRow.workData[i].first)
                multi_choice[ich].baseValue = multi_choice[ich].baseValue - dualRow.workData[i].second * dot
            end
        end
    end
end

function HEkkDual:minorUpdatePrimal()
    local multi_choice = self.multi_choice
    local choice = multi_choice[self.multi_iChoice]
    local finish = self.multi_finish[self.multi_nFinish]
    local valueOut = choice.baseValue
    local lowerOut = choice.baseLower
    local upperOut = choice.baseUpper
    if self.delta_primal < 0 then
        self.theta_primal = (valueOut - lowerOut) / self.alpha_row
        finish.basicBound = lowerOut
    end
    if self.delta_primal > 0 then
        self.theta_primal = (valueOut - upperOut) / self.alpha_row
        finish.basicBound = upperOut
    end
    finish.theta_primal = self.theta_primal

    if self.edge_weight_mode == EdgeWeightMode.kDevex and not self.new_devex_framework then
        local edge_weight = self.ekk_instance_.dual_edge_weight_
        -- (HiGHS prints an error if row_out < 0)
        local updated_edge_weight = edge_weight[self.row_out]
        self.new_devex_framework = self:newDevexFramework(updated_edge_weight)
        self.minor_new_devex_framework = self.new_devex_framework
        -- Transform the edge weight of the pivotal row according to the
        -- simplex update
        local new_pivotal_edge_weight = self.computed_edge_weight / (self.alpha_row * self.alpha_row)
        new_pivotal_edge_weight = stdmax(1.0, new_pivotal_edge_weight)
        -- Store the Devex weight of the leaving row now - OK since it's
        -- stored in finish->EdWt and the updated weights are stored in
        -- multi_choice[*].infeasEdWt
        finish.EdWt = new_pivotal_edge_weight
    end

    --
    -- 5. Update the other primal value
    --    By the pivot (theta_primal)
    --
    local Tp = self.Tp
    for ich = 0, self.multi_num - 1 do
        local this_choice = multi_choice[ich]
        if this_choice.row_out >= 0 then
            local this_ep = this_choice.row_ep
            local dot = self.a_matrix:computeDot(this_ep, self.variable_in)
            this_choice.baseValue = this_choice.baseValue - self.theta_primal * dot
            local value = this_choice.baseValue
            local lower = this_choice.baseLower
            local upper = this_choice.baseUpper
            local infeas = 0
            if value < lower - Tp then infeas = value - lower end
            if value > upper + Tp then infeas = value - upper end
            infeas = infeas * infeas
            this_choice.infeasValue = infeas
            if self.edge_weight_mode == EdgeWeightMode.kDevex then
                -- Update the other Devex weights
                local new_pivotal_edge_weight = finish.EdWt
                local aa_iRow = dot
                this_choice.infeasEdWt = stdmax(this_choice.infeasEdWt, new_pivotal_edge_weight * aa_iRow * aa_iRow)
            end
        end
    end
end

function HEkkDual:minorUpdatePivots()
    local ekk_instance_ = self.ekk_instance_
    local finish = self.multi_finish[self.multi_nFinish]
    ekk_instance_:updatePivots(self.variable_in, self.row_out, self.move_out)
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        -- Transform the edge weight of the pivotal row according to the
        -- simplex update
        finish.EdWt = finish.EdWt / (self.alpha_row * self.alpha_row)
    end
    finish.basicValue = ekk_instance_.info_.workValue_[self.variable_in] + self.theta_primal
    ekk_instance_:updateMatrix(self.variable_in, self.variable_out)
    finish.variable_in = self.variable_in
    finish.alpha_row = self.alpha_row
    -- numericalTrouble is not set in minor iterations, only in
    -- majorUpdate, so set it to an illegal value so that its
    -- distribution is not updated
    self.numericalTrouble = -1
    ekk_instance_.iteration_count_ = ekk_instance_.iteration_count_ + 1
end

function HEkkDual:minorUpdateRows()
    local multi_choice = self.multi_choice
    local Row = self.multi_finish[self.multi_nFinish].row_ep
    local updateRows_inDense = (Row.count < 0) or (Row.count > 0.1 * self.solver_num_row)
    if updateRows_inDense then
        local multi_nTasks = 0
        local multi_iwhich = {}
        local multi_xpivot = {}
        local multi_vector = {}

        --
        -- Dense mode
        --  1. Find which ones to do and the pivotX
        --  2. Do all of them in task parallel
        --

        -- Collect tasks
        for ich = 0, self.multi_num - 1 do
            if multi_choice[ich].row_out >= 0 then
                local next_ep = multi_choice[ich].row_ep
                local pivotX = self.a_matrix:computeDot(next_ep, self.variable_in)
                if abs(pivotX) >= kHighsTiny then
                    multi_vector[multi_nTasks] = next_ep
                    multi_xpivot[multi_nTasks] = -pivotX / self.alpha_row
                    multi_iwhich[multi_nTasks] = ich
                    multi_nTasks = multi_nTasks + 1
                end
            end
        end

        -- Perform tasks
        -- highs::parallel::for_each(0, multi_nTasks, ...): a plain loop
        for i = 0, multi_nTasks - 1 do
            local nextEp = multi_vector[i]
            local xpivot = multi_xpivot[i]
            nextEp:saxpy(xpivot, Row)
            nextEp:tight()
            if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then multi_xpivot[i] = nextEp:norm2() end
        end

        -- Put weight back
        if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
            for i = 0, multi_nTasks - 1 do multi_choice[multi_iwhich[i]].infeasEdWt = multi_xpivot[i] end
        end
    else
        -- Sparse mode: just do it sequentially
        for ich = 0, self.multi_num - 1 do
            if multi_choice[ich].row_out >= 0 then
                local next_ep = multi_choice[ich].row_ep
                local pivotX = self.a_matrix:computeDot(next_ep, self.variable_in)
                if abs(pivotX) >= kHighsTiny then
                    next_ep:saxpy(-pivotX / self.alpha_row, Row)
                    next_ep:tight()
                    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
                        multi_choice[ich].infeasEdWt = next_ep:norm2()
                    end
                end
            end
        end
    end
end

function HEkkDual:minorInitialiseDevexFramework()
    -- Set the local Devex weights to 1
    for i = 0, self.multi_num - 1 do self.multi_choice[i].infeasEdWt = 1.0 end
    self.minor_new_devex_framework = false
end

function HEkkDual:majorUpdate()
    --
    -- 0. See if it's ready to perform a major update
    --
    if self.rebuild_reason ~= 0 then self.multi_chooseAgain = 1 end
    if self.multi_chooseAgain == 0 then return end

    -- Major update - FTRANs
    self:majorUpdateFtranPrepare()
    self:majorUpdateFtranParallel()
    self:majorUpdateFtranFinal()

    -- Major update - check for roll back
    for iFn = 0, self.multi_nFinish - 1 do
        local iFinish = self.multi_finish[iFn]
        local iColumn = iFinish.col_aq
        local iRow_Out = iFinish.row_out

        -- Use the two pivot values to identify numerical trouble
        local reinvert
        reinvert, self.numericalTrouble = self.ekk_instance_:reinvertOnNumericalTrouble("HEkkDual::majorUpdate",
            iColumn.array[iRow_Out], iFinish.alpha_row, H.kMultiNumericalTroubleTolerance)
        if reinvert then
            -- HighsInt startUpdate = ekk_instance_.info_.update_count -
            -- multi_nFinish;
            self.rebuild_reason = H.kRebuildReasonPossiblySingularBasis
            -- if (startUpdate > 0) {
            self:majorRollback()
            return
            -- }
        end
    end

    -- Major update - primal and factor
    self:majorUpdatePrimal()
    self:majorUpdateFactor()
    if self.new_devex_framework then self:initialiseDevexFramework() end
    self:iterationAnalysisMajor()
end

function HEkkDual:majorUpdateFtranPrepare()
    local a_matrix = self.a_matrix
    local multi_finish = self.multi_finish
    -- Prepare FTRAN BFRT buffer
    self.col_BFRT:clear()
    for iFn = 0, self.multi_nFinish - 1 do
        local finish = multi_finish[iFn]
        local Vec = finish.col_BFRT
        a_matrix:collectAj(Vec, finish.variable_in, finish.theta_primal)

        -- Update this buffer by previous Row_ep
        for jFn = iFn - 1, 0, -1 do
            local jFinish = multi_finish[jFn]
            local jRow_epArray = jFinish.row_ep.array
            local pivotX = 0
            for k = 0, Vec.count - 1 do
                local iRow = Vec.index[k]
                pivotX = pivotX + Vec.array[iRow] * jRow_epArray[iRow]
            end
            if abs(pivotX) > kHighsTiny then
                pivotX = pivotX / jFinish.alpha_row
                a_matrix:collectAj(Vec, jFinish.variable_in, -pivotX)
                a_matrix:collectAj(Vec, jFinish.variable_out, pivotX)
            end
        end
        self.col_BFRT:saxpy(1.0, Vec)
    end

    -- Prepare regular FTRAN buffer
    for iFn = 0, self.multi_nFinish - 1 do
        local iFinish = multi_finish[iFn]
        local iColumn = iFinish.col_aq
        iColumn:clear()
        iColumn.packFlag = true
        a_matrix:collectAj(iColumn, iFinish.variable_in, 1)
    end
end

function HEkkDual:majorUpdateFtranParallel()
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local multi_finish = self.multi_finish
    local info = ekk_instance_.info_

    -- Prepare buffers
    local multi_ntasks = 0
    local multi_density = {}
    local multi_vector = {}
    -- BFRT first
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordBefore(H.kSimplexNlaFtranBfrt, self.col_BFRT.count, info.col_aq_density)
    end
    multi_density[multi_ntasks] = info.col_aq_density
    multi_vector[multi_ntasks] = self.col_BFRT
    multi_ntasks = multi_ntasks + 1
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        -- Then DSE
        for iFn = 0, self.multi_nFinish - 1 do
            if analysis.analyse_simplex_summary_data then
                analysis:operationRecordBefore(H.kSimplexNlaFtranDse, multi_finish[iFn].row_ep.count,
                    info.row_DSE_density)
            end
            multi_density[multi_ntasks] = info.row_DSE_density
            multi_vector[multi_ntasks] = multi_finish[iFn].row_ep
            multi_ntasks = multi_ntasks + 1
        end
    end
    -- Then Column
    for iFn = 0, self.multi_nFinish - 1 do
        if analysis.analyse_simplex_summary_data then
            analysis:operationRecordBefore(H.kSimplexNlaFtran, multi_finish[iFn].col_aq.count, info.col_aq_density)
        end
        multi_density[multi_ntasks] = info.col_aq_density
        multi_vector[multi_ntasks] = multi_finish[iFn].col_aq
        multi_ntasks = multi_ntasks + 1
    end

    -- Perform FTRAN
    -- highs::parallel::for_each(0, multi_ntasks, ...): a plain loop
    for i = 0, multi_ntasks - 1 do
        local rhs = multi_vector[i]
        local density = multi_density[i]
        local factor_timer_clock_pointer = analysis:getThreadFactorTimerClockPointer()
        ekk_instance_.simplex_nla_:ftran(rhs, density, factor_timer_clock_pointer)
    end

    -- Update ticks
    for iFn = 0, self.multi_nFinish - 1 do
        local finish = multi_finish[iFn]
        local Col = finish.col_aq
        local Row = finish.row_ep
        ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + Col.synthetic_tick
        ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + Row.synthetic_tick
    end

    -- Update rates
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordAfter(H.kSimplexNlaFtranBfrt, self.col_BFRT.count)
    end
    for iFn = 0, self.multi_nFinish - 1 do
        local finish = multi_finish[iFn]
        local Col = finish.col_aq
        local Row = finish.row_ep
        local local_col_aq_density = Col.count / self.solver_num_row
        info.col_aq_density = ekk_instance_:updateOperationResultDensity(local_col_aq_density, info.col_aq_density)
        if analysis.analyse_simplex_summary_data then
            analysis:operationRecordAfter(H.kSimplexNlaFtran, Col.count)
        end
        if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
            local local_row_DSE_density = Row.count / self.solver_num_row
            info.row_DSE_density = ekk_instance_:updateOperationResultDensity(local_row_DSE_density,
                info.row_DSE_density)
            if analysis.analyse_simplex_summary_data then
                analysis:operationRecordAfter(H.kSimplexNlaFtranDse, Row.count)
            end
        end
    end
end

function HEkkDual:majorUpdateFtranFinal()
    local multi_finish = self.multi_finish
    local updateFTRAN_inDense = self.dualRHS.workCount < 0
    if updateFTRAN_inDense then
        for iFn = 0, self.multi_nFinish - 1 do
            multi_finish[iFn].col_aq.count = -1
            multi_finish[iFn].row_ep.count = -1
            local myCol = multi_finish[iFn].col_aq.array
            local myRow = multi_finish[iFn].row_ep.array
            for jFn = 0, iFn - 1 do
                local pivotRow = multi_finish[jFn].row_out
                local pivotAlpha = multi_finish[jFn].alpha_row
                local pivotArray = multi_finish[jFn].col_aq.array
                local pivotX1 = myCol[pivotRow]
                local pivotX2 = myRow[pivotRow]

                -- The FTRAN regular buffer
                if abs(pivotX1) > kHighsTiny then
                    local pivot = pivotX1 / pivotAlpha
                    -- highs::parallel::for_each(0, solver_num_row, ..., 100): a plain loop
                    for i = 0, self.solver_num_row - 1 do myCol[i] = myCol[i] - pivot * pivotArray[i] end
                    myCol[pivotRow] = pivot
                end
                -- The FTRAN-DSE buffer
                if abs(pivotX2) > kHighsTiny then
                    local pivot = pivotX2 / pivotAlpha
                    -- highs::parallel::for_each(0, solver_num_row, ..., 100): a plain loop
                    for i = 0, self.solver_num_row - 1 do myRow[i] = myRow[i] - pivot * pivotArray[i] end
                    myRow[pivotRow] = pivot
                end
            end
        end
    else
        for iFn = 0, self.multi_nFinish - 1 do
            local finish = multi_finish[iFn]
            local Col = finish.col_aq
            local Row = finish.row_ep
            for jFn = 0, iFn - 1 do
                local jFinish = multi_finish[jFn]
                local pivotRow = jFinish.row_out
                local pivotX1 = Col.array[pivotRow]
                -- The FTRAN regular buffer
                if abs(pivotX1) > kHighsTiny then
                    pivotX1 = pivotX1 / jFinish.alpha_row
                    Col:saxpy(-pivotX1, jFinish.col_aq)
                    Col.array[pivotRow] = pivotX1
                end
                -- The FTRAN-DSE buffer
                local pivotX2 = Row.array[pivotRow]
                if abs(pivotX2) > kHighsTiny then
                    pivotX2 = pivotX2 / jFinish.alpha_row
                    Row:saxpy(-pivotX2, jFinish.col_aq)
                    Row.array[pivotRow] = pivotX2
                end
            end
        end
    end
end

function HEkkDual:majorUpdatePrimal()
    local ekk_instance_ = self.ekk_instance_
    local dualRHS = self.dualRHS
    local multi_finish = self.multi_finish
    local solver_num_row = self.solver_num_row
    local baseValue, baseLower, baseUpper = self.baseValue, self.baseLower, self.baseUpper
    local Tp = self.Tp
    local updatePrimal_inDense = dualRHS.workCount < 0
    if updatePrimal_inDense then
        -- Dense update of primal values, infeasibility list and
        -- non-pivotal edge weights
        local mixArray = self.col_BFRT.array
        local local_work_infeasibility = dualRHS.work_infeasibility
        -- highs::parallel::for_each(0, solver_num_row, ..., 100): a plain loop
        for iRow = 0, solver_num_row - 1 do
            baseValue[iRow] = baseValue[iRow] - mixArray[iRow]
            local value = baseValue[iRow]
            local less = baseLower[iRow] - value
            local more = value - baseUpper[iRow]
            local infeas = less > Tp and less or (more > Tp and more or 0)
            if ekk_instance_.info_.store_squared_primal_infeasibility then
                local_work_infeasibility[iRow] = infeas * infeas
            else
                local_work_infeasibility[iRow] = abs(infeas)
            end
        end

        if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge or
            (self.edge_weight_mode == EdgeWeightMode.kDevex and not self.new_devex_framework) then
            -- Dense update of any edge weights (except weights for pivotal rows)
            local edge_weight = ekk_instance_.dual_edge_weight_
            for iFn = 0, self.multi_nFinish - 1 do
                -- multi_finish[iFn].EdWt has already been transformed to correspond to
                -- the new basis
                local new_pivotal_edge_weight = multi_finish[iFn].EdWt
                local colArray = multi_finish[iFn].col_aq.array
                if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
                    -- Update steepest edge weights
                    local dseArray = multi_finish[iFn].row_ep.array
                    local Kai = -2 / multi_finish[iFn].alpha_row
                    -- highs::parallel::for_each(0, solver_num_row, ..., 100): a plain loop
                    for iRow = 0, solver_num_row - 1 do
                        local aa_iRow = colArray[iRow]
                        edge_weight[iRow] = edge_weight[iRow] +
                            aa_iRow * (new_pivotal_edge_weight * aa_iRow + Kai * dseArray[iRow])
                        edge_weight[iRow] = stdmax(kMinDualSteepestEdgeWeight, edge_weight[iRow])
                    end
                else
                    -- Update Devex weights
                    for iRow = 0, solver_num_row - 1 do
                        local aa_iRow = colArray[iRow]
                        edge_weight[iRow] = stdmax(edge_weight[iRow], new_pivotal_edge_weight * aa_iRow * aa_iRow)
                    end
                end
            end
        end
    else
        -- Sparse update of primal values, infeasibility list and
        -- non-pivotal edge weights
        dualRHS:updatePrimal(self.col_BFRT, 1)
        dualRHS:updateInfeasList(self.col_BFRT)

        -- Sparse update of any edge weights and infeasList. Weights for
        -- rows pivotal in this set of MI are updated, but this is based
        -- on the previous updated weights not the computed pivotal weight
        -- that's known. For the rows pivotal in this set of MI, the
        -- weights will be over-written in the next section of code.
        for iFn = 0, self.multi_nFinish - 1 do
            local finish = multi_finish[iFn]
            local Col = finish.col_aq
            local new_pivotal_edge_weight = finish.EdWt
            if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
                -- Update steepest edge weights
                local Row = finish.row_ep
                local Kai = -2 / finish.alpha_row
                ekk_instance_:updateDualSteepestEdgeWeights(finish.row_out, finish.variable_in, Col,
                    new_pivotal_edge_weight, Kai, Row.array)
            elseif self.edge_weight_mode == EdgeWeightMode.kDevex and not self.new_devex_framework then
                -- Update Devex weights
                ekk_instance_:updateDualDevexWeights(Col, new_pivotal_edge_weight)
            end
            dualRHS:updateInfeasList(Col)
        end
    end

    -- Update primal value for the rows pivotal in this set of MI
    for iFn = 0, self.multi_nFinish - 1 do
        local finish = multi_finish[iFn]
        local iRow = finish.row_out
        local value = baseValue[iRow] - finish.basicBound + finish.basicValue
        dualRHS:updatePivots(iRow, value)
    end

    -- Update any edge weights for the rows pivotal in this set of MI.
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge or
        (self.edge_weight_mode == EdgeWeightMode.kDevex and not self.new_devex_framework) then
        -- Update weights for the pivots using the computed values.
        local edge_weight = ekk_instance_.dual_edge_weight_
        for iFn = 0, self.multi_nFinish - 1 do
            local iRow = multi_finish[iFn].row_out
            local new_pivotal_edge_weight = multi_finish[iFn].EdWt
            local colArray = multi_finish[iFn].col_aq.array
            -- The weight for this pivot is known, but weights for rows
            -- pivotal earlier need to be updated
            if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
                -- Steepest edge
                local dseArray = multi_finish[iFn].row_ep.array
                local Kai = -2 / multi_finish[iFn].alpha_row
                for jFn = 0, iFn - 1 do
                    local jRow = multi_finish[jFn].row_out
                    local value = colArray[jRow]
                    edge_weight[jRow] = edge_weight[jRow] + value * (new_pivotal_edge_weight * value + Kai * dseArray[jRow])
                    edge_weight[jRow] = stdmax(kMinDualSteepestEdgeWeight, edge_weight[jRow])
                end
                edge_weight[iRow] = new_pivotal_edge_weight
            else
                -- Devex
                for jFn = 0, iFn - 1 do
                    local jRow = multi_finish[jFn].row_out
                    local value = colArray[jRow]
                    edge_weight[jRow] = stdmax(edge_weight[jRow], new_pivotal_edge_weight * value * value)
                end
                edge_weight[iRow] = new_pivotal_edge_weight
                self.num_devex_iterations = self.num_devex_iterations + 1
            end
        end
    end
    self:checkNonUnitWeightError("999")
end

function HEkkDual:majorUpdateFactor()
    local ekk_instance_ = self.ekk_instance_
    local multi_finish = self.multi_finish
    local multi_nFinish = self.multi_nFinish
    --
    -- 9. Update the factor by CFT
    --
    local iRows = vecNew(multi_nFinish, 0)
    for iCh = 0, multi_nFinish - 2 do
        multi_finish[iCh].row_ep.next = multi_finish[iCh + 1].row_ep
        multi_finish[iCh].col_aq.next = multi_finish[iCh + 1].col_aq
        iRows[iCh] = multi_finish[iCh].row_out
    end
    if multi_nFinish > 0 then iRows[multi_nFinish - 1] = multi_finish[multi_nFinish - 1].row_out end
    if multi_nFinish > 0 then
        self.rebuild_reason = ekk_instance_:updateFactor(multi_finish[0].col_aq, multi_finish[0].row_ep, iRows,
            self.rebuild_reason)
    end

    -- Determine whether to reinvert based on the synthetic clock
    local use_build_synthetic_tick = ekk_instance_.build_synthetic_tick_ * H.kMultiBuildSyntheticTickMu
    local reinvert_syntheticClock = ekk_instance_.total_synthetic_tick_ >= use_build_synthetic_tick
    local performed_min_updates = ekk_instance_.info_.update_count >= H.kMultiSyntheticTickReinversionMinUpdateCount
    if reinvert_syntheticClock and performed_min_updates then
        self.rebuild_reason = H.kRebuildReasonSyntheticClockSaysInvert
    end
end

function HEkkDual:majorRollback()
    local ekk_instance_ = self.ekk_instance_
    local basis_ = ekk_instance_.basis_
    for iFn = self.multi_nFinish - 1, 0, -1 do
        local finish = self.multi_finish[iFn]

        -- 1. Roll back pivot
        basis_.nonbasicMove_[finish.variable_in] = finish.move_in
        basis_.nonbasicFlag_[finish.variable_in] = 1
        basis_.nonbasicMove_[finish.variable_out] = 0
        basis_.nonbasicFlag_[finish.variable_out] = 0
        basis_.basicIndex_[finish.row_out] = finish.variable_out

        -- 2. Roll back matrix
        ekk_instance_:updateMatrix(finish.variable_out, finish.variable_in)

        -- 3. Roll back flips
        local flipList = finish.flipList
        for k = 0, flipList.n - 1 do ekk_instance_:flipBound(flipList[k]) end

        -- 4. Roll back cost
        ekk_instance_.info_.workShift_[finish.variable_in] = 0
        ekk_instance_.info_.workShift_[finish.variable_out] = finish.shiftOut

        -- 5. The iteration count
        ekk_instance_.iteration_count_ = ekk_instance_.iteration_count_ - 1
    end
end

function HEkkDual:checkNonUnitWeightError(message)
    local error_found = false
    if self.edge_weight_mode == EdgeWeightMode.kDantzig then
        local edge_weight = self.ekk_instance_.dual_edge_weight_
        local unit_wt_error = 0
        for iRow = 0, self.solver_num_row - 1 do unit_wt_error = unit_wt_error + abs(edge_weight[iRow] - 1.0) end
        error_found = unit_wt_error > 1e-4
        -- (HiGHS prints "Non-unit Edge weight error" if error_found)
    end
    return error_found
end

function HEkkDual:iterationAnalysisMinorData()
    local analysis = self.analysis
    analysis.multi_iteration_count = self.multi_iteration
    analysis.multi_chosen = self.multi_chosen
    analysis.multi_finished = self.multi_nFinish
end

function HEkkDual:iterationAnalysisMinor()
    local analysis = self.analysis
    -- Possibly report on the iteration
    -- PAMI uses alpha_row but serial solver uses alpha
    self.alpha_col = self.alpha_row
    self:iterationAnalysisData()
    self:iterationAnalysisMinorData()
    analysis:iterationReport()
    if analysis.analyse_simplex_summary_data then analysis:iterationRecord() end
end

function HEkkDual:iterationAnalysisMajorData()
    local info = self.ekk_instance_.info_
    local analysis = self.analysis
    analysis.numerical_trouble = self.numericalTrouble
    analysis.min_concurrency = info.min_concurrency
    analysis.num_concurrency = info.num_concurrency
    analysis.max_concurrency = info.max_concurrency
end

function HEkkDual:iterationAnalysisMajor()
    local analysis = self.analysis
    self:iterationAnalysisMajorData()
    -- Possibly switch from DSE to Devex
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        local switch_to_devex = false
        --    switch_to_devex = analysis->switchToDevex();
        switch_to_devex = self.ekk_instance_:switchToDevex()
        if switch_to_devex then
            self.edge_weight_mode = EdgeWeightMode.kDevex
            -- Set up the Devex framework
            self:initialiseDevexFramework()
        end
    end
    if analysis.analyse_simplex_summary_data then
        analysis:iterationRecord()
        analysis:iterationRecordMajor()
    end
end
