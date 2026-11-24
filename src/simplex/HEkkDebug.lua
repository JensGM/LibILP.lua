-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkDebug.cpp, HiGHS 1.16.0. MIT licence.
--
-- The debugging methods of HEkk (simplex/HEkk.lua). What a check decides is kept: each returns the
-- HighsDebugStatus (or the boolean) that HiGHS returns, at the levels of the option
-- highs_debug_level at which HiGHS makes the check. What it prints is not (PORTING.md, "No
-- output"): debugReportInitialBasis and debugReportReinvertOnNumericalTrouble do nothing.
--
--   * A `const HighsLp* lp` argument is the LP, or nil for NULL.
--   * The static variables of debugReporting, timeReporting, debugSimplex and debugComputeDual are
--     locals of this file, shared by every HEkk as in C++.
--   * debugWorseStatus and debugDebugToHighsStatus are functions of lp_data/HighsDebug, read from H
--     when they are called; until that file is ported their three lines are here.
local H = LibILP.highs

local HEkk = H.HEkk
local HVector = H.HVector
local vecNew, vecCopy = H.vecNew, H.vecCopy
local abs, max, min, floor, sqrt = math.abs, math.max, math.min, math.floor, math.sqrt
local stdmax = H.stdmax
local band = bit.band

local HighsStatus = H.HighsStatus
local HighsDebugStatus = H.HighsDebugStatus
local HighsModelStatus = H.HighsModelStatus
local SimplexAlgorithm = H.SimplexAlgorithm
local highs_isInfinity = H.highs_isInfinity

local kHighsInf = H.kHighsInf
local kHighsDebugLevelCheap = H.kHighsDebugLevelCheap
local kHighsDebugLevelCostly = H.kHighsDebugLevelCostly
local kHighsDebugLevelExpensive = H.kHighsDebugLevelExpensive
local kHighsIllegalInfeasibilityMeasure = H.kHighsIllegalInfeasibilityMeasure
local kNonbasicFlagTrue, kNonbasicFlagFalse = H.kNonbasicFlagTrue, H.kNonbasicFlagFalse
local kNonbasicMoveUp, kNonbasicMoveDn, kNonbasicMoveZe = H.kNonbasicMoveUp, H.kNonbasicMoveDn, H.kNonbasicMoveZe

-- io/HighsIO.h (the fallbacks are HiGHS's values, for when that file is not loaded yet)
local kHighsLogDevLevelDetailed = H.kHighsLogDevLevelDetailed or 2
local kHighsLogDevLevelVerbose = H.kHighsLogDevLevelVerbose or 3

local ok_feasibility_difference = 1e-3

local large_basic_dual = 1e-12
local excessive_basic_dual = sqrt(large_basic_dual)

local large_residual_error = 1e-12
local excessive_residual_error = sqrt(large_residual_error)

local updated_dual_small_relative_error = 1e-12
local updated_dual_large_relative_error = sqrt(updated_dual_small_relative_error)
local updated_dual_small_absolute_error = 1e-6
local updated_dual_large_absolute_error = sqrt(updated_dual_small_absolute_error)

-- lp_data/HighsDebug.cpp
local function debugDebugToHighsStatus(debug_status)
    local ported = H.debugDebugToHighsStatus
    if ported then return ported(debug_status) end
    if debug_status == HighsDebugStatus.kWarning or debug_status == HighsDebugStatus.kLargeError then
        return HighsStatus.kWarning
    elseif debug_status == HighsDebugStatus.kError or debug_status == HighsDebugStatus.kExcessiveError or
        debug_status == HighsDebugStatus.kLogicalError then
        return HighsStatus.kError
    end
    return HighsStatus.kOk
end

local function debugWorseStatus(status0, status1)
    local ported = H.debugWorseStatus
    if ported then return ported(status0, status1) end
    return max(status0, status1)
end

function HEkk:debugInitialise()
    self.debug_solve_call_num_ = self.debug_solve_call_num_ + 1
    self.debug_initial_build_synthetic_tick_ = self.build_synthetic_tick_
    local debug_from_solve_call_num = -12
    local debug_num_solve = 3
    local debug_to_solve_call_num = debug_from_solve_call_num + debug_num_solve - 1
    local debug_build_synthetic_tick = 445560
    if self.debug_solve_call_num_ < debug_from_solve_call_num then
        self.debug_solve_report_ = false
    elseif self.debug_solve_call_num_ == debug_from_solve_call_num then
        self.debug_solve_report_ = self.build_synthetic_tick_ == debug_build_synthetic_tick
    elseif self.debug_solve_call_num_ > debug_to_solve_call_num then
        self.debug_solve_report_ = false
    end
    local time_from_solve_call_num = -1
    local time_to_solve_call_num = time_from_solve_call_num
    self.time_report_ = self.debug_solve_call_num_ >= time_from_solve_call_num and
        self.debug_solve_call_num_ <= time_to_solve_call_num
    local debug_basis_id = -999
    self.debug_basis_report_ = self.basis_.debug_id == debug_basis_id
    if self.debug_solve_report_ then
        self:debugReporting(-1)
        self:debugReporting(0, kHighsLogDevLevelVerbose)
    end
    if self.time_report_ then
        self:timeReporting(-1)
        self:timeReporting(0)
    end
end

-- a report only
function HEkk:debugReportInitialBasis() end

-- static HighsInt highs_analysis_level
local time_reporting_highs_analysis_level = 0

function HEkk:timeReporting(save_mod_recover)
    local options_ = self.options_
    if save_mod_recover == -1 then
        time_reporting_highs_analysis_level = options_.highs_analysis_level
    elseif save_mod_recover == 0 then
        -- Ensure that kHighsAnalysisLevelSolverTime is set
        if band(H.kHighsAnalysisLevelSolverTime, time_reporting_highs_analysis_level) == 0 then
            options_.highs_analysis_level = options_.highs_analysis_level + H.kHighsAnalysisLevelSolverTime
        end
    else
        options_.highs_analysis_level = time_reporting_highs_analysis_level
        -- (the report of the clocks is not ported; the port times nothing)
        self.analysis_.analyse_simplex_time = false
    end
end

-- static bool output_flag; static HighsInt log_dev_level, highs_analysis_level, highs_debug_level;
-- static bool analyse_simplex_runtime_data
local debug_reporting = {
    output_flag = false,
    log_dev_level = 0,
    highs_analysis_level = 0,
    highs_debug_level = 0,
    analyse_simplex_runtime_data = false,
}

function HEkk:debugReporting(save_mod_recover, log_dev_level_)
    if log_dev_level_ == nil then log_dev_level_ = kHighsLogDevLevelDetailed end
    local options_, analysis_ = self.options_, self.analysis_
    if save_mod_recover == -1 then
        debug_reporting.output_flag = options_.output_flag
        debug_reporting.log_dev_level = options_.log_dev_level
        debug_reporting.highs_analysis_level = options_.highs_analysis_level
        debug_reporting.highs_debug_level = options_.highs_debug_level
        debug_reporting.analyse_simplex_runtime_data = analysis_.analyse_simplex_runtime_data
    elseif save_mod_recover == 0 then
        options_.output_flag = true
        options_.log_dev_level = log_dev_level_
        options_.highs_analysis_level = H.kHighsAnalysisLevelSolverRuntimeData
        options_.highs_debug_level = kHighsDebugLevelCostly
        if log_dev_level_ == kHighsLogDevLevelVerbose then analysis_.analyse_simplex_runtime_data = true end
    else
        options_.output_flag = debug_reporting.output_flag
        options_.log_dev_level = debug_reporting.log_dev_level
        options_.highs_analysis_level = debug_reporting.highs_analysis_level
        options_.highs_debug_level = debug_reporting.highs_debug_level
        analysis_.analyse_simplex_runtime_data = debug_reporting.analyse_simplex_runtime_data
    end
end

-- static double max_max_basic_dual, max_max_primal_residual, max_max_dual_residual: they only
-- decide what is reported
local max_max_basic_dual = 0
local max_max_primal_residual = 0
local max_max_dual_residual = 0

function HEkk:debugSimplex(message, algorithm, phase, initialise)
    if self.options_.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    if initialise then
        max_max_basic_dual = 0
        max_max_primal_residual = 0
        max_max_dual_residual = 0
        return HighsDebugStatus.kOk
    end
    local return_status = HighsDebugStatus.kOk
    local lp = self.lp_
    local info = self.info_
    local basis = self.basis_
    local options = self.options_

    local num_col = lp.num_col_
    local num_row = lp.num_row_
    local num_tot = num_col + num_row

    -- Check the nonbasic flags are all kNonbasicFlagTrue or kNonbasicFlagFalse
    for iVar = 0, num_tot - 1 do
        local flag = basis.nonbasicFlag_[iVar]
        local flag_error = flag ~= kNonbasicFlagTrue and flag ~= kNonbasicFlagFalse
        if flag_error then return HighsDebugStatus.kLogicalError end
    end
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance
    local num_dual_infeasibility = 0
    local max_dual_infeasibility = 0
    local sum_dual_infeasibility = 0
    local num_primal_infeasibility = 0
    local max_primal_infeasibility = 0
    local sum_primal_infeasibility = 0
    -- Check the nonbasic variables
    for iVar = 0, num_tot - 1 do
        if basis.nonbasicFlag_[iVar] ~= kNonbasicFlagFalse then
            -- For nonbasic variables, check that they are on a bound (or free
            -- at 0 with correct nonbasic move. Determine dual infeasibilities
            local dual = info.workDual_[iVar]
            local lower = info.workLower_[iVar]
            local upper = info.workUpper_[iVar]
            local value = info.workValue_[iVar]
            local primal_error = 0
            local dual_infeasibility = 0
            local move
            if lower == upper then
                primal_error = abs(lower - value)
                move = kNonbasicMoveZe
            elseif value == lower then
                move = kNonbasicMoveUp
                dual_infeasibility = stdmax(-dual, 0.)
            elseif value == upper then
                move = kNonbasicMoveDn
                dual_infeasibility = stdmax(dual, 0.)
            else
                -- If not fixed or at a bound, only valid status can be zero and free
                primal_error = abs(value)
                move = kNonbasicMoveZe
                dual_infeasibility = abs(dual)
            end
            if dual_infeasibility > 0 then
                if dual_infeasibility > dual_feasibility_tolerance then
                    num_dual_infeasibility = num_dual_infeasibility + 1
                end
                max_dual_infeasibility = stdmax(dual_infeasibility, max_dual_infeasibility)
                sum_dual_infeasibility = sum_dual_infeasibility + dual_infeasibility
            end
            if primal_error ~= 0 then return HighsDebugStatus.kLogicalError end
            local move_error = move ~= basis.nonbasicMove_[iVar]
            if move_error then return HighsDebugStatus.kLogicalError end
        end
    end
    -- Check the basic variables
    local max_basic_dual = 0
    local base = info.primal_simplex_phase1_cost_perturbation_multiplier * 5e-7
    for iRow = 0, num_row - 1 do
        local iVar = basis.basicIndex_[iRow]
        -- For basic variables, check that the nonbasic flag isn't set,
        -- that nonbasicMove is zero, that baseLower/Upper are correct,
        -- that the dual is zero and, in primal phase 1, that the cost is
        -- correct. Determine primal infeasibilities
        local nonbasicFlag_error = basis.nonbasicFlag_[iVar] == kNonbasicFlagTrue
        if nonbasicFlag_error then return HighsDebugStatus.kLogicalError end
        local nonbasicMove_error = (basis.nonbasicMove_[iVar] ~= 0)
        if nonbasicMove_error then return HighsDebugStatus.kLogicalError end
        local workLower = info.workLower_[iVar]
        local workUpper = info.workUpper_[iVar]
        local cost = info.workCost_[iVar]
        local dual = info.workDual_[iVar]
        local lower = info.baseLower_[iRow]
        local upper = info.baseUpper_[iRow]
        local value = info.baseValue_[iRow]
        local baseBound_error = workLower ~= lower or workUpper ~= upper
        if baseBound_error then return HighsDebugStatus.kLogicalError end
        max_basic_dual = stdmax(abs(dual), max_basic_dual)
        local bound_violated = 0
        if value < lower - primal_feasibility_tolerance then
            bound_violated = -1
        elseif value > upper + primal_feasibility_tolerance then
            bound_violated = 1
        end
        if algorithm == SimplexAlgorithm.kPrimal and phase == 1 then
            local primal_phase1_cost = bound_violated
            if base ~= 0 then primal_phase1_cost = primal_phase1_cost * (1 + base * info.numTotRandomValue_[iRow]) end
            local primal_phase1_cost_error = (abs(cost - primal_phase1_cost) ~= 0.0)
            if primal_phase1_cost_error then return HighsDebugStatus.kLogicalError end
        end
        if bound_violated ~= 0 then
            -- @primal_infeasibility calculation
            local primal_infeasibility = 0
            if bound_violated < 0 then
                primal_infeasibility = lower - value
            else
                primal_infeasibility = value - upper
            end
            if primal_infeasibility > primal_feasibility_tolerance then
                num_primal_infeasibility = num_primal_infeasibility + 1
            end
            max_primal_infeasibility = stdmax(primal_infeasibility, max_primal_infeasibility)
            sum_primal_infeasibility = sum_primal_infeasibility + primal_infeasibility
        end
    end
    -- Report on basic dual values
    if max_basic_dual > excessive_basic_dual then
        return_status = debugWorseStatus(HighsDebugStatus.kError, return_status)
    elseif max_basic_dual > large_basic_dual then
        return_status = debugWorseStatus(HighsDebugStatus.kWarning, return_status)
    else
        return_status = debugWorseStatus(HighsDebugStatus.kOk, return_status)
    end
    if max_basic_dual > 2 * max_max_basic_dual then max_max_basic_dual = max_basic_dual end
    -- Check that the number, max and sums of primal and dual infeasibilities (if
    -- known) are correct
    local info_num_primal_infeasibility = info.num_primal_infeasibilities
    if info_num_primal_infeasibility >= 0 then
        local illegal_num_primal_infeasibility = num_primal_infeasibility ~= info_num_primal_infeasibility
        if illegal_num_primal_infeasibility then return HighsDebugStatus.kLogicalError end
    end
    local info_max_primal_infeasibility = info.max_primal_infeasibility
    if info_max_primal_infeasibility ~= kHighsIllegalInfeasibilityMeasure then
        local illegal_max_primal_infeasibility = abs(max_primal_infeasibility - info_max_primal_infeasibility) >
            ok_feasibility_difference
        if illegal_max_primal_infeasibility then return HighsDebugStatus.kLogicalError end
    end
    local info_sum_primal_infeasibility = info.sum_primal_infeasibilities
    if info_sum_primal_infeasibility ~= kHighsIllegalInfeasibilityMeasure then
        local illegal_sum_primal_infeasibility = abs(sum_primal_infeasibility - info_sum_primal_infeasibility) >
            ok_feasibility_difference
        if illegal_sum_primal_infeasibility then return HighsDebugStatus.kLogicalError end
    end
    local info_num_dual_infeasibility = info.num_dual_infeasibilities
    if info_num_dual_infeasibility >= 0 then
        local illegal_num_dual_infeasibility = num_dual_infeasibility ~= info_num_dual_infeasibility
        if illegal_num_dual_infeasibility then return HighsDebugStatus.kLogicalError end
    end
    local info_max_dual_infeasibility = info.max_dual_infeasibility
    if info_max_dual_infeasibility ~= kHighsIllegalInfeasibilityMeasure then
        local illegal_max_dual_infeasibility = abs(max_dual_infeasibility - info_max_dual_infeasibility) >
            ok_feasibility_difference
        if illegal_max_dual_infeasibility then return HighsDebugStatus.kLogicalError end
    end
    local info_sum_dual_infeasibility = info.sum_dual_infeasibilities
    if info_sum_dual_infeasibility ~= kHighsIllegalInfeasibilityMeasure then
        local illegal_sum_dual_infeasibility = abs(sum_dual_infeasibility - info_sum_dual_infeasibility) >
            ok_feasibility_difference
        if illegal_sum_dual_infeasibility then return HighsDebugStatus.kLogicalError end
    end
    -- Check any assumed feasibility
    local require_primal_feasible_in_primal_simplex = algorithm == SimplexAlgorithm.kPrimal and
        (phase == 0 or phase == 2)
    local require_primal_feasible_in_dual_simplex = algorithm == SimplexAlgorithm.kDual and phase == 0
    local require_primal_feasible = require_primal_feasible_in_primal_simplex or
        require_primal_feasible_in_dual_simplex
    local illegal_primal_infeasibility = require_primal_feasible and num_primal_infeasibility > 0
    if illegal_primal_infeasibility then
        -- Should be primal feasible, but isn't
        return HighsDebugStatus.kLogicalError
    end
    local require_dual_feasible_in_dual_simplex = algorithm == SimplexAlgorithm.kDual and
        self.status_.has_fresh_rebuild and info.allow_cost_perturbation

    local illegal_dual_infeasibility = (require_dual_feasible_in_dual_simplex or phase == 0) and
        num_dual_infeasibility > 0
    if illegal_dual_infeasibility then
        -- Dual simplex or optimal but has dual infeasibilities
        return HighsDebugStatus.kLogicalError
    end

    if options.highs_debug_level < kHighsDebugLevelCostly then return return_status end
    -- Now determine the primal and dual residuals.
    --
    -- This uses the primal values for the columns to determine row
    -- activities that are checked against the primal values for the
    -- rows. It uses the pi vector to determine column duals. The
    -- entries of the pi vector are the negated duals for nonbasic rows,
    -- and costs for basic rows. The latter are normally zero, but will
    -- be nonzero if the constraint is violated in primal phase 1, or if
    -- the row cost is a perturbed zero in dual simplex.
    local primal_value = vecNew(num_tot, 0)
    local dual_value = vecNew(num_tot, 0)
    for iVar = 0, num_tot - 1 do
        primal_value[iVar] = info.workValue_[iVar]
        dual_value[iVar] = info.workDual_[iVar]
    end
    for iRow = 0, num_row - 1 do
        local iVar = basis.basicIndex_[iRow]
        primal_value[iVar] = info.baseValue_[iRow]
        dual_value[iVar] = -info.workCost_[iVar]
    end
    -- Accumulate primal_activities
    local max_dual_residual = 0
    local primal_activity = vecNew(num_row, 0)
    local a_start, a_index, a_value = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_
    for iCol = 0, num_col - 1 do
        local dual = info.workCost_[iCol]
        local value = primal_value[iCol]
        for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
            local iRow = a_index[iEl]
            local iVar = num_col + iRow
            local Avalue = a_value[iEl]
            primal_activity[iRow] = primal_activity[iRow] + value * Avalue
            dual = dual + dual_value[iVar] * Avalue
        end
        local dual_residual = abs(dual - info.workDual_[iCol])
        max_dual_residual = stdmax(dual_residual, max_dual_residual)
    end
    -- Remember that simplex row values are the negated row activities
    local max_primal_residual = 0
    for iRow = 0, num_row - 1 do
        local iVar = num_col + iRow
        local primal_residual = abs(primal_activity[iRow] + primal_value[iVar])
        max_primal_residual = stdmax(primal_residual, max_primal_residual)
    end
    if max_primal_residual > excessive_residual_error then
        return_status = debugWorseStatus(HighsDebugStatus.kError, return_status)
    elseif max_primal_residual > large_residual_error then
        return_status = debugWorseStatus(HighsDebugStatus.kWarning, return_status)
    else
        return_status = debugWorseStatus(HighsDebugStatus.kOk, return_status)
    end
    if max_primal_residual > 2 * max_max_primal_residual then max_max_primal_residual = max_primal_residual end
    if max_dual_residual > excessive_residual_error then
        return_status = debugWorseStatus(HighsDebugStatus.kError, return_status)
    elseif max_dual_residual > large_residual_error then
        return_status = debugWorseStatus(HighsDebugStatus.kWarning, return_status)
    else
        return_status = debugWorseStatus(HighsDebugStatus.kOk, return_status)
    end
    if max_dual_residual > 2 * max_max_dual_residual then max_max_dual_residual = max_dual_residual end
    return return_status
end

-- Methods below are not called externally

-- a report only
function HEkk:debugReportReinvertOnNumericalTrouble(method_name, numerical_trouble_measure, alpha_from_col,
                                                    alpha_from_row, numerical_trouble_tolerance, reinvert) end

function HEkk:debugUpdatedDual(updated_dual, computed_dual)
    local options = self.options_
    if options.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local updated_dual_absolute_error = abs(updated_dual - computed_dual)
    local updated_dual_relative_error = updated_dual_absolute_error / stdmax(abs(computed_dual), 1.0)
    local sign_error = updated_dual * computed_dual <= 0
    local at_least_small_error = sign_error or updated_dual_absolute_error > updated_dual_small_absolute_error or
        updated_dual_relative_error > updated_dual_small_relative_error
    if not at_least_small_error then return return_status end

    if updated_dual_relative_error > updated_dual_large_relative_error or
        updated_dual_absolute_error > updated_dual_large_absolute_error then
        return_status = HighsDebugStatus.kLargeError
    elseif updated_dual_relative_error > updated_dual_small_relative_error or
        updated_dual_absolute_error > updated_dual_small_absolute_error then
        return_status = HighsDebugStatus.kSmallError
    else
        return_status = HighsDebugStatus.kOk
    end
    if sign_error then return_status = HighsDebugStatus.kLargeError end
    return return_status
end

function HEkk:debugRetainedDataOk(lp)
    if not self.status_.initialised_for_new_lp or self.options_.highs_debug_level < kHighsDebugLevelCostly then
        return HighsDebugStatus.kNotChecked
    end
    local return_status = HighsDebugStatus.kOk

    if self.status_.has_basis then
        local call_status = self:debugBasisCorrect(lp)
        local basis_correct = debugDebugToHighsStatus(call_status) ~= HighsStatus.kError
        if not basis_correct then return_status = HighsDebugStatus.kLogicalError end
    end

    if self.status_.has_invert then
        local call_status = self:debugNlaCheckInvert("HEkk::debugRetainedDataOk")
        local invert_ok = debugDebugToHighsStatus(call_status) ~= HighsStatus.kError
        if not invert_ok then return_status = HighsDebugStatus.kLogicalError end
    end
    return return_status
end

function HEkk:debugBasisCorrect(lp)
    -- Nontrivially expensive analysis of a Simplex basis, checking
    -- consistency, and then correctness of nonbasicMove
    local options = self.options_
    if options.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local consistent = self:debugBasisConsistent() ~= HighsDebugStatus.kLogicalError
    if not consistent then return_status = HighsDebugStatus.kLogicalError end
    if options.highs_debug_level < kHighsDebugLevelCostly then return return_status end
    local correct_nonbasicMove = self:debugNonbasicMove(lp) ~= HighsDebugStatus.kLogicalError
    if not correct_nonbasicMove then return_status = HighsDebugStatus.kLogicalError end
    return return_status
end

function HEkk:debugBasisConsistent()
    -- Cheap analysis of a Simplex basis, checking vector sizes, numbers
    -- of basic/nonbasic variables and non-repetition of basic variables
    if self.options_.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local lp = self.lp_
    local basis = self.basis_
    -- Check consistency of nonbasicFlag
    if self:debugNonbasicFlagConsistent() == HighsDebugStatus.kLogicalError then
        return_status = HighsDebugStatus.kLogicalError
    end
    local right_size = basis.basicIndex_.n == lp.num_row_
    -- Check consistency of basicIndex
    if not right_size then return_status = HighsDebugStatus.kLogicalError end
    -- Use localNonbasicFlag so that duplicate entries in basicIndex can
    -- be spotted
    local localNonbasicFlag = vecCopy(basis.nonbasicFlag_)
    for iRow = 0, lp.num_row_ - 1 do
        local iCol = basis.basicIndex_[iRow]
        -- (an entry that is not there, where the C++ reads beyond the vector, counts as an error)
        local flag = iCol ~= nil and localNonbasicFlag[iCol] or nil
        -- Indicate that this column has been found in basicIndex
        if iCol ~= nil then localNonbasicFlag[iCol] = -1 end
        if flag ~= 0 then
            -- Nonzero value for localNonbasicFlag entry means that column is either
            -- nonbasic, or is -1 since it has already been found in basicIndex
            return_status = HighsDebugStatus.kLogicalError
        end
    end
    return return_status
end

function HEkk:debugNonbasicFlagConsistent()
    if self.options_.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local lp = self.lp_
    local basis = self.basis_
    local numTot = lp.num_col_ + lp.num_row_
    local right_size = basis.nonbasicFlag_.n == numTot
    if not right_size then return_status = HighsDebugStatus.kLogicalError end
    local num_basic_variables = 0
    for var = 0, numTot - 1 do
        if basis.nonbasicFlag_[var] == kNonbasicFlagFalse then num_basic_variables = num_basic_variables + 1 end
    end
    local right_num_basic_variables = num_basic_variables == lp.num_row_
    if not right_num_basic_variables then return_status = HighsDebugStatus.kLogicalError end
    return return_status
end

function HEkk:debugNonbasicMove(pass_lp)
    -- Non-trivially expensive check of NonbasicMove
    if self.options_.highs_debug_level < kHighsDebugLevelCostly then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local basis = self.basis_
    local num_free_variable_move_errors = 0
    local num_lower_bounded_variable_move_errors = 0
    local num_upper_bounded_variable_move_errors = 0
    local num_boxed_variable_move_errors = 0
    local num_fixed_variable_move_errors = 0
    -- (without an LP passed, that of the HEkk is used)
    local use_lp = pass_lp or self.lp_
    local num_col = use_lp.num_col_
    local num_row = use_lp.num_row_

    local numTot = num_col + num_row
    local right_size = basis.nonbasicMove_.n == numTot
    -- Check consistency of nonbasicMove
    if not right_size then return_status = HighsDebugStatus.kLogicalError end
    local lower
    local upper

    local nonbasicFlag_, nonbasicMove_ = basis.nonbasicFlag_, basis.nonbasicMove_
    for iVar = 0, numTot - 1 do
        if nonbasicFlag_[iVar] ~= 0 then
            -- Nonbasic variable
            if iVar < num_col then
                lower = use_lp.col_lower_[iVar]
                upper = use_lp.col_upper_[iVar]
            else
                local iRow = iVar - num_col
                lower = -use_lp.row_upper_[iRow]
                upper = -use_lp.row_lower_[iRow]
            end

            if highs_isInfinity(upper) then
                if highs_isInfinity(-lower) then
                    -- Free
                    if nonbasicMove_[iVar] ~= 0 then
                        num_free_variable_move_errors = num_free_variable_move_errors + 1
                    end
                else
                    -- Only lower bounded
                    if nonbasicMove_[iVar] ~= kNonbasicMoveUp then
                        num_lower_bounded_variable_move_errors = num_lower_bounded_variable_move_errors + 1
                    end
                end
            else
                if highs_isInfinity(-lower) then
                    -- Only upper bounded
                    if nonbasicMove_[iVar] ~= kNonbasicMoveDn then
                        num_upper_bounded_variable_move_errors = num_upper_bounded_variable_move_errors + 1
                    end
                else
                    -- Boxed or fixed
                    if lower ~= upper then
                        -- Boxed
                        if nonbasicMove_[iVar] == 0 then
                            num_boxed_variable_move_errors = num_boxed_variable_move_errors + 1
                        end
                    else
                        -- Fixed
                        if nonbasicMove_[iVar] ~= 0 then
                            num_fixed_variable_move_errors = num_fixed_variable_move_errors + 1
                        end
                    end
                end
            end
        end
    end
    local num_errors = num_free_variable_move_errors + num_lower_bounded_variable_move_errors +
        num_upper_bounded_variable_move_errors + num_boxed_variable_move_errors + num_fixed_variable_move_errors

    if num_errors ~= 0 then return_status = HighsDebugStatus.kLogicalError end
    return return_status
end

function HEkk:debugNlaScalingOk(lp)
    local ok = true
    local simplex_nla = self.simplex_nla_
    if lp.scale_.has_scaling then
        -- The LP has scaling, so ensure that the simplex NLA has its scaling
        ok = simplex_nla.scale_ == lp.scale_
    else
        -- The LP has no scaling, so ensure that the simplex NLA has no scaling
        ok = simplex_nla.scale_ == nil
    end
    return ok
end

function HEkk:debugNlaCheckInvert(message, alt_debug_level)
    return self.simplex_nla_:debugCheckInvert(message, alt_debug_level)
end

function HEkk:debugOkForSolve(algorithm, phase)
    if self.options_.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local lp = self.lp_
    local basis = self.basis_
    -- Minimal check - just look at flags. This means we trust them!
    -- (what is missing is only reported)
    if self.options_.highs_debug_level < kHighsDebugLevelCostly then return return_status end
    -- Basis and data check
    if self:debugBasisConsistent() == HighsDebugStatus.kLogicalError then return HighsDebugStatus.kLogicalError end
    -- Check work cost, lower, upper and range
    if not self:debugWorkArraysOk(algorithm, phase) then return HighsDebugStatus.kLogicalError end
    local numTot = lp.num_col_ + lp.num_row_
    -- Check nonbasic move against work cost, lower, upper and range
    for var = 0, numTot - 1 do
        if basis.nonbasicFlag_[var] ~= 0 then
            -- Nonbasic variable
            if not self:debugOneNonbasicMoveVsWorkArraysOk(var) then return HighsDebugStatus.kLogicalError end
        end
    end
    return return_status
end

function HEkk:debugWorkArraysOk(algorithm, phase)
    local lp = self.lp_
    local info = self.info_
    local ok = true
    -- Don't check dual simplex phase 1 bounds or perturbed bounds
    local dual_phase1 = algorithm == SimplexAlgorithm.kDual and phase == 1
    local primal_phase1 = algorithm == SimplexAlgorithm.kPrimal and phase == 1
    if not (dual_phase1 or info.bounds_perturbed) then
        for col = 0, lp.num_col_ - 1 do
            local var = col
            if not highs_isInfinity(-info.workLower_[var]) then
                local lp_lower = info.workLower_[var]
                ok = lp_lower == lp.col_lower_[col]
                if not ok then return ok end
            end
            if not highs_isInfinity(info.workUpper_[var]) then
                local lp_upper = info.workUpper_[var]
                ok = lp_upper == lp.col_upper_[col]
                if not ok then return ok end
            end
        end
        for row = 0, lp.num_row_ - 1 do
            local var = lp.num_col_ + row
            if not highs_isInfinity(-info.workLower_[var]) then
                local lp_lower = info.workLower_[var]
                ok = lp_lower == -lp.row_upper_[row]
                if not ok then return ok end
            end
            if not highs_isInfinity(info.workUpper_[var]) then
                local lp_upper = info.workUpper_[var]
                ok = lp_upper == -lp.row_lower_[row]
                if not ok then return ok end
            end
        end
        local numTot = lp.num_col_ + lp.num_row_
        for var = 0, numTot - 1 do
            ok = info.workRange_[var] == (info.workUpper_[var] - info.workLower_[var])
            if not ok then return ok end
        end
    end
    -- Don't check costs against the LP, when using primal simplex in
    -- primal phase 1, if the LP is primal infeasible, or if the costs
    -- have been changed
    local costs_changed = info.costs_perturbed or info.costs_shifted
    if not (primal_phase1 or self.model_status_ == HighsModelStatus.kInfeasible or costs_changed) then
        for col = 0, lp.num_col_ - 1 do
            local var = col
            local work_cost = info.workCost_[var]
            local ok_cost = lp.sense_ * lp.col_cost_[col]
            ok = work_cost == ok_cost
            if not ok then return ok end
        end
        for row = 0, lp.num_row_ - 1 do
            local var = lp.num_col_ + row
            ok = info.workCost_[var] == 0.
            if not ok then return ok end
        end
    end
    -- ok must be true if we reach here
    return ok
end

function HEkk:debugOneNonbasicMoveVsWorkArraysOk(var)
    local info = self.info_
    local basis = self.basis_
    -- Make sure we're not checking a basic variable
    if basis.nonbasicFlag_[var] == 0 then return true end
    local ok
    if not highs_isInfinity(-info.workLower_[var]) then
        if not highs_isInfinity(info.workUpper_[var]) then
            -- Finite lower and upper bounds so nonbasic move depends on whether they
            -- are equal
            if info.workLower_[var] == info.workUpper_[var] then
                -- Fixed variable
                ok = basis.nonbasicMove_[var] == kNonbasicMoveZe
                if not ok then return ok end
                ok = info.workValue_[var] == info.workLower_[var]
                if not ok then return ok end
            else
                -- Boxed variable
                ok = (basis.nonbasicMove_[var] == kNonbasicMoveUp) or (basis.nonbasicMove_[var] == kNonbasicMoveDn)
                if not ok then return ok end
                if basis.nonbasicMove_[var] == kNonbasicMoveUp then
                    ok = info.workValue_[var] == info.workLower_[var]
                    if not ok then return ok end
                else
                    ok = info.workValue_[var] == info.workUpper_[var]
                    if not ok then return ok end
                end
            end
        else
            -- Infinite upper bound
            ok = basis.nonbasicMove_[var] == kNonbasicMoveUp
            if not ok then return ok end
            ok = info.workValue_[var] == info.workLower_[var]
            if not ok then return ok end
        end
    else
        -- Infinite lower bound
        if not highs_isInfinity(info.workUpper_[var]) then
            ok = basis.nonbasicMove_[var] == kNonbasicMoveDn
            if not ok then return ok end
            ok = info.workValue_[var] == info.workUpper_[var]
            if not ok then return ok end
        else
            -- Infinite upper bound
            ok = basis.nonbasicMove_[var] == kNonbasicMoveZe
            if not ok then return ok end
            ok = info.workValue_[var] == 0.0
            if not ok then return ok end
        end
    end
    -- ok must be true if we reach here
    return ok
end

function HEkk:debugNonbasicFreeColumnSet(num_free_col, nonbasic_free_col_set)
    local options = self.options_
    if options.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local lp = self.lp_
    local info = self.info_
    local basis = self.basis_
    local num_tot = lp.num_col_ + lp.num_row_

    -- Check the number of free columns
    local check_num_free_col = 0
    for iVar = 0, num_tot - 1 do
        if info.workLower_[iVar] <= -kHighsInf and info.workUpper_[iVar] >= kHighsInf then
            check_num_free_col = check_num_free_col + 1
        end
    end
    if check_num_free_col ~= num_free_col then return HighsDebugStatus.kLogicalError end
    if num_free_col == 0 then return HighsDebugStatus.kOk end
    -- Debug HSet nonbasic_free_col
    local nonbasic_free_col_ok = nonbasic_free_col_set:debug()
    if not nonbasic_free_col_ok then return HighsDebugStatus.kLogicalError end

    -- Check that we have the right number of nonbasic free columns
    local num_nonbasic_free_col = nonbasic_free_col_set:count()
    local check_num_nonbasic_free_col = 0
    for iVar = 0, num_tot - 1 do
        local nonbasic_free = basis.nonbasicFlag_[iVar] == kNonbasicFlagTrue and info.workLower_[iVar] <= -kHighsInf and
            info.workUpper_[iVar] >= kHighsInf
        if nonbasic_free then check_num_nonbasic_free_col = check_num_nonbasic_free_col + 1 end
    end
    if check_num_nonbasic_free_col ~= num_nonbasic_free_col then return HighsDebugStatus.kLogicalError end
    -- Check that all in the set are nonbasic free columns
    local nonbasic_free_col_set_entry = nonbasic_free_col_set:entry()
    for ix = 0, num_nonbasic_free_col - 1 do
        local iVar = nonbasic_free_col_set_entry[ix]
        local nonbasic_free = basis.nonbasicFlag_[iVar] == kNonbasicFlagTrue and info.workLower_[iVar] <= -kHighsInf and
            info.workUpper_[iVar] >= kHighsInf
        if not nonbasic_free then return HighsDebugStatus.kLogicalError end
    end
    return HighsDebugStatus.kOk
end

function HEkk:devDebugDualSteepestEdgeWeights(message)
    -- Possibly force the expensive check for development work
    -- (check_dual_edge_weights = false in the source)
    return self:debugDualSteepestEdgeWeights()
end

function HEkk:debugDualSteepestEdgeWeights(alt_debug_level)
    if alt_debug_level == nil then alt_debug_level = -1 end
    local use_debug_level = (alt_debug_level >= 0) and alt_debug_level or self.options_.highs_debug_level
    if use_debug_level < kHighsDebugLevelCostly then return HighsDebugStatus.kNotChecked end
    local lp = self.lp_
    local num_row = lp.num_row_
    local dual_edge_weight_ = self.dual_edge_weight_
    local dual_steepest_edge_weight_norm = 0
    local dual_steepest_edge_weight_error = 0
    local num_check_weight
    if use_debug_level < kHighsDebugLevelExpensive then
        for iRow = 0, num_row - 1 do
            dual_steepest_edge_weight_norm = dual_steepest_edge_weight_norm + abs(dual_edge_weight_[iRow])
        end
        -- Just check a few weights
        num_check_weight = max(1, min(10, floor(num_row / 10)))
        local row_ep = HVector.new()
        row_ep:setup(num_row)
        for iCheck = 0, num_check_weight - 1 do
            local iRow = self.random_:integer(num_row)
            local true_weight = self:computeDualSteepestEdgeWeight(iRow, row_ep)
            dual_steepest_edge_weight_error = dual_steepest_edge_weight_error +
                abs(dual_edge_weight_[iRow] - true_weight)
        end
    else
        -- Check all weights
        num_check_weight = num_row
        local updated_dual_edge_weight = vecCopy(dual_edge_weight_)
        self:computeDualSteepestEdgeWeights()
        for iRow = 0, num_row - 1 do
            dual_steepest_edge_weight_norm = dual_steepest_edge_weight_norm + abs(dual_edge_weight_[iRow])
            local error = abs(updated_dual_edge_weight[iRow] - dual_edge_weight_[iRow])
            dual_steepest_edge_weight_error = dual_steepest_edge_weight_error + error
        end
        -- this->dual_edge_weight_ = updated_dual_edge_weight
        for iRow = 0, updated_dual_edge_weight.n - 1 do dual_edge_weight_[iRow] = updated_dual_edge_weight[iRow] end
        dual_edge_weight_.n = updated_dual_edge_weight.n
    end
    -- Now assess the relative error
    local relative_dual_steepest_edge_weight_error = dual_steepest_edge_weight_error / dual_steepest_edge_weight_norm
    local large_relative_dual_steepest_edge_weight_error = 1e-3
    if relative_dual_steepest_edge_weight_error > 10 * self.debug_max_relative_dual_steepest_edge_weight_error then
        self.debug_max_relative_dual_steepest_edge_weight_error = relative_dual_steepest_edge_weight_error
        if relative_dual_steepest_edge_weight_error > large_relative_dual_steepest_edge_weight_error then
            return HighsDebugStatus.kLargeError
        end
    end
    return HighsDebugStatus.kOk
end

function HEkk:debugRowMatrix() return HighsDebugStatus.kOk end

-- static vector<double> previous_dual
local previous_dual = H.vec()

function HEkk:debugComputeDual(initialise)
    local info = self.info_
    if initialise then
        previous_dual = vecCopy(info.workDual_)
        return HighsDebugStatus.kOk
    end
    -- (what follows in HiGHS counts the changes of the duals for a report: only the side effect on
    -- the saved duals, zeroed for the basic variables, is kept)
    local basis = self.basis_
    local num_tot = self.lp_.num_col_ + self.lp_.num_row_
    for iVar = 0, num_tot - 1 do
        if basis.nonbasicFlag_[iVar] == 0 then previous_dual[iVar] = 0 end
    end
    return HighsDebugStatus.kOk
end

function HEkk:debugSimplexDualInfeasible(message, force_report)
    self:computeSimplexDualInfeasible()
    return HighsDebugStatus.kOk
end

function HEkk:debugNoShiftsOrPerturbations()
    local info_ = self.info_
    local model_status_ = self.model_status_
    if model_status_ == HighsModelStatus.kOptimal then
        if info_.costs_shifted or info_.costs_perturbed or info_.bounds_shifted or info_.bounds_perturbed then
            return false
        end
    elseif model_status_ == HighsModelStatus.kInfeasible then
        if info_.bounds_shifted or info_.bounds_perturbed then return false end
    elseif model_status_ == HighsModelStatus.kUnboundedOrInfeasible then
        if info_.costs_shifted or info_.costs_perturbed then return false end
    else
        return true
    end
    return true
end
