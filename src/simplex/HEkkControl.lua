-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkControl.cpp, HiGHS 1.16.0. MIT licence.
--
-- The methods of HEkk (simplex/HEkk.lua) that control the simplex solvers: the densities of the
-- results of the operations, which decide the hyper-sparse paths, and the switch from dual
-- steepest edge to Devex weights.
--
--   density = ekk:updateOperationResultDensity(local_density, density)
--
-- `double& density` is passed in and returned:
-- info.col_aq_density = ekk:updateOperationResultDensity(local_col_aq_density, info.col_aq_density).
local H = LibILP.highs

local HEkk = H.HEkk
local abs, log = math.abs, math.log
local stdmax = H.stdmax

local kRunningAverageMultiplier = H.kRunningAverageMultiplier

function HEkk:initialiseControl()
    local info_, options_ = self.info_, self.options_
    -- Copy tolerances from options
    info_.allow_dual_steepest_edge_to_devex_switch = options_.simplex_dual_edge_weight_strategy ==
        H.kSimplexEdgeWeightStrategyChoose
    info_.dual_steepest_edge_weight_log_error_threshold = options_.dual_steepest_edge_weight_log_error_threshold
    info_.control_iteration_count0 = self.iteration_count_
    -- Initialise the densities
    info_.col_aq_density = 0
    info_.row_ep_density = 0
    info_.row_ap_density = 0
    info_.row_DSE_density = 0
    info_.col_steepest_edge_density = 0
    info_.col_basic_feasibility_change_density = 0
    info_.row_basic_feasibility_change_density = 0
    info_.col_BFRT_density = 0
    info_.primal_col_density = 0
    -- Set the row_dual_density to 1 since it's assumed all costs are at
    -- least perturbed from zero, if not initially nonzero
    info_.dual_col_density = 1
    -- Initialise the data used to determine the switch from DSE to
    -- Devex
    info_.costly_DSE_frequency = 0
    info_.num_costly_DSE_iteration = 0
    info_.costly_DSE_measure = 0
    info_.average_log_low_DSE_weight_error = 0
    info_.average_log_high_DSE_weight_error = 0
end

-- void updateOperationResultDensity(const double local_density, double& density) const
function HEkk:updateOperationResultDensity(local_density, density)
    density = (1 - kRunningAverageMultiplier) * density + kRunningAverageMultiplier * local_density
    return density
end

function HEkk:assessDSEWeightError(computed_edge_weight, updated_edge_weight)
    local info_ = self.info_
    -- Compute the (relative) dual steepest edge weight error for
    -- analysis and debugging
    self.edge_weight_error_ = abs(updated_edge_weight - computed_edge_weight) / stdmax(1.0, computed_edge_weight)
    -- Compute the relative deviation in the updated weight compared
    -- with the computed weight
    local weight_relative_deviation
    if updated_edge_weight < computed_edge_weight then
        -- Updated weight is low
        weight_relative_deviation = computed_edge_weight / updated_edge_weight
        info_.average_log_low_DSE_weight_error = 0.99 * info_.average_log_low_DSE_weight_error +
            0.01 * log(weight_relative_deviation)
    else
        -- Updated weight is correct or high
        weight_relative_deviation = updated_edge_weight / computed_edge_weight
        info_.average_log_high_DSE_weight_error = 0.99 * info_.average_log_high_DSE_weight_error +
            0.01 * log(weight_relative_deviation)
    end
end

function HEkk:switchToDevex()
    local info_ = self.info_
    -- Parameters controlling switch from DSE to Devex on cost
    local kCostlyDseMeasureLimit = 1000.0
    local kCostlyDseMinimumDensity = 0.01
    local kCostlyDseFractionNumTotalIterationBeforeSwitch = 0.1
    local kCostlyDseFractionNumCostlyDseIterationBeforeSwitch = 0.05
    local switch_to_devex = false
    -- Firstly consider switching on the basis of NLA cost
    local costly_DSE_measure_denominator
    costly_DSE_measure_denominator = stdmax(stdmax(info_.row_ep_density, info_.col_aq_density), info_.row_ap_density)
    if costly_DSE_measure_denominator > 0 then
        info_.costly_DSE_measure = info_.row_DSE_density / costly_DSE_measure_denominator
        info_.costly_DSE_measure = info_.costly_DSE_measure * info_.costly_DSE_measure
    else
        info_.costly_DSE_measure = 0
    end
    local costly_DSE_iteration = info_.costly_DSE_measure > kCostlyDseMeasureLimit and
        info_.row_DSE_density > kCostlyDseMinimumDensity
    info_.costly_DSE_frequency = (1 - kRunningAverageMultiplier) * info_.costly_DSE_frequency
    if costly_DSE_iteration then
        info_.num_costly_DSE_iteration = info_.num_costly_DSE_iteration + 1
        info_.costly_DSE_frequency = info_.costly_DSE_frequency + kRunningAverageMultiplier * 1.0
        -- What if non-dual iterations have been performed: need to think about this
        local local_iteration_count = self.iteration_count_ - info_.control_iteration_count0
        local local_num_tot = self.lp_.num_col_ + self.lp_.num_row_
        -- Switch to Devex if at least 5% of the (at least) 0.1NumTot iterations
        -- have been costly
        switch_to_devex = info_.allow_dual_steepest_edge_to_devex_switch and
            (info_.num_costly_DSE_iteration >
                local_iteration_count * kCostlyDseFractionNumCostlyDseIterationBeforeSwitch) and
            (local_iteration_count > kCostlyDseFractionNumTotalIterationBeforeSwitch * local_num_tot)
    end
    if not switch_to_devex then
        -- Secondly consider switching on the basis of weight accuracy
        local local_measure = info_.average_log_low_DSE_weight_error + info_.average_log_high_DSE_weight_error
        local local_threshold = info_.dual_steepest_edge_weight_log_error_threshold
        switch_to_devex = info_.allow_dual_steepest_edge_to_devex_switch and local_measure > local_threshold
    end
    return switch_to_devex
end
