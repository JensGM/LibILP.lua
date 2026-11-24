-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HighsSimplexAnalysis.h and HighsSimplexAnalysis.cpp, HiGHS 1.16.0.
-- MIT licence.
--
-- Analyse simplex iterations, both for run-time control and data gathering.
--
-- Only what the logic of the solver reads or writes is ported (PORTING.md, "No output"): the
-- fields, which the simplex solvers set every iteration and HEkk reads back, setup(), the record
-- of the accuracy of the dual steepest edge weights, the prediction of the density of a solve and
-- the data on the form of INVERT. HiGHS's timers and reports are dropped:
--
--   * analyse_simplex_time and analyse_factor_time are always false, there are no clocks
--     (thread_simplex_clocks, thread_factor_clocks) and pointer_serial_factor_clocks is nil, which
--     is what the solvers pass on to FTRAN and BTRAN as the "factor timer clock pointer";
--   * simplexTimerStart / Stop and the other clock methods, the records of each operation and each
--     iteration (operationRecordBefore / After, iterationRecord, iterationRecordMajor) and every
--     report are there, so that code written from the C++ can call them, and do nothing. The
--     flags that guard them in the C++ (analyse_simplex_summary_data, analyse_simplex_runtime_data,
--     analyse_factor_data, analyse_lp_data, analyse_simplex_data) are set from the option
--     highs_analysis_level as in HiGHS.
local H = LibILP.highs

local vec, vecNew = H.vec, H.vecNew
local band = bit.band
local log = math.log
local stdmax = H.stdmax

-- enum TRAN_STAGE. Not an enum class: its enumerators are free constants of H, and fields of
-- H.TRAN_STAGE.
local TRAN_STAGE = {
    TRAN_STAGE_FTRAN_LOWER = 0,
    TRAN_STAGE_FTRAN_UPPER_FT = 1,
    TRAN_STAGE_FTRAN_UPPER = 2,
    TRAN_STAGE_BTRAN_UPPER = 3,
    TRAN_STAGE_BTRAN_UPPER_FT = 4,
    TRAN_STAGE_BTRAN_LOWER = 5,
    NUM_TRAN_STAGE_TYPE = 6,
}
H.TRAN_STAGE = TRAN_STAGE
for key, value in pairs(TRAN_STAGE) do H[key] = value end
local NUM_TRAN_STAGE_TYPE = TRAN_STAGE.NUM_TRAN_STAGE_TYPE

H.kAnIterTraceMaxNumRec = 20
H.kIterationReportLogType = H.HighsLogType.kVerbose

local TranStageAnalysis = {}
TranStageAnalysis.__index = TranStageAnalysis
H.TranStageAnalysis = TranStageAnalysis

function TranStageAnalysis.new()
    return setmetatable({
        name_ = "",
        rhs_density_ = H.HighsScatterData.new(),
        num_decision_ = 0,
        num_wrong_original_sparse_decision_ = 0,
        num_wrong_original_hyper_decision_ = 0,
        num_wrong_new_sparse_decision_ = 0,
        num_wrong_new_hyper_decision_ = 0,
    }, TranStageAnalysis)
end

local HighsSimplexAnalysis = {}
HighsSimplexAnalysis.__index = HighsSimplexAnalysis
H.HighsSimplexAnalysis = HighsSimplexAnalysis

function HighsSimplexAnalysis.new()
    return setmetatable({
        timer_ = nil,
        pointer_serial_factor_clocks = nil,
        -- HighsLogOptions log_options: a default one (its pointers null) until messaging()
        log_options = H.HighsLogOptions.new(),

        -- Local copies of LP data
        numRow = 0,
        numCol = 0,
        numTot = 0,
        model_name_ = "",
        lp_name_ = "",

        -- Interpreted shortcuts from bit settings in highs_analysis_level
        analyse_lp_data = false,
        analyse_simplex_summary_data = false,
        analyse_simplex_runtime_data = false,
        analyse_simplex_time = false,
        analyse_factor_data = false,
        analyse_factor_time = false,
        analyse_simplex_data = false,

        -- Control parameters moving to info
        simplex_strategy = 0,
        edge_weight_mode = H.EdgeWeightMode.kSteepestEdge,
        solve_phase = 0,
        simplex_iteration_count = 0,
        devex_iteration_count = 0,
        pivotal_row_index = 0,
        leaving_variable = 0,
        entering_variable = 0,
        rebuild_reason = 0,
        rebuild_reason_string = "",
        reduced_rhs_value = 0.0,
        reduced_cost_value = 0.0,
        edge_weight = 0.0,
        edge_weight_error = 0.0,
        primal_delta = 0.0,
        primal_step = 0.0,
        dual_step = 0.0,
        pivot_value_from_column = 0.0,
        pivot_value_from_row = 0.0,
        factor_pivot_threshold = 0.0,
        numerical_trouble = 0.0,
        objective_value = 0.0,
        num_primal_infeasibility = 0,
        num_dual_infeasibility = 0,
        sum_primal_infeasibility = 0.0,
        sum_dual_infeasibility = 0.0,
        -- This triple is an original infeasibility record, so it includes max,
        -- but it's only used for reporting
        num_dual_phase_1_lp_dual_infeasibility = 0,
        max_dual_phase_1_lp_dual_infeasibility = 0.0,
        sum_dual_phase_1_lp_dual_infeasibility = 0.0,
        num_devex_framework = 0,
        col_aq_density = 0.0,
        row_ep_density = 0.0,
        row_ap_density = 0.0,
        row_DSE_density = 0.0,
        col_steepest_edge_density = 0.0,
        col_basic_feasibility_change_density = 0.0,
        row_basic_feasibility_change_density = 0.0,
        col_BFRT_density = 0.0,
        primal_col_density = 0.0,
        dual_col_density = 0.0,
        num_costly_DSE_iteration = 0,
        costly_DSE_measure = 0.0,

        -- Local copies of simplex data for reporting
        multi_iteration_count = 0,
        multi_chosen = 0,
        multi_finished = 0,
        min_concurrency = 0,
        num_concurrency = 0,
        max_concurrency = 0,

        -- Unused
        num_col_price = 0,
        num_row_price = 0,
        num_row_price_with_switch = 0,

        num_primal_cycling_detections = 0,
        num_dual_cycling_detections = 0,

        num_quad_chuzc = 0,
        num_heap_chuzc = 0,
        sum_quad_chuzc_size = 0.0,
        sum_heap_chuzc_size = 0.0,
        max_quad_chuzc_size = 0,
        max_heap_chuzc_size = 0,

        num_improve_choose_column_row_call = 0,
        num_remove_pivot_from_pack = 0,

        num_correct_dual_primal_flip = 0,
        min_correct_dual_primal_flip_dual_infeasibility = H.kHighsInf,
        max_correct_dual_primal_flip = 0.0,
        num_correct_dual_cost_shift = 0,
        max_correct_dual_cost_shift_dual_infeasibility = 0.0,
        max_correct_dual_cost_shift = 0.0,
        net_num_single_cost_shift = 0,
        num_single_cost_shift = 0,
        max_single_cost_shift = 0.0,
        sum_single_cost_shift = 0.0,

        -- Tolerances for analysis of TRAN stages - could be needed for
        -- control if this is ever used again!
        original_start_density_tolerance = vec(),
        new_start_density_tolerance = vec(),
        historical_density_tolerance = vec(),
        predicted_density_tolerance = vec(),
        tran_stage = vec(),

        num_dual_steepest_edge_weight_check = 0,
        num_dual_steepest_edge_weight_reject = 0,
        num_wrong_low_dual_steepest_edge_weight = 0,
        num_wrong_high_dual_steepest_edge_weight = 0,
        average_frequency_low_dual_steepest_edge_weight = 0.0,
        average_frequency_high_dual_steepest_edge_weight = 0.0,
        average_log_low_dual_steepest_edge_weight_error = 0.0,
        average_log_high_dual_steepest_edge_weight_error = 0.0,
        max_average_frequency_low_dual_steepest_edge_weight = 0.0,
        max_average_frequency_high_dual_steepest_edge_weight = 0.0,
        max_sum_average_frequency_extreme_dual_steepest_edge_weight = 0.0,
        max_average_log_low_dual_steepest_edge_weight_error = 0.0,
        max_average_log_high_dual_steepest_edge_weight_error = 0.0,
        max_sum_average_log_extreme_dual_steepest_edge_weight_error = 0.0,

        num_invert_report_since_last_header = -1,
        num_iteration_report_since_last_header = -1,
        highs_run_time = 0.0,
        last_user_log_time = -H.kHighsInf,
        delta_user_log_time = 1e0,
        timeless_log = false,

        average_concurrency = 0.0,
        average_fraction_of_possible_minor_iterations_performed = 0.0,
        sum_multi_chosen = 0,
        sum_multi_finished = 0,

        -- Analysis of INVERT form
        num_invert = 0,
        num_kernel = 0,
        num_major_kernel = 0,
        max_kernel_dim = 0.0,
        sum_kernel_dim = 0.0,
        running_average_kernel_dim = 0.0,
        sum_invert_fill_factor = 0.0,
        sum_kernel_fill_factor = 0.0,
        sum_major_kernel_fill_factor = 0.0,
        running_average_invert_fill_factor = 1.0,
        running_average_kernel_fill_factor = 1.0,
        running_average_major_kernel_fill_factor = 1.0,

        AnIterIt0 = 0,
        AnIterPrevIt = 0,
    }, HighsSimplexAnalysis)
end

function HighsSimplexAnalysis:setup(lp_name, lp, options, simplex_iteration_count_)
    -- Copy Problem size
    self.numRow = lp.num_row_
    self.numCol = lp.num_col_
    self.numTot = self.numRow + self.numCol
    self.model_name_ = lp.model_name_
    self.lp_name_ = lp_name
    -- Set up analysis logic short-cuts
    local highs_analysis_level = options.highs_analysis_level
    self.analyse_lp_data = band(H.kHighsAnalysisLevelModelData, highs_analysis_level) ~= 0
    self.analyse_simplex_summary_data = band(H.kHighsAnalysisLevelSolverSummaryData, highs_analysis_level) ~= 0
    self.analyse_simplex_runtime_data = band(H.kHighsAnalysisLevelSolverRuntimeData, highs_analysis_level) ~= 0
    self.analyse_factor_data = band(H.kHighsAnalysisLevelNlaData, highs_analysis_level) ~= 0
    self.analyse_simplex_data = self.analyse_simplex_summary_data or self.analyse_simplex_runtime_data
    self.highs_run_time = 0
    self.last_user_log_time = -H.kHighsInf
    self.delta_user_log_time = 5e0

    self:setupSimplexTime(options)
    self:setupFactorTime(options)

    self.AnIterIt0 = simplex_iteration_count_
    -- Copy messaging parameter from options
    self:messaging(options.log_options)
    self.timeless_log = options.timeless_log
    -- Initialise the densities
    self.col_aq_density = 0
    self.row_ep_density = 0
    self.row_ap_density = 0
    self.row_DSE_density = 0
    self.col_steepest_edge_density = 0
    self.col_basic_feasibility_change_density = 0
    self.row_basic_feasibility_change_density = 0
    self.col_BFRT_density = 0
    self.primal_col_density = 0
    -- Set the row_dual_density to 1 since it's assumed all costs are at
    -- least perturbed from zero, if not initially nonzero
    self.dual_col_density = 1
    -- Set up the data structures for scatter data
    local tran_stage = vec()
    self.tran_stage = tran_stage
    for tran_stage_type = 0, NUM_TRAN_STAGE_TYPE - 1 do
        local stage = TranStageAnalysis.new()
        H.initialiseScatterData(20, stage.rhs_density_)
        H.vecPush(tran_stage, stage)
    end
    tran_stage[TRAN_STAGE.TRAN_STAGE_FTRAN_LOWER].name_ = "FTRAN lower"
    tran_stage[TRAN_STAGE.TRAN_STAGE_FTRAN_UPPER_FT].name_ = "FTRAN upper FT"
    tran_stage[TRAN_STAGE.TRAN_STAGE_FTRAN_UPPER].name_ = "FTRAN upper"
    tran_stage[TRAN_STAGE.TRAN_STAGE_BTRAN_UPPER].name_ = "BTRAN upper"
    tran_stage[TRAN_STAGE.TRAN_STAGE_BTRAN_UPPER_FT].name_ = "BTRAN upper FT"
    tran_stage[TRAN_STAGE.TRAN_STAGE_BTRAN_LOWER].name_ = "BTRAN lower"
    self.original_start_density_tolerance = vecNew(NUM_TRAN_STAGE_TYPE, 0.05)
    self.new_start_density_tolerance = vecNew(NUM_TRAN_STAGE_TYPE, 0.05)
    self.historical_density_tolerance = vecNew(NUM_TRAN_STAGE_TYPE, 0)
    self.predicted_density_tolerance = vecNew(NUM_TRAN_STAGE_TYPE, 0)
    self.historical_density_tolerance[TRAN_STAGE.TRAN_STAGE_FTRAN_LOWER] = 0.15
    self.historical_density_tolerance[TRAN_STAGE.TRAN_STAGE_FTRAN_UPPER] = 0.10
    self.historical_density_tolerance[TRAN_STAGE.TRAN_STAGE_BTRAN_UPPER] = 0.10
    self.historical_density_tolerance[TRAN_STAGE.TRAN_STAGE_BTRAN_LOWER] = 0.15
    self.predicted_density_tolerance[TRAN_STAGE.TRAN_STAGE_FTRAN_LOWER] = 0.10
    self.predicted_density_tolerance[TRAN_STAGE.TRAN_STAGE_FTRAN_UPPER] = 0.10
    self.predicted_density_tolerance[TRAN_STAGE.TRAN_STAGE_BTRAN_UPPER] = 0.10
    self.predicted_density_tolerance[TRAN_STAGE.TRAN_STAGE_BTRAN_LOWER] = 0.10

    -- Initialise the measures used to analyse accuracy of steepest edge weights
    local dual_edge_weight_strategy = options.simplex_dual_edge_weight_strategy
    if dual_edge_weight_strategy == H.kSimplexEdgeWeightStrategyChoose or
        dual_edge_weight_strategy == H.kSimplexEdgeWeightStrategySteepestEdge then
        -- Initialise the measures used to analyse accuracy of steepest edge weights
        self.num_dual_steepest_edge_weight_check = 0
        self.num_dual_steepest_edge_weight_reject = 0
        self.num_wrong_low_dual_steepest_edge_weight = 0
        self.num_wrong_high_dual_steepest_edge_weight = 0
        self.average_frequency_low_dual_steepest_edge_weight = 0
        self.average_frequency_high_dual_steepest_edge_weight = 0
        self.average_log_low_dual_steepest_edge_weight_error = 0
        self.average_log_high_dual_steepest_edge_weight_error = 0
        self.max_average_frequency_low_dual_steepest_edge_weight = 0
        self.max_average_frequency_high_dual_steepest_edge_weight = 0
        self.max_sum_average_frequency_extreme_dual_steepest_edge_weight = 0
        self.max_average_log_low_dual_steepest_edge_weight_error = 0
        self.max_average_log_high_dual_steepest_edge_weight_error = 0
        self.max_sum_average_log_extreme_dual_steepest_edge_weight_error = 0
    end
    self.num_devex_framework = 0

    self.num_iteration_report_since_last_header = -1
    self.num_invert_report_since_last_header = -1
    -- Set values used to skip an iteration report when column (row)
    -- choice has found nothing in primal (dual) simplex
    self.entering_variable = -1
    self.pivotal_row_index = -1

    -- Set following averages to illegal values so that first average is
    -- set equal to first value
    self.average_concurrency = -1
    self.average_fraction_of_possible_minor_iterations_performed = -1
    self.sum_multi_chosen = 0
    self.sum_multi_finished = 0

    if self.analyse_simplex_summary_data then
        self.AnIterPrevIt = simplex_iteration_count_
        -- (the records of the operations, the trace of the iterations and the distributions of
        -- values that HiGHS sets up here only feed its summary report: not ported)
        self.num_col_price = 0
        self.num_row_price = 0
        self.num_row_price_with_switch = 0
        self.num_primal_cycling_detections = 0
        self.num_dual_cycling_detections = 0
        -- Initialise the dual simplex flip/shift records
        self.num_quad_chuzc = 0
        self.num_heap_chuzc = 0
        self.sum_quad_chuzc_size = 0
        self.sum_heap_chuzc_size = 0
        self.max_quad_chuzc_size = 0
        self.max_heap_chuzc_size = 0

        self.num_improve_choose_column_row_call = 0
        self.num_remove_pivot_from_pack = 0

        self.num_correct_dual_primal_flip = 0
        self.min_correct_dual_primal_flip_dual_infeasibility = H.kHighsInf
        self.max_correct_dual_primal_flip = 0
        self.num_correct_dual_cost_shift = 0
        self.max_correct_dual_cost_shift_dual_infeasibility = 0
        self.max_correct_dual_cost_shift = 0
        self.net_num_single_cost_shift = 0
        self.num_single_cost_shift = 0
        self.max_single_cost_shift = 0
        self.sum_single_cost_shift = 0
    end
end

-- HiGHS sets up the clocks of each thread here if the option asks for the time of the simplex
-- solver: there are no timers in the port, so nothing is timed
function HighsSimplexAnalysis:setupSimplexTime(options) self.analyse_simplex_time = false end

function HighsSimplexAnalysis:setupFactorTime(options)
    self.analyse_factor_time = false
    self.pointer_serial_factor_clocks = nil
end

function HighsSimplexAnalysis:messaging(log_options_) self.log_options = log_options_ end

-- The iteration and INVERT reports are ported, as the log is something a test reads (the
-- rebuild reason, in TestEkk's "Ekk-excessive-primal-value"); highsLogDev and highsLogUser
-- decide, as in HiGHS, whether anything is written. The std::stringstream analysis_log is a
-- table of strings, joined when it is logged. The timer is read as 0 when there is none (as in
-- lp_data/Highs.lua). Overloads: iterationReport() / iterationReport(header), invertReport() /
-- invertReport(header), userInvertReport(force) / userInvertReport(header, force).

-- void iterationReport(); void iterationReport(const bool header);
function HighsSimplexAnalysis:iterationReport(header)
    if header ~= nil then return self:iterationReportHeader(header) end
    if self.log_options.log_dev_level < H.kIterationReportLogType then return end
    header = (self.num_iteration_report_since_last_header < 0) or
        (self.num_iteration_report_since_last_header > 49)
    if header then
        self:iterationReportHeader(header)
        self.num_iteration_report_since_last_header = 0
    end
    self:iterationReportHeader(false)
end

-- Called externally - from HEkkPrimal/Dual::reportRebuild
-- void invertReport(); void invertReport(const bool header);
function HighsSimplexAnalysis:invertReport(header)
    if header ~= nil then return self:invertReportHeader(header) end
    if self.log_options.log_dev_level ~= 0 then
        header = (self.num_invert_report_since_last_header < 0) or
            (self.num_invert_report_since_last_header > 49) or
            (self.num_iteration_report_since_last_header >= 0)
        if header then
            self:invertReportHeader(header)
            self.num_invert_report_since_last_header = 0
        end
        self:invertReportHeader(false)
        -- Force an iteration report header if this is an INVERT report without an
        -- rebuild_reason
        if self.rebuild_reason == 0 then self.num_iteration_report_since_last_header = -1 end
    else
        local force = false
        self:userInvertReport(force)
    end
end

-- void invertReport(const bool header)
function HighsSimplexAnalysis:invertReportHeader(header)
    self.analysis_log = {}
    self:reportAlgorithmPhase(header)
    self:reportIterationObjective(header)
    if self.analyse_simplex_runtime_data then
        if self.simplex_strategy == H.kSimplexStrategyDualMulti then
            -- Report on threads and PAMI
            self:reportThreads(header)
            self:reportMulti(header)
        end
        self:reportDensity(header)
        --  reportCondition(header);
    end
    self:reportInfeasibility(header)
    --  if (analyse_simplex_runtime_data)
    self:reportInvert(header)
    H.highsLogDev(self.log_options, H.HighsLogType.kInfo, "%s\n", table.concat(self.analysis_log))
    if not header then self.num_invert_report_since_last_header = self.num_invert_report_since_last_header + 1 end
end

-- Called externally - from HEkk::returnFromSolve
-- void userInvertReport(const bool force); void userInvertReport(const bool header, const bool force);
function HighsSimplexAnalysis:userInvertReport(a, b)
    if b ~= nil then return self:userInvertReportHeader(a, b) end
    local force = a
    if self.last_user_log_time < 0 then
        local header = true
        self:userInvertReportHeader(header, force)
    end
    self:userInvertReportHeader(false, force)
end

-- void userInvertReport(const bool header, const bool force)
function HighsSimplexAnalysis:userInvertReportHeader(header, force)
    if self.timeless_log then
        self.highs_run_time = self.highs_run_time + 1
    else
        self.highs_run_time = self.timer_ and self.timer_:read() or 0
    end
    if not force and self.highs_run_time < self.last_user_log_time + self.delta_user_log_time then return end
    self.analysis_log = {}
    self:reportIterationObjective(header)
    self:reportInfeasibility(header)
    if not self.timeless_log then self:reportRunTime(header, self.highs_run_time) end
    H.highsLogUser(self.log_options, H.HighsLogType.kInfo, "%s\n", table.concat(self.analysis_log))
    if not header then self.last_user_log_time = self.highs_run_time end
    if self.highs_run_time > 200 * self.delta_user_log_time then
        self.delta_user_log_time = self.delta_user_log_time * 10
    end
end

-- void iterationReport(const bool header)
function HighsSimplexAnalysis:iterationReportHeader(header)
    self.analysis_log = {}
    if not header then
        if self:dualAlgorithm() then
            if self.pivotal_row_index < 0 then return end
        else
            if self.entering_variable < 0 then return end
        end
    end
    self:reportAlgorithmPhase(header)
    self:reportIterationObjective(header)
    if self.analyse_simplex_runtime_data then
        self:reportDensity(header)
        self:reportIterationData(header)
        self:reportInfeasibility(header)
    end
    H.highsLogDev(self.log_options, H.kIterationReportLogType, "%s\n", table.concat(self.analysis_log))
    if not header then
        self.num_iteration_report_since_last_header = self.num_iteration_report_since_last_header + 1
    end
end

-- *analysis_log << text
local function out(self, text)
    local log = self.analysis_log
    log[#log + 1] = text
end

function HighsSimplexAnalysis:reportAlgorithmPhase(header)
    if header then
        out(self, "     ")
    else
        local algorithm_name
        if self:dualAlgorithm() then
            algorithm_name = "Du"
        else
            algorithm_name = "Pr"
        end
        out(self, H.highsFormatToString("%2sPh%1d", algorithm_name, self.solve_phase))
    end
end

function HighsSimplexAnalysis:reportIterationObjective(header)
    if header then
        out(self, "  Iteration        Objective    ")
    else
        out(self, H.highsFormatToString(" %10d %20.10e", self.simplex_iteration_count, self.objective_value))
    end
end

function HighsSimplexAnalysis:reportInfeasibility(header)
    if header then
        out(self, " Infeasibilities num(sum)")
    else
        -- Primal infeasibility information may not be known if dual ray
        -- has proved primal infeasibility
        if self.num_primal_infeasibility <= H.kHighsIllegalInfeasibilityCount or
            self.sum_primal_infeasibility >= H.kHighsIllegalInfeasibilityMeasure then
            return
        end
        if self.solve_phase == 1 then
            out(self, H.highsFormatToString(" Ph1: %d(%g)", self.num_primal_infeasibility,
                self.sum_primal_infeasibility))
        else
            out(self, H.highsFormatToString(" Pr: %d(%g)", self.num_primal_infeasibility,
                self.sum_primal_infeasibility))
        end
        if self.sum_dual_infeasibility > 0 then
            out(self, H.highsFormatToString("; Du: %d(%g)", self.num_dual_infeasibility,
                self.sum_dual_infeasibility))
        end
    end
end

function HighsSimplexAnalysis:reportThreads(header)
    if header then
        out(self, H.highsFormatToString(" Concurr."))
    elseif self.num_concurrency > 0 then
        out(self, H.highsFormatToString(" %2d|%2d|%2d", self.min_concurrency, self.num_concurrency,
            self.max_concurrency))
    else
        out(self, H.highsFormatToString("   |  |  "))
    end
end

function HighsSimplexAnalysis:reportMulti(header)
    if header then
        out(self, H.highsFormatToString("  Multi"))
    elseif self.average_fraction_of_possible_minor_iterations_performed >= 0 then
        out(self, H.highsFormatToString("   %3d%%",
            math.floor(100 * self.average_fraction_of_possible_minor_iterations_performed)))
    else
        out(self, H.highsFormatToString("       "))
    end
end

function HighsSimplexAnalysis:reportOneDensity(density)
    local log_10_density = self:intLog10(density)
    if log_10_density > -99 then
        out(self, H.highsFormatToString(" %4d", log_10_density))
    else
        out(self, H.highsFormatToString("     "))
    end
end

function HighsSimplexAnalysis:reportDensity(header)
    local rp_steepest_edge = self.edge_weight_mode == H.EdgeWeightMode.kSteepestEdge
    if header then
        out(self, H.highsFormatToString(" C_Aq R_Ep R_Ap"))
        if rp_steepest_edge then
            out(self, H.highsFormatToString(" S_Ed"))
        else
            out(self, H.highsFormatToString("     "))
        end
    else
        self:reportOneDensity(self.col_aq_density)
        self:reportOneDensity(self.row_ep_density)
        self:reportOneDensity(self.row_ap_density)
        local use_steepest_edge_density
        if rp_steepest_edge then
            if self.simplex_strategy == H.kSimplexStrategyPrimal then
                use_steepest_edge_density = self.col_steepest_edge_density
            else
                use_steepest_edge_density = self.row_DSE_density
            end
        else
            use_steepest_edge_density = 0
        end
        self:reportOneDensity(use_steepest_edge_density)
    end
end

function HighsSimplexAnalysis:reportInvert(header)
    if header then return end
    out(self, " " .. self.rebuild_reason_string)
end

function HighsSimplexAnalysis:reportIterationData(header)
    if header then
        out(self, H.highsFormatToString(
            "     EnC     LvC     LvR        ThDu        ThPr        DlPr       NumCk          Aa"))
    elseif self.pivotal_row_index >= 0 then
        out(self, H.highsFormatToString(" %7d %7d %7d", self.entering_variable, self.leaving_variable,
            self.pivotal_row_index))
        if self.entering_variable >= 0 then
            out(self, H.highsFormatToString(" %11.4g %11.4g %11.4g %11.4g %11.4g", self.dual_step, self.primal_step,
                self.primal_delta, self.numerical_trouble, self.pivot_value_from_column))
        else
            -- Unboundedness in dual simplex
            out(self, H.highsFormatToString("                         %11.4g                        ",
                self.primal_delta))
        end
    else
        -- Bound swap in primal simplex
        out(self, H.highsFormatToString(" %7d %7d %7d %11.4g %11.4g                                    ",
            self.entering_variable, self.leaving_variable, self.pivotal_row_index, self.dual_step, self.primal_step))
    end
end

-- HiGHS writes " %15.8gs" in a debug build and " %.1fs" otherwise: the port is the release build
function HighsSimplexAnalysis:reportRunTime(header, run_time)
    if header then return end
    out(self, H.highsFormatToString(" %.1fs", run_time))
end

function HighsSimplexAnalysis:intLog10(v)
    -- static_cast<HighsInt> truncates towards zero
    local value = v > 0 and -2.0 * log(v) / log(10.0) or 99
    if value >= 0 then return math.floor(value) end
    return -math.floor(-value)
end

function HighsSimplexAnalysis:dualAlgorithm()
    local simplex_strategy = self.simplex_strategy
    return simplex_strategy == H.kSimplexStrategyDual or simplex_strategy == H.kSimplexStrategyDualTasks or
        simplex_strategy == H.kSimplexStrategyDualMulti
end

function HighsSimplexAnalysis:dualSteepestEdgeWeightError(computed_edge_weight, updated_edge_weight)
    local kWeightErrorThreshold = 4.0
    local accept_weight = updated_edge_weight >= H.kAcceptDseWeightThreshold * computed_edge_weight
    local low_weight_error = 0
    local high_weight_error = 0
    local weight_error
    self.num_dual_steepest_edge_weight_check = self.num_dual_steepest_edge_weight_check + 1
    if not accept_weight then
        self.num_dual_steepest_edge_weight_reject = self.num_dual_steepest_edge_weight_reject + 1
    end
    if updated_edge_weight < computed_edge_weight then
        -- Updated weight is low
        weight_error = computed_edge_weight / updated_edge_weight
        if weight_error > kWeightErrorThreshold then low_weight_error = 1 end
        self.average_log_low_dual_steepest_edge_weight_error =
            0.99 * self.average_log_low_dual_steepest_edge_weight_error + 0.01 * log(weight_error)
    else
        -- Updated weight is correct or high
        weight_error = updated_edge_weight / computed_edge_weight
        if weight_error > kWeightErrorThreshold then high_weight_error = 1 end
        self.average_log_high_dual_steepest_edge_weight_error =
            0.99 * self.average_log_high_dual_steepest_edge_weight_error + 0.01 * log(weight_error)
    end
    self.average_frequency_low_dual_steepest_edge_weight =
        0.99 * self.average_frequency_low_dual_steepest_edge_weight + 0.01 * low_weight_error
    self.average_frequency_high_dual_steepest_edge_weight =
        0.99 * self.average_frequency_high_dual_steepest_edge_weight + 0.01 * high_weight_error
    self.max_average_frequency_low_dual_steepest_edge_weight = stdmax(
        self.max_average_frequency_low_dual_steepest_edge_weight,
        self.average_frequency_low_dual_steepest_edge_weight)
    self.max_average_frequency_high_dual_steepest_edge_weight = stdmax(
        self.max_average_frequency_high_dual_steepest_edge_weight,
        self.average_frequency_high_dual_steepest_edge_weight)
    self.max_sum_average_frequency_extreme_dual_steepest_edge_weight = stdmax(
        self.max_sum_average_frequency_extreme_dual_steepest_edge_weight,
        self.average_frequency_low_dual_steepest_edge_weight + self.average_frequency_high_dual_steepest_edge_weight)
    self.max_average_log_low_dual_steepest_edge_weight_error = stdmax(
        self.max_average_log_low_dual_steepest_edge_weight_error,
        self.average_log_low_dual_steepest_edge_weight_error)
    self.max_average_log_high_dual_steepest_edge_weight_error = stdmax(
        self.max_average_log_high_dual_steepest_edge_weight_error,
        self.average_log_high_dual_steepest_edge_weight_error)
    self.max_sum_average_log_extreme_dual_steepest_edge_weight_error = stdmax(
        self.max_sum_average_log_extreme_dual_steepest_edge_weight_error,
        self.average_log_low_dual_steepest_edge_weight_error + self.average_log_high_dual_steepest_edge_weight_error)
end

-- bool predictEndDensity(tran_stage_id, start_density, double& end_density): the predicted density
-- is returned after the declared result
function HighsSimplexAnalysis:predictEndDensity(tran_stage_type, start_density)
    return H.predictFromScatterData(self.tran_stage[tran_stage_type].rhs_density_, start_density)
end

function HighsSimplexAnalysis:afterTranStage(tran_stage_type, start_density, end_density, historical_density,
                                             predicted_end_density, use_solve_sparse_original_HFactor_logic,
                                             use_solve_sparse_new_HFactor_logic)
    local stage = self.tran_stage[tran_stage_type]
    local kMaxHyperDensity = 0.1

    if predicted_end_density > 0 then
        stage.num_decision_ = stage.num_decision_ + 1
        if end_density <= kMaxHyperDensity then
            -- Should have done hyper-sparse TRAN
            if use_solve_sparse_original_HFactor_logic then
                -- Original logic makes wrong decision to use sparse TRAN
                stage.num_wrong_original_sparse_decision_ = stage.num_wrong_original_sparse_decision_ + 1
            end
            if use_solve_sparse_new_HFactor_logic then
                -- New logic makes wrong decision to use sparse TRAN
                stage.num_wrong_new_sparse_decision_ = stage.num_wrong_new_sparse_decision_ + 1
            end
        else
            -- Should have done sparse TRAN
            if not use_solve_sparse_original_HFactor_logic then
                -- Original logic makes wrong decision to use hyper TRAN
                stage.num_wrong_original_hyper_decision_ = stage.num_wrong_original_hyper_decision_ + 1
            end
            if not use_solve_sparse_new_HFactor_logic then
                -- New logic makes wrong decision to use hyper TRAN
                stage.num_wrong_new_hyper_decision_ = stage.num_wrong_new_hyper_decision_ + 1
            end
        end
    end
    H.updateScatterData(start_density, end_density, stage.rhs_density_)
    H.regressScatterData(stage.rhs_density_)
end

-- The clocks: there are none
function HighsSimplexAnalysis:simplexTimerStart(simplex_clock, thread_id) end

function HighsSimplexAnalysis:simplexTimerStop(simplex_clock, thread_id) end

function HighsSimplexAnalysis:simplexTimerRunning(simplex_clock, thread_id) return false end

function HighsSimplexAnalysis:simplexTimerNumCall(simplex_clock, thread_id) return 0 end

function HighsSimplexAnalysis:simplexTimerRead(simplex_clock, thread_id) return 0 end

function HighsSimplexAnalysis:getThreadFactorTimerClockPointer() return nil end

function HighsSimplexAnalysis:getThreadSimplexTimerClocks() return vec() end

function HighsSimplexAnalysis:getThreadSimplexTimerClockPtr(i) return nil end

function HighsSimplexAnalysis:getThreadFactorTimerClocks() return vec() end

function HighsSimplexAnalysis:getThreadFactorTimerClockPtr(i) return nil end

-- The records behind the summary report: not kept
function HighsSimplexAnalysis:iterationRecord() end

function HighsSimplexAnalysis:iterationRecordMajor() end

-- (both overloads: with an HVector or with a count)
function HighsSimplexAnalysis:operationRecordBefore(operation_type, vector, historical_density) end

function HighsSimplexAnalysis:operationRecordAfter(operation_type, vector) end

function HighsSimplexAnalysis:summaryReport() end

function HighsSimplexAnalysis:summaryReportFactor() end

function HighsSimplexAnalysis:reportSimplexTimer() end

function HighsSimplexAnalysis:reportFactorTimer() end

function HighsSimplexAnalysis:updateInvertFormData(factor)
    self.num_invert = self.num_invert + 1
    local invert_fill_factor = ((1.0 * factor.invert_num_el) / factor.basis_matrix_num_el)
    self.sum_invert_fill_factor = self.sum_invert_fill_factor + invert_fill_factor
    self.running_average_invert_fill_factor = 0.95 * self.running_average_invert_fill_factor +
        0.05 * invert_fill_factor

    local kernel_relative_dim = (1.0 * factor.kernel_dim) / self.numRow
    if factor.kernel_dim ~= 0 then
        self.num_kernel = self.num_kernel + 1
        self.max_kernel_dim = stdmax(kernel_relative_dim, self.max_kernel_dim)
        self.sum_kernel_dim = self.sum_kernel_dim + kernel_relative_dim
        self.running_average_kernel_dim = 0.95 * self.running_average_kernel_dim + 0.05 * kernel_relative_dim

        local kernel_invert_num_el = factor.invert_num_el - (factor.basis_matrix_num_el - factor.kernel_num_el) -
            factor.kernel_dim
        local kernel_fill_factor = (1.0 * kernel_invert_num_el) / (factor.kernel_num_el + factor.kernel_dim)
        self.sum_kernel_fill_factor = self.sum_kernel_fill_factor + kernel_fill_factor
        self.running_average_kernel_fill_factor = 0.95 * self.running_average_kernel_fill_factor +
            0.05 * kernel_fill_factor
        local kMajorKernelRelativeDimThreshold = 0.1
        if kernel_relative_dim > kMajorKernelRelativeDimThreshold then
            self.num_major_kernel = self.num_major_kernel + 1
            self.sum_major_kernel_fill_factor = self.sum_major_kernel_fill_factor + kernel_fill_factor
            self.running_average_major_kernel_fill_factor = 0.95 * self.running_average_major_kernel_fill_factor +
                0.05 * kernel_fill_factor
        end
    end
end

function HighsSimplexAnalysis:reportInvertFormData() end

function HighsSimplexAnalysis:numInvert() return self.num_invert end
