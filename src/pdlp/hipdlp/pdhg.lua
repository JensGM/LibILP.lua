-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/pdhg.cc and pdhg.hpp, HiGHS 1.16.0. MIT licence.
--
-- HiGHS's own PDLP solver, HiPDLP: the class H.PDLPSolver (PDLPSolver.new()),
-- CPU build. The GPU members and methods (#if defined(CUPDLP_GPU) ||
-- defined(HIPDLP_GPU), pdhg.cu) are not ported. PrimalDualParams::initialise,
-- MalitskyPockParams::initialise and AdaptiveLinesearchParams::initialise,
-- which pdhg.cc defines, are here too.
--
-- Calling conventions of this file:
--   * A std::vector member assigned from another vector (x_current_ = x) is
--     copied into the member's own table, so that no two members share a
--     table; the identity of dSlackPos_ and dSlackNeg_ matters, since
--     computeDualSlacks compares addresses (`&dSlackPos == &dSlackPos_`).
--   * passLp(lp) keeps the table (a pointer in C++).
--   * runConvergenceCheck(iter, output_x, output_y) returns should_terminate
--     and status (TerminationStatus& status is returned).
--   * computeDualityGap returns its tuple as five return values.
--   * setup(options, timer): timer may be nil (no HighsTimer yet); the time
--     then reads as 0, so that the time limit has no effect.
--   * The logger writes nothing (see logger.lua); printConstraintInfo only
--     logs and does nothing; the profiling clocks (PDLP_PROFILE is 0) and the
--     debug log (PDLP_DEBUG_LOG is 0) are not compiled in HiGHS either.
--   * powerMethod draws a random start vector with std::mt19937 and then
--     overwrites it with ones (the cuPDLP-C variant, the one HiGHS selects):
--     the random draws are not ported, as they cannot change the result.
--   * Cooperation: the main loop calls H.tick() where it checks the time
--     limit; a cancelled solve stops there with TerminationStatus TIMEOUT.
local H = LibILP.highs

local vec, vecNew, vecResize, vecAssign, vecPush, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecAssign, H.vecPush,
    H.vecCopy
local math_abs, math_sqrt, math_log, math_exp, math_min, math_max = math.abs, math.sqrt, math.log, math.exp, math.min,
    math.max
local INFINITY = math.huge
local kHighsInf = H.kHighsInf

local TerminationStatus = H.TerminationStatus
local StepSizeStrategy = H.StepSizeStrategy
local RestartStrategy = H.RestartStrategy
local PostSolveRetcode = H.PostSolveRetcode
local LogLevel = H.LogLevel

local PDHG_CHECK_INTERVAL = 40
local kDivergentMovement = 1e10

H.kUseCupdlpx = true
H.kTempSetting = true

-- std::max / std::min of two doubles
local stdmax, stdmin = H.stdmax, H.stdmin -- (NaN-safe in the game: util/HighsVec)
local isfinite = H.isfinite -- (NaN-safe in the game: util/HighsVec)

-- dst = src for std::vector: copied into dst's own table
local function vset(dst, src)
    local n = src.n
    for i = 0, n - 1 do dst[i] = src[i] end
    dst.n = n
    return dst
end

-- The time on the HiGHS timer, 0 without one
local function readTimer(timer)
    if timer then return timer:read() end
    return 0
end

---------------------------------------------------------------------------
-- PrimalDualParams::initialise and friends (defined in pdhg.cc)
---------------------------------------------------------------------------
function H.PrimalDualParams:initialise()
    self.eta = 0
    self.omega = 0
    self.tolerance = 0
    self.max_iterations = 0
    self.device_type = H.Device.CPU
    self.time_limit = kHighsInf
    self.restart_strategy = RestartStrategy.NO_RESTART
    self.fixed_restart_interval = 0
    self.use_halpern_restart = false
    self.halpern_gamma = 1.0
    self.use_ruiz_scaling = false
    self.use_pc_scaling = false
    self.use_l2_scaling = false
    self.ruiz_iterations = 10
    self.ruiz_norm = INFINITY
    self.pc_alpha = 1.0
    self.k_p = 0.99
    self.k_i = 0.01
    self.k_d = 0.0
    self.step_size_strategy = StepSizeStrategy.FIXED
    self.malitsky_pock_params:initialise()
    self.adaptive_linesearch_params:initialise()
    if self.log_options_ and self.log_options_.clear then self.log_options_:clear() end
end

function H.MalitskyPockParams:initialise()
    self.step_size_interpolation = 0.5 -- Between 0 and 1
    self.step_size_downscaling_factor = 0.7
    self.linesearch_contraction_factor = 0.99
end

function H.AdaptiveLinesearchParams:initialise()
    self.step_size_reduction_exponent = 0.3
    self.step_size_growth_exponent = 0.6
end

---------------------------------------------------------------------------
-- PDLPSolver
---------------------------------------------------------------------------
local PDLPSolver = {}
PDLPSolver.__index = PDLPSolver
H.PDLPSolver = PDLPSolver

function PDLPSolver.new()
    return setmetatable({
        lp_ = H.HighsLp.new(),
        original_lp_ = nil,
        unscaled_processed_lp_ = H.HighsLp.new(),
        params_ = H.PrimalDualParams.new(),
        stepsize_ = H.StepSizeConfig.new(),
        logger_ = H.Logger.new(),
        log_options_ = H.HighsLogOptions and H.HighsLogOptions.new() or {},
        results_ = H.SolverResults.new(),
        scaling_ = H.Scaling.new(),
        restart_scheme_ = H.RestartScheme.new(),
        original_num_col_ = 0,
        num_eq_rows_ = 0,
        sense_origin_ = 1,
        unscaled_rhs_norm_ = 0.0,
        unscaled_c_norm_ = 0.0,
        is_equality_row_ = vec(),
        constraint_new_idx_ = vec(),
        constraint_types_ = vec(),
        x_current_ = vec(), y_current_ = vec(),
        x_next_ = vec(), y_next_ = vec(),
        x_avg_ = vec(), y_avg_ = vec(),
        x_sum_ = vec(), y_sum_ = vec(),
        x_at_last_restart_ = vec(), y_at_last_restart_ = vec(),
        reflected_x_ = vec(), reflected_y_ = vec(), -- For over-relaxed Halpern
        x_anchor_ = vec(), y_anchor_ = vec(), -- For Halpern
        Ax_cache_ = vec(), ATy_cache_ = vec(),
        Ax_next_ = vec(), ATy_next_ = vec(),
        Ax_avg_ = vec(), ATy_avg_ = vec(),
        K_times_x_diff_ = vec(),
        dSlackPos_ = vec(), dSlackNeg_ = vec(),
        dSlackPosAvg_ = vec(), dSlackNegAvg_ = vec(),
        halpern_dual_slack_next_ = vec(),
        halpern_dual_slack_next_valid_ = false,
        initial_fpe_ = 0.0, -- For Halpern restart
        fpe_ = 0.0,
        final_iter_count_ = 0,
        num_rejected_steps_ = 0,
        halpern_iteration_ = 0,
        sum_weights_ = 0.0,
        current_eta_ = 0.0,
        ratio_last_two_step_sizes_ = 1.0,
        primal_weight_ = 1.0,
        best_primal_weight_ = 1.0,
        primal_weight_error_sum_ = 0.0,
        primal_weight_last_error_ = 0.0,
        best_primal_dual_residual_gap_ = INFINITY,
        highs_timer_p_ = nil,
    }, PDLPSolver)
end

function PDLPSolver:passLp(lp) self.original_lp_ = lp end
function PDLPSolver:getTerminationCode() return self.results_.term_code end
function PDLPSolver:getIterationCount() return self.final_iter_count_ end
function PDLPSolver:getNumCol() return self.lp_.num_col_ end
function PDLPSolver:getNumRow() return self.lp_.num_row_ end

-- Logs counts of the constraint and bound types only: nothing to do in the port
function PDLPSolver:printConstraintInfo()
    if self.original_lp_ == nil then return end
end

function PDLPSolver:preprocessLp()
    local original_lp_ = self.original_lp_
    local ConstraintType = H.ConstraintType
    local EQ, LEQ, GEQ, BOUND, FREE = ConstraintType.EQ, ConstraintType.LEQ, ConstraintType.GEQ,
        ConstraintType.BOUND, ConstraintType.FREE

    local nRows_orig = original_lp_.num_row_
    local nCols_orig = original_lp_.num_col_

    local num_new_cols = 0
    local nEqs = 0
    local num_free_rows = 0
    self.sense_origin_ = (original_lp_.sense_ == H.ObjSense.kMinimize) and 1 or -1
    self.lp_.offset_ = original_lp_.offset_ * self.sense_origin_
    local constraint_types_ = self.constraint_types_
    vecResize(constraint_types_, nRows_orig, 0)

    -- 1. First pass: Classify constraints and count slack variables needed
    for i = 0, nRows_orig - 1 do
        local has_lower = original_lp_.row_lower_[i] > -kHighsInf
        local has_upper = original_lp_.row_upper_[i] < kHighsInf

        if has_lower and has_upper then
            if original_lp_.row_lower_[i] == original_lp_.row_upper_[i] then
                constraint_types_[i] = EQ
                nEqs = nEqs + 1
            else
                constraint_types_[i] = BOUND
                num_new_cols = num_new_cols + 1
                nEqs = nEqs + 1
            end
        elseif has_lower then
            constraint_types_[i] = GEQ
        elseif has_upper then
            constraint_types_[i] = LEQ
        else
            constraint_types_[i] = FREE
            num_free_rows = num_free_rows + 1
        end
    end

    -- 2. Set new dimensions
    local processed_lp = self.lp_
    processed_lp.num_col_ = nCols_orig + num_new_cols
    processed_lp.num_row_ = nRows_orig - num_free_rows -- Free rows are removed
    self.original_num_col_ = nCols_orig
    local constraint_new_idx_ = self.constraint_new_idx_
    vecResize(constraint_new_idx_, nRows_orig, 0)

    vecResize(processed_lp.col_cost_, processed_lp.num_col_, 0)
    vecResize(processed_lp.col_lower_, processed_lp.num_col_, 0)
    vecResize(processed_lp.col_upper_, processed_lp.num_col_, 0)
    vecResize(processed_lp.row_lower_, processed_lp.num_row_, 0)
    vecResize(processed_lp.row_upper_, processed_lp.num_row_, 0)

    -- 3. Determine row permutation: EQ/BOUND first, then LEQ/GEQ; free rows are
    -- removed
    local eq_idx = 0
    local ineq_idx = nEqs
    for i = 0, nRows_orig - 1 do
        if constraint_types_[i] == EQ or constraint_types_[i] == BOUND then
            constraint_new_idx_[i] = eq_idx
            eq_idx = eq_idx + 1
        elseif constraint_types_[i] == FREE then
            constraint_new_idx_[i] = -1 -- Mark free rows with -1
        else
            constraint_new_idx_[i] = ineq_idx
            ineq_idx = ineq_idx + 1
        end
    end

    -- 4. Create is_equality_row_ vector based on NEW ordering
    vecResize(self.is_equality_row_, processed_lp.num_row_, false)
    for i = 0, nRows_orig - 1 do
        if constraint_types_[i] ~= FREE then -- Skip free rows
            local new_row_idx = constraint_new_idx_[i]
            self.is_equality_row_[new_row_idx] = (constraint_types_[i] == EQ or constraint_types_[i] == BOUND)
        end
    end

    -- 5. Populate costs and bounds for original and new slack variables
    for i = 0, nCols_orig - 1 do
        processed_lp.col_cost_[i] = original_lp_.col_cost_[i] * self.sense_origin_
        processed_lp.col_lower_[i] = original_lp_.col_lower_[i]
        processed_lp.col_upper_[i] = original_lp_.col_upper_[i]
    end

    local current_slack_col = nCols_orig
    for i = 0, nRows_orig - 1 do
        if constraint_types_[i] == BOUND then
            processed_lp.col_cost_[current_slack_col] = 0.0
            processed_lp.col_lower_[current_slack_col] = original_lp_.row_lower_[i]
            processed_lp.col_upper_[current_slack_col] = original_lp_.row_upper_[i]
            current_slack_col = current_slack_col + 1
        end
    end

    -- 6. Set the new RHS (row bounds) in PERMUTED order
    for i = 0, nRows_orig - 1 do
        local t = constraint_types_[i]
        if t ~= FREE then -- Skip free rows
            local new_row_idx = constraint_new_idx_[i]
            if t == EQ then
                processed_lp.row_lower_[new_row_idx] = original_lp_.row_lower_[i]
                processed_lp.row_upper_[new_row_idx] = original_lp_.row_upper_[i]
            elseif t == GEQ then
                processed_lp.row_lower_[new_row_idx] = original_lp_.row_lower_[i]
                processed_lp.row_upper_[new_row_idx] = kHighsInf
            elseif t == LEQ then
                -- Becomes -ax >= -b
                processed_lp.row_lower_[new_row_idx] = -original_lp_.row_upper_[i]
                processed_lp.row_upper_[new_row_idx] = kHighsInf
            elseif t == BOUND then
                -- Becomes ax - z = 0
                processed_lp.row_lower_[new_row_idx] = 0.0
                processed_lp.row_upper_[new_row_idx] = 0.0
            end
        end
    end

    -- 7. Build the constraint matrix with proper row ordering
    -- First, get the original matrix in column-wise format
    local original_matrix = original_lp_.a_matrix_:getColwise()

    -- Create new matrix
    local processed_matrix = processed_lp.a_matrix_
    processed_matrix:clear()
    processed_matrix.format_ = H.MatrixFormat.kColwise
    processed_matrix.num_col_ = processed_lp.num_col_
    processed_matrix.num_row_ = processed_lp.num_row_

    -- Reserve space
    vecResize(processed_matrix.start_, processed_lp.num_col_ + 1, 0)

    -- Build column by column
    processed_matrix.start_[0] = 0
    for col = 0, nCols_orig - 1 do
        -- For each column, add entries in the new row order
        local col_entries = {}

        for el = original_matrix.start_[col], original_matrix.start_[col + 1] - 1 do
            local old_row = original_matrix.index_[el]

            -- Skip free rows
            if constraint_types_[old_row] ~= FREE then
                local new_row = constraint_new_idx_[old_row]
                local val = original_matrix.value_[el]

                -- Apply scaling for LEQ constraints
                if constraint_types_[old_row] == LEQ then val = -val end

                col_entries[#col_entries + 1] = { first = new_row, second = val }
            end
        end

        -- Sort by row index to maintain proper sparse matrix format
        -- (std::sort of pairs: by first, then by second)
        table.sort(col_entries, function(a, b)
            if a.first ~= b.first then return a.first < b.first end
            return a.second < b.second
        end)

        -- Add to matrix
        for _, entry in ipairs(col_entries) do
            vecPush(processed_matrix.index_, entry.first)
            vecPush(processed_matrix.value_, entry.second)
        end

        processed_matrix.start_[col + 1] = processed_matrix.index_.n
    end

    -- Add slack variable columns
    current_slack_col = nCols_orig
    for i = 0, nRows_orig - 1 do
        if constraint_types_[i] == BOUND then
            local row_idx = constraint_new_idx_[i]
            vecPush(processed_matrix.index_, row_idx)
            vecPush(processed_matrix.value_, -1.0)
            processed_matrix.start_[current_slack_col + 1] = processed_matrix.index_.n
            current_slack_col = current_slack_col + 1
        end
    end

    self.num_eq_rows_ = nEqs
    self.scaling_:passLp(processed_lp)
    self.unscaled_processed_lp_ = processed_lp:copy()

    -- 8. Compute and store norms of unscaled cost and rhs
    self.unscaled_c_norm_ = H.linalg.vectorNorm(processed_lp.col_cost_)
    self.unscaled_rhs_norm_ = H.linalg.vectorNorm(processed_lp.row_lower_)

    self:printConstraintInfo()
end

function PDLPSolver:postprocess(solution)
    local original_lp_ = self.original_lp_
    local lp_ = self.lp_
    local ConstraintType = H.ConstraintType
    if original_lp_ == nil then return PostSolveRetcode.DIMENSION_MISMATCH end

    local x_current_, y_current_ = self.x_current_, self.y_current_
    if x_current_.n == 0 or (y_current_.n == 0 and lp_.num_row_ > 0) then return PostSolveRetcode.INVALID_SOLUTION end

    if x_current_.n ~= lp_.num_col_ or y_current_.n ~= lp_.num_row_ then
        return PostSolveRetcode.DIMENSION_MISMATCH
    end

    -- 2. Resize solution object to original dimensions
    vecResize(solution.col_value, self.original_num_col_, 0)
    vecResize(solution.row_value, original_lp_.num_row_, 0)
    vecResize(solution.col_dual, self.original_num_col_, 0)
    vecResize(solution.row_dual, original_lp_.num_row_, 0)

    -- 3. Recover Primal Column Values (x)
    for i = 0, original_lp_.num_col_ - 1 do
        if i >= x_current_.n then return PostSolveRetcode.DIMENSION_MISMATCH end

        solution.col_value[i] = x_current_[i]

        if not isfinite(solution.col_value[i]) then return PostSolveRetcode.NUMERICAL_ERROR end
    end

    local final_primal_objective = original_lp_.offset_
    for i = 0, self.original_num_col_ - 1 do
        final_primal_objective = final_primal_objective + original_lp_.col_cost_[i] * solution.col_value[i]
    end
    self.results_.primal_obj = final_primal_objective

    -- 4. Recover Dual Row Values (y)
    local y_reordered = vecCopy(y_current_)
    for orig_row = 0, original_lp_.num_row_ - 1 do
        local reordered_row = self.constraint_new_idx_[orig_row]

        if self.constraint_types_[orig_row] == ConstraintType.FREE then
            solution.row_dual[orig_row] = 0.0 -- Free rows have zero duals
        else
            -- Get the dual value from the reordered position
            local dual_value = y_reordered[reordered_row]

            -- Apply sign correction for LEQ constraints
            if self.constraint_types_[orig_row] == ConstraintType.LEQ then
                solution.row_dual[orig_row] = -dual_value * self.sense_origin_
            else
                solution.row_dual[orig_row] = dual_value * self.sense_origin_
            end
        end
    end

    -- 5. Recover Primal Row Values (ax)
    local row_scale = self.scaling_:getRowScaling()
    local col_scale = self.scaling_:getColScaling()
    if self.scaling_:isScaled() then
        -- Unscale matrix, costs, and rhs
        local u = self.unscaled_processed_lp_
        for iCol = 0, u.num_col_ - 1 do
            u.col_cost_[iCol] = u.col_cost_[iCol] / col_scale[iCol]
            for iEl = u.a_matrix_.start_[iCol], u.a_matrix_.start_[iCol + 1] - 1 do
                local iRow = u.a_matrix_.index_[iEl]
                u.a_matrix_.value_[iEl] = u.a_matrix_.value_[iEl] / (row_scale[iRow] * col_scale[iCol])
            end
        end
    end

    local ax_original = vecNew(original_lp_.num_row_, 0.0)

    -- Get original matrix in column-wise format
    local orig_matrix = original_lp_.a_matrix_:getColwise()

    -- Compute ax using only the original columns (not slack variables)
    for col = 0, self.original_num_col_ - 1 do
        local x_val = x_current_[col] -- Use unscaled x values

        for el = orig_matrix.start_[col], orig_matrix.start_[col + 1] - 1 do
            local row = orig_matrix.index_[el]
            local a_val = orig_matrix.value_[el]
            ax_original[row] = ax_original[row] + a_val * x_val
        end
    end

    -- Now ax_original contains the correct row activity values
    for orig_row = 0, original_lp_.num_row_ - 1 do
        solution.row_value[orig_row] = ax_original[orig_row]
    end

    -- 6. Recover Dual Column Values (Reduced Costs)
    -- The duals on the variable bounds l <= x <= u are the reduced costs.
    -- In the PDLP framework, these are given by dSlackPos - dSlackNeg.
    for i = 0, self.original_num_col_ - 1 do
        if i >= self.dSlackPos_.n or i >= self.dSlackNeg_.n then return PostSolveRetcode.DIMENSION_MISMATCH end
        solution.col_dual[i] = self.dSlackPos_[i] - self.dSlackNeg_[i]
        solution.col_dual[i] = solution.col_dual[i] * self.sense_origin_
    end

    solution.value_valid = true -- to do
    solution.dual_valid = true

    return PostSolveRetcode.OK
end

function PDLPSolver:solve(x, y)
    -- 1. Initialization and setup
    self:initializeStepSizes()
    self:initialize() -- Resets vectors, caches, and sets initial x_current, y_current
    self.best_primal_weight_ = self.primal_weight_
    self.best_primal_dual_residual_gap_ = INFINITY

    -- initialize internal solver state
    self.restart_scheme_:passParams(self.params_)
    self.restart_scheme_:initialize(self.results_)

    -- Copy initial input x,y to internal state
    vset(self.x_current_, x)
    vset(self.y_current_, y)
    H.linalg.projectBounds(self.lp_, self.x_current_)

    if self.params_.use_halpern_restart then
        vset(self.x_anchor_, self.x_current_)
        vset(self.y_anchor_, self.y_current_)
        self.halpern_iteration_ = 0
    end

    H.linalg.ax(self.lp_, self.x_current_, self.Ax_cache_)
    H.linalg.aTy(self.lp_, self.y_current_, self.ATy_cache_)

    local termination_status = TerminationStatus.NOTSET
    local do_restart = false
    local last_trial_fpe = INFINITY
    self.final_iter_count_ = 0

    -- =========================================================================
    -- INITIAL CONVERGENCE CHECK (ITERATION 0)
    -- =========================================================================
    local should_terminate
    should_terminate, termination_status = self:runConvergenceCheck(self.final_iter_count_, x, y, termination_status)

    if should_terminate then
        self:solveReturn(termination_status)
        return
    end

    -- 2. Main cuPDLPx-style Loop
    while self.final_iter_count_ < self.params_.max_iterations do
        -- check global time limit (and, in the port, whether the solve is cancelled)
        local cancelled = H.tick()
        if cancelled or readTimer(self.highs_timer_p_) > self.params_.time_limit then
            termination_status = TerminationStatus.TIMEOUT
            break
        end

        -- -- Step 1 (Major, isolated for restart-FPE check) --
        self:performHalpernPdhgStep(true, 1)

        if do_restart then
            self.fpe_ = self:computeFixedPointError()
            self.initial_fpe_ = self.fpe_
            do_restart = false
        end
        -- -- Steps 2 to PDHG_CHECK_INTERVAL - 1 (Minor) --
        for i = 2, PDHG_CHECK_INTERVAL - 1 do
            self:performHalpernPdhgStep(false, i)
        end
        self:performHalpernPdhgStep(true, PDHG_CHECK_INTERVAL)

        -- Compute Error for Restart Check
        self.fpe_ = self:computeFixedPointError()
        self.halpern_iteration_ = self.halpern_iteration_ + PDHG_CHECK_INTERVAL
        self.final_iter_count_ = self.final_iter_count_ + PDHG_CHECK_INTERVAL

        -- =======================================================================
        -- CONVERGENCE CHECK
        -- =======================================================================
        local check_status
        should_terminate, check_status = self:runConvergenceCheck(self.final_iter_count_, x, y, check_status)
        if should_terminate then
            termination_status = check_status
            break
        end

        -- =======================================================================
        -- RESTART CHECK
        -- =======================================================================
        do_restart = self:checkRestartCriteria(self.fpe_, self.initial_fpe_, last_trial_fpe, self.halpern_iteration_,
            self.final_iter_count_)
        last_trial_fpe = self.fpe_

        -- -- Perform Restart --
        if do_restart then
            if self.params_.step_size_strategy == StepSizeStrategy.PID then
                self:updatePrimalWeightAtRestart(self.results_)
            end
            vset(self.x_anchor_, self.x_next_)
            vset(self.y_anchor_, self.y_next_)
            vset(self.x_current_, self.x_next_)
            vset(self.y_current_, self.y_next_)
            H.linalg.ax(self.lp_, self.x_current_, self.Ax_cache_)
            H.linalg.aTy(self.lp_, self.y_current_, self.ATy_cache_)

            self.halpern_iteration_ = 0
            last_trial_fpe = INFINITY
        end
    end

    -- 3. Loop Finished
    if termination_status == TerminationStatus.NOTSET then
        termination_status = TerminationStatus.MAXITER
    end

    self:solveReturn(termination_status)
end

function PDLPSolver:computeFixedPointError()
    local lp_ = self.lp_
    local primal_norm_sq = 0.0
    local dual_norm_sq = 0.0
    local cross_term = 0.0

    local delta_x = vecNew(lp_.num_col_, 0.0)
    local delta_y = vecNew(lp_.num_row_, 0.0)

    local x_next_, reflected_x_ = self.x_next_, self.reflected_x_
    for i = 0, lp_.num_col_ - 1 do
        delta_x[i] = x_next_[i] - reflected_x_[i]
        primal_norm_sq = primal_norm_sq + delta_x[i] * delta_x[i]
    end

    local y_next_, reflected_y_ = self.y_next_, self.reflected_y_
    for i = 0, lp_.num_row_ - 1 do
        delta_y[i] = y_next_[i] - reflected_y_[i]
        dual_norm_sq = dual_norm_sq + delta_y[i] * delta_y[i]
    end

    local AT_delta_y = vecNew(lp_.num_col_, 0.0)
    H.linalg.aTy(lp_, delta_y, AT_delta_y)

    for i = 0, lp_.num_col_ - 1 do
        cross_term = cross_term + delta_x[i] * AT_delta_y[i]
    end

    local movement = primal_norm_sq * self.params_.omega + dual_norm_sq / self.params_.omega
    local interaction = 2.0 * self.params_.eta * cross_term

    return math_sqrt(stdmax(0.0, movement + interaction))
end

function PDLPSolver:runConvergenceCheck(iter, output_x, output_y, status)
    local lp_ = self.lp_
    local params_ = self.params_
    -- 1. Compute Average Iterate (GPU or CPU)
    self:computeAverageIterate(self.Ax_avg_, self.ATy_avg_)

    local current_results = H.SolverResults.new()
    local average_results = H.SolverResults.new()
    local current_converged = false
    local average_converged = false

    -- 2. Check Convergence (GPU or CPU)
    if params_.use_halpern_restart and iter > 0 then
        local Ax_pdhg = vecNew(lp_.num_row_, 0.0)
        local ATy_pdhg = vecNew(lp_.num_col_, 0.0)
        H.linalg.ax(lp_, self.x_next_, Ax_pdhg)
        H.linalg.aTy(lp_, self.y_next_, ATy_pdhg)
        current_converged = self:checkConvergence(iter, self.x_next_, self.y_next_, Ax_pdhg, ATy_pdhg,
            params_.tolerance, current_results, "[L]", self.dSlackPos_, self.dSlackNeg_)
    else
        current_converged = self:checkConvergence(iter, self.x_current_, self.y_current_, self.Ax_cache_,
            self.ATy_cache_, params_.tolerance, current_results, "[L]", self.dSlackPos_, self.dSlackNeg_)
    end
    if not params_.use_halpern_restart then
        average_converged = self:checkConvergence(iter, self.x_avg_, self.y_avg_, self.Ax_avg_, self.ATy_avg_,
            params_.tolerance, average_results, "[A]", self.dSlackPosAvg_, self.dSlackNegAvg_)
    end

    -- 3. Handle Convergence Success
    if current_converged or average_converged then
        local prefer_avg = average_converged

        -- Copy result to output vectors
        if prefer_avg then
            vset(output_x, self.x_avg_)
            vset(output_y, self.y_avg_)
            vset(self.dSlackPos_, self.dSlackPosAvg_)
            vset(self.dSlackNeg_, self.dSlackNegAvg_)
        elseif params_.use_halpern_restart and iter > 0 then
            vset(output_x, self.x_next_)
            vset(output_y, self.y_next_)
        else
            vset(output_x, self.x_current_)
            vset(output_y, self.y_current_)
        end

        self.final_iter_count_ = iter
        self.results_ = prefer_avg and average_results or current_results
        -- Final logging on optimality
        local forced = true
        self.logger_:printIterationStats(self.final_iter_count_, self.results_, self.primal_weight_, forced)

        status = TerminationStatus.OPTIMAL
        return true, status -- Stop
    else
        -- Log the iteration if not converged
        self.logger_:printIterationStats(iter, current_results, self.primal_weight_)
    end

    self.results_ = current_results
    return false, status
end

function PDLPSolver:checkRestartCriteria(current_fpe, initial_fpe, last_trial_fpe, halpern_iteration,
                                         final_iter_count)
    if final_iter_count == PDHG_CHECK_INTERVAL then return true end

    if final_iter_count > PDHG_CHECK_INTERVAL then
        if current_fpe <= self.restart_scheme_:getSufficientDecayFactor() * initial_fpe then return true end
        if current_fpe <= self.restart_scheme_:getNecessaryDecayFactor() * initial_fpe then
            if current_fpe > last_trial_fpe then return true end
        end
        if halpern_iteration >= self.restart_scheme_:getArtificialRestartThreshold() * final_iter_count then
            return true
        end
    end

    return false
end

-- ----------------------------------------------------------------------------
-- Helper: Perform PDHG Step
-- ----------------------------------------------------------------------------
function PDLPSolver:performPdhgStep()
    local strategy = self.params_.step_size_strategy
    if strategy == StepSizeStrategy.FIXED then
        self:updateIteratesFixed()
    elseif strategy == StepSizeStrategy.ADAPTIVE then
        self:updateIteratesAdaptive()
    elseif strategy == StepSizeStrategy.MALITSKY_POCK then
        -- Note: Error handling for MP failure simplified for brevity
        self:updateIteratesMalitskyPock(false)
    elseif strategy == StepSizeStrategy.PID then
        -- assert(111 == 999)
    end
end

-- ----------------------------------------------------------------------------
-- Helper: Perform Halpern Step
-- ----------------------------------------------------------------------------
function PDLPSolver:performHalpernPdhgStep(is_major, k_offset)
    local lp_ = self.lp_
    local primal_step = self.stepsize_.primal_step
    local dual_step = self.stepsize_.dual_step
    local rho = self.params_.halpern_gamma

    local current_k = self.halpern_iteration_ + k_offset
    local w = current_k / (current_k + 1.0)

    local x_current_, x_next_, reflected_x_, x_anchor_ = self.x_current_, self.x_next_, self.reflected_x_,
        self.x_anchor_
    local y_current_, y_next_, reflected_y_, y_anchor_ = self.y_current_, self.y_next_, self.reflected_y_,
        self.y_anchor_
    local col_cost, col_lower, col_upper = lp_.col_cost_, lp_.col_lower_, lp_.col_upper_
    local ATy_cache_ = self.ATy_cache_

    -- --- STEP 1: Primal projection + reflection ---
    if is_major then
        if self.halpern_dual_slack_next_.n ~= lp_.num_col_ then
            vecResize(self.halpern_dual_slack_next_, lp_.num_col_, 0.0)
        end
        self.halpern_dual_slack_next_valid_ = true
    end
    local halpern_dual_slack_next_ = self.halpern_dual_slack_next_
    for i = 0, lp_.num_col_ - 1 do
        local temp = x_current_[i] - primal_step * (col_cost[i] - ATy_cache_[i])
        -- linalg::projectBox(temp, lower, upper) = std::max(l, std::min(x, u))
        local temp_proj = stdmax(col_lower[i], stdmin(temp, col_upper[i]))
        if is_major then
            x_next_[i] = temp_proj -- pdhg_primal (for convergence check)
            halpern_dual_slack_next_[i] = (temp_proj - temp) / primal_step
        end
        reflected_x_[i] = 2.0 * temp_proj - x_current_[i]
    end

    -- --- STEP 2: SpMV on reflected primal ---
    H.linalg.ax(lp_, reflected_x_, self.Ax_next_)
    local Ax_next_ = self.Ax_next_

    -- --- STEP 3: Dual projection + reflection ---
    local row_lower, row_upper = lp_.row_lower_, lp_.row_upper_
    for j = 0, lp_.num_row_ - 1 do
        local temp = y_current_[j] / dual_step - Ax_next_[j]
        local lower_proj = -row_upper[j]
        local upper_proj = -row_lower[j]
        local temp_proj = stdmax(lower_proj, stdmin(temp, upper_proj))

        local pdhg_dual_j = (temp - temp_proj) * dual_step

        if is_major then y_next_[j] = pdhg_dual_j end
        reflected_y_[j] = 2.0 * pdhg_dual_j - y_current_[j]
    end

    -- --- STEP 4: Halpern blend ---
    for i = 0, lp_.num_col_ - 1 do
        local blended = rho * reflected_x_[i] + (1.0 - rho) * x_current_[i]
        x_current_[i] = w * blended + (1.0 - w) * x_anchor_[i]
    end
    for j = 0, lp_.num_row_ - 1 do
        local blended = rho * reflected_y_[j] + (1.0 - rho) * y_current_[j]
        y_current_[j] = w * blended + (1.0 - w) * y_anchor_[j]
    end

    -- --- STEP 5: Recompute aTy ---
    H.linalg.aTy(lp_, y_current_, ATy_cache_)
end

-- ----------------------------------------------------------------------------
-- Helper: Accumulate Averages
-- ----------------------------------------------------------------------------
function PDLPSolver:accumulateAverages(iter)
    local inner_iter = iter - self.restart_scheme_:getLastRestartIter()
    local dMeanStepSize = math_sqrt(self.stepsize_.primal_step * self.stepsize_.dual_step)

    if self.params_.use_halpern_restart then
        self:updateAverageIterates(self.x_current_, self.y_current_, inner_iter)
    else
        self:updateAverageIterates(self.x_next_, self.y_next_, inner_iter)
    end
end

-- ----------------------------------------------------------------------------
-- Helper: Prepare for Next Iteration
-- ----------------------------------------------------------------------------
function PDLPSolver:prepareNextIteration()
    if self.params_.use_halpern_restart then
        -- Halpern update already wrote into x_current_, no swap needed
        return
    else
        vset(self.x_current_, self.x_next_)
        vset(self.y_current_, self.y_next_)
        vset(self.Ax_cache_, self.Ax_next_)
        vset(self.ATy_cache_, self.ATy_next_)
    end
end

function PDLPSolver:solveReturn(term_code)
    self.results_.term_code = term_code
end

function PDLPSolver:initialize()
    local lp_ = self.lp_
    local ncol, nrow = lp_.num_col_, lp_.num_row_
    -- initialize x and y based on the LP problem
    vecResize(self.x_current_, ncol, 0.0)
    vecResize(self.y_current_, nrow, 0.0)
    vecResize(self.x_next_, ncol, 0.0)
    vecResize(self.y_next_, nrow, 0.0)

    vset(self.x_at_last_restart_, self.x_current_)
    vset(self.y_at_last_restart_, self.y_current_)
    vecResize(self.x_sum_, ncol, 0.0)
    vecResize(self.y_sum_, nrow, 0.0)

    self.sum_weights_ = 0.0

    vecResize(self.x_avg_, ncol, 0.0)
    vecResize(self.y_avg_, nrow, 0.0)

    vecResize(self.reflected_x_, ncol, 0.0)
    vecResize(self.reflected_y_, nrow, 0.0)
    vecResize(self.x_anchor_, ncol, 0.0)
    vecResize(self.y_anchor_, nrow, 0.0)
    self.halpern_iteration_ = 0

    vecResize(self.Ax_cache_, nrow, 0.0)
    vecResize(self.ATy_cache_, ncol, 0.0)
    vecResize(self.Ax_next_, nrow, 0.0)
    vecResize(self.ATy_next_, ncol, 0.0)

    -- Member variables added back in HPP:
    vecResize(self.Ax_avg_, nrow, 0.0)
    vecResize(self.ATy_avg_, ncol, 0.0)
    vecResize(self.K_times_x_diff_, nrow, 0.0)

    vecResize(self.dSlackPos_, ncol, 0.0)
    vecResize(self.dSlackNeg_, ncol, 0.0)
    vecResize(self.dSlackPosAvg_, ncol, 0.0)
    vecResize(self.dSlackNegAvg_, ncol, 0.0)
    vecResize(self.halpern_dual_slack_next_, ncol, 0.0)
    self.halpern_dual_slack_next_valid_ = false
end

-- Update primal weight
function PDLPSolver:computeStepSizeRatio(working_params)
    local stepsize_ = self.stepsize_
    -- 1. Calculate the L2 norm of the difference between current and last-restart
    -- iterates.
    local primal_diff_norm = H.linalg.diffTwoNorm(self.x_at_last_restart_, self.x_current_)
    local dual_diff_norm = H.linalg.diffTwoNorm(self.y_at_last_restart_, self.y_current_)

    local dMeanStepSize = math_sqrt(stepsize_.primal_step * stepsize_.dual_step)

    -- 2. Update the primal weight (beta = omega^2) if movements are significant.
    if stdmin(primal_diff_norm, dual_diff_norm) > 1e-10 then
        local beta_update_ratio = dual_diff_norm / primal_diff_norm
        local old_beta = stepsize_.beta

        local dLogBetaUpdate = 0.5 * math_log(beta_update_ratio) + 0.5 * math_log(math_sqrt(old_beta))
        stepsize_.beta = math_exp(2.0 * dLogBetaUpdate)
    end

    stepsize_.primal_step = dMeanStepSize / math_sqrt(stepsize_.beta)
    stepsize_.dual_step = stepsize_.primal_step * stepsize_.beta
    working_params.eta = math_sqrt(stepsize_.primal_step * stepsize_.dual_step)
    working_params.omega = math_sqrt(stepsize_.beta)
    self.restart_scheme_:updateBeta(stepsize_.beta)
end

function PDLPSolver:updateAverageIterates(x, y, inner_iter)
    local dMeanStepSize = math_sqrt(self.stepsize_.primal_step * self.stepsize_.dual_step)
    local x_sum_, y_sum_ = self.x_sum_, self.y_sum_
    for i = 0, x.n - 1 do x_sum_[i] = x_sum_[i] + x[i] * dMeanStepSize end
    for i = 0, y.n - 1 do y_sum_[i] = y_sum_[i] + y[i] * dMeanStepSize end
    self.sum_weights_ = self.sum_weights_ + dMeanStepSize
end

function PDLPSolver:computeAverageIterate(ax_avg, aty_avg)
    local sum_weights_ = self.sum_weights_
    local dPrimalScale = sum_weights_ > 1e-10 and 1.0 / sum_weights_ or 1.0
    local dDualScale = sum_weights_ > 1e-10 and 1.0 / sum_weights_ or 1.0

    local x_avg_, y_avg_, x_sum_, y_sum_ = self.x_avg_, self.y_avg_, self.x_sum_, self.y_sum_
    for i = 0, x_avg_.n - 1 do x_avg_[i] = x_sum_[i] * dPrimalScale end
    for i = 0, y_avg_.n - 1 do y_avg_[i] = y_sum_[i] * dDualScale end

    H.linalg.ax(self.lp_, x_avg_, ax_avg)
    H.linalg.aTy(self.lp_, y_avg_, aty_avg)
end

-- lambda = c - proj_{\Lambda}(c - K^T y)
function PDLPSolver:computeLambda(y, ATy_vector)
    local lp_ = self.lp_
    local lambda = vecNew(lp_.num_col_, 0.0)
    for i = 0, lp_.num_col_ - 1 do
        local residual = lp_.col_cost_[i] - ATy_vector[i]

        if lp_.col_lower_[i] <= -kHighsInf and lp_.col_upper_[i] >= kHighsInf then
            lambda[i] = 0
        elseif lp_.col_lower_[i] <= -kHighsInf then
            lambda[i] = stdmin(0.0, residual)
        elseif lp_.col_upper_[i] >= kHighsInf then
            lambda[i] = stdmax(0.0, residual)
        else
            lambda[i] = residual
        end
    end
    return lambda
end

function PDLPSolver:computePrimalFeasibility(Ax_vector)
    local lp_ = self.lp_
    local primal_residual = vecNew(lp_.num_row_, 0.0)

    -- Compute ax - rhs
    for i = 0, lp_.num_row_ - 1 do
        primal_residual[i] = Ax_vector[i] - lp_.row_lower_[i]

        -- For inequality constraints, project to negative part
        if not self.is_equality_row_[i] then primal_residual[i] = stdmin(0.0, primal_residual[i]) end
    end

    -- Apply scaling if needed
    if self.scaling_:isScaled() then
        local row_scale = self.scaling_:getRowScaling()
        for i = 0, lp_.num_row_ - 1 do
            primal_residual[i] = primal_residual[i] * row_scale[i]
        end
    end

    return H.linalg.vectorNorm(primal_residual)
end

function PDLPSolver:computeDualSlacks(dualResidual, dSlackPos, dSlackNeg)
    local lp_ = self.lp_
    -- Ensure vectors are correctly sized
    if dSlackPos.n ~= lp_.num_col_ then vecResize(dSlackPos, lp_.num_col_, 0.0) end
    if dSlackNeg.n ~= lp_.num_col_ then vecResize(dSlackNeg, lp_.num_col_, 0.0) end

    for i = 0, lp_.num_col_ - 1 do
        if self.params_.use_halpern_restart then
            -- For Halpern current iterate checks, use major-step dual slack:
            -- dual_slack = (proj(temp) - temp) / primal_step.
            -- For other cases (e.g. average iterate), fall back to sign/bounds
            -- projection.
            local use_cached_halpern_slack = (dSlackPos == self.dSlackPos_) and (dSlackNeg == self.dSlackNeg_) and
                self.halpern_dual_slack_next_valid_ and (self.halpern_dual_slack_next_.n == lp_.num_col_)

            local dual_slack = 0.0
            if use_cached_halpern_slack then
                dual_slack = self.halpern_dual_slack_next_[i]
            else
                local has_lower = lp_.col_lower_[i] > -kHighsInf
                local has_upper = lp_.col_upper_[i] < kHighsInf
                if has_lower and has_upper then
                    dual_slack = dualResidual[i]
                elseif has_lower then
                    dual_slack = stdmax(0.0, dualResidual[i])
                elseif has_upper then
                    dual_slack = stdmin(0.0, dualResidual[i])
                end
            end

            dSlackPos[i] = stdmax(0.0, dual_slack)
            dSlackNeg[i] = stdmax(0.0, -dual_slack)
        else
            -- Compute positive slack (for lower bounds)
            -- CUPDLP: max(dual_residual, 0) * hasLower
            if lp_.col_lower_[i] > -kHighsInf then
                dSlackPos[i] = stdmax(0.0, dualResidual[i])
            else
                dSlackPos[i] = 0.0
            end

            -- Compute negative slack (for upper bounds)
            -- CUPDLP: -min(dual_residual, 0) * hasUpper
            if lp_.col_upper_[i] < kHighsInf then
                dSlackNeg[i] = stdmax(0.0, -dualResidual[i])
            else
                dSlackNeg[i] = 0.0
            end
        end
    end
end

function PDLPSolver:computeDualFeasibility(ATy_vector, dSlackPos, dSlackNeg)
    local lp_ = self.lp_
    -- dualResidual = c-A'y
    local dualResidual = H.linalg.vectorSubtract(lp_.col_cost_, ATy_vector)

    -- Call the refactored function to populate dSlackPos and dSlackNeg
    self:computeDualSlacks(dualResidual, dSlackPos, dSlackNeg)

    local dual_residual = vecNew(lp_.num_col_, 0.0)

    for i = 0, lp_.num_col_ - 1 do
        -- Matching CUPDLP: c - A'y - dSlackPos + dSlackNeg
        dual_residual[i] = dualResidual[i] - dSlackPos[i] + dSlackNeg[i]
    end

    -- Apply scaling if needed
    if self.scaling_:isScaled() then
        local col_scale = self.scaling_:getColScaling()
        for i = 0, lp_.num_col_ - 1 do
            dual_residual[i] = dual_residual[i] * col_scale[i]
        end
    end

    return H.linalg.vectorNorm(dual_residual)
end

-- Returns duality_gap, qTy, lT_lambda_plus, uT_lambda_minus, cTx
function PDLPSolver:computeDualityGap(x, y, lambda)
    local lp_ = self.lp_
    local qTy = 0.0
    for i = 0, lp_.num_row_ - 1 do
        if lp_.row_lower_[i] > -kHighsInf then
            qTy = qTy + lp_.row_lower_[i] * y[i]
        else
            qTy = qTy + lp_.row_upper_[i] * y[i]
        end
    end

    local lT_lambda_plus = 0.0
    local uT_lambda_minus = 0.0

    for i = 0, lp_.num_col_ - 1 do
        if lp_.col_lower_[i] > -kHighsInf then
            lT_lambda_plus = lT_lambda_plus + lp_.col_lower_[i] * stdmax(0.0, lambda[i])
        end
        if lp_.col_upper_[i] < kHighsInf then
            uT_lambda_minus = uT_lambda_minus + lp_.col_upper_[i] * stdmax(0.0, -lambda[i])
        end
    end

    local dual_objective = qTy + lT_lambda_plus - uT_lambda_minus

    local cTx = 0.0
    for i = 0, lp_.num_col_ - 1 do
        cTx = cTx + lp_.col_cost_[i] * x[i]
    end

    local duality_gap = math_abs(dual_objective - cTx)
    return duality_gap, qTy, lT_lambda_plus, uT_lambda_minus, cTx
end

function PDLPSolver:computeDualObjective(y, dSlackPos, dSlackNeg)
    local lp_ = self.lp_
    local dual_obj = lp_.offset_

    -- Compute b'y (or rhs'y in cuPDLP notation)
    for i = 0, lp_.num_row_ - 1 do
        dual_obj = dual_obj + lp_.row_lower_[i] * y[i]
    end

    -- Add contribution from lower bounds: l'*slackPos
    for i = 0, lp_.num_col_ - 1 do
        if lp_.col_lower_[i] > -kHighsInf then
            dual_obj = dual_obj + lp_.col_lower_[i] * dSlackPos[i]
        end
    end

    -- Subtract contribution from upper bounds: u'*slackNeg
    for i = 0, lp_.num_col_ - 1 do
        if lp_.col_upper_[i] < kHighsInf then
            dual_obj = dual_obj - lp_.col_upper_[i] * dSlackNeg[i]
        end
    end

    return dual_obj
end

function PDLPSolver:checkConvergence(iter, x, y, ax_vector, aty_vector, epsilon, results, type, dSlackPos, dSlackNeg)
    local lp_ = self.lp_
    -- computeDualSlacks is now called inside computeDualFeasibility

    -- Compute primal feasibility
    local primal_feasibility = self:computePrimalFeasibility(ax_vector)
    results.primal_feasibility = primal_feasibility

    -- Compute dual feasibility
    -- This will populate dSlackPos and dSlackNeg
    local dual_feasibility = self:computeDualFeasibility(aty_vector, dSlackPos, dSlackNeg)
    results.dual_feasibility = dual_feasibility

    -- Compute objectives
    local primal_obj = lp_.offset_
    for i = 0, lp_.num_col_ - 1 do
        primal_obj = primal_obj + lp_.col_cost_[i] * x[i]
    end
    results.primal_obj = primal_obj

    -- Pass the now-populated slack vectors to computeDualObjective
    local dual_obj = self:computeDualObjective(y, dSlackPos, dSlackNeg)
    results.dual_obj = dual_obj

    -- Compute duality gap
    local duality_gap = primal_obj - dual_obj
    results.duality_gap = math_abs(duality_gap)

    -- Compute relative gap (matching cuPDLP formula)
    local relative_obj_gap = math_abs(duality_gap) / (1.0 + math_abs(primal_obj) + math_abs(dual_obj))
    results.relative_obj_gap = relative_obj_gap

    -- check convergence criteria (matching cuPDLP)
    -- (a NaN measure, e.g. from an infinite bound times 0: C++'s `<` is
    -- false; tested first, as the game's Lua compares a NaN as true)
    local isnan = H.isnan
    local primal_feasible = not isnan(primal_feasibility) and
        primal_feasibility < epsilon * (1.0 + self.unscaled_rhs_norm_)
    local dual_feasible = not isnan(dual_feasibility) and dual_feasibility < epsilon * (1.0 + self.unscaled_c_norm_)
    local gap_small = not isnan(relative_obj_gap) and relative_obj_gap < epsilon

    return primal_feasible and dual_feasible and gap_small
end

function PDLPSolver:powerMethod()
    local lp = self.lp_
    local op_norm_sq = 1.0
    if lp.num_col_ == 0 or lp.num_row_ == 0 then return op_norm_sq end

    -- Parameters for the power method
    local max_iter = 20
    local tol = 1e-6

    -- initialize a random vector x
    -- (std::mt19937 with seed 12345 and a uniform distribution on [-1, 1],
    -- then normalised: overwritten below for the method HiGHS selects, and
    -- not ported)
    local x_vec = vecNew(lp.num_col_, 0.0)

    local kYanyuPowerMethod = 0
    local kYanyuPowerMethodDev = 1
    local kCuPdlpAATPowerMethod = 2

    local power_method = kCuPdlpAATPowerMethod
    -- Dev version of Yanyu power method (based on A'A) has
    --
    -- * First iterate as vector of ones
    --
    -- * No "convergence" check

    -- cuPDLP-C version of power method is based on AA'
    --
    -- Allocate memory for matrix-vector products
    local y_vec = vec()
    local z_vec = vec()
    if power_method < kCuPdlpAATPowerMethod then
        vecResize(y_vec, lp.num_row_, 0.0)
        vecResize(z_vec, lp.num_col_, 0.0)
    else
        vecResize(y_vec, lp.num_col_, 0.0)
        vecResize(z_vec, lp.num_row_, 0.0)
    end

    local op_norm_sq_old = 0.0

    if power_method == kYanyuPowerMethodDev then
        -- Start from a vector
        vecAssign(x_vec, lp.num_col_, 1)
    elseif power_method == kCuPdlpAATPowerMethod then
        vecAssign(x_vec, lp.num_row_, 1)
    end
    local matrix = lp.a_matrix_
    local lambda = 0.0
    local previous_lambda = lambda
    for iter = 0, max_iter - 1 do
        if power_method == kYanyuPowerMethod then
            -- Original Yanyu power method
            --
            -- Compute A'ax = A'(ax)
            H.linalg.ax(lp, x_vec, y_vec)
            H.linalg.aTy(lp, y_vec, z_vec) -- Note: aTy computes A' * vector

            -- Estimate the squared operator norm (largest eigenvalue of A'A)
            op_norm_sq = H.linalg.dot(x_vec, z_vec)

            -- check for convergence
            if math_abs(op_norm_sq - op_norm_sq_old) < tol * op_norm_sq then return op_norm_sq end
            op_norm_sq_old = op_norm_sq

            -- Prepare for the next iteration
            H.linalg.normalize(z_vec) -- Normalize the result
            vset(x_vec, z_vec)
        else
            if power_method == kYanyuPowerMethodDev then
                -- Yanyu power method without "convergence" check
                --
                -- Compute z = A'ax = A'(ax)
                matrix:product(y_vec, x_vec)
                matrix:productTranspose(z_vec, y_vec)
                -- Compute the Rayleigh quotient of x which, since x'x=1, is
                --
                -- lambda = x'A'ax = x'(A'ax) = x'z
                lambda = H.linalg.dot(x_vec, z_vec)
                -- x = z / norm(z)
                local z_norm = math_sqrt(H.linalg.dot(z_vec, z_vec))
                for iCol = 0, lp.num_col_ - 1 do x_vec[iCol] = z_vec[iCol] / z_norm end
            else
                -- cuPDLP-C power method
                --
                -- Compute z = AA'x = A(A'x)
                matrix:productTranspose(y_vec, x_vec)
                matrix:product(z_vec, y_vec)
                -- q = z / norm(z)
                local z_norm = math_sqrt(H.linalg.dot(z_vec, z_vec))
                for iRow = 0, lp.num_row_ - 1 do z_vec[iRow] = z_vec[iRow] / z_norm end
                -- Compute the Rayleigh quotient of q which, since q'q=1, is
                --
                -- lambda = q'AA'q = w^Tw = ||w||_2
                --
                -- where w = A'q
                --
                -- y_vec is no longer needed, so w is stored in it
                matrix:productTranspose(y_vec, z_vec)
                lambda = H.linalg.dot(y_vec, y_vec)
                vset(x_vec, z_vec)
            end
            local dl_lambda = math_abs(lambda - previous_lambda)
            previous_lambda = lambda
        end
    end
    if power_method ~= kYanyuPowerMethod then op_norm_sq = lambda end
    -- If the method did not converge within max_iter
    return op_norm_sq
end

function PDLPSolver:setup(options, timer)
    self.logger_:initialise(options.log_dev_level, options.log_options, timer)
    self.logger_:printHeader()
    self.highs_timer_p_ = timer
    -- (highsLogUser "Using HiPDLP first order PDLP solver on a CPU: performance may be disappointing!")

    local params_ = self.params_
    params_:initialise()
    --  params.eta = 0; Not set in parse_options_file
    --  params.omega = 0; Not set in parse_options_file
    params_.tolerance = options.pdlp_optimality_tolerance
    if options.kkt_tolerance ~= H.kDefaultKktTolerance then params_.tolerance = options.kkt_tolerance end
    params_.max_iterations = options.pdlp_iteration_limit
    params_.device_type = H.Device.CPU
    params_.time_limit = options.time_limit

    params_.use_ruiz_scaling = false
    params_.use_pc_scaling = false
    params_.use_l2_scaling = false
    if bit.band(options.pdlp_features_off, H.kPdlpScalingOff) == 0 then
        -- Use scaling: now see which
        params_.use_ruiz_scaling = bit.band(options.pdlp_scaling_mode, H.kPdlpScalingRuiz) ~= 0
        params_.use_pc_scaling = bit.band(options.pdlp_scaling_mode, H.kPdlpScalingPC) ~= 0
        params_.use_l2_scaling = bit.band(options.pdlp_scaling_mode, H.kPdlpScalingL2) ~= 0
    end
    params_.ruiz_iterations = options.pdlp_ruiz_iterations
    --  params_.ruiz_norm = INFINITY; Not set in parse_options_file
    --  params_.pc_alpha = 1.0; Not set in parse_options_file

    -- HiPDLP solve loop is Halpern-only.
    params_.restart_strategy = RestartStrategy.ADAPTIVE_RESTART
    params_.use_halpern_restart = true
    -- (logs that pdlp_restart_strategy and the restart-off flag are ignored)

    params_.step_size_strategy = StepSizeStrategy.FIXED
    if options.pdlp_step_size_strategy == H.kPdlpStepSizeStrategyPid then
        params_.step_size_strategy = StepSizeStrategy.PID
    elseif options.pdlp_step_size_strategy ~= H.kPdlpStepSizeStrategyFixed then
        params_.step_size_strategy = StepSizeStrategy.PID
    end

    self.scaling_:passParams(params_)
    self.restart_scheme_:passParams(params_)
    -- Copy what's needed to use HiGHS logging
    params_.log_options_ = options.log_options
    -- log the options
    self.logger_:printParams(params_)
    return H.HighsStatus.kOk
end

function PDLPSolver:scaleProblem()
    self.scaling_:passLp(self.lp_)
    self.scaling_:passParams(self.params_)
    self.scaling_:initialize(self.lp_)
    self.scaling_:scaleProblem()
end

function PDLPSolver:unscaleSolution(x, y)
    self.scaling_:unscaleSolution(x, y)

    vset(self.x_current_, x)
    vset(self.y_current_, y)

    local col_scale = self.scaling_:getColScaling()
    local dSlackPos_, dSlackNeg_ = self.dSlackPos_, self.dSlackNeg_
    if dSlackPos_.n ~= 0 and col_scale.n == dSlackPos_.n then
        for i = 0, dSlackPos_.n - 1 do
            dSlackPos_[i] = dSlackPos_[i] * col_scale[i]
            dSlackNeg_[i] = dSlackNeg_[i] * col_scale[i]
        end
    end
end

function PDLPSolver:logSummary()
    self.logger_:printSummary(self.results_, self.final_iter_count_, readTimer(self.highs_timer_p_))
end

-- =============================================================================
--  SECTION 4: Step Update Methods (from step.cc)
-- =============================================================================

function PDLPSolver:initializeStepSizes()
    local params_, stepsize_ = self.params_, self.stepsize_
    params_.omega = (self.unscaled_c_norm_ + 1.0) / (self.unscaled_rhs_norm_ + 1.0)
    self.primal_weight_ = params_.omega
    self.best_primal_weight_ = self.primal_weight_
    stepsize_.beta = self.primal_weight_ * self.primal_weight_

    if params_.step_size_strategy ~= StepSizeStrategy.FIXED and params_.step_size_strategy ~= StepSizeStrategy.PID then
        params_.step_size_strategy = StepSizeStrategy.FIXED
    end

    local op_norm_sq = self:powerMethod()

    stepsize_.power_method_lambda = op_norm_sq

    local safety_factor = 0.998
    local base_step = safety_factor / math_sqrt(op_norm_sq)

    params_.eta = base_step
    stepsize_.primal_step = base_step / params_.omega
    stepsize_.dual_step = base_step * params_.omega
end

function PDLPSolver:updatePrimalWeightAtRestart(results)
    local lp_ = self.lp_
    local params_, stepsize_ = self.params_, self.stepsize_
    -- Compute delta = pdhg_iterate - anchor
    local primal_dist = 0.0
    local dual_dist = 0.0

    -- CPU version
    for i = 0, lp_.num_col_ - 1 do
        local diff = self.x_next_[i] - self.x_anchor_[i]
        primal_dist = primal_dist + diff * diff
    end
    for j = 0, lp_.num_row_ - 1 do
        local diff = self.y_next_[j] - self.y_anchor_[j]
        dual_dist = dual_dist + diff * diff
    end
    primal_dist = math_sqrt(primal_dist)
    dual_dist = math_sqrt(dual_dist)

    local rel_primal = results.primal_feasibility / (1.0 + self.unscaled_rhs_norm_)
    local rel_dual = results.dual_feasibility / (1.0 + self.unscaled_c_norm_)
    local ratio_infeas = (rel_primal > 0.0) and (rel_dual / rel_primal) or 1e300

    -- cuPDLPx-style weight update (PID control)
    if primal_dist > 1e-16 and dual_dist > 1e-16 and primal_dist < 1e12 and dual_dist < 1e12 and
        ratio_infeas > 1e-8 and ratio_infeas < 1e8 then
        local error = math_log(dual_dist) - math_log(primal_dist) - math_log(self.primal_weight_)

        self.primal_weight_error_sum_ = params_.i_smooth * self.primal_weight_error_sum_ + error
        local delta_error = error - self.primal_weight_last_error_

        self.primal_weight_ = self.primal_weight_ *
            math_exp(params_.k_p * error + params_.k_i * self.primal_weight_error_sum_ + params_.k_d * delta_error)

        self.primal_weight_last_error_ = error
    else
        -- Revert to best known weight
        self.primal_weight_ = self.best_primal_weight_
        self.primal_weight_error_sum_ = 0.0
        self.primal_weight_last_error_ = 0.0
    end

    -- Track best weight
    local gap
    -- (a NaN residual: C++'s `>` is false; tested first, as the game's Lua
    -- compares a NaN as true)
    if not H.isnan(rel_primal) and not H.isnan(rel_dual) and rel_primal > 0.0 and rel_dual > 0.0 then
        gap = math_abs(math.log10(rel_dual / rel_primal))
    else
        gap = self.best_primal_dual_residual_gap_
    end
    if gap < self.best_primal_dual_residual_gap_ then
        self.best_primal_dual_residual_gap_ = gap
        self.best_primal_weight_ = self.primal_weight_
    end

    local eta = math_sqrt(stepsize_.primal_step * stepsize_.dual_step) -- invariant
    stepsize_.beta = self.primal_weight_ * self.primal_weight_
    stepsize_.primal_step = eta / self.primal_weight_
    stepsize_.dual_step = eta * self.primal_weight_
    params_.omega = self.primal_weight_
    self.restart_scheme_:updateBeta(stepsize_.beta)
end

function PDLPSolver:updateX(x, aty, primal_step)
    local lp_ = self.lp_
    local x_new = vecNew(lp_.num_col_, 0.0)
    for i = 0, lp_.num_col_ - 1 do
        local gradient = lp_.col_cost_[i] - aty[i]
        x_new[i] = H.linalg.projectBox(x[i] - primal_step * gradient, lp_.col_lower_[i], lp_.col_upper_[i])
    end
    return x_new
end

function PDLPSolver:updateY(y, ax, ax_next, dual_step)
    local lp_ = self.lp_
    local y_new = vecNew(lp_.num_row_, 0.0)
    for j = 0, lp_.num_row_ - 1 do
        local extr_ax = 2 * ax_next[j] - ax[j]
        local is_equality = (lp_.row_lower_[j] == lp_.row_upper_[j])
        local q = lp_.row_lower_[j]
        local dual_update = y[j] + dual_step * (q - extr_ax)
        y_new[j] = is_equality and dual_update or H.linalg.projectNonNegative(dual_update)
    end
    return y_new
end

function PDLPSolver:updateIteratesFixed()
    self.x_next_ = self:updateX(self.x_current_, self.ATy_cache_, self.stepsize_.primal_step)
    H.linalg.ax(self.lp_, self.x_next_, self.Ax_next_)
    self.y_next_ = self:updateY(self.y_current_, self.Ax_cache_, self.Ax_next_, self.stepsize_.dual_step)
    H.linalg.aTy(self.lp_, self.y_next_, self.ATy_next_)
end

function PDLPSolver:updateIteratesAdaptive()
    local lp_ = self.lp_
    local stepsize_ = self.stepsize_
    local MIN_ETA = 1e-6
    local MAX_ETA = 1.0

    local accepted_step = false
    local inner_iterations = 0
    local num_rejected_steps = 0

    local dStepSizeUpdate = math_sqrt(stepsize_.primal_step * stepsize_.dual_step)

    -- Compute candidate solution
    local x_candidate = vecCopy(self.x_current_) -- Start from current x
    local y_candidate = vecCopy(self.y_current_) -- Start from current y
    local ax_candidate = vecCopy(self.Ax_cache_) -- Start from current ax
    local aty_candidate = vecCopy(self.ATy_cache_) -- Start from current aTy
    local xupdate = vecCopy(self.x_next_)
    local yupdate = vecCopy(self.y_next_)
    local axupdate = vecCopy(self.Ax_next_)
    local atyupdate = vecCopy(self.ATy_next_)
    while not accepted_step do
        stepsize_.step_size_iter = stepsize_.step_size_iter + 1 -- nStepSizeIter
        inner_iterations = inner_iterations + 1
        -- Calculate step sizes for this iteration
        local primal_step_update = dStepSizeUpdate / math_sqrt(stepsize_.beta)
        local dual_step_update = dStepSizeUpdate * math_sqrt(stepsize_.beta)

        -- Primal update
        xupdate = self:updateX(x_candidate, aty_candidate, primal_step_update)
        H.linalg.ax(lp_, xupdate, axupdate)

        -- Dual update with timing
        yupdate = self:updateY(y_candidate, ax_candidate, axupdate, dual_step_update)
        H.linalg.aTy(lp_, yupdate, atyupdate)

        -- Compute deltas
        local delta_x = vecNew(lp_.num_col_, 0.0)
        local delta_y = vecNew(lp_.num_row_, 0.0)
        local delta_aty = vecNew(lp_.num_col_, 0.0)

        for i = 0, x_candidate.n - 1 do delta_x[i] = xupdate[i] - x_candidate[i] end
        for i = 0, y_candidate.n - 1 do delta_y[i] = yupdate[i] - y_candidate[i] end
        for i = 0, aty_candidate.n - 1 do delta_aty[i] = atyupdate[i] - aty_candidate[i] end

        -- Compute movement and nonlinearity
        local movement = self:computeMovement(delta_x, delta_y)
        local nonlinearity = self:computeNonlinearity(delta_x, delta_aty)
        -- Compute step size limit
        local step_size_limit = (nonlinearity ~= 0.0) and (movement / math_abs(nonlinearity)) or INFINITY

        if dStepSizeUpdate <= step_size_limit then
            accepted_step = true
        else
            num_rejected_steps = num_rejected_steps + 1
        end

        -- Compute new step size
        local first_term
        if step_size_limit == INFINITY or step_size_limit == -INFINITY then
            first_term = step_size_limit
        else
            first_term = (1.0 - (stepsize_.step_size_iter + 1.0) ^
                (-self.params_.adaptive_linesearch_params.step_size_reduction_exponent)) * step_size_limit
        end

        local second_term = (1.0 + (stepsize_.step_size_iter + 1.0) ^
            (-self.params_.adaptive_linesearch_params.step_size_growth_exponent)) * dStepSizeUpdate

        dStepSizeUpdate = stdmin(first_term, second_term)
    end

    self.x_next_ = xupdate
    self.y_next_ = yupdate
    self.Ax_next_ = axupdate
    self.ATy_next_ = atyupdate

    self.current_eta_ = dStepSizeUpdate
    stepsize_.primal_step = dStepSizeUpdate / math_sqrt(stepsize_.beta)
    stepsize_.dual_step = dStepSizeUpdate * math_sqrt(stepsize_.beta)
end

function PDLPSolver:updateIteratesMalitskyPock(first_iteration)
    local x_candidate = vecNew(self.lp_.num_col_, 0.0)
    return true
end

-- =============================================================================
--  SECTION 5: Step Helper Methods (from step.cc)
-- =============================================================================

function PDLPSolver:checkNumericalStability(delta_x, delta_y)
    local movement = self:computeMovement(delta_x, delta_y)
    -- (the warnings are logged in the original)
    if movement == 0.0 then return false end
    if movement > kDivergentMovement then return false end
    return true -- Placeholder
end

function PDLPSolver:computeMovement(delta_primal, delta_dual)
    local primal_squared_norm = 0.0
    for i = 0, delta_primal.n - 1 do
        local val = delta_primal[i]
        primal_squared_norm = primal_squared_norm + val * val
    end

    local dual_squared_norm = 0.0
    for i = 0, delta_dual.n - 1 do
        local val = delta_dual[i]
        dual_squared_norm = dual_squared_norm + val * val
    end

    local primal_weight = math_sqrt(self.stepsize_.beta)
    return (0.5 * primal_weight * primal_squared_norm) + (0.5 / primal_weight) * dual_squared_norm
end

function PDLPSolver:computeNonlinearity(delta_primal, delta_aty)
    -- Nonlinearity = |Dx' * D(A'y)|
    local nonlinearity = 0.0
    for i = 0, delta_primal.n - 1 do
        nonlinearity = nonlinearity + delta_primal[i] * delta_aty[i]
    end
    return nonlinearity -- cupdlp does not take absolute value
end
