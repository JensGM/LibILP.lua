-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/feasibility_highs.hpp, HiGHS 1.16.0. MIT licence.
--
--   modelstatus = H.computeStartingPointHighs(instance, settings, stats, modelstatus, result,
--                                             highs_model_status, highs_basis, highs_solution, timer)
--
-- (a static function of the header in HiGHS, used by a_quass.cpp). The
-- QpModelStatus& modelstatus is passed in and returned, as in
-- computeStartingPointBounded; result, a QpHotstartInformation, is filled in
-- place; highs_model_status is not used, as in HiGHS. Phase 1 solves an LP
-- through a Highs object (H.Highs, read when it is needed).
--
-- The supplied basis and solution, and those of the Highs object, are read
-- where they are; HiGHS copies them into use_basis and use_solution, which
-- are only read.
local H = LibILP.highs

local vec, vecNew, vecPush, vecCopy = H.vec, H.vecNew, H.vecPush, H.vecCopy
local abs = math.abs
local stdmax = H.stdmax
local kHighsInf = H.kHighsInf

local function readTimer(timer)
    if timer then return timer:read() end
    return 0
end

function H.computeStartingPointHighs(instance, settings, stats, modelstatus, result, highs_model_status, highs_basis,
                                     highs_solution, timer)
    local QpModelStatus, BasisStatus, HighsBasisStatus = H.QpModelStatus, H.BasisStatus, H.HighsBasisStatus
    local have_starting_point = false
    local debug_report = false
    if settings.allow_hot_start and highs_solution.value_valid then
        -- #1350 add primal_feasibility_tolerance to settings
        local primal_feasibility_tolerance = settings.lambda_zero_threshold

        local num_var_infeasibilities, max_var_infeasibility, sum_var_infeasibilities, num_con_infeasibilities,
        max_con_infeasibility, sum_con_infeasibilities, max_con_residual, sum_con_residuals =
            H.assessQpPrimalFeasibility(instance, primal_feasibility_tolerance, highs_solution.col_value,
                highs_solution.row_value)

        -- (debug_report, which is false, prints the infeasibilities)
        have_starting_point = num_var_infeasibilities == 0 and num_con_infeasibilities == 0 and highs_basis.valid
    end
    -- compute initial feasible point
    local use_basis
    local use_solution
    local function isfreevar(iVar)
        return instance.var_lo[iVar] == -kHighsInf and instance.var_up[iVar] == kHighsInf
    end
    if have_starting_point then
        use_basis = highs_basis
        use_solution = highs_solution
        -- Have to assume that the supplied basis is feasible
        modelstatus = QpModelStatus.kNotset
    else
        local Highs = H.Highs
        if not Highs then H.notPorted("Highs") end
        local highs = Highs.new()

        -- set HiGHS to be silent
        highs:setOptionValue("output_flag", false)
        highs:setOptionValue("presolve", H.kHighsOnString)
        -- Set the residual time limit
        local use_time_limit = stdmax(settings.time_limit - readTimer(timer), 0.001)
        highs:setOptionValue("time_limit", use_time_limit)

        local lp = H.HighsLp.new()
        lp.a_matrix_.index_ = vecCopy(instance.A.mat.index)
        lp.a_matrix_.start_ = vecCopy(instance.A.mat.start)
        lp.a_matrix_.value_ = vecCopy(instance.A.mat.value)
        lp.a_matrix_.format_ = H.MatrixFormat.kColwise
        lp.col_cost_ = vecNew(instance.num_var, 0.0)
        -- lp.col_cost_ = runtime.instance.c.value;
        lp.col_lower_ = vecCopy(instance.var_lo)
        lp.col_upper_ = vecCopy(instance.var_up)
        lp.row_lower_ = vecCopy(instance.con_lo)
        lp.row_upper_ = vecCopy(instance.con_up)
        lp.num_col_ = instance.num_var
        lp.num_row_ = instance.num_con

        -- create artificial bounds for free variables: false by default
        if settings.phase1boundfreevars then
            for i = 0, instance.num_var - 1 do
                if isfreevar(i) then
                    lp.col_lower_[i] = -1E5
                    lp.col_upper_[i] = 1E5
                end
            end
        end

        highs:passModel(lp)
        -- Make free variables basic: false by default
        if settings.phase1movefreevarsbasic then
            local basis = H.HighsBasis.new()
            basis.alien = true -- Set true when basis is instantiated
            for i = 0, instance.num_con - 1 do
                vecPush(basis.row_status, HighsBasisStatus.kNonbasic)
            end

            for i = 0, instance.num_var - 1 do
                -- make free variables basic
                if instance.var_lo[i] == -kHighsInf and instance.var_up[i] == kHighsInf then
                    -- free variable
                    vecPush(basis.col_status, HighsBasisStatus.kBasic)
                else
                    vecPush(basis.col_status, HighsBasisStatus.kNonbasic)
                end
            end

            highs:setBasis(basis)

            highs:setOptionValue("simplex_strategy", H.kSimplexStrategyPrimal)
        end

        local status = highs:run()
        if status == H.HighsStatus.kError then
            modelstatus = QpModelStatus.kError
            return modelstatus
        end

        local HighsModelStatus = H.HighsModelStatus
        local phase1stat = highs:getModelStatus()
        if phase1stat == HighsModelStatus.kOptimal then
            modelstatus = QpModelStatus.kNotset
        elseif phase1stat == HighsModelStatus.kInfeasible then
            modelstatus = QpModelStatus.kInfeasible
        elseif phase1stat == HighsModelStatus.kTimeLimit then
            modelstatus = QpModelStatus.kTimeLimit
        elseif phase1stat == HighsModelStatus.kInterrupt then
            modelstatus = QpModelStatus.kInterrupt
        else
            modelstatus = QpModelStatus.kError
        end

        stats.phase1_iterations = highs:getInfo().simplex_iteration_count

        if modelstatus ~= QpModelStatus.kNotset then return modelstatus end

        -- Should only get here if feasibility problem is solved to
        -- optimality - hence there is a feasible basis

        use_basis = highs:getBasis()
        use_solution = highs:getSolution()
    end

    local num_small_x0 = 0
    local num_small_ra = 0
    local zero_activity_tolerance = have_starting_point and 0 or 1e-4
    local x0 = H.QpVector.new(instance.num_var)
    local ra = H.QpVector.new(instance.num_con)
    for i = 0, x0.dim - 1 do
        if abs(use_solution.col_value[i]) > zero_activity_tolerance then
            x0.value[i] = use_solution.col_value[i]
            x0.index[x0.num_nz] = i
            x0.num_nz = x0.num_nz + 1
        elseif abs(use_solution.col_value[i]) > 0 then
            num_small_x0 = num_small_x0 + 1
        end
    end

    for i = 0, ra.dim - 1 do
        if abs(use_solution.row_value[i]) > zero_activity_tolerance then
            ra.value[i] = use_solution.row_value[i]
            ra.index[ra.num_nz] = i
            ra.num_nz = ra.num_nz + 1
        elseif abs(use_solution.row_value[i]) > 0 then
            num_small_ra = num_small_ra + 1
        end
    end
    -- (debug_report prints the numbers of small values)
    local initial_active = vec()
    local initial_inactive = vec()
    local initial_status = vec()

    local num_highs_basis_status = HighsBasisStatus.kNonbasic + 1
    local debug_row_status_count = vecNew(num_highs_basis_status, 0)
    for i = 0, use_basis.row_status.n - 1 do
        local status = use_basis.row_status[i]
        debug_row_status_count[status] = debug_row_status_count[status] + 1
        if status == HighsBasisStatus.kLower then
            vecPush(initial_active, i)
            vecPush(initial_status, BasisStatus.kActiveAtLower)
        elseif status == HighsBasisStatus.kUpper then
            vecPush(initial_active, i)
            vecPush(initial_status, BasisStatus.kActiveAtUpper)
        elseif status == HighsBasisStatus.kZero then
            -- Shouldn't happen, since free rows are basic in a logical
            -- basis and remain basic, or are removed by presolve and
            -- restored as basic in postsolve
            -- That said, a free row that is nonbasic in the Highs basis
            -- must be counted as inactive in the QP basis for accounting
            -- purposes
            vecPush(initial_inactive, i)
        elseif status ~= HighsBasisStatus.kBasic then
            -- Surely an error, but not a problem before, since simplex
            -- solver cannot return a HighsBasisStatus::kNonbasic
            -- variable. Does matter now, since a saved QP basis will
            -- generally have such variables.
            --
            --      initial_inactive.push_back(instance.num_con + i);
            --
            -- A HighsBasisStatus::kNonbasic variable corresponds one-to-one
            -- with being inactive in the QP basis
            vecPush(initial_inactive, i)
        else
            -- (status is HighsBasisStatus::kBasic)
        end
    end

    local debug_col_status_count = vecNew(num_highs_basis_status, 0)
    for i = 0, use_basis.col_status.n - 1 do
        local status = use_basis.col_status[i]
        debug_col_status_count[status] = debug_col_status_count[status] + 1
        if status == HighsBasisStatus.kLower then
            if isfreevar(i) then
                vecPush(initial_inactive, instance.num_con + i)
            else
                vecPush(initial_active, instance.num_con + i)
                vecPush(initial_status, BasisStatus.kActiveAtLower)
            end
        elseif status == HighsBasisStatus.kUpper then
            if isfreevar(i) then
                vecPush(initial_inactive, instance.num_con + i)
            else
                vecPush(initial_active, instance.num_con + i)
                vecPush(initial_status, BasisStatus.kActiveAtUpper)
            end
        elseif status == HighsBasisStatus.kZero then
            vecPush(initial_inactive, instance.num_con + i)
        elseif status ~= HighsBasisStatus.kBasic then
            vecPush(initial_inactive, instance.num_con + i)
        else
            -- (status is HighsBasisStatus::kBasic)
        end
    end

    -- (debug_report prints the status counts)

    -- This used to be an assert
    if initial_active.n + initial_inactive.n ~= instance.num_var then
        modelstatus = QpModelStatus.kError
        return modelstatus
    end

    -- (if !have_starting_point, HiGHS asserts that every inactive row or
    -- column is free)

    result.status = initial_status
    result.active = initial_active
    result.inactive = initial_inactive
    result.primal:assign(x0)
    result.rowact:assign(ra)
    return modelstatus
end
