-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/QpAsmWrapper.cpp and QpAsmWrapper.h, HiGHS 1.16.0. MIT licence.
--
-- The call into the active set QP solver from lp_data/HighsSolve (solveQp).
-- The two overloads, told apart by their first argument:
--
--   return_status = H.solveQpAsm(solver_object)
--       solver_object a HighsQpSolverObject; writes solver_object.model_status_
--   return_status, model_status = H.solveQpAsm(options, timer, lp, hessian, basis, solution, info, callback)
--       (HighsModelStatus& model_status is only written, so it is returned; basis, solution and
--       info are filled in place)
--
-- timer is the HighsTimer of the run, read as timer:read(), or nil while
-- there is no HighsTimer (then time_limit has no effect).
local H = LibILP.highs

local vecCopy, vecPush = H.vecCopy, H.vecPush

-- HighsHessianFunctionType testOracleCallSquareHessian, in the Lua form of
-- model/HighsHessian.lua:
--   status, hessian_x_num_entries =
--       call(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, hessian_p)
-- HiGHS copies the HighsHessian that hessian_p points to on every call; it
-- is only read, so it is read where it is.
local function testOracleCallSquareHessian(call_type, x_num_entries, x_index, x_value, hessian_x_index,
                                           hessian_x_value, hessian_p)
    local hessian = hessian_p

    -- Lambda for adding multiple of Hessian column into hessian_x_value
    local function addScaledQcol(iCol, x_value_)
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            hessian_x_value[iRow] = hessian_x_value[iRow] + hessian.value_[iEl] * x_value_
        end
    end

    if call_type == H.kHessianOracleCallTypeEntry then
        local iCol = x_index[0]
        local iRow = hessian_x_index[0]
        -- Zero Qx value in case the Hessian entry requested is zero
        hessian_x_value[0] = 0
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            if hessian.index_[iEl] == iRow then
                hessian_x_value[0] = hessian.value_[iEl]
                return 0
            end
        end
    elseif call_type == H.kHessianOracleCallTypeColumn then
        -- Get the entries in column iCol
        local hessian_x_num_entries = 0
        local iCol = x_index[0]
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            hessian_x_index[hessian_x_num_entries] = hessian.index_[iEl]
            hessian_x_value[hessian_x_num_entries] = hessian.value_[iEl]
            hessian_x_num_entries = hessian_x_num_entries + 1
        end
        return 0, hessian_x_num_entries
    else
        if x_index == nil then
            -- Simple product with full vector x, full vector q_x
            for iCol = 0, hessian.dim_ - 1 do
                addScaledQcol(iCol, x_value[iCol])
            end
        else
            -- x is scattered with x_num_entries entries in rows x_index
            for iX = 0, x_num_entries - 1 do
                local iCol = x_index[iX]
                addScaledQcol(iCol, x_value[iCol])
            end
        end
    end
    return 0
end

-- The struct copy of a HessianOracle
local function copyOracle(oracle)
    local copy = H.HessianOracle.new()
    copy.dim_ = oracle.dim_
    copy.multiplier_ = oracle.multiplier_
    copy.shift_ = oracle.shift_
    copy.call_ = oracle.call_
    copy.data_ = oracle.data_
    return copy
end

local function logUser(log_options, log_type, format, ...)
    if H.highsLogUser then H.highsLogUser(log_options, log_type, format, ...) end
end

local solveQpAsmModel

function H.solveQpAsm(solver_object, ...)
    if select("#", ...) == 0 then
        local return_status, model_status = solveQpAsmModel(solver_object.options_, solver_object.timer_,
            solver_object.model_.lp_, solver_object.model_.hessian_, solver_object.basis_, solver_object.solution_,
            solver_object.highs_info_, solver_object.callback_)
        solver_object.model_status_ = model_status
        return return_status
    end
    return solveQpAsmModel(solver_object, ...)
end

solveQpAsmModel = function(options, timer, lp, hessian, basis, solution, info, callback)
    local HighsStatus, HighsLogType, QpModelStatus, QpAsmStatus = H.HighsStatus, H.HighsLogType, H.QpModelStatus,
        H.QpAsmStatus
    local instance = H.Instance.new(lp.num_col_, lp.num_row_)

    instance.sense = lp.sense_
    instance.num_con = lp.num_row_
    instance.num_var = lp.num_col_

    instance.A.mat.num_col = lp.num_col_
    instance.A.mat.num_row = lp.num_row_
    instance.A.mat.start = vecCopy(lp.a_matrix_.start_)
    instance.A.mat.index = vecCopy(lp.a_matrix_.index_)
    instance.A.mat.value = vecCopy(lp.a_matrix_.value_)
    instance.c.value = vecCopy(lp.col_cost_)
    instance.offset = lp.offset_
    instance.con_lo = vecCopy(lp.row_lower_)
    instance.con_up = vecCopy(lp.row_upper_)
    instance.var_lo = vecCopy(lp.col_lower_)
    instance.var_up = vecCopy(lp.col_upper_)
    -- Clear the instance Hessian data
    instance.Q.mat:clear()
    local oracle_hessian = H.HighsHessian.new()
    if hessian.dim_ > 0 then
        if options.test_qp_oracle then
            -- Test the Hessian oracle by using the incumbent Hessian as data for it
            oracle_hessian = hessian:toSquare()
            instance.Q.mat.oracle_.dim_ = hessian.dim_
            instance.Q.mat.oracle_.call_ = testOracleCallSquareHessian
            instance.Q.mat.oracle_.data_ = oracle_hessian
        end
        -- Generate the explicit Hessian data to use if not testing the
        -- oracle, and to cross-check the oracle results
        instance.Q.mat.num_col = lp.num_col_
        instance.Q.mat.num_row = lp.num_col_
        H.triangularToSquareHessian(hessian, instance.Q.mat.start, instance.Q.mat.index, instance.Q.mat.value)
    else
        instance.Q.mat.oracle_ = copyOracle(hessian.oracle_)
    end

    local c = instance.c
    for i = 0, c.value.n - 1 do
        if c.value[i] ~= 0.0 then
            c.index[c.num_nz] = i
            c.num_nz = c.num_nz + 1
        end
    end

    if lp.sense_ == H.ObjSense.kMaximize then
        -- Negate the vector and Hessian
        for i = 0, c.value.n - 1 do c.value[i] = c.value[i] * -1.0 end
        if instance.Q.mat.num_col > 0 then
            local value = instance.Q.mat.value
            for i = 0, value.n - 1 do value[i] = value[i] * -1.0 end
        end
        if instance.Q.mat:isOracle() then instance.Q.mat.oracle_.multiplier_ = -1 end
    end

    local settings = H.Settings.new()
    local stats = H.Statistics.new()

    settings.reportingfequency = 100
    if options.qp_iteration_limit <= 10 then
        settings.reportingfequency = 1
    elseif options.qp_iteration_limit <= 100 then
        settings.reportingfequency = 10
    end
    -- Setting qp_update_limit = 10 leads to error with lpHighs3
    local qp_update_limit = 1000 -- 1000; // default
    if qp_update_limit ~= settings.reinvertfrequency then
        logUser(options.log_options, HighsLogType.kInfo, "Changing QP reinversion frequency from %d to %d\n",
            settings.reinvertfrequency, qp_update_limit)
        settings.reinvertfrequency = qp_update_limit
    end

    settings.allow_hot_start = options.qp_allow_hot_start
    settings.iteration_limit = options.qp_iteration_limit
    settings.nullspace_limit = options.qp_nullspace_limit
    settings.hessian_regularization_value = options.qp_regularization_value
    settings.primal_feasibility_tolerance = options.primal_feasibility_tolerance

    -- Define the QP model status logging function
    settings.qp_model_status_log:subscribe(function(qp_model_status)
        if qp_model_status == QpModelStatus.kUndetermined or qp_model_status == QpModelStatus.kLargeNullspace or
            qp_model_status == QpModelStatus.kNonConvex or qp_model_status == QpModelStatus.kError or
            qp_model_status == QpModelStatus.kNotset then
            logUser(options.log_options, HighsLogType.kInfo, "QP solver model status: %s\n",
                H.qpModelStatusToString(qp_model_status))
        end
    end)

    -- Define the QP solver iteration logging function
    settings.iteration_log_header:subscribe(function(null)
        logUser(options.log_options, HighsLogType.kInfo, "  Iteration        Objective     NullspaceDim\n")
    end)

    -- Define the QP solver iteration logging function
    settings.iteration_log:subscribe(function(stats_)
        local rep = stats_.iteration.n - 1
        local time_string = options.timeless_log and "" or H.highsFormatToString(" %9.2fs", stats_.time[rep])
        logUser(options.log_options, HighsLogType.kInfo, "%11d  %15.8g           %6d%s\n", stats_.iteration[rep],
            stats_.objval[rep], stats_.nullspacedimension[rep], time_string)
    end)

    -- Define the QP nullspace limit logging function
    settings.nullspace_limit_log:subscribe(function(nullspace_limit)
        logUser(options.log_options, HighsLogType.kError, "QP solver has exceeded nullspace limit of %d\n",
            nullspace_limit)
    end)

    -- Define the degeneracy failure logging function
    settings.degeneracy_fail_log:subscribe(function(degeneracy_fail_data)
        logUser(options.log_options, HighsLogType.kError,
            "QP solver has failed due to degeneracy: cannot find non-active constraint to leave basis." ..
            " max: log(d[%d]) = %lf\n", degeneracy_fail_data.first, degeneracy_fail_data.second)
    end)

    settings.time_limit = options.time_limit
    settings.lambda_zero_threshold = options.dual_feasibility_tolerance

    local strategy = options.simplex_primal_edge_weight_strategy
    if strategy == 0 then
        settings.pricing = H.PricingStrategy.DantzigWolfe
    elseif strategy == 1 then
        settings.pricing = H.PricingStrategy.Devex
    elseif strategy == 2 then
        settings.pricing = H.PricingStrategy.SteepestEdge
    else
        settings.pricing = H.PricingStrategy.Devex
    end

    local status, model_status = H.solveqp(instance, settings, stats, basis, solution, timer, callback)

    -- QP solver can fail, so should return something other than
    -- QpAsmStatus::kOk
    if status == QpAsmStatus.kError then return HighsStatus.kError, model_status end

    local return_status = status == QpAsmStatus.kWarning and HighsStatus.kWarning or HighsStatus.kOk

    -- Set the QP-specific values of info
    info.simplex_iteration_count = info.simplex_iteration_count + stats.phase1_iterations
    info.qp_iteration_count = info.qp_iteration_count + stats.num_iterations
    -- Basis validity is set locally to solvers; solution status is set
    -- in getKktErrors
    info.basis_validity = basis.valid and H.kBasisValidityValid or H.kBasisValidityInvalid
    return return_status, model_status
end
