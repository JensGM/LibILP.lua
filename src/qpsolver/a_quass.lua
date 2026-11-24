-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/a_quass.cpp and a_quass.hpp, HiGHS 1.16.0. MIT licence.
--
--   qp_asm_status, highs_model_status =
--       H.solveqp(instance, settings, stats, highs_basis, highs_solution, qp_timer, callback)
--
-- HighsModelStatus& highs_model_status is only written, so it is returned
-- after the QpAsmStatus. highs_basis and highs_solution are read (for a hot
-- start) and filled in place, keeping their identity. qp_timer is the
-- HighsTimer of the run, or nil (see qpsolver/quass.lua).
local H = LibILP.highs

local vecResize, vecAssign = H.vecResize, H.vecAssign

-- QpAsmStatus quass2highs(instance, settings, stats, qp_model_status, qp_solution,
--                         HighsModelStatus& highs_model_status, highs_basis, highs_solution):
-- returns the QpAsmStatus and highs_model_status
local function quass2highs(instance, settings, stats, qp_model_status, qp_solution, highs_basis, highs_solution)
    local QpModelStatus, QpAsmStatus, HighsModelStatus = H.QpModelStatus, H.QpAsmStatus, H.HighsModelStatus
    local highs_model_status
    settings.qp_model_status_log:fire(qp_model_status)
    local qp_asm_return_status = QpAsmStatus.kError
    if qp_model_status == QpModelStatus.kOptimal then
        highs_model_status = HighsModelStatus.kOptimal
        qp_asm_return_status = QpAsmStatus.kOk
    elseif qp_model_status == QpModelStatus.kUnbounded then
        highs_model_status = HighsModelStatus.kUnbounded
        qp_asm_return_status = QpAsmStatus.kOk
    elseif qp_model_status == QpModelStatus.kInfeasible then
        highs_model_status = HighsModelStatus.kInfeasible
        qp_asm_return_status = QpAsmStatus.kOk
    elseif qp_model_status == QpModelStatus.kIterationLimit then
        highs_model_status = HighsModelStatus.kIterationLimit
        qp_asm_return_status = QpAsmStatus.kWarning
    elseif qp_model_status == QpModelStatus.kTimeLimit then
        highs_model_status = HighsModelStatus.kTimeLimit
        qp_asm_return_status = QpAsmStatus.kWarning
    elseif qp_model_status == QpModelStatus.kInterrupt then
        highs_model_status = HighsModelStatus.kInterrupt
        qp_asm_return_status = QpAsmStatus.kWarning
    elseif qp_model_status == QpModelStatus.kUndetermined then
        highs_model_status = HighsModelStatus.kSolveError
        qp_asm_return_status = QpAsmStatus.kError
        return QpAsmStatus.kError, highs_model_status
    elseif qp_model_status == QpModelStatus.kLargeNullspace then
        highs_model_status = HighsModelStatus.kSolveError
        return QpAsmStatus.kError, highs_model_status
    elseif qp_model_status == QpModelStatus.kNonConvex then
        highs_model_status = HighsModelStatus.kSolveError
        return QpAsmStatus.kError, highs_model_status
    elseif qp_model_status == QpModelStatus.kError then
        highs_model_status = HighsModelStatus.kSolveError
        return QpAsmStatus.kError, highs_model_status
    elseif qp_model_status == QpModelStatus.kNotset then
        highs_model_status = HighsModelStatus.kNotset
        return QpAsmStatus.kError, highs_model_status
    else
        highs_model_status = HighsModelStatus.kNotset
        return QpAsmStatus.kError, highs_model_status
    end

    -- extract variable values
    local col_value, col_dual = highs_solution.col_value, highs_solution.col_dual
    vecResize(col_value, instance.num_var)
    vecResize(col_dual, instance.num_var)
    for iCol = 0, instance.num_var - 1 do
        col_value[iCol] = qp_solution.primal.value[iCol]
        col_dual[iCol] = instance.sense * qp_solution.dualvar.value[iCol]
    end
    -- extract constraint activity
    local row_value, row_dual = highs_solution.row_value, highs_solution.row_dual
    vecResize(row_value, instance.num_con)
    vecResize(row_dual, instance.num_con)
    -- Negate the vector and Hessian
    for iRow = 0, instance.num_con - 1 do
        row_value[iRow] = qp_solution.rowactivity.value[iRow]
        row_dual[iRow] = instance.sense * qp_solution.dualcon.value[iRow]
    end
    highs_solution.value_valid = true
    highs_solution.dual_valid = true

    -- extract basis status
    local BasisStatus, HighsBasisStatus = H.BasisStatus, H.HighsBasisStatus
    local col_status, row_status = highs_basis.col_status, highs_basis.row_status
    vecResize(col_status, instance.num_var)
    vecResize(row_status, instance.num_con)

    -- (debug_report, which is false, prints the statuses)
    for i = 0, instance.num_var - 1 do
        local status = qp_solution.status_var[i]
        if status == BasisStatus.kActiveAtLower then
            col_status[i] = HighsBasisStatus.kLower
        elseif status == BasisStatus.kActiveAtUpper then
            col_status[i] = HighsBasisStatus.kUpper
        elseif status == BasisStatus.kInactiveInBasis then
            col_status[i] = HighsBasisStatus.kNonbasic
        else
            col_status[i] = HighsBasisStatus.kBasic
        end
    end

    for i = 0, instance.num_con - 1 do
        local status = qp_solution.status_con[i]
        if status == BasisStatus.kActiveAtLower then
            row_status[i] = HighsBasisStatus.kLower
        elseif status == BasisStatus.kActiveAtUpper then
            row_status[i] = HighsBasisStatus.kUpper
        elseif status == BasisStatus.kInactiveInBasis then
            row_status[i] = HighsBasisStatus.kNonbasic
        else
            row_status[i] = HighsBasisStatus.kBasic
        end
    end
    highs_basis.valid = true
    highs_basis.alien = false
    highs_basis.useful = true
    return qp_asm_return_status, highs_model_status
end

function H.solveqp(instance, settings, stats, highs_basis, highs_solution, qp_timer, callback)
    local QpModelStatus, QpAsmStatus, BasisStatus = H.QpModelStatus, H.QpAsmStatus, H.BasisStatus
    local qp_model_status = QpModelStatus.kUndetermined

    local qp_solution = H.QpSolution.new(instance)

    -- presolve

    -- scale instance, store scaling factors

    -- perturb instance, store perturbance information

    -- Regularize any explicit Hessian
    local mat = instance.Q.mat
    if mat.num_col > 0 then
        for i = 0, instance.num_var - 1 do
            for index = mat.start[i], mat.start[i + 1] - 1 do
                if mat.index[index] == i then
                    mat.value[index] = mat.value[index] + settings.hessian_regularization_value
                end
            end
        end
    end
    if mat:isOracle() then
        -- Save the regularization value to apply in oracle operations
        mat.oracle_.shift_ = settings.hessian_regularization_value
    end

    -- compute initial feasible point
    local startinfo = H.QpHotstartInformation.new(instance.num_var, instance.num_con)

    if instance.num_con == 0 and (instance.num_var <= 5000 or mat:isDiagonal()) then
        -- For a pure bounded QP compute a starting point from the
        -- unconstrained QP solution. If Q is diagonal, do this directly,
        -- otherwise compute a Cholesky decomposition (hence dimension
        -- restriction).
        qp_model_status = H.computeStartingPointBounded(instance, settings, stats, qp_model_status, startinfo,
            qp_timer)
        if qp_model_status == QpModelStatus.kOptimal or qp_model_status == QpModelStatus.kUnbounded or
            qp_model_status == QpModelStatus.kNonConvex then
            if qp_model_status == QpModelStatus.kOptimal then
                -- Optimality occurs only if the unconstrained solution is
                -- feasible, so copy in the primal solution, zero the column
                -- duals and set the column status to inactive
                qp_solution.primal:assign(startinfo.primal)
                vecAssign(qp_solution.dualvar.value, instance.num_var, 0)
                vecAssign(qp_solution.status_var, instance.num_var, BasisStatus.kInactive)
            end
            return quass2highs(instance, settings, stats, qp_model_status, qp_solution, highs_basis, highs_solution)
        end
    else
        qp_model_status = H.computeStartingPointHighs(instance, settings, stats, qp_model_status, startinfo, nil,
            highs_basis, highs_solution, qp_timer)
        if qp_model_status ~= QpModelStatus.kNotset then
            return quass2highs(instance, settings, stats, qp_model_status, qp_solution, highs_basis, highs_solution)
        end
    end
    if callback.user_callback then
        if callback.active[H.kCallbackQpFirstFeasiblePoint] then
            callback:clearHighsCallbackOutput()
            -- callback.data_out.qp_solution = startinfo.primal.value (a copy)
            local qp_solution_out = callback.data_out.qp_solution or H.vec()
            local value = startinfo.primal.value
            for i = 0, value.n - 1 do qp_solution_out[i] = value[i] end
            qp_solution_out.n = value.n
            callback.data_out.qp_solution = qp_solution_out
            local interrupt = callback:callbackAction(H.kCallbackQpFirstFeasiblePoint, "QP: first feasible solution")
        end
        if callback.active[H.kCallbackQpInterrupt] then
            callback:clearHighsCallbackOutput()
            callback.data_out.qpasm_iteration_count = 0
            callback.data_out.objective_function_value = instance:objval(startinfo.primal)
            if callback:callbackAction(H.kCallbackQpInterrupt, "QP: interrupt") then
                return QpAsmStatus.kOk, H.HighsModelStatus.kInterrupt
            end
        end
    end
    -- solve
    local _
    _, qp_model_status = H.solveqpActual(instance, settings, startinfo, stats, qp_solution, qp_timer, callback)

    -- undo perturbation and resolve

    -- undo scaling and resolve

    -- postsolve

    -- Transform QP status and qp_solution to HiGHS highs_basis and highs_solution
    return quass2highs(instance, settings, stats, qp_model_status, qp_solution, highs_basis, highs_solution)
end
