-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/a_asm.cpp and a_asm.hpp, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--   num_var_infeasibilities, max_var_infeasibility, sum_var_infeasibilities, num_con_infeasibilities,
--   max_con_infeasibility, sum_con_infeasibilities, max_con_residual, sum_con_residuals =
--       H.assessQpPrimalFeasibility(instance, primal_feasibility_tolerance, var_value, con_value)
--   qp_asm_status, status = H.solveqpActual(instance, settings, startinfo, stats, solution, qp_timer, callback)
--       (QpModelStatus& status is returned; solution, a QpSolution, is filled in place)
--   qp_timer is the HighsTimer of the run, or nil (see qpsolver/quass.lua)
local H = LibILP.highs

local vecNew, vecCopy = H.vecNew, H.vecCopy
local abs = math.abs
local stdmax = H.stdmax

H.QpAsmStatus = {
    kOk = 0,
    kWarning = 1,
    kError = 2,
    --  NEGATIVEEIGENVALUEINREDUCEDHESSIAN,
    --  BASISRANKDEFICIENT
}

local QpSolution = {}
QpSolution.__index = QpSolution
H.QpSolution = QpSolution

function QpSolution.new(instance)
    local QpVector, BasisStatus = H.QpVector, H.BasisStatus
    return setmetatable({
        primal = QpVector.new(instance.num_var),
        rowactivity = QpVector.new(instance.num_con),
        dualvar = QpVector.new(instance.num_var),
        dualcon = QpVector.new(instance.num_con),

        status_var = vecNew(instance.num_var, BasisStatus.kInactive),
        status_con = vecNew(instance.num_con, BasisStatus.kInactive),
    }, QpSolution)
end

local QpHotstartInformation = {}
QpHotstartInformation.__index = QpHotstartInformation
H.QpHotstartInformation = QpHotstartInformation

function QpHotstartInformation.new(num_var, num_row)
    local QpVector = H.QpVector
    return setmetatable({
        active = H.vec(),
        inactive = H.vec(),
        status = H.vec(),
        primal = QpVector.new(num_var),
        rowact = QpVector.new(num_row),
    }, QpHotstartInformation)
end

-- the purpose of this is the pure algorithmic solution of a QP instance with
-- given hotstart information. scenarios: 1) start from a given phase1 solution
-- 2) start from a user-given hotstart solution
-- 3) start from a qp solution that was attained from a scaled instance and
-- cleanup 4) start from a qp solution that was attained from a perturbed
-- instance and cleanup 5) start from a qp solution and cleanup after
-- recomputing basis and reduced hessian factorization

function H.solveqpActual(instance, settings, startinfo, stats, solution, qp_timer, callback)
    local rt = H.Runtime.new(instance, stats)
    rt.settings = settings:copy()
    local quass = H.Quass.new(rt)

    local basis = H.Basis.new(rt, startinfo.active, startinfo.status, startinfo.inactive)

    quass:solve(startinfo.primal, startinfo.rowact, basis, qp_timer, callback)

    local status = rt.status

    solution.status_var = vecCopy(rt.status_var)
    solution.status_con = vecCopy(rt.status_con)
    solution.primal:assign(rt.primal)
    solution.dualvar:assign(rt.dualvar)
    solution.rowactivity:assign(rt.rowactivity)
    solution.dualcon:assign(rt.dualcon)

    return H.QpAsmStatus.kOk, status
end

function H.qpBasisStatusToString(qp_basis_status)
    local BasisStatus = H.BasisStatus
    if qp_basis_status == BasisStatus.kInactive then
        return "Inactive"
    elseif qp_basis_status == BasisStatus.kActiveAtLower then
        return "Active at lower bound"
    elseif qp_basis_status == BasisStatus.kActiveAtUpper then
        return "Active at upper bound"
    elseif qp_basis_status == BasisStatus.kInactiveInBasis then
        return "Inactive in basis"
    end
    return "Unidentified QP basis status"
end

function H.qpModelStatusToString(qp_model_status)
    local QpModelStatus = H.QpModelStatus
    if qp_model_status == QpModelStatus.kNotset then
        return "Not set"
    elseif qp_model_status == QpModelStatus.kUndetermined then
        return "Undetermined"
    elseif qp_model_status == QpModelStatus.kOptimal then
        return "Optimal"
    elseif qp_model_status == QpModelStatus.kUnbounded then
        return "Unbounded"
    elseif qp_model_status == QpModelStatus.kInfeasible then
        return "Infeasible"
    elseif qp_model_status == QpModelStatus.kIterationLimit then
        return "Iteration limit"
    elseif qp_model_status == QpModelStatus.kTimeLimit then
        return "Time ;limit"
    elseif qp_model_status == QpModelStatus.kLargeNullspace then
        return "Large nullspace"
    elseif qp_model_status == QpModelStatus.kNonConvex then
        return "Non-convex"
    elseif qp_model_status == QpModelStatus.kError then
        return "Error"
    end
    return "Unidentified QP model status"
end

function H.assessQpPrimalFeasibility(instance, primal_feasibility_tolerance, var_value, con_value)
    local HighsCDouble = H.HighsCDouble
    local num_var_infeasibilities = 0
    local max_var_infeasibility = 0
    local sum_var_infeasibilities = 0
    local num_con_infeasibilities = 0
    local max_con_infeasibility = 0
    local sum_con_infeasibilities = 0
    local max_con_residual = 0
    local sum_con_residuals = 0
    -- Valid solution, but is it feasible?
    local con_value_quad = {}
    for iCon = 0, instance.num_con - 1 do con_value_quad[iCon] = HighsCDouble.new(0.0) end
    local mat = instance.A.mat
    for iVar = 0, instance.num_var - 1 do
        local lower = instance.var_lo[iVar]
        local upper = instance.var_up[iVar]
        local primal = var_value[iVar]
        local var_infeasibility = 0
        if primal < lower - primal_feasibility_tolerance then
            var_infeasibility = lower - primal
        elseif primal > upper + primal_feasibility_tolerance then
            var_infeasibility = primal - upper
        end
        if var_infeasibility > 0 then
            if var_infeasibility > primal_feasibility_tolerance then
                num_var_infeasibilities = num_var_infeasibilities + 1
            end
            max_var_infeasibility = stdmax(var_infeasibility, max_var_infeasibility)
            sum_var_infeasibilities = sum_var_infeasibilities + var_infeasibility
        end
        for iEl = mat.start[iVar], mat.start[iVar + 1] - 1 do
            con_value_quad[mat.index[iEl]]:add(primal * mat.value[iEl])
        end
    end
    for iCon = 0, instance.num_con - 1 do
        local lower = instance.con_lo[iCon]
        local upper = instance.con_up[iCon]
        local primal = con_value[iCon]
        local con_infeasibility = 0
        if primal < lower - primal_feasibility_tolerance then
            con_infeasibility = lower - primal
        elseif primal > upper + primal_feasibility_tolerance then
            con_infeasibility = primal - upper
        end
        if con_infeasibility > 0 then
            if con_infeasibility > primal_feasibility_tolerance then
                num_con_infeasibilities = num_con_infeasibilities + 1
            end
            max_con_infeasibility = stdmax(con_infeasibility, max_con_infeasibility)
            sum_con_infeasibilities = sum_con_infeasibilities + con_infeasibility
        end
        local con_residual = abs(primal - con_value_quad[iCon]:double())
        max_con_residual = stdmax(con_residual, max_con_residual)
        sum_con_residuals = sum_con_residuals + con_residual
    end
    return num_var_infeasibilities, max_var_infeasibility, sum_var_infeasibilities, num_con_infeasibilities,
        max_con_infeasibility, sum_con_infeasibilities, max_con_residual, sum_con_residuals
end
