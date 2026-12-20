-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_solver.c and cupdlp_solver.h, HiGHS 1.16.0. MIT licence.
--
-- The solver of cuPDLP-C: residuals, infeasibility detection, termination,
-- the main loop, and the conversion of the solution to and from HiGHS's.
--
-- Calling conventions of this file (scalars that C returns through a
-- pointer are returned, in parameter order; arrays are filled in place):
--   dPrimalFeasibility, dPrimalObj = PDHG_Compute_Primal_Feasibility(work, primalResidual, ax, x)
--   dDualFeasibility, dDualObj = PDHG_Compute_Dual_Feasibility(work, dualResidual, aty, x, y, dSlackPos, dSlackNeg)
--       (the original's dComplementarity pointer is never written, and is dropped)
--   dPrimalInfeasObj, dPrimalInfeasRes = PDHG_Compute_Primal_Infeasibility(work, y, dSlackPos, dSlackNeg, aty, dualObj)
--   dDualInfeasObj, dDualInfeasRes = PDHG_Compute_Dual_Infeasibility(work, x, ax, primalObj)
--   retcode = PDHG_Solve(has_variables, pdhg)       (const cupdlp_int* has_variables is the value)
--   retcode, value_valid, dual_valid = PDHG_PreSolve(pdhg, nCols_origin, constraint_new_idx,
--       constraint_type, col_value, col_dual, row_value, row_dual, value_valid, dual_valid)
--   retcode, value_valid, dual_valid = PDHG_PostSolve(...)     (the same parameters)
--   retcode, value_valid, dual_valid, model_status, num_iter = LP_SolvePDHG(pdhg, ifChangeIntParam,
--       intParam, ifChangeFloatParam, floatParam, fp, nCols_origin, col_value, col_dual, row_value,
--       row_dual, value_valid, dual_valid, ifSaveSol, fp_sol, constraint_new_idx, constraint_type,
--       model_status, num_iter)
--   value_valid and dual_valid are numbers (cupdlp_int), 0 or 1.
--
-- The printing of the original (iteration log, summary, timings) is dropped:
-- PDHG_Print_Header, PDHG_Print_Iter and PDHG_Print_Iter_Average do nothing.
--
-- Cooperation: PDHG_Compute_SolvingTime, where cuPDLP-C reads its clock to
-- check the time limit, calls H.tick(); a cancelled solve sets the time limit
-- to -1, so the solve stops at the next check as if the time limit had been
-- reached.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local math_abs, math_sqrt = math.abs, math.sqrt
local INFINITY = math.huge

local function ifScaled(scaling) return (scaling.ifScaled or 0) ~= 0 end

function C.PDHG_Compute_Primal_Feasibility(work, primalResidual, ax, x)
    local problem = work.problem
    local lp = problem.data
    local scaling = work.scaling

    -- primal variable violation

    -- todo, add this
    --    *dPrimalObj = Dotprod_Neumaier(problem->cost, x, lp->nCols);
    local _, dPrimalObj = C.cupdlp_dot(work, lp.nCols, x, problem.cost)
    dPrimalObj = dPrimalObj * problem.sense_origin + problem.offset

    C.CUPDLP_COPY_VEC(primalResidual, ax, lp.nRows)

    local alpha = -1.0
    C.cupdlp_axpy(work, lp.nRows, alpha, problem.rhs, primalResidual)

    C.cupdlp_projNeg(primalResidual, lp.nRows - problem.nEqs, problem.nEqs)

    if ifScaled(scaling) then
        C.cupdlp_edot(primalResidual, work.rowScale, lp.nRows)
    end

    local _, dPrimalFeasibility = C.cupdlp_twoNorm(work, lp.nRows, primalResidual)
    return dPrimalFeasibility, dPrimalObj
end

function C.PDHG_Compute_Dual_Feasibility(work, dualResidual, aty, x, y, dSlackPos, dSlackNeg)
    local problem = work.problem
    local lp = problem.data
    local resobj = work.resobj
    local scaling = work.scaling
    -- todo, compute Neumaier
    local _, dDualObj = C.cupdlp_dot(work, lp.nRows, y, problem.rhs)

    -- @note:
    -- original dual residual in pdlp:
    -- they compute:
    --    violation   +  reduced cost
    --  |max(-y, 0)|  + |(I-\Pi)(c-Α'\nu)|
    -- compute c - A'y

    C.CUPDLP_COPY_VEC(dualResidual, aty, lp.nCols)
    local alpha = -1.0
    C.cupdlp_scaleVector(work, alpha, dualResidual, lp.nCols)

    alpha = 1.0
    C.cupdlp_axpy(work, lp.nCols, alpha, problem.cost, dualResidual)

    C.CUPDLP_COPY_VEC(dSlackPos, dualResidual, lp.nCols)

    C.cupdlp_projPos(dSlackPos, lp.nCols)

    C.cupdlp_edot(dSlackPos, problem.hasLower, lp.nCols)

    local _, temp = C.cupdlp_dot(work, lp.nCols, dSlackPos, resobj.dLowerFiltered)
    dDualObj = dDualObj + temp

    C.CUPDLP_COPY_VEC(dSlackNeg, dualResidual, lp.nCols)

    C.cupdlp_projNeg(dSlackNeg, lp.nCols)

    C.cupdlp_scaleVector(work, -1.0, dSlackNeg, lp.nCols)

    C.cupdlp_edot(dSlackNeg, problem.hasUpper, lp.nCols)

    _, temp = C.cupdlp_dot(work, lp.nCols, dSlackNeg, resobj.dUpperFiltered)
    dDualObj = dDualObj - temp

    dDualObj = dDualObj * problem.sense_origin + problem.offset

    alpha = -1.0
    C.cupdlp_axpy(work, lp.nCols, alpha, dSlackPos, dualResidual)
    alpha = 1.0
    C.cupdlp_axpy(work, lp.nCols, alpha, dSlackNeg, dualResidual)

    if ifScaled(scaling) then
        C.cupdlp_edot(dualResidual, work.colScale, lp.nCols)
    end

    local _, dDualFeasibility = C.cupdlp_twoNorm(work, lp.nCols, dualResidual)
    return dDualFeasibility, dDualObj
end

function C.PDHG_Compute_Primal_Infeasibility(work, y, dSlackPos, dSlackNeg, aty, dualObj)
    local problem = work.problem
    local resobj = work.resobj
    local scaling = work.scaling

    local alpha

    local yNrmSq = 1.0
    local slackPosNrmSq = 1.0
    local slackNegSq = 1.0
    local dScale = 1.0

    -- y, ldb ray
    C.CUPDLP_COPY_VEC(resobj.dualInfeasRay, y, problem.data.nRows)
    C.CUPDLP_COPY_VEC(resobj.dualInfeasLbRay, dSlackPos, problem.data.nCols)
    C.CUPDLP_COPY_VEC(resobj.dualInfeasUbRay, dSlackNeg, problem.data.nCols)
    yNrmSq = C.cupdlp_twoNormSquared(work, problem.data.nRows, resobj.dualInfeasRay)
    slackPosNrmSq = C.cupdlp_twoNormSquared(work, problem.data.nCols, resobj.dualInfeasLbRay)
    slackNegSq = C.cupdlp_twoNormSquared(work, problem.data.nCols, resobj.dualInfeasUbRay)
    dScale = math_sqrt(yNrmSq + slackPosNrmSq + slackNegSq)
    -- dScale /= sqrt(problem->data->nRows + 2 * problem->data->nCols);
    if dScale < 1e-8 then dScale = 1.0 end
    C.cupdlp_scaleVector(work, 1 / dScale, resobj.dualInfeasRay, problem.data.nRows)
    C.cupdlp_scaleVector(work, 1 / dScale, resobj.dualInfeasLbRay, problem.data.nCols)
    C.cupdlp_scaleVector(work, 1 / dScale, resobj.dualInfeasUbRay, problem.data.nCols)

    -- dual obj
    local dPrimalInfeasObj = (dualObj - problem.offset) / problem.sense_origin / dScale

    -- dual constraints [ATy1 + GTy2 + lambda]
    C.CUPDLP_COPY_VEC(resobj.dualInfeasConstr, aty, problem.data.nCols)
    C.cupdlp_scaleVector(work, 1.0 / dScale, resobj.dualInfeasConstr, problem.data.nCols)
    alpha = 1.0
    C.cupdlp_axpy(work, problem.data.nCols, alpha, resobj.dualInfeasLbRay, resobj.dualInfeasConstr)
    alpha = -1.0
    C.cupdlp_axpy(work, problem.data.nCols, alpha, resobj.dualInfeasUbRay, resobj.dualInfeasConstr)
    if ifScaled(scaling) then
        C.cupdlp_edot(resobj.dualInfeasConstr, work.colScale, problem.data.nCols)
    end
    local _, dPrimalInfeasRes = C.cupdlp_twoNorm(work, problem.data.nCols, resobj.dualInfeasConstr)

    -- dual bound
    -- always satisfied, no need to check
    return dPrimalInfeasObj, dPrimalInfeasRes
end

function C.PDHG_Compute_Dual_Infeasibility(work, x, ax, primalObj)
    local problem = work.problem
    local resobj = work.resobj
    local scaling = work.scaling
    local pScale = 1.0
    local pConstrResSq = 0.0
    local pBoundLbResSq = 0.0
    local pBoundUbResSq = 0.0

    -- x ray
    C.CUPDLP_COPY_VEC(resobj.primalInfeasRay, x, problem.data.nCols)
    local _
    _, pScale = C.cupdlp_twoNorm(work, problem.data.nCols, resobj.primalInfeasRay)
    -- pScale /= sqrt(problem->data->nCols);
    if pScale < 1e-8 then pScale = 1.0 end
    C.cupdlp_scaleVector(work, 1.0 / pScale, resobj.primalInfeasRay, problem.data.nCols)

    -- primal obj
    local dDualInfeasObj = (primalObj - problem.offset) / problem.sense_origin / pScale

    -- primal constraints [Ax, min(Gx, 0)]
    C.CUPDLP_COPY_VEC(resobj.primalInfeasConstr, ax, problem.data.nRows)
    C.cupdlp_scaleVector(work, 1.0 / pScale, resobj.primalInfeasConstr, problem.data.nRows)
    C.cupdlp_projNeg(resobj.primalInfeasConstr, problem.data.nRows - problem.nEqs, problem.nEqs)
    if ifScaled(scaling) then
        C.cupdlp_edot(resobj.primalInfeasConstr, work.rowScale, problem.data.nRows)
    end
    pConstrResSq = C.cupdlp_twoNormSquared(work, problem.data.nRows, resobj.primalInfeasConstr)

    -- primal bound
    -- lb
    C.CUPDLP_COPY_VEC(resobj.primalInfeasBound, resobj.primalInfeasRay, problem.data.nCols)
    C.cupdlp_projNeg(resobj.primalInfeasBound, problem.data.nCols)
    C.cupdlp_edot(resobj.primalInfeasBound, problem.hasLower, problem.data.nCols)
    if ifScaled(scaling) then
        C.cupdlp_ediv(resobj.primalInfeasBound, work.colScale, problem.data.nCols)
    end
    pBoundLbResSq = C.cupdlp_twoNormSquared(work, problem.data.nCols, resobj.primalInfeasBound)
    -- ub
    C.CUPDLP_COPY_VEC(resobj.primalInfeasBound, resobj.primalInfeasRay, problem.data.nCols)
    C.cupdlp_projPos(resobj.primalInfeasBound, problem.data.nCols)
    C.cupdlp_edot(resobj.primalInfeasBound, problem.hasUpper, problem.data.nCols)
    if ifScaled(scaling) then
        C.cupdlp_ediv(resobj.primalInfeasBound, work.colScale, problem.data.nCols)
    end
    pBoundUbResSq = C.cupdlp_twoNormSquared(work, problem.data.nCols, resobj.primalInfeasBound)

    -- sum up
    local dDualInfeasRes = math_sqrt(pConstrResSq + pBoundLbResSq + pBoundUbResSq)
    return dDualInfeasObj, dDualInfeasRes
end

-- must be called after PDHG_Compute_Residuals(CUPDLPwork *work)
-- because it needs resobj->dSlackPos and resobj->dSlackNeg
function C.PDHG_Compute_Infeas_Residuals(work)
    local iterates = work.iterates
    local resobj = work.resobj

    local iter = work.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]

    -- current solution
    resobj.dPrimalInfeasObj, resobj.dPrimalInfeasRes = C.PDHG_Compute_Primal_Infeasibility(work, y.data,
        resobj.dSlackPos, resobj.dSlackNeg, aty.data, resobj.dDualObj)
    resobj.dDualInfeasObj, resobj.dDualInfeasRes = C.PDHG_Compute_Dual_Infeasibility(work, x.data, ax.data,
        resobj.dPrimalObj)

    -- average solution
    resobj.dPrimalInfeasObjAverage, resobj.dPrimalInfeasResAverage = C.PDHG_Compute_Primal_Infeasibility(work,
        iterates.yAverage.data, resobj.dSlackPosAverage, resobj.dSlackNegAverage, iterates.atyAverage.data,
        resobj.dDualObjAverage)
    resobj.dDualInfeasObjAverage, resobj.dDualInfeasResAverage = C.PDHG_Compute_Dual_Infeasibility(work,
        iterates.xAverage.data, iterates.axAverage.data, resobj.dPrimalObjAverage)
end

function C.PDHG_Compute_Residuals(work)
    local resobj = work.resobj
    local iterates = work.iterates

    local iter = work.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]

    resobj.dPrimalFeas, resobj.dPrimalObj = C.PDHG_Compute_Primal_Feasibility(work, resobj.primalResidual,
        ax.data, x.data)
    resobj.dDualFeas, resobj.dDualObj = C.PDHG_Compute_Dual_Feasibility(work, resobj.dualResidual, aty.data,
        x.data, y.data, resobj.dSlackPos, resobj.dSlackNeg)

    resobj.dPrimalFeasAverage, resobj.dPrimalObjAverage = C.PDHG_Compute_Primal_Feasibility(work,
        resobj.primalResidualAverage, iterates.axAverage.data, iterates.xAverage.data)
    resobj.dDualFeasAverage, resobj.dDualObjAverage = C.PDHG_Compute_Dual_Feasibility(work,
        resobj.dualResidualAverage, iterates.atyAverage.data, iterates.xAverage.data, iterates.yAverage.data,
        resobj.dSlackPosAverage, resobj.dSlackNegAverage)

    resobj.dDualityGap = resobj.dPrimalObj - resobj.dDualObj
    resobj.dRelObjGap = math_abs(resobj.dPrimalObj - resobj.dDualObj) /
        (1.0 + math_abs(resobj.dPrimalObj) + math_abs(resobj.dDualObj))

    resobj.dDualityGapAverage = resobj.dPrimalObjAverage - resobj.dDualObjAverage
    resobj.dRelObjGapAverage = math_abs(resobj.dPrimalObjAverage - resobj.dDualObjAverage) /
        (1.0 + math_abs(resobj.dPrimalObjAverage) + math_abs(resobj.dDualObjAverage))
end

function C.PDHG_Init_Variables(has_variables, work)
    local problem = work.problem
    local lp = problem.data
    local stepsize = work.stepsize
    local iterates = work.iterates

    local iter = work.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]

    if has_variables == 0 then C.CUPDLP_ZERO_VEC(x.data, lp.nCols) end

    -- XXX: PDLP Does not project x0,  so we uncomment for 1-1 comparison

    C.PDHG_Project_Bounds(work, x.data)
    local _, x_norm = C.cupdlp_twoNorm(work, lp.nCols, x.data)

    if has_variables == 0 then C.CUPDLP_ZERO_VEC(y.data, lp.nRows) end

    C.Ax(work, ax, x)
    C.ATy(work, aty, y)

    C.CUPDLP_ZERO_VEC(iterates.xSum, lp.nCols)
    C.CUPDLP_ZERO_VEC(iterates.ySum, lp.nRows)
    C.CUPDLP_ZERO_VEC(iterates.xAverage.data, lp.nCols)
    C.CUPDLP_ZERO_VEC(iterates.yAverage.data, lp.nRows)

    C.PDHG_Project_Bounds(work, iterates.xSum)
    C.PDHG_Project_Bounds(work, iterates.xAverage.data)

    stepsize.dSumPrimalStep = 0.0
    stepsize.dSumDualStep = 0.0

    C.CUPDLP_ZERO_VEC(iterates.xLastRestart, lp.nCols)
    C.CUPDLP_ZERO_VEC(iterates.yLastRestart, lp.nRows)
end

-- TODO: this function seems considering
--       l1 <= Ax <= u1
--       l2 <=  x <= u2
--       needs rewritten for current formulation
-- (Not called by HiGHS. The counts are only logged, and the asserts are
-- dropped.)
function C.PDHG_Check_Data(work)
    local problem = work.problem
    local lp = problem.data
    local nFreeCol, nFixedCol, nUpperCol, nLowerCol, nRangedCol = 0, 0, 0, 0, 0
    for iSeq = 0, lp.nCols - 1 do
        local hasLower = problem.lower[iSeq] > -INFINITY
        local hasUpper = problem.upper[iSeq] < INFINITY
        if not hasLower and not hasUpper then nFreeCol = nFreeCol + 1 end
        if hasLower and hasUpper then
            if problem.lower[iSeq] == problem.upper[iSeq] then
                nFixedCol = nFixedCol + 1
            else
                nRangedCol = nRangedCol + 1
            end
        end
        if hasLower and not hasUpper then nLowerCol = nLowerCol + 1 end
        if hasUpper and not hasLower then nUpperCol = nUpperCol + 1 end
    end
    -- (the loop over rows in the original runs from nCols to nCols: it does nothing)
end

function C.PDHG_Check_Primal_Infeasibility(pdhg, dPrimalInfeasObj, dPrimalInfeasRes)
    local resobj = pdhg.resobj

    local primalCode = C.FEASIBLE

    if dPrimalInfeasObj > 0.0 then
        if dPrimalInfeasRes < resobj.dFeasTol * dPrimalInfeasObj then primalCode = C.INFEASIBLE end
    end

    return primalCode
end

function C.PDHG_Check_Dual_Infeasibility(pdhg, dDualInfeasObj, dDualInfeasRes)
    local resobj = pdhg.resobj

    local dualCode = C.FEASIBLE

    if dDualInfeasObj < 0.0 then
        if dDualInfeasRes < -resobj.dFeasTol * dDualInfeasObj then dualCode = C.INFEASIBLE end
    end

    return dualCode
end

function C.PDHG_Check_Infeasibility(pdhg, bool_print)
    local resobj = pdhg.resobj
    local t_code = C.FEASIBLE

    -- current solution

    -- primal infeasibility
    if C.PDHG_Check_Primal_Infeasibility(pdhg, resobj.dPrimalInfeasObj, resobj.dPrimalInfeasRes) == C.INFEASIBLE then
        resobj.primalCode = C.INFEASIBLE
        resobj.termInfeasIterate = C.LAST_ITERATE
        t_code = C.INFEASIBLE_OR_UNBOUNDED
    end

    -- dual infeasibility
    if C.PDHG_Check_Dual_Infeasibility(pdhg, resobj.dDualInfeasObj, resobj.dDualInfeasRes) == C.INFEASIBLE then
        resobj.dualCode = C.INFEASIBLE
        resobj.termInfeasIterate = C.LAST_ITERATE
        t_code = C.INFEASIBLE_OR_UNBOUNDED
    end

    -- average solution
    -- primal infeasibility
    if C.PDHG_Check_Primal_Infeasibility(pdhg, resobj.dPrimalInfeasObjAverage, resobj.dPrimalInfeasResAverage) ==
        C.INFEASIBLE then
        resobj.primalCode = C.INFEASIBLE
        resobj.termInfeasIterate = C.AVERAGE_ITERATE
        t_code = C.INFEASIBLE_OR_UNBOUNDED
    end

    -- dual infeasibility
    if C.PDHG_Check_Dual_Infeasibility(pdhg, resobj.dDualInfeasObjAverage, resobj.dDualInfeasResAverage) ==
        C.INFEASIBLE then
        resobj.dualCode = C.INFEASIBLE
        resobj.termInfeasIterate = C.AVERAGE_ITERATE
        t_code = C.INFEASIBLE_OR_UNBOUNDED
    end

    return t_code
end

function C.PDHG_Check_Termination(pdhg, bool_print)
    local settings = pdhg.settings
    local resobj = pdhg.resobj
    local scaling = pdhg.scaling
    local bool_pass = (resobj.dPrimalFeas < settings.dPrimalTol * (1.0 + scaling.dNormRhs)) and
        (resobj.dDualFeas < settings.dDualTol * (1.0 + scaling.dNormCost))
    bool_pass = bool_pass and (resobj.dRelObjGap < settings.dGapTol)
    return bool_pass
end

function C.PDHG_Check_Termination_Average(pdhg, bool_print)
    local settings = pdhg.settings
    local resobj = pdhg.resobj
    local scaling = pdhg.scaling
    local bool_pass = (resobj.dPrimalFeasAverage < settings.dPrimalTol * (1.0 + scaling.dNormRhs)) and
        (resobj.dDualFeasAverage < settings.dDualTol * (1.0 + scaling.dNormCost)) and
        (resobj.dRelObjGapAverage < settings.dGapTol)
    return bool_pass
end

function C.PDHG_Print_Header(pdhg) end

function C.PDHG_Print_Iter(pdhg) end

function C.PDHG_Print_Iter_Average(pdhg) end

function C.PDHG_Compute_SolvingTime(pdhg)
    local timers = pdhg.timers
    -- The port's cooperation point (see the head of this file)
    if H.tick() then pdhg.settings.dTimeLim = -1 end
    timers.dSolvingTime = C.getTimeStamp() - timers.dSolvingBeg
end

function C.PDHG_Solve(has_variables, pdhg)
    local retcode = C.RETCODE_OK

    local problem = pdhg.problem
    local settings = pdhg.settings
    local resobj = pdhg.resobj
    local iterates = pdhg.iterates
    local timers = pdhg.timers

    timers.nIter = 0
    timers.dSolvingBeg = C.getTimeStamp()

    -- PDHG_Init_Data does nothing!
    C.PDHG_Init_Data(pdhg)

    if C.PDHG_Init_Step_Sizes(pdhg) ~= C.RETCODE_OK then return C.RETCODE_FAILED end -- CUPDLP_CALL

    C.PDHG_Init_Variables(has_variables, pdhg)

    -- Main loop!
    timers.nIter = 0
    while timers.nIter < settings.nIterLim do
        C.PDHG_Compute_SolvingTime(pdhg)

        local bool_checking = (timers.nIter < 10) or (timers.nIter == (settings.nIterLim - 1)) or
            (timers.dSolvingTime > settings.dTimeLim)
        bool_checking = bool_checking or (timers.nIter % C.CUPDLP_RELEASE_INTERVAL == 0)
        -- bool_print, full_print and the logging that they control are dropped
        if bool_checking then
            C.PDHG_Compute_Average_Iterate(pdhg)
            C.PDHG_Compute_Residuals(pdhg)
            C.PDHG_Compute_Infeas_Residuals(pdhg)

            if C.PDHG_Check_Termination(pdhg, 0) then
                resobj.termIterate = C.LAST_ITERATE
                resobj.termCode = C.OPTIMAL
                break
            end

            if C.PDHG_Check_Termination_Average(pdhg, 0) then
                local iter = pdhg.timers.nIter
                local x = iterates.x[iter % 2]
                local y = iterates.y[iter % 2]
                local ax = iterates.ax[iter % 2]
                local aty = iterates.aty[iter % 2]

                C.CUPDLP_COPY_VEC(x.data, iterates.xAverage.data, problem.nCols)
                C.CUPDLP_COPY_VEC(y.data, iterates.yAverage.data, problem.nRows)
                C.CUPDLP_COPY_VEC(ax.data, iterates.axAverage.data, problem.nRows)
                C.CUPDLP_COPY_VEC(aty.data, iterates.atyAverage.data, problem.nCols)
                C.CUPDLP_COPY_VEC(resobj.dSlackPos, resobj.dSlackPosAverage, problem.nCols)
                C.CUPDLP_COPY_VEC(resobj.dSlackNeg, resobj.dSlackNegAverage, problem.nCols)

                resobj.termIterate = C.AVERAGE_ITERATE
                resobj.termCode = C.OPTIMAL
                break
            end

            if C.PDHG_Check_Infeasibility(pdhg, 0) == C.INFEASIBLE_OR_UNBOUNDED then
                resobj.termCode = C.INFEASIBLE_OR_UNBOUNDED
                break
            end

            if timers.dSolvingTime > settings.dTimeLim then
                resobj.termCode = C.TIMELIMIT_OR_ITERLIMIT
                break
            end

            if timers.nIter >= (settings.nIterLim - 1) then
                resobj.termCode = C.TIMELIMIT_OR_ITERLIMIT
                break
            end

            C.PDHG_Restart_Iterate(pdhg)
        end

        if C.PDHG_Update_Iterate(pdhg) == C.RETCODE_FAILED then
            resobj.termCode = C.TIMELIMIT_OR_ITERLIMIT
            break
        end
        timers.nIter = timers.nIter + 1
    end

    -- The summary and the timings are printed here in the original.

    return retcode
end

function C.PDHG_PreSolve(pdhg, nCols_origin, constraint_new_idx, constraint_type, col_value, col_dual, row_value,
                         row_dual, value_valid, dual_valid)
    local retcode = C.RETCODE_OK
    if value_valid == 0 or dual_valid == 0 then
        -- Nothing to presolve
        return retcode, value_valid, dual_valid
    end

    local problem = pdhg.problem
    local iterates = pdhg.iterates
    local scaling = pdhg.scaling
    local sense = problem.sense_origin

    local x = iterates.x[0]
    local y = iterates.y[0]

    -- Have to build cuPDLP-C solution in CPU row and column buffers, so
    -- that only copy operations are required to put the cuPDLP-C
    -- solution into GPU buffers
    local col_buffer = C.cupdlp_init_zero_vec(problem.nCols)
    local row_buffer = C.cupdlp_init_zero_vec(problem.nRows)

    C.CUPDLP_ZERO_VEC(x.data, problem.nCols)
    C.CUPDLP_ZERO_VEC(y.data, problem.nRows)

    local iCol = 0
    while iCol < nCols_origin do
        col_buffer[iCol] = col_value[iCol]
        iCol = iCol + 1
    end

    for iRow = 0, problem.nRows - 1 do
        local mu = constraint_type[iRow] == 1 and -1 or 1
        row_buffer[constraint_new_idx[iRow]] = sense * mu * row_dual[iRow]
        if constraint_type[iRow] == 3 then
            col_buffer[iCol] = row_value[iRow]
            iCol = iCol + 1
        end
    end

    -- Copy into GPU buffers
    C.CUPDLP_COPY_VEC(x.data, col_buffer, problem.nCols)
    C.CUPDLP_COPY_VEC(y.data, row_buffer, problem.nRows)

    -- Scale
    if ifScaled(scaling) then
        C.cupdlp_edot(x.data, pdhg.colScale, problem.nCols)
        C.cupdlp_edot(y.data, pdhg.rowScale, problem.nRows)
    end
    return retcode, value_valid, dual_valid
end

function C.PDHG_PostSolve(pdhg, nCols_origin, constraint_new_idx, constraint_type, col_value, col_dual, row_value,
                          row_dual, value_valid, dual_valid)
    local retcode = C.RETCODE_OK

    local problem = pdhg.problem
    local iterates = pdhg.iterates
    local scaling = pdhg.scaling
    local resobj = pdhg.resobj
    local sense = problem.sense_origin

    -- flag
    local col_value_flag = 0
    local col_dual_flag = 0
    local row_value_flag = 0
    local row_dual_flag = 0

    -- allocate buffer
    local col_buffer = C.cupdlp_init_zero_vec(problem.nCols)
    local row_buffer = C.cupdlp_init_zero_vec(problem.nRows)
    local col_buffer2 = C.cupdlp_init_zero_vec(problem.nCols)

    local iter = pdhg.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]

    -- unscale
    if ifScaled(scaling) then
        C.cupdlp_ediv(x.data, pdhg.colScale, problem.nCols)
        C.cupdlp_ediv(y.data, pdhg.rowScale, problem.nRows)
        C.cupdlp_edot(resobj.dSlackPos, pdhg.colScale, problem.nCols)
        C.cupdlp_edot(resobj.dSlackNeg, pdhg.colScale, problem.nCols)
        C.cupdlp_edot(ax.data, pdhg.rowScale, problem.nRows)
        C.cupdlp_edot(aty.data, pdhg.colScale, problem.nCols)
    end

    -- col value: extract x from (x, z)
    if col_value then
        C.CUPDLP_COPY_VEC(col_value, x.data, nCols_origin)
        col_value_flag = 1
    end

    -- row value
    if row_value then
        if constraint_new_idx then
            C.CUPDLP_COPY_VEC(row_buffer, ax.data, problem.nRows)

            -- un-permute row value
            for i = 0, problem.nRows - 1 do
                row_value[i] = row_buffer[constraint_new_idx[i]]
            end
        else
            C.CUPDLP_COPY_VEC(row_value, ax.data, problem.nRows)
        end

        if constraint_type then
            C.CUPDLP_COPY_VEC(col_buffer, x.data, problem.nCols)

            -- EQ = 0, LEQ = 1, GEQ = 2, BOUND = 3
            local j = 0
            for i = 0, problem.nRows - 1 do
                if constraint_type[i] == 1 then -- LEQ: multiply -1
                    row_value[i] = -row_value[i]
                elseif constraint_type[i] == 3 then -- BOUND: get Ax from Ax - z
                    row_value[i] = row_value[i] + col_buffer[nCols_origin + j]
                    j = j + 1
                end
            end
        end

        row_value_flag = 1
    end

    -- col duals of l <= x <= u
    if col_dual then
        C.CUPDLP_COPY_VEC(col_buffer, resobj.dSlackPos, nCols_origin)
        C.CUPDLP_COPY_VEC(col_buffer2, resobj.dSlackNeg, nCols_origin)

        for i = 0, nCols_origin - 1 do
            col_dual[i] = col_buffer[i] - col_buffer2[i]
        end

        C.ScaleVector(sense, col_dual, nCols_origin)

        col_dual_flag = 1
    end

    -- row dual: recover y
    if row_dual then
        if constraint_new_idx then
            C.CUPDLP_COPY_VEC(row_buffer, y.data, problem.nRows)
            -- un-permute row dual
            for i = 0, problem.nRows - 1 do
                row_dual[i] = row_buffer[constraint_new_idx[i]]
            end
        else
            C.CUPDLP_COPY_VEC(row_dual, y.data, problem.nRows)
        end

        C.ScaleVector(sense, row_dual, problem.nRows)

        if constraint_type then
            -- EQ = 0, LEQ = 1, GEQ = 2, BOUND = 3
            for i = 0, problem.nRows - 1 do
                if constraint_type[i] == 1 then -- LEQ: multiply -1
                    row_dual[i] = -row_dual[i]
                end
            end
        end

        row_dual_flag = 1
    end

    -- valid
    if value_valid then
        value_valid = (col_value_flag ~= 0 and row_value_flag ~= 0) and 1 or 0
    end

    if dual_valid then
        dual_valid = (col_dual_flag ~= 0 and row_dual_flag ~= 0) and 1 or 0
    end

    return retcode, value_valid, dual_valid
end

function C.LP_SolvePDHG(pdhg, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam, fp, nCols_origin,
                        col_value, col_dual, row_value, row_dual, value_valid, dual_valid, ifSaveSol, fp_sol,
                        constraint_new_idx, constraint_type, model_status, num_iter)
    local retcode = C.RETCODE_OK

    -- Set the parameters first - which is silent
    if C.PDHG_SetUserParam(pdhg, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK then
        return C.RETCODE_FAILED, value_valid, dual_valid, model_status, num_iter
    end

    -- Call PDHG_PrintHugeCUPDHG() if logging level (set in
    -- PDHG_SetUserParam) is verbose
    if pdhg.settings.nLogLevel > 1 then C.PDHG_PrintHugeCUPDHG() end

    retcode, value_valid, dual_valid = C.PDHG_PreSolve(pdhg, nCols_origin, constraint_new_idx, constraint_type,
        col_value, col_dual, row_value, row_dual, value_valid, dual_valid)
    if retcode ~= C.RETCODE_OK then return C.RETCODE_FAILED, value_valid, dual_valid, model_status, num_iter end

    local has_variables = ((value_valid + dual_valid) ~= 0) and 1 or 0

    if C.PDHG_Solve(has_variables, pdhg) ~= C.RETCODE_OK then
        return C.RETCODE_FAILED, value_valid, dual_valid, model_status, num_iter
    end

    model_status = pdhg.resobj.termCode
    num_iter = pdhg.timers.nIter

    retcode, value_valid, dual_valid = C.PDHG_PostSolve(pdhg, nCols_origin, constraint_new_idx, constraint_type,
        col_value, col_dual, row_value, row_dual, value_valid, dual_valid)
    if retcode ~= C.RETCODE_OK then return C.RETCODE_FAILED, value_valid, dual_valid, model_status, num_iter end

    if fp then C.writeJson(fp, pdhg) end

    if ifSaveSol and fp_sol then
        if fp ~= fp_sol then
            C.writeSol(fp_sol, nCols_origin, pdhg.problem.nRows, col_value, col_dual, row_value, row_dual)
        end
    end

    return retcode, value_valid, dual_valid, model_status, num_iter
end
