-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_step.c and cupdlp_step.h, HiGHS 1.16.0. MIT licence.
--
-- The PDHG step of cuPDLP-C: gradient steps, the power method, the fixed
-- and the adaptive step sizes, and the average iterate.
--
--   retcode, lambda = PDHG_Power_Method(work)     (cupdlp_float *lambda is returned)
--
-- CUPDLP_CHECK_TIMEOUT (a macro of cupdlp_solver.h) jumps to exit_cleanup
-- with RETCODE_FAILED; here the function returns RETCODE_FAILED at that
-- point. As in the original, PDHG_Update_Iterate returns RETCODE_OK even
-- then (its exit_cleanup returns RETCODE_OK), having skipped
-- PDHG_Update_Average. The line search statistics (CUPDLP_DEBUG) and the
-- power method's log are dropped.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local math_abs, math_sqrt, math_log, math_exp = math.abs, math.sqrt, math.log, math.exp
local INFINITY = math.huge

-- C's fmin: a NaN argument is ignored
local function fmin(a, b)
    if H.isnan(a) then return b end
    if H.isnan(b) then return a end
    if a < b then return a end
    return b
end

-- x^{k+1} = proj_{X}(x^k - dPrimalStep * (c - A'y^k))
function C.PDHG_primalGradientStep(work, xUpdate, x, ATy, dPrimalStepSize)
    local problem = work.problem

    C.CUPDLP_COPY_VEC(xUpdate.data, x.data, problem.nCols)

    local alpha = -dPrimalStepSize
    C.cupdlp_axpy(work, problem.nCols, alpha, problem.cost, xUpdate.data)
    alpha = dPrimalStepSize
    C.cupdlp_axpy(work, problem.nCols, alpha, ATy.data, xUpdate.data)

    C.cupdlp_projub(xUpdate.data, problem.upper, problem.nCols)
    C.cupdlp_projlb(xUpdate.data, problem.lower, problem.nCols)
end

-- y^{k+1} = proj_{Y}(y^k + dDualStep * (b - A * (2x^{k+1} - x^{k})))
function C.PDHG_dualGradientStep(work, yUpdate, y, Ax, AxUpdate, dDualStepSize)
    local problem = work.problem

    C.CUPDLP_COPY_VEC(yUpdate.data, y.data, problem.nRows)

    local alpha = dDualStepSize
    C.cupdlp_axpy(work, problem.nRows, alpha, problem.rhs, yUpdate.data)
    alpha = -2.0 * dDualStepSize
    C.cupdlp_axpy(work, problem.nRows, alpha, AxUpdate.data, yUpdate.data)
    alpha = dDualStepSize
    C.cupdlp_axpy(work, problem.nRows, alpha, Ax.data, yUpdate.data)

    C.cupdlp_projPos(yUpdate.data, problem.nRows - problem.nEqs, problem.nEqs)
end

function C.PDHG_Power_Method(work)
    local retcode = C.RETCODE_OK
    local problem = work.problem
    local lp = problem.data
    local iterates = work.iterates
    local lambda = 0.0

    -- work->buffer is a CUPDLPvec*, but a pointer to its values is
    -- needed for some linalg calls
    local q = work.buffer.data

    C.cupdlp_initvec(q, 1.0, lp.nRows)

    local iter = work.timers.nIter
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]

    local res = 0.0
    local previous_lambda = 0.0
    -- q is stored in work->buffer->data
    --
    -- z is stored in ax->data
    --
    -- y is stored in aty->data
    for _ = 0, 19 do
        -- z = A*A'*q
        --
        -- as y = A'q...
        C.ATy(work, aty, work.buffer)
        -- ... then z = Ay
        C.Ax(work, ax, aty)

        -- q = z / norm(z)
        C.CUPDLP_COPY_VEC(q, ax.data, lp.nRows)
        local _, qNorm = C.cupdlp_twoNorm(work, lp.nRows, q)
        C.cupdlp_scaleVector(work, 1.0 / qNorm, q, lp.nRows)

        -- Now compute the Rayleigh quotient of q which, since q'q=1 is
        --
        -- lambda = q'AA'q = w^Tw = ||w||_2
        --
        -- where w = A'q
        --
        -- aty is no longer needed, so w is stored in aty->data
        C.ATy(work, aty, work.buffer)

        lambda = C.cupdlp_twoNormSquared(work, lp.nCols, aty.data)

        local alpha = -lambda
        -- Now compute the residual between z = A*A'*q (old q) and
        -- lambda.q (new q) to just to log progress
        --
        -- z := z - lambda.q
        C.cupdlp_axpy(work, lp.nRows, alpha, q, ax.data)

        res = C.cupdlp_twoNormSquared(work, lp.nCols, ax.data)

        local dl_lambda = math_abs(lambda - previous_lambda)
        previous_lambda = lambda
    end

    return retcode, lambda
end

function C.PDHG_Compute_Step_Size_Ratio(pdhg)
    local problem = pdhg.problem
    local iterates = pdhg.iterates
    local stepsize = pdhg.stepsize
    local dMeanStepSize = math_sqrt(stepsize.dPrimalStep * stepsize.dDualStep)

    local iter = pdhg.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]

    local dDiffPrimal = C.cupdlp_diffTwoNorm(pdhg, x.data, iterates.xLastRestart, problem.nCols)
    local dDiffDual = C.cupdlp_diffTwoNorm(pdhg, y.data, iterates.yLastRestart, problem.nRows)

    if fmin(dDiffPrimal, dDiffDual) > 1e-10 then
        local dBetaUpdate = dDiffDual / dDiffPrimal
        local dLogBetaUpdate = 0.5 * math_log(dBetaUpdate) + 0.5 * math_log(math_sqrt(stepsize.dBeta))
        stepsize.dBeta = math_exp(dLogBetaUpdate) * math_exp(dLogBetaUpdate)
    end

    stepsize.dPrimalStep = dMeanStepSize / math_sqrt(stepsize.dBeta)
    stepsize.dDualStep = stepsize.dPrimalStep * stepsize.dBeta
    stepsize.dTheta = 1.0
end

function C.PDHG_Update_Iterate_Constant_Step_Size(pdhg)
    local iterates = pdhg.iterates
    local stepsize = pdhg.stepsize

    local iter = pdhg.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]
    local xUpdate = iterates.x[(iter + 1) % 2]
    local yUpdate = iterates.y[(iter + 1) % 2]
    local axUpdate = iterates.ax[(iter + 1) % 2]
    local atyUpdate = iterates.aty[(iter + 1) % 2]

    C.Ax(pdhg, ax, x)
    C.ATy(pdhg, aty, y)

    -- x^{k+1} = proj_{X}(x^k - dPrimalStep * (c - A'y^k))
    C.PDHG_primalGradientStep(pdhg, xUpdate, x, aty, stepsize.dPrimalStep)

    C.Ax(pdhg, axUpdate, xUpdate)

    -- y^{k+1} = proj_{Y}(y^k + dDualStep * (b - A * (2 x^{k+1} - x^{k})))
    C.PDHG_dualGradientStep(pdhg, yUpdate, y, ax, axUpdate, stepsize.dDualStep)

    C.ATy(pdhg, atyUpdate, yUpdate)
end

function C.PDHG_Update_Iterate_Malitsky_Pock(pdhg)
    -- cupdlp_printf("Malitsky-Pock is not implemented\n"); exit(-1);
    error("Malitsky-Pock is not implemented")
end

function C.PDHG_Update_Iterate_Adaptive_Step_Size(pdhg)
    local retcode = C.RETCODE_OK
    local iterates = pdhg.iterates
    local stepsize = pdhg.stepsize

    local iter = pdhg.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]
    local xUpdate = iterates.x[(iter + 1) % 2]
    local yUpdate = iterates.y[(iter + 1) % 2]
    local axUpdate = iterates.ax[(iter + 1) % 2]
    local atyUpdate = iterates.aty[(iter + 1) % 2]

    local dStepSizeUpdate = math_sqrt(stepsize.dPrimalStep * stepsize.dDualStep)

    local isDone = false
    -- number of steps this round
    local stepIterThis = 0
    while not isDone do
        stepsize.nStepSizeIter = stepsize.nStepSizeIter + 1
        stepIterThis = stepIterThis + 1

        local dPrimalStepUpdate = dStepSizeUpdate / math_sqrt(stepsize.dBeta)
        local dDualStepUpdate = dStepSizeUpdate * math_sqrt(stepsize.dBeta)

        -- x^{k+1} = proj_{X}(x^k - dPrimalStep * (c - A'y^k))
        C.PDHG_primalGradientStep(pdhg, xUpdate, x, aty, dPrimalStepUpdate)

        C.Ax(pdhg, axUpdate, xUpdate)

        -- y^{k+1} = proj_{Y}(y^k + dDualStep * (b - A * (2 x^{k+1} - x^{k})))
        C.PDHG_dualGradientStep(pdhg, yUpdate, y, ax, axUpdate, dDualStepUpdate)

        C.ATy(pdhg, atyUpdate, yUpdate)

        local dMovement, dInteraction = C.cupdlp_compute_interaction_and_movement(pdhg)

        local dStepSizeLimit
        if dInteraction ~= 0.0 then
            dStepSizeLimit = dMovement / math_abs(dInteraction)
        else
            dStepSizeLimit = INFINITY
        end
        if dStepSizeUpdate <= dStepSizeLimit then
            isDone = true
        else
            -- CUPDLP_CHECK_TIMEOUT(pdhg)
            C.PDHG_Compute_SolvingTime(pdhg)
            if pdhg.timers.dSolvingTime > pdhg.settings.dTimeLim then
                return C.RETCODE_FAILED
            end
        end

        local dFirstTerm = (1.0 - (stepsize.nStepSizeIter + 1.0) ^ (-C.PDHG_STEPSIZE_REDUCTION_EXP)) *
            dStepSizeLimit
        local dSecondTerm = (1.0 + (stepsize.nStepSizeIter + 1.0) ^ (-C.PDHG_STEPSIZE_GROWTH_EXP)) *
            dStepSizeUpdate
        dStepSizeUpdate = fmin(dFirstTerm, dSecondTerm)
    end

    stepsize.dPrimalStep = dStepSizeUpdate / math_sqrt(stepsize.dBeta)
    stepsize.dDualStep = dStepSizeUpdate * math_sqrt(stepsize.dBeta)

    return retcode
end

function C.PDHG_Init_Step_Sizes(pdhg)
    local retcode = C.RETCODE_OK

    local problem = pdhg.problem
    local iterates = pdhg.iterates
    local stepsize = pdhg.stepsize

    if stepsize.eLineSearchMethod == C.PDHG_FIXED_LINESEARCH then
        local lambda
        retcode, lambda = C.PDHG_Power_Method(pdhg)
        if retcode ~= C.RETCODE_OK then return C.RETCODE_FAILED end -- CUPDLP_CALL
        stepsize.dPrimalStep = lambda
        local power_method_lambda = stepsize.dPrimalStep
        -- PDLP Intial primal weight = norm(cost) / norm(rhs) = sqrt(beta)
        local a = C.cupdlp_twoNormSquared(pdhg, problem.nCols, problem.cost)
        local b = C.cupdlp_twoNormSquared(pdhg, problem.nRows, problem.rhs)

        if fmin(a, b) > 1e-6 then
            stepsize.dBeta = a / b
        else
            stepsize.dBeta = 1.0
        end

        stepsize.dPrimalStep = 0.8 / math_sqrt(stepsize.dPrimalStep)
        stepsize.dDualStep = stepsize.dPrimalStep
        stepsize.dPrimalStep = stepsize.dPrimalStep / math_sqrt(stepsize.dBeta)
        stepsize.dDualStep = stepsize.dDualStep * math_sqrt(stepsize.dBeta)
    else
        stepsize.dTheta = 1.0

        -- PDLP Intial primal weight = norm(cost) / norm(rhs) = sqrt(beta)
        local a = C.cupdlp_twoNormSquared(pdhg, problem.nCols, problem.cost)
        local b = C.cupdlp_twoNormSquared(pdhg, problem.nRows, problem.rhs)

        if fmin(a, b) > 1e-6 then
            stepsize.dBeta = a / b
        else
            stepsize.dBeta = 1.0
        end
        -- infNorm can be avoid by previously calculated infNorm of csc matrix
        stepsize.dPrimalStep = (1.0 / problem.data.csc_matrix.MatElemNormInf) / math_sqrt(stepsize.dBeta)
        stepsize.dDualStep = stepsize.dPrimalStep * stepsize.dBeta
        iterates.dLastRestartBeta = stepsize.dBeta
    end

    iterates.iLastRestartIter = 0
    stepsize.dSumPrimalStep = 0
    stepsize.dSumDualStep = 0

    return retcode
end

function C.PDHG_Compute_Average_Iterate(work)
    local problem = work.problem
    local lp = problem.data
    local stepsize = work.stepsize
    local iterates = work.iterates

    local dPrimalScale = stepsize.dSumPrimalStep > 0.0 and 1.0 / stepsize.dSumPrimalStep or 1.0
    local dDualScale = stepsize.dSumDualStep > 0.0 and 1.0 / stepsize.dSumDualStep or 1.0

    C.CUPDLP_COPY_VEC(iterates.xAverage.data, iterates.xSum, lp.nCols)
    C.CUPDLP_COPY_VEC(iterates.yAverage.data, iterates.ySum, lp.nRows)
    C.cupdlp_scaleVector(work, dPrimalScale, iterates.xAverage.data, lp.nCols)
    C.cupdlp_scaleVector(work, dDualScale, iterates.yAverage.data, lp.nRows)

    C.Ax(work, iterates.axAverage, iterates.xAverage)
    C.ATy(work, iterates.atyAverage, iterates.yAverage)
end

function C.PDHG_Update_Average(work)
    local problem = work.problem
    local lp = problem.data
    local stepsize = work.stepsize
    local iterates = work.iterates

    local iter = work.timers.nIter
    local xUpdate = iterates.x[(iter + 1) % 2]
    local yUpdate = iterates.y[(iter + 1) % 2]

    -- PDLP weighs average iterates in this way
    local dMeanStepSize = math_sqrt(stepsize.dPrimalStep * stepsize.dDualStep)
    C.cupdlp_axpy(work, lp.nCols, dMeanStepSize, xUpdate.data, iterates.xSum)
    C.cupdlp_axpy(work, lp.nRows, dMeanStepSize, yUpdate.data, iterates.ySum)

    stepsize.dSumPrimalStep = stepsize.dSumPrimalStep + dMeanStepSize
    stepsize.dSumDualStep = stepsize.dSumDualStep + dMeanStepSize
end

function C.PDHG_Update_Iterate(pdhg)
    -- PDHG_USE_TIMERS
    local timers = pdhg.timers
    timers.nUpdateIterateCalls = timers.nUpdateIterateCalls + 1

    local stepsize = pdhg.stepsize

    local method = stepsize.eLineSearchMethod
    if method == C.PDHG_FIXED_LINESEARCH then
        C.PDHG_Update_Iterate_Constant_Step_Size(pdhg)
    elseif method == C.PDHG_MALITSKY_POCK_LINESEARCH then
        C.PDHG_Update_Iterate_Malitsky_Pock(pdhg)
    elseif method == C.PDHG_ADAPTIVE_LINESEARCH then
        -- CUPDLP_CALL: on a failure, go to exit_cleanup, which returns RETCODE_OK
        if C.PDHG_Update_Iterate_Adaptive_Step_Size(pdhg) ~= C.RETCODE_OK then return C.RETCODE_OK end
    end

    C.PDHG_Update_Average(pdhg)

    return C.RETCODE_OK
end
