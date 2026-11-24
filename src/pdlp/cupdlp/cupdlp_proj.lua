-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_proj.c and cupdlp_proj.h, HiGHS 1.16.0. MIT licence.
--
-- Projection onto the bounds, and the restart of the iterates.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

-- primal projection: project x to [lower, upper]
function C.PDHG_Project_Bounds(work, r)
    local problem = work.problem
    C.cupdlp_projub(r, problem.upper, problem.nCols)
    C.cupdlp_projlb(r, problem.lower, problem.nCols)
end

function C.PDHG_Restart_Iterate(pdhg)
    local method = pdhg.settings.eRestartMethod
    if method == C.PDHG_WITHOUT_RESTART then
        -- nothing
    elseif method == C.PDHG_GPU_RESTART then
        C.PDHG_Restart_Iterate_GPU(pdhg)
    elseif method == C.PDHG_CPU_RESTART then
        -- TODO: implement PDHG_Restart_Iterate_CPU(pdhg);
    end
end

function C.PDHG_Restart_Iterate_GPU(pdhg)
    local problem = pdhg.problem
    local iterates = pdhg.iterates
    local stepsize = pdhg.stepsize
    local resobj = pdhg.resobj
    local timers = pdhg.timers

    local restart_choice = C.PDHG_Check_Restart_GPU(pdhg)

    if restart_choice == C.PDHG_NO_RESTART then return end

    local iter = pdhg.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local ax = iterates.ax[iter % 2]
    local aty = iterates.aty[iter % 2]

    stepsize.dSumPrimalStep = 0.0
    stepsize.dSumDualStep = 0.0
    C.CUPDLP_ZERO_VEC(iterates.xSum, problem.nCols)
    C.CUPDLP_ZERO_VEC(iterates.ySum, problem.nRows)

    if restart_choice == C.PDHG_RESTART_TO_AVERAGE then
        resobj.dPrimalFeasLastRestart = resobj.dPrimalFeasAverage
        resobj.dDualFeasLastRestart = resobj.dDualFeasAverage
        resobj.dDualityGapLastRestart = resobj.dDualityGapAverage

        C.CUPDLP_COPY_VEC(x.data, iterates.xAverage.data, problem.nCols)
        C.CUPDLP_COPY_VEC(y.data, iterates.yAverage.data, problem.nRows)
        C.CUPDLP_COPY_VEC(ax.data, iterates.axAverage.data, problem.nRows)
        C.CUPDLP_COPY_VEC(aty.data, iterates.atyAverage.data, problem.nCols)
    else
        resobj.dPrimalFeasLastRestart = resobj.dPrimalFeas
        resobj.dDualFeasLastRestart = resobj.dDualFeas
        resobj.dDualityGapLastRestart = resobj.dDualityGap
    end

    C.PDHG_Compute_Step_Size_Ratio(pdhg)

    C.CUPDLP_COPY_VEC(iterates.xLastRestart, x.data, problem.nCols)
    C.CUPDLP_COPY_VEC(iterates.yLastRestart, y.data, problem.nRows)

    iterates.iLastRestartIter = timers.nIter

    C.PDHG_Compute_Residuals(pdhg)
end
