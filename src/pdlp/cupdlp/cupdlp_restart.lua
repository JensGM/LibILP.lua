-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_restart.c and cupdlp_restart.h, HiGHS 1.16.0. MIT licence.
--
-- The restart test of cuPDLP-C (the "GPU" restart, which is the one HiGHS
-- uses on the CPU too). The "Last restart was iter" messages are dropped.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local math_abs, math_sqrt = math.abs, math.sqrt

C.PDHG_restart_choice = { PDHG_NO_RESTART = 0, PDHG_RESTART_TO_CURRENT = 1, PDHG_RESTART_TO_AVERAGE = 2 }
C.PDHG_NO_RESTART = 0
C.PDHG_RESTART_TO_CURRENT = 1
C.PDHG_RESTART_TO_AVERAGE = 2

function C.PDHG_Check_Restart_GPU(work)
    local stepsize = work.stepsize
    local iterates = work.iterates
    local resobj = work.resobj
    local timers = work.timers

    -- Is it first time called?
    if timers.nIter == iterates.iLastRestartIter then
        resobj.dPrimalFeasLastRestart = resobj.dPrimalFeas
        resobj.dDualFeasLastRestart = resobj.dDualFeas
        resobj.dDualityGapLastRestart = resobj.dDualityGap

        resobj.dPrimalFeasLastCandidate = resobj.dPrimalFeas
        resobj.dDualFeasLastCandidate = resobj.dDualFeas
        resobj.dDualityGapLastCandidate = resobj.dDualityGap

        return C.PDHG_NO_RESTART
    end

    local muCurrent = C.PDHG_Restart_Score_GPU(work.stepsize.dBeta, work.resobj.dPrimalFeas,
        work.resobj.dDualFeas, work.resobj.dDualityGap)
    local muAverage = C.PDHG_Restart_Score_GPU(work.stepsize.dBeta, work.resobj.dPrimalFeasAverage,
        work.resobj.dDualFeasAverage, work.resobj.dDualityGapAverage)
    local muCandidate = 0.0
    local restart_choice = C.PDHG_RESTART_TO_AVERAGE
    if muCurrent < muAverage then
        restart_choice = C.PDHG_RESTART_TO_CURRENT
        muCandidate = muCurrent
    else
        muCandidate = muAverage
    end

    -- Or should we do artificial restart based on iteration count?
    if (timers.nIter - iterates.iLastRestartIter) >= 0.36 * timers.nIter then
        -- Doing artificial restart.
    else
        local muLastRestart = C.PDHG_Restart_Score_GPU(work.stepsize.dBeta, work.resobj.dPrimalFeasLastRestart,
            work.resobj.dDualFeasLastRestart, work.resobj.dDualityGapLastRestart)

        -- Sufficient decay
        if muCandidate < 0.2 * muLastRestart then
            -- Doing sufficient restart.
        else
            local muLastCandidate = C.PDHG_Restart_Score_GPU(work.stepsize.dBeta,
                work.resobj.dPrimalFeasLastCandidate, work.resobj.dDualFeasLastCandidate,
                work.resobj.dDualityGapLastCandidate)

            -- Necessary decay
            if muCandidate < 0.8 * muLastRestart and muCandidate > muLastCandidate then
                -- Doing necessary restart.
            else
                restart_choice = C.PDHG_NO_RESTART
            end
        end
    end
    -- record candidate
    if muCurrent < muAverage then
        resobj.dPrimalFeasLastCandidate = resobj.dPrimalFeas
        resobj.dDualFeasLastCandidate = resobj.dDualFeas
        resobj.dDualityGapLastCandidate = resobj.dDualityGap
    else
        resobj.dPrimalFeasLastCandidate = resobj.dPrimalFeasAverage
        resobj.dDualFeasLastCandidate = resobj.dDualFeasAverage
        resobj.dDualityGapLastCandidate = resobj.dDualityGapAverage
    end
    return restart_choice
end

function C.PDHG_Check_Restart_Merit_Function(work)
    local resobj = work.resobj
    return (math_abs(resobj.dDualityGap) > 2.0 * math_abs(resobj.dDualityGapAverage)) and
        (resobj.dPrimalFeas > 2.0 * resobj.dPrimalFeasAverage)
end

function C.PDHG_Restart_Score_GPU(weightSquared, dPrimalFeas, dDualFeas, dDualityGap)
    local dScoreGPU = 0.0
    dScoreGPU = math_sqrt(weightSquared * dPrimalFeas * dPrimalFeas + dDualFeas * dDualFeas / weightSquared +
        dDualityGap * dDualityGap)
    return dScoreGPU
end
