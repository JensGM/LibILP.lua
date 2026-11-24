-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HSimplexReport.cpp and HSimplexReport.h, HiGHS 1.16.0. MIT licence.
--
-- H.reportSimplexPhaseIterations(log_options, iteration_count, info, initialise):
-- with initialise, it records the starting counts in info (the fields
-- iteration_count0, dual_phase1_iteration_count0, ...); otherwise it logs the
-- iterations of each phase since then. The highsLogUser line for counts that
-- do not add up is kept; the highsLogDev summary line is dropped (PORTING.md).
local H = LibILP.highs

local HighsLogType = H.HighsLogType

function H.reportSimplexPhaseIterations(log_options, iteration_count, info, initialise)
    if initialise == nil then initialise = false end
    if info.run_quiet then return end
    if initialise then
        info.iteration_count0 = iteration_count
        info.dual_phase1_iteration_count0 = info.dual_phase1_iteration_count
        info.dual_phase2_iteration_count0 = info.dual_phase2_iteration_count
        info.primal_phase1_iteration_count0 = info.primal_phase1_iteration_count
        info.primal_phase2_iteration_count0 = info.primal_phase2_iteration_count
        info.primal_bound_swap0 = info.primal_bound_swap
        return
    end
    local delta_iteration_count = iteration_count - info.iteration_count0
    local delta_dual_phase1_iteration_count = info.dual_phase1_iteration_count - info.dual_phase1_iteration_count0
    local delta_dual_phase2_iteration_count = info.dual_phase2_iteration_count - info.dual_phase2_iteration_count0
    local delta_primal_phase1_iteration_count =
        info.primal_phase1_iteration_count - info.primal_phase1_iteration_count0
    local delta_primal_phase2_iteration_count =
        info.primal_phase2_iteration_count - info.primal_phase2_iteration_count0
    local delta_primal_bound_swap = info.primal_bound_swap - info.primal_bound_swap0

    local check_delta_iteration_count = delta_dual_phase1_iteration_count + delta_dual_phase2_iteration_count +
        delta_primal_phase1_iteration_count + delta_primal_phase2_iteration_count
    if check_delta_iteration_count ~= delta_iteration_count then
        H.highsLogUser(log_options, HighsLogType.kError,
            "Iteration total error %d + %d + %d + %d = %d != %d\n",
            delta_dual_phase1_iteration_count, delta_dual_phase2_iteration_count,
            delta_primal_phase1_iteration_count,
            delta_primal_phase2_iteration_count, check_delta_iteration_count,
            delta_iteration_count)
    end
    -- (the stringstream iteration_report and the highsLogDev line
    -- "Simplex iterations: ...Total %d" are dropped)
    local _ = delta_primal_bound_swap
end
