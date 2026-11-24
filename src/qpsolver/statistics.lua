-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/statistics.hpp, HiGHS 1.16.0. MIT licence.
--
-- time_start and time_end are std::chrono time points in HiGHS, written and
-- never read; here they hold the clock of H.getWallTime() if there is one,
-- and 0 otherwise.
local H = LibILP.highs

local vec = H.vec

local Statistics = {}
Statistics.__index = Statistics
H.Statistics = Statistics

function Statistics.new()
    return setmetatable({
        phase1_iterations = 0,
        num_iterations = 0,
        time_start = 0,
        time_end = 0,

        iteration = vec(),
        nullspacedimension = vec(),
        objval = vec(),
        time = vec(),
        sum_primal_infeasibilities = vec(),
        num_primal_infeasibilities = vec(),
        density_nullspace = vec(),
        density_factor = vec(),
    }, Statistics)
end
