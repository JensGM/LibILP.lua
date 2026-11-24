-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/solver_results.hpp, HiGHS 1.16.0. MIT licence.
--
-- The results of HiPDLP: enum class TerminationStatus and
-- TerminationIterate (H.TerminationStatus.OPTIMAL, ...), and the struct
-- SolverResults (H.SolverResults.new(); results:copy() for the C++ copy).
local H = LibILP.highs

local vec, vecCopy = H.vec, H.vecCopy

H.TerminationStatus = { NOTSET = 0, OPTIMAL = 1, INFEASIBLE = 2, UNBOUNDED = 3, MAXITER = 4, TIMEOUT = 5, ERROR = 6 }

H.TerminationIterate = { LAST_ITERATE = 0, AVERAGE_ITERATE = 1 }

local SolverResults = {}
SolverResults.__index = SolverResults
H.SolverResults = SolverResults

local scalars = {
    "primal_obj", "dual_obj", "duality_gap", "complementarity", "primal_feasibility", "dual_feasibility",
    "relative_obj_gap",
    -- --- Averaged Metrics ---
    "primal_obj_average", "dual_obj_average", "duality_gap_average", "primal_feasibility_average",
    "dual_feasibility_average",
    -- --- Infeasibility Detection Metrics ---
    "primal_infeasibility_obj", "dual_infeasibility_obj", "primal_infeasibility_res", "dual_infeasibility_res",
    -- --- Restart Statistics ---
    "primal_feasibility_last_restart", "dual_feasibility_last_restart", "duality_gap_last_restart",
}
local vectors = { "primal_residual", "dual_residual", "primal_residual_average", "dual_residual_average" }

function SolverResults.new()
    local self = setmetatable({}, SolverResults)
    self.term_code = H.TerminationStatus.TIMEOUT
    self.term_iterate = H.TerminationIterate.LAST_ITERATE
    for _, name in ipairs(scalars) do self[name] = 0.0 end
    for _, name in ipairs(vectors) do self[name] = vec() end
    return self
end

-- SolverResults& operator=(const SolverResults&): into the same table
function SolverResults:assign(other)
    self.term_code = other.term_code
    self.term_iterate = other.term_iterate
    for _, name in ipairs(scalars) do self[name] = other[name] end
    for _, name in ipairs(vectors) do self[name] = vecCopy(other[name]) end
    return self
end

function SolverResults:copy() return SolverResults.new():assign(self) end
