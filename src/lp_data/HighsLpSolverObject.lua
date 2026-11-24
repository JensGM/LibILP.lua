-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsLpSolverObject.h, HiGHS 1.16.0. MIT licence.
--
-- The class HighsLpSolverObject: what an LP solver is handed.
--
--   local solver_object = H.HighsLpSolverObject.new(lp, basis, solution, highs_info, ekk_instance, callback,
--                                                   options, timer)
--
-- Its members are references in C++: here they are the tables themselves, which a solver changes
-- in place and never replaces. timer is nil while there is no HighsTimer, and profiling_ is nil
-- (a null pointer) until setProfiling is called. The model status, the one member that is a value,
-- is written to solver_object.model_status_.
local H = LibILP.highs

local HighsModelStatus = H.HighsModelStatus

local HighsLpSolverObject = {}
HighsLpSolverObject.__index = HighsLpSolverObject
H.HighsLpSolverObject = HighsLpSolverObject

function HighsLpSolverObject.new(lp, basis, solution, highs_info, ekk_instance, callback, options, timer)
    return setmetatable({
        lp_ = lp,
        basis_ = basis,
        solution_ = solution,
        highs_info_ = highs_info,
        ekk_instance_ = ekk_instance,
        callback_ = callback,
        options_ = options,
        timer_ = timer,
        profiling_ = nil,
        model_status_ = HighsModelStatus.kNotset,
    }, HighsLpSolverObject)
end

function HighsLpSolverObject:setProfiling(profiling)
    self.profiling_ = profiling
end
