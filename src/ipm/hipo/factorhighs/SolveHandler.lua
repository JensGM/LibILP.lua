-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/SolveHandler.cpp and SolveHandler.h, HiGHS 1.16.0. MIT licence.
--
-- Interface class to handle different formats of dense matrices during the
-- solve phase.
-- Any implementation of a specific format needs to define:
-- - forwardSolve  : to perform the solve with matrix L
-- - backwardSolve : to perform the solve with matrix L^T
-- - diagSolve     : to perform the solve with matrix D
--
-- SolveHandler.init(self, S, sn_columns, data, options) sets the fields of a
-- derived object. The solves take x and an offset (double* x):
-- handler:forwardSolve(x, x_offset); pos, neg, zero = handler:inertia(tol).
local H = LibILP.highs
local Hipo = H.Hipo

local SolveHandler = {}
SolveHandler.__index = SolveHandler
Hipo.SolveHandler = SolveHandler

function SolveHandler.init(self, S, sn_columns, data, options)
    self.S_ = S
    self.sn_columns_ = sn_columns
    self.data_ = data
    self.options_ = options
    return self
end

-- =================================================================
-- Pure virtual functions.
-- These need to be defined by any derived class.
-- =================================================================
function SolveHandler:forwardSolve(x, x_offset) H.notPorted("SolveHandler::forwardSolve (pure virtual)") end
function SolveHandler:backwardSolve(x, x_offset) H.notPorted("SolveHandler::backwardSolve (pure virtual)") end
function SolveHandler:diagSolve(x, x_offset) H.notPorted("SolveHandler::diagSolve (pure virtual)") end
function SolveHandler:inertia(tol) H.notPorted("SolveHandler::inertia (pure virtual)") end
