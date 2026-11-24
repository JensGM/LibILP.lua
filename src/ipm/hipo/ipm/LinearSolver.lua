-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/LinearSolver.h, HiGHS 1.16.0. MIT licence.
--
-- Interface class for solving augmented system or normal equations.
--
-- Any linear solver needs to define the functions:
-- - factorAS: factorise the augmented system
-- - solveAS: solve a linear system with the augmented system
-- - factorNE: factorise the normal equations
-- - solveNE: solve a linear system with the normal equations
-- - clear: reset the data structure for the next factorisation.
--
-- The linear solver may also define functions:
-- - setup: perform any preliminary calculation (e.g. symbolic factorisation)
-- - flops: return number of flops needed for factorisation
-- - spops: return number of sparse ops needed for factorisation
-- - nz: return number of nonzeros in factorisation
-- - getReg: extract regularisation
--
-- NB: forming the normal equations or augmented system is delegated to the
-- linear solver chosen, so that only the appropriate data (upper triangle,
-- lower triangle, or else) is constructed.
--
-- A derived class sets Hipo.LinearSolver as the __index of its own class
-- table's metatable; its objects carry valid_. The pure virtual functions
-- raise if a derived class does not define them.
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

Hipo.LinearSolverType = { kFactorHighsType = 1, kUpLookingType = 2 }
Hipo.kFactorHighsType = 1
Hipo.kUpLookingType = 2

local LinearSolver = {}
LinearSolver.__index = LinearSolver
Hipo.LinearSolver = LinearSolver

-- Pure virtual functions.
local function pure(name)
    return function() error("pure virtual function called: LinearSolver::" .. name, 2) end
end
LinearSolver.factorAS = pure("factorAS")
LinearSolver.solveAS = pure("solveAS")
LinearSolver.factorNE = pure("factorNE")
LinearSolver.solveNE = pure("solveNE")
LinearSolver.clear = pure("clear")
LinearSolver.type = pure("type")

-- Virtual functions.
-- These may be overridden by derived classes, if needed.
function LinearSolver:setup() return 0 end
function LinearSolver:flops() return 0 end
function LinearSolver:spops() return 0 end
function LinearSolver:nz() return 0 end
function LinearSolver:getReg(reg) end

function Hipo.LinearSolverTypeToString(t)
    local type_map = {
        [Hipo.kFactorHighsType] = "FactorHighs",
        [Hipo.kUpLookingType] = "UpLooking",
    }

    local found = type_map[t]
    if found ~= nil then return found end
    return "XUnknown"
end
