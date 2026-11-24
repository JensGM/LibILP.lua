-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsDebugSol.cpp and HighsDebugSol.h, HiGHS 1.16.0. MIT licence.
--
-- The debug solution of the MIP solver: H.HighsDebugSol.new(mipsolver). HiGHS has two versions
-- of the struct: with HIGHS_DEBUGSOL defined, one that reads a known solution from the file of
-- the option mip_debug_solution_file and checks every bound change, cut and conflict against it;
-- without it, as HiGHS is built by default, an empty struct whose methods do nothing. The port
-- has the second (H.HIGHS_DEBUGSOL is not set): the methods take the C++ arguments and do
-- nothing. The checks of the first version are not ported.
local H = LibILP.highs

local setmetatable = setmetatable

local HighsDebugSol = {}
HighsDebugSol.__index = HighsDebugSol
H.HighsDebugSol = HighsDebugSol

function HighsDebugSol.new(mipsolver) return setmetatable({}, HighsDebugSol) end

function HighsDebugSol:newIncumbentFound() end

function HighsDebugSol:activate() end

function HighsDebugSol:shrink(newColIndex) end

function HighsDebugSol:registerDomain(domain) end

function HighsDebugSol:boundChangeAdded(domain, domchg, branching) end

function HighsDebugSol:boundChangeRemoved(domain, domchg) end

function HighsDebugSol:resetDomain(domain) end

function HighsDebugSol:nodePruned(localdomain, cutoff) end

function HighsDebugSol:checkCut(Rindex, Rvalue, Rlen, rhs) end

function HighsDebugSol:checkRow(Rindex, Rvalue, Rlen, Rlower, Rupper) end

function HighsDebugSol:checkRowAggregation(lp, Rindex, Rvalue, Rlen) end

function HighsDebugSol:checkClique(clq, clqlen) end

function HighsDebugSol:checkVub(col, vubcol, vubcoef, vubconstant) end

function HighsDebugSol:checkVlb(col, vlbcol, vlbcoef, vlbconstant) end

function HighsDebugSol:checkConflictReasonFrontier(reasonSideFrontier, domchgstack) end

function HighsDebugSol:checkConflictReconvergenceFrontier(reconvergenceFrontier, reconvDomchgPos, domchgstack) end
