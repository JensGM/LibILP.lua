-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/FactorHighs_c_api.cpp and FactorHighs_c_api.h, HiGHS 1.16.0. MIT licence.
--
-- The C interface of FactorHighs, as free functions of H under their own
-- names. A handle (void* in C) is the FHsolver or Symbolic table; arrays are
-- zero-based tables. FactorHighs_inertia(FH, tol) returns pos, neg, zero, and
-- FactorHighs_getRegularisation(FH, reg) and FactorHighs_iperm(FH, S, ip) fill
-- their last argument.
--
-- FactorHighs_initialise returns 0 when HiPO's external parts are there (the
-- orderings and BLAS of extern/: H.amd, H.blas, H.metis, H.rcm), as HiGHS
-- does when its extras are available; the thread count is accepted and
-- ignored (one thread). destroy and terminate do nothing (no memory to free).
local H = LibILP.highs
local Hipo = H.Hipo

function H.FactorHighs_initialise(threads)
    -- highs::parallel::initialize_scheduler(threads): one thread
    local hipo_available = H.amd ~= nil and H.blas ~= nil and H.metis ~= nil and H.rcm ~= nil
    -- HighsExtras::blas::openblas_set_num_threads is highs_openblas_set_num_threads of extern/blas/myblas
    if hipo_available and H.blas.highs_openblas_set_num_threads then H.blas.highs_openblas_set_num_threads(1) end
    return hipo_available and 0 or 1
end

function H.FactorHighs_terminate() end

function H.FactorHighs_create() return Hipo.FHsolver.new() end
function H.FactorHighs_destroy(FH) if FH then FH:destroy() end end

function H.FactorHighs_symbolic_create() return Hipo.Symbolic.new() end
function H.FactorHighs_symbolic_destroy(S) end

function H.FactorHighs_analyse(FH, S, n, nz, rows, ptr, signs, perm)
    return FH:analyse(S, n, nz, rows, ptr, signs, perm)
end

function H.FactorHighs_factorise(FH, S, n, nz, rows, ptr, vals)
    return FH:factorise(S, n, nz, rows, ptr, vals)
end

function H.FactorHighs_solve(FH, x, k) return FH:solve(x, k) end
function H.FactorHighs_forwardSolve(FH, x, k) return FH:forwardSolve(x, k) end
function H.FactorHighs_diagSolve(FH, x, k) return FH:diagSolve(x, k) end
function H.FactorHighs_backwardSolve(FH, x, k) return FH:backwardSolve(x, k) end

function H.FactorHighs_setRegularisation(FH, reg_p, reg_d) FH:setRegularisation(reg_p, reg_d) end
function H.FactorHighs_getRegularisation(FH, reg) FH:getRegularisation(reg) end
function H.FactorHighs_newIter(FH) FH:newIter() end
function H.FactorHighs_setBlockSize(FH, nb) FH:setBlockSize(nb) end
function H.FactorHighs_setPivoting(FH, pivoting) FH:setPivoting(pivoting) end
function H.FactorHighs_setLogging(FH, display) FH:setLogger(nil, display) end

function H.FactorHighs_inertia(FH, tol) return FH:inertia(tol) end

function H.FactorHighs_symbolic_print(FH, S, verbose)
    S:print(FH:getLogger(), verbose ~= 0 and verbose ~= false and verbose ~= nil)
end

function H.FactorHighs_iperm(FH, S, ip) FH:iperm(S, ip) end
function H.FactorHighs_setOneIndexing(FH, one_indexing) FH:setOneIndexing(one_indexing) end

function H.FactorHighs_reorderMetis(FH, n, nz, rows, ptr, perm)
    return FH:reorderMetis(n, nz, rows, ptr, perm, false, 0)
end
function H.FactorHighs_reorderAmd(FH, n, nz, rows, ptr, perm)
    return FH:reorderAmd(n, nz, rows, ptr, perm, false)
end
function H.FactorHighs_reorderRcm(FH, n, nz, rows, ptr, perm)
    return FH:reorderRcm(n, nz, rows, ptr, perm, false)
end
