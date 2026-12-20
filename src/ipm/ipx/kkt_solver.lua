-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/kkt_solver.cc and kkt_solver.h, HiGHS 1.16.0. MIT licence.
--
-- Interface to KKT solver implementations. A KKT solver implements a direct or
-- iterative method for solving
--
--   [ G   AI' ] (x) = (a) ,                        (1)
--   [ AI   0  ] (y)   (b)
--
-- where AI is the m-by-(n+m) matrix defined by a model and G is a positive
-- semidefinite diagonal matrix. The solver may add regularization to G and/or
-- the zero block.
--
-- An iterative solver must compute an approximate solution of the form
--
--   [ G   AI' ] (x) = (a) + (res)                  (2)
--   [ AI   0  ] (y)   (b)   ( 0 )
--
-- that satisfies Infnorm(D*res) <= tol, where D is the diagonal matrix with
-- entries D[i,i] = sqrt(1/G[i,i]) if G[i,i] != 0 and D[i,i] = 1 otherwise.
--
-- A derived class sets KKTSolver as the __index of its metatable and defines
-- _Factorize, _Solve and _iter (and may define _basis_changes and _basis).
-- Needs timer.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx

local KKTSolver = {}
KKTSolver.__index = KKTSolver
Ipx.KKTSolver = KKTSolver

-- Factorizes the KKT matrix (direct solver) or prepares preconditioner
-- (iterative solver). The diagonal matrix G is built from @iterate.
function KKTSolver:Factorize(pt, info)
    local timer = Ipx.Timer.new()
    self:_Factorize(pt, info)
    info.time_kkt_factorize = info.time_kkt_factorize + timer:Elapsed()
end

-- Solves KKT system. If an iterative method is used, @tol is the required
-- tolerance for the residual in (2) as specified above.
function KKTSolver:Solve(a, b, tol, x, y, info)
    local timer = Ipx.Timer.new()
    self:_Solve(a, b, tol, x, y, info)
    info.time_kkt_solve = info.time_kkt_solve + timer:Elapsed()
end

-- If an iterative method is used, returns the # iterations in all Solve()
-- calls since the last call to Factorize().
function KKTSolver:iter() return self:_iter() end

-- If a basis matrix is maintained, returns the # basis changes in the last
-- call to Factorize(). Otherwise returns 0.
function KKTSolver:basis_changes() return self:_basis_changes() end

-- If a basis matrix is maintained, returns it. Otherwise returns nil.
function KKTSolver:basis() return self:_basis() end

function KKTSolver:_basis_changes() return 0 end
function KKTSolver:_basis() return nil end
