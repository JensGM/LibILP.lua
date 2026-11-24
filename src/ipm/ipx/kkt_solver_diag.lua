-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/kkt_solver_diag.cc and kkt_solver_diag.h, HiGHS 1.16.0. MIT licence.
--
-- KKTSolverDiag implements a KKT solver that applies the Conjugate Residuals
-- method with diagonal preconditioning to the normal equations. If the (1,1)
-- block of the KKT matrix is not positive definite, regularization is applied.
--
-- In the call to Factorize() @iterate is allowed to be NULL, in which case the
-- (1,1) block of the KKT matrix is the identity matrix.
-- Needs kkt_solver, normal_matrix, diagonal_precond, conjugate_residuals and model.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local sqrt, huge = math.sqrt, math.huge
local vecNew = H.vecNew

local KKTSolverDiag = setmetatable({}, { __index = Ipx.KKTSolver })
KKTSolverDiag.__index = KKTSolverDiag
Ipx.KKTSolverDiag = KKTSolverDiag

function KKTSolverDiag.new(control, model)
    local m = model:rows()
    local n = model:cols()
    return setmetatable({
        control_ = control,
        model_ = model,
        normal_matrix_ = Ipx.NormalMatrix.new(model),
        precond_ = Ipx.DiagonalPrecond.new(model),
        W_ = vecNew(m + n, 0.0), -- diagonal matrix in AI*W*AI'
        resscale_ = vecNew(m, 0.0), -- residual scaling factors for CR termination test
        factorized_ = false, -- KKT matrix factorized?
        maxiter_ = -1,
        iter_ = 0, -- # CR iterations since last Factorize()
    }, KKTSolverDiag)
end

function KKTSolverDiag:maxiter(new_maxiter)
    if new_maxiter == nil then return self.maxiter_ end
    self.maxiter_ = new_maxiter
end

function KKTSolverDiag:_iter() return self.iter_ end

function KKTSolverDiag:_Factorize(pt, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local W_ = self.W_
    self.iter_ = 0
    self.factorized_ = false

    if pt then
        local xl = pt:xl()
        local xu = pt:xu()
        local zl = pt:zl()
        local zu = pt:zu()

        -- Build matrix W for AI*W*AI'. For free variables set W[j] to
        -- 1.0/regval, where regval is a regularization value. regval is chosen
        -- as the minimum of the complementarity measure mu and the smallest
        -- nonzero diagonal entry of the (1,1) block of the KKT matrix.
        local regval = pt:mu()
        for j = 0, n + m - 1 do
            local g = zl[j] / xl[j] + zu[j] / xu[j]
            if g ~= 0.0 and g < regval then regval = g end
            W_[j] = 1.0 / g -- infinity if g is zero
        end
        for j = 0, n + m - 1 do
            if W_[j] == huge or W_[j] == -huge then W_[j] = 1.0 / regval end
        end
    else
        for j = 0, W_.n - 1 do W_[j] = 1.0 end
    end

    -- Residual scaling factors for termination test of CR method (see below).
    for i = 0, m - 1 do self.resscale_[i] = 1.0 / sqrt(W_[n + i]) end

    -- Build normal matrix and preconditioner.
    self.normal_matrix_:Prepare(W_)
    self.precond_:Factorize(W_, info)
    if info.errflag ~= 0 then return end
    self.factorized_ = true
end

-- Reduces the KKT system
--
--   [ W^{-1}  AI' ] (x) = (a) + (res)
--   [ AI       0  ] (y)   (b)   ( 0 )
--
-- to normal equations
--
--   C * y := (AI*W*AI') * y = -b + AI*W*(a+res)
--
-- and solves by the CR method. The solution to the KKT system is recovered so
-- that the first n entries of res are zero. Therefore the residual in the
-- normal equations is W[B]*res[B], where B is the slack basis. By multiplying
-- by resscale, the CR method termination criterion tests the condition required
-- from the KKT solver (see kkt_solver.h).
function KKTSolverDiag:_Solve(a, b, tol, x, y, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local AI = self.model_:AI()
    local Ap, Ai, Ax = AI.colptr_, AI.rowidx_, AI.values_
    local W_ = self.W_

    -- Compose right-hand side AI*W*a-b.
    local rhs = vecNew(b.n, 0.0)
    for i = 0, b.n - 1 do rhs[i] = -b[i] end
    for j = 0, n + m - 1 do Ipx.ScatterColumn(AI, j, W_[j] * a[j], rhs) end

    -- Solve normal equations.
    for i = 0, y.n - 1 do y[i] = 0.0 end
    self.normal_matrix_:reset_time()
    self.precond_:reset_time()
    local cr = Ipx.ConjugateResiduals.new(self.control_)
    cr:Solve(self.normal_matrix_, self.precond_, rhs, tol, self.resscale_, self.maxiter_, y)
    info.errflag = cr:errflag()
    info.kktiter1 = info.kktiter1 + cr:iter()
    info.time_cr1 = info.time_cr1 + cr:time()
    info.time_cr1_AAt = info.time_cr1_AAt + self.normal_matrix_:time()
    info.time_cr1_pre = info.time_cr1_pre + self.precond_:time()
    self.iter_ = self.iter_ + cr:iter()

    -- Recover solution to KKT system.
    for i = 0, m - 1 do x[n + i] = b[i] end
    for j = 0, n - 1 do
        local aty = Ipx.DotColumn(AI, j, y)
        x[j] = W_[j] * (a[j] - aty)
        for p = Ap[j], Ap[j + 1] - 1 do
            local i = Ai[p]
            x[n + i] = x[n + i] - x[j] * Ax[p]
        end
    end
end
