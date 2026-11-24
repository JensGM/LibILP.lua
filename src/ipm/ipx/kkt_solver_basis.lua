-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/kkt_solver_basis.cc and kkt_solver_basis.h, HiGHS 1.16.0. MIT licence.
--
-- KKTSolverBasis implements a KKT solver using the CR method with basis
-- preconditioning. Maintaining a basis matrix allows to remove degenerate
-- variables from the optimization process. This technique is applied in
-- Factorize() if parameter ipm_drop_primal or ipm_drop_dual is positive.
--
-- In the call to Factorize() @iterate must not be NULL.
-- Needs basis, kkt_solver, splitted_normal_matrix, conjugate_residuals,
-- maxvolume and indexed_vector.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, huge = math.abs, math.huge
local INFINITY = huge
local vec, vecNew, vecPush, vecPop = H.vec, H.vecNew, H.vecPush, H.vecPop

local KKTSolverBasis = setmetatable({}, { __index = Ipx.KKTSolver })
KKTSolverBasis.__index = KKTSolverBasis
Ipx.KKTSolverBasis = KKTSolverBasis

-- DropPrimal() and DropDual() do not choose entries as pivots that are <=
-- kPivotZeroTol.
KKTSolverBasis.kPivotZeroTol = 1e-7
local kPivotZeroTol = KKTSolverBasis.kPivotZeroTol

-- Constructor wraps a Basis object into a KKTSolverBasis object. The basis
-- must have been initialized to a starting basis and must be valid as long
-- as the KKT solver is used. Its associated model defines the LP data.
function KKTSolverBasis.new(control, basis)
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    return setmetatable({
        control_ = control,
        model_ = model,
        basis_ = basis,
        splitted_normal_matrix_ = Ipx.SplittedNormalMatrix.new(model),
        colscale_ = vecNew(n + m, 0.0), -- interior point column scaling factors
        factorized_ = false, -- preconditioner prepared?
        maxiter_ = -1,
        iter_ = 0,
        basis_changes_ = 0,
    }, KKTSolverBasis)
end

function KKTSolverBasis:maxiter(new_maxiter)
    if new_maxiter == nil then return self.maxiter_ end
    self.maxiter_ = new_maxiter
end

function KKTSolverBasis:_iter() return self.iter_ end
function KKTSolverBasis:_basis_changes() return self.basis_changes_ end
function KKTSolverBasis:_basis() return self.basis_ end

function KKTSolverBasis:_Factorize(iterate, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local control_, basis_, colscale_ = self.control_, self.basis_, self.colscale_
    info.errflag = 0
    self.factorized_ = false
    self.iter_ = 0
    self.basis_changes_ = 0

    for j = 0, n + m - 1 do colscale_[j] = iterate:ScalingFactor(j) end

    -- Remove degenerate variables unless the primal objective is smaller than
    -- the dual objective. In the latter case the model might be infeasible or
    -- unbounded. In order not to affect an infeasibility test in the IPM (not
    -- yet implemented) we do not remove variables if the model looks
    -- infeasible.
    if iterate:pobjective() >= iterate:dobjective() then
        self:DropPrimal(iterate, info)
        if info.errflag ~= 0 then return end
        self:DropDual(iterate, info)
        if info.errflag ~= 0 then return end
    end

    -- Run maxvolume ("Russian algorithm").
    local maxvol = Ipx.Maxvolume.new(control_)
    if control_:update_heuristic() == 0 then
        info.errflag = maxvol:RunSequential(colscale_, basis_)
    else
        info.errflag = maxvol:RunHeuristic(colscale_, basis_)
    end
    info.updates_ipm = info.updates_ipm + maxvol:updates()
    info.time_maxvol = info.time_maxvol + maxvol:time()
    self.basis_changes_ = self.basis_changes_ + maxvol:updates()
    if info.errflag ~= 0 then return end

    -- Refactorize and build preconditioned normal matrix.
    if not basis_:FactorizationIsFresh() then
        info.errflag = basis_:Factorize()
        if info.errflag ~= 0 then return end
    end
    self.splitted_normal_matrix_:Prepare(basis_, colscale_)

    self.factorized_ = true
end

-- Reduces the KKT system to preconditioned normal equations while taking free
-- variables (which must be basic) into account. See [1, Section 6.4].
--
-- [1] L. Schork, "Basis Preconditioning in Interior Point Methods", PhD thesis
--     (2018)
function KKTSolverBasis:_Solve(a, b, tol, x, y, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local AI = self.model_:AI()
    local basis_, colscale_ = self.basis_, self.colscale_
    local BASIC, NONBASIC, BASIC_FREE = Ipx.Basis.BASIC, Ipx.Basis.NONBASIC, Ipx.Basis.BASIC_FREE
    local DotColumn, ScatterColumn = Ipx.DotColumn, Ipx.ScatterColumn
    local rhs = vecNew(m, 0.0) -- unpermuted right-hand side
    local work = vecNew(m, 0.0)
    info.errflag = 0

    -- Compute work = inverse(B')*v, where v[p] = a[basis[p]] if variable
    -- basis[p] is free, and v[p] = 0 otherwise.
    local num_free = 0
    for p = 0, m - 1 do
        local j = basis_:at(p)
        if basis_:StatusOf(j) == BASIC_FREE then
            work[p] = a[j]
            num_free = num_free + 1
        end
    end
    if num_free > 0 then basis_:SolveDense(work, work, "T") end

    -- Compute rhs = inverse(B)*(N*D2[nonbasic]*(a[nonbasic]-N'*work)).
    if num_free > 0 then
        for j = 0, n + m - 1 do
            if basis_:StatusOf(j) == NONBASIC then
                local d2 = colscale_[j] * colscale_[j]
                local alpha = a[j] - DotColumn(AI, j, work)
                alpha = alpha * d2
                ScatterColumn(AI, j, alpha, rhs)
            end
        end
    else
        for j = 0, n + m - 1 do
            if basis_:StatusOf(j) == NONBASIC then
                local d2 = colscale_[j] * colscale_[j]
                local alpha = d2 * a[j]
                ScatterColumn(AI, j, alpha, rhs)
            end
        end
    end
    basis_:SolveDense(rhs, rhs, "N")

    -- Compute work = inverse(B)*b.
    basis_:SolveDense(b, work, "N")

    -- Build rhs[p] = (rhs[p]-work[p])/D[j] + D[j]*a[j], where j = basis[p]
    -- is not a free variable, and rhs[p] = 0 otherwise.
    for p = 0, m - 1 do
        local j = basis_:at(p)
        if basis_:StatusOf(j) == BASIC then
            local d = colscale_[j]
            rhs[p] = (rhs[p] - work[p]) / d + a[j] * d
        else
            rhs[p] = 0.0
        end
    end

    -- Build permuted rhs in work.
    local colperm = self.splitted_normal_matrix_:colperm()
    for k = 0, m - 1 do work[k] = rhs[colperm[k]] end

    -- Solve normal equations.
    self.splitted_normal_matrix_:reset_time()
    local lhs = rhs -- don't need rhs any more
    for k = 0, m - 1 do lhs[k] = 0.0 end
    local cr = Ipx.ConjugateResiduals.new(self.control_)
    cr:Solve(self.splitted_normal_matrix_, work, tol, nil, self.maxiter_, lhs)
    if (cr:errflag() == H.IPX_ERROR_cr_matrix_not_posdef or cr:errflag() == H.IPX_ERROR_cr_iter_limit) and
        self.splitted_normal_matrix_:useExtendedPrecision() then
        -- Restart the recurrence; its earlier products used double precision.
        info.kktiter2 = info.kktiter2 + cr:iter()
        info.time_cr2 = info.time_cr2 + cr:time()
        self.iter_ = self.iter_ + cr:iter()
        for k = 0, m - 1 do lhs[k] = 0.0 end
        cr:Solve(self.splitted_normal_matrix_, work, tol, nil, self.maxiter_, lhs)
    end
    info.errflag = cr:errflag()
    info.kktiter2 = info.kktiter2 + cr:iter()
    info.time_cr2 = info.time_cr2 + cr:time()
    info.time_cr2_NNt = info.time_cr2_NNt + self.splitted_normal_matrix_:time_NNt()
    info.time_cr2_B = info.time_cr2_B + self.splitted_normal_matrix_:time_B()
    info.time_cr2_Bt = info.time_cr2_Bt + self.splitted_normal_matrix_:time_Bt()
    self.iter_ = self.iter_ + cr:iter()

    -- Permute back solution to normal equations.
    for k = 0, m - 1 do y[colperm[k]] = lhs[k] end

    -- Recover dual solution to KKT system.
    for p = 0, m - 1 do
        local j = basis_:at(p)
        if basis_:StatusOf(j) == BASIC then
            y[p] = y[p] / colscale_[j]
        else
            y[p] = a[j] -- slot in solution to free basic variable
        end
    end
    basis_:SolveDense(y, y, "T")

    -- Compute x[nonbasic] and work = b - N*x[nonbasic].
    for i = 0, b.n - 1 do work[i] = b[i] end
    for j = 0, n + m - 1 do
        local xj = 0.0
        if basis_:StatusOf(j) == NONBASIC then
            xj = a[j] - DotColumn(AI, j, y)
            xj = xj * (colscale_[j] * colscale_[j])
            ScatterColumn(AI, j, -xj, work)
        end
        x[j] = xj
    end

    -- Compute x[basic].
    basis_:SolveDense(work, work, "N")
    for p = 0, m - 1 do x[basis_:at(p)] = work[p] end
end

-- Processes basic variables that are close to a bound by either pivoting
-- them out of the basis or making them "implied"; i.e. the dual is fixed at
-- its current value and the variable is treated as free by the interior
-- point solver. After the LP solve finished, the primal is set to its
-- bound.
function KKTSolverBasis:DropPrimal(iterate, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local basis_, colscale_ = self.basis_, self.colscale_
    local xl = iterate:xl()
    local xu = iterate:xu()
    local zl = iterate:zl()
    local zu = iterate:zu()
    local btran, row = Ipx.IndexedVector.new(m), Ipx.IndexedVector.new(n + m)
    local drop_primal = self.control_:ipm_drop_primal()
    local volume_tol = 2.0
    info.errflag = 0

    local candidates = vec()
    for p = 0, m - 1 do
        local jb = basis_:at(p)
        if basis_:StatusOf(jb) == Ipx.Basis.BASIC then -- ignore free variables
            local xj, zj -- choose which bound is nearer
            if xl[jb] <= xu[jb] then
                xj = xl[jb]
                zj = zl[jb]
            else
                xj = xu[jb]
                zj = zu[jb]
            end
            if xj < 0.01 * zj and xj <= drop_primal then vecPush(candidates, jb) end
        end
    end
    if candidates.n == 0 then return end

    -- Maintain a copy of the inverse scaling factors of basic variables for
    -- faster access.
    local invscale_basic = vecNew(m, 0.0)
    for p = 0, m - 1 do
        local j = basis_:at(p)
        invscale_basic[p] = 1.0 / colscale_[j]
    end

    while candidates.n > 0 do
        local jb = candidates[candidates.n - 1]
        local p = basis_:PositionOf(jb)
        -- Pivot jb out of the basis if the volume increase sufficiently.
        local s = invscale_basic[p]
        basis_:TableauRow(jb, btran, row, true)
        local jmax = -1
        local vmax = volume_tol
        Ipx.for_each_nonzero(row, function(j, pivot)
            pivot = abs(pivot)
            if pivot > kPivotZeroTol then
                local v = pivot * colscale_[j] * s
                if v > vmax then
                    vmax = v
                    jmax = j
                end
            end
        end)
        local retry = false
        if jmax >= 0 then
            -- Pivot jb out of the basis.
            local pivot = row.elements_[jmax]
            -- (debug output if |pivot| < 1e-3)
            local exchanged
            info.errflag, exchanged = basis_:ExchangeIfStable(jb, jmax, pivot, 1)
            if info.errflag ~= 0 then return end
            if not exchanged then
                retry = true -- factorization was unstable, try again
            else
                invscale_basic[p] = 1.0 / colscale_[jmax]
                info.updates_ipm = info.updates_ipm + 1
                self.basis_changes_ = self.basis_changes_ + 1
            end
        else
            -- Make variable jb "implied" at a bound.
            if zl[jb] / xl[jb] > zu[jb] / xu[jb] then
                iterate:make_implied_lb(jb)
            else
                iterate:make_implied_ub(jb)
            end
            basis_:FreeBasicVariable(jb)
            invscale_basic[p] = 0.0
            colscale_[jb] = INFINITY
            info.primal_dropped = info.primal_dropped + 1
        end
        if not retry then vecPop(candidates) end
    end
end

-- Processes nonbasic variables whose dual is close to zero by either
-- pivoting them into the basis or "fixing" the primal; i.e. the variable is
-- removed from optimization and the primal remains at its current value.
-- The dual is set to zero.
function KKTSolverBasis:DropDual(iterate, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local basis_, colscale_ = self.basis_, self.colscale_
    local xl = iterate:xl()
    local xu = iterate:xu()
    local zl = iterate:zl()
    local zu = iterate:zu()
    local ftran = Ipx.IndexedVector.new(m)
    local drop_dual = self.control_:ipm_drop_dual()
    local volume_tol = 2.0
    info.errflag = 0

    local candidates = vec()
    for jn = 0, n + m - 1 do
        if basis_:StatusOf(jn) == Ipx.Basis.NONBASIC then
            local xj, zj
            if zl[jn] >= zu[jn] then -- choose larger dual variable
                xj = xl[jn]
                zj = zl[jn]
            else
                xj = xu[jn]
                zj = zu[jn]
            end
            if zj < 0.01 * xj and zj <= drop_dual then vecPush(candidates, jn) end
        end
    end
    if candidates.n == 0 then return end

    -- Maintain a copy of the inverse scaling factors of basic variables for
    -- faster access.
    local invscale_basic = vecNew(m, 0.0)
    for p = 0, m - 1 do
        local j = basis_:at(p)
        invscale_basic[p] = 1.0 / colscale_[j]
    end

    while candidates.n > 0 do
        H.tick() -- (the port's yield point)
        local jn = candidates[candidates.n - 1]
        -- Pivot jn into the basis if volume increases sufficiently.
        local s = colscale_[jn]
        basis_:SolveForUpdate(jn, ftran)
        local pmax = -1
        local vmax = volume_tol
        Ipx.for_each_nonzero(ftran, function(p, pivot)
            pivot = abs(pivot)
            if pivot > kPivotZeroTol then
                local v = pivot * invscale_basic[p] * s
                if v > vmax then
                    vmax = v
                    pmax = p
                end
            end
        end)
        local retry = false
        if pmax >= 0 then
            local pivot = ftran.elements_[pmax]
            -- (debug output if |pivot| < 1e-3)
            local jb = basis_:at(pmax)
            -- Pivot jn into the basis.
            local exchanged
            info.errflag, exchanged = basis_:ExchangeIfStable(jb, jn, pivot, -1)
            if info.errflag ~= 0 then return end
            if not exchanged then
                retry = true -- factorization was unstable, try again
            else
                invscale_basic[pmax] = 1.0 / colscale_[jn]
                info.updates_ipm = info.updates_ipm + 1
                self.basis_changes_ = self.basis_changes_ + 1
            end
        else
            -- Make variable jn "fixed" at its current value.
            iterate:make_fixed(jn)
            basis_:FixNonbasicVariable(jn)
            colscale_[jn] = 0.0
            info.dual_dropped = info.dual_dropped + 1
        end
        if not retry then vecPop(candidates) end
    end
end
