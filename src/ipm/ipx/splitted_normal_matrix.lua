-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/splitted_normal_matrix.cc and splitted_normal_matrix.h, HiGHS 1.16.0. MIT licence.
--
-- SplittedNormalMatrix provides matrix-vector products with
--
--   C = inv(B)*AI*AI'*inv(B') = I + inv(B)*N*N'*inv(B'),
--
-- where AI is the m-by-(n+m) matrix defined by the model and [B N] is the
-- partitioning of AI into basic and nonbasic columns defined by the basis.
-- The columns of B and N are scaled by the interior point scaling factors
-- provided in the call to Prepare().
--
-- When a variable has status BASIC_FREE, the row and column of C become a unit
-- vector. When a variable has status NONBASIC_FIXED, it is dropped from N.
-- Needs basis, linear_operator, model, sparse_matrix, timer, utils and
-- util/HighsCDouble.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local vec, vecNew, vecClear, vecPush = H.vec, H.vecNew, H.vecClear, H.vecPush

local SplittedNormalMatrix = setmetatable({}, { __index = Ipx.LinearOperator })
SplittedNormalMatrix.__index = SplittedNormalMatrix
Ipx.SplittedNormalMatrix = SplittedNormalMatrix

-- Accumulate each triangular solve in double-double precision.
-- (x is a vector of HighsCDouble)
local function PreciseSolve(A, x, transpose, lower, unit)
    local HighsCDouble = H.HighsCDouble
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    local ncols = A:cols()
    local forward = transpose ~= lower
    for step = 0, ncols - 1 do
        local j = forward and step or ncols - 1 - step
        local begin = Ap[j] + ((lower and not unit) and 1 or 0)
        local end_ = Ap[j + 1] - ((not lower and not unit) and 1 or 0)
        local diagonal = lower and begin - 1 or end_
        if transpose then
            local sum = HighsCDouble.new(0)
            for k = begin, end_ - 1 do sum:add(x[Ai[k]] * Ax[k]) end
            x[j]:sub(sum)
        end
        if not unit then x[j]:div(Ax[diagonal]) end
        if not transpose then
            for k = begin, end_ - 1 do x[Ai[k]]:sub(x[j] * Ax[k]) end
        end
    end
end

-- Constructor stores a reference to the model. No data is copied. The model
-- must be valid as long as the object is used.
function SplittedNormalMatrix.new(model)
    local m = model:rows()
    return setmetatable({
        model_ = model,
        L_ = Ipx.SparseMatrix.new(), -- lower triangular factor without unit diagonal
        U_ = Ipx.SparseMatrix.new(), -- upper triangular factor with scaled columns
        N_ = Ipx.SparseMatrix.new(), -- N with scaled columns and permuted row indices
        free_positions_ = vec(), -- positions corresponding to free vars
        colperm_ = vecNew(m, 0), -- column permutation from LU factor
        rowperm_inv_ = vecNew(m, 0), -- inverse row permutation from LU factor
        work_ = vecNew(m, 0.0), -- size m workspace
        precise_ = false, -- retain precision after roundoff failure
        prepared_ = false, -- operator prepared?
        time_B_ = 0.0, -- time solves with B
        time_Bt_ = 0.0, -- time solves with B'
        time_NNt_ = 0.0, -- time matrix-vector products with NN'
    }, SplittedNormalMatrix)
end

-- Prepares object for subsequent calls to Apply(). @colscale must hold n+m
-- scaling factors for the columns of AI. The scaling factors are copied.
function SplittedNormalMatrix:Prepare(basis, colscale)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local AI = self.model_:AI()
    local BASIC, NONBASIC, BASIC_FREE = Ipx.Basis.BASIC, Ipx.Basis.NONBASIC, Ipx.Basis.BASIC_FREE

    self.prepared_ = false
    self.N_:clear() -- deallocate old memory

    basis:GetLuFactors(self.L_, self.U_, self.rowperm_inv_, self.colperm_)
    self.rowperm_inv_ = Ipx.InversePerm(self.rowperm_inv_)
    local colperm_ = self.colperm_

    -- Scale columns of U.
    for k = 0, m - 1 do
        local p = colperm_[k]
        local j = basis:at(p)
        -- Nothing to do for BASIC_FREE variables.
        if basis:StatusOf(j) == BASIC then
            local d = colscale[j]
            Ipx.ScaleColumn(self.U_, k, d)
        end
    end

    -- Build N with permuted row indices.
    local nonbasic_vars = vec()
    for j = 0, n + m - 1 do
        if basis:StatusOf(j) == NONBASIC then vecPush(nonbasic_vars, j) end
    end
    self.N_ = Ipx.CopyColumns(AI, nonbasic_vars)
    Ipx.PermuteRows(self.N_, self.rowperm_inv_)

    -- Scale columns of N.
    for k = 0, nonbasic_vars.n - 1 do
        local j = nonbasic_vars[k]
        local d = colscale[j]
        Ipx.ScaleColumn(self.N_, k, d)
    end

    -- Build list of free variables.
    vecClear(self.free_positions_)
    for k = 0, m - 1 do
        local p = colperm_[k]
        local j = basis:at(p)
        if basis:StatusOf(j) == BASIC_FREE then vecPush(self.free_positions_, k) end
    end
    self.prepared_ = true
end

-- Return true only when upgrading, so the caller retries at most once.
function SplittedNormalMatrix:useExtendedPrecision()
    if self.precise_ then return false end
    self.precise_ = true
    return true
end

-- Returns the column permutation from the LU factorization of the basis
-- matrix. The permutation was stored in the object by Prepare().
function SplittedNormalMatrix:colperm() return self.colperm_ end

-- Returns computation times for operations since last call to reset_time().
function SplittedNormalMatrix:time_B() return self.time_B_ end
function SplittedNormalMatrix:time_Bt() return self.time_Bt_ end
function SplittedNormalMatrix:time_NNt() return self.time_NNt_ end

function SplittedNormalMatrix:reset_time()
    self.time_B_ = 0.0
    self.time_Bt_ = 0.0
    self.time_NNt_ = 0.0
end

function SplittedNormalMatrix:_Apply(rhs, lhs, want_dot)
    if self.precise_ then return self:ApplyPrecise(rhs, lhs, want_dot) end
    local timer = Ipx.Timer.new()
    local work_ = self.work_

    -- Compute work = inverse(B') * rhs.
    for i = 0, rhs.n - 1 do work_[i] = rhs[i] end
    timer:Reset()
    Ipx.BackwardSolve(self.L_, self.U_, work_)
    self.time_Bt_ = self.time_Bt_ + timer:Elapsed()

    -- Compute lhs = N*N' * work.
    for i = 0, lhs.n - 1 do lhs[i] = 0.0 end
    timer:Reset()
    Ipx.AddNormalProduct(self.N_, nil, work_, lhs)
    self.time_NNt_ = self.time_NNt_ + timer:Elapsed()

    -- Compute lhs := inverse(B) * lhs.
    timer:Reset()
    Ipx.ForwardSolve(self.L_, self.U_, lhs)
    self.time_B_ = self.time_B_ + timer:Elapsed()

    for i = 0, lhs.n - 1 do lhs[i] = lhs[i] + rhs[i] end
    local free_positions_ = self.free_positions_
    for k = 0, free_positions_.n - 1 do lhs[free_positions_[k]] = 0.0 end
    if want_dot then return Ipx.Dot(rhs, lhs) end
end

function SplittedNormalMatrix:ApplyPrecise(rhs, lhs, want_dot)
    local HighsCDouble = H.HighsCDouble
    local timer = Ipx.Timer.new()
    local m = rhs.n
    local w, z = vecNew(m, 0), vecNew(m, 0)
    for i = 0, m - 1 do
        w[i] = HighsCDouble.new(rhs[i])
        z[i] = HighsCDouble.new(0.0)
    end
    timer:Reset()
    PreciseSolve(self.U_, w, true, false, false)
    PreciseSolve(self.L_, w, true, true, true)
    self.time_Bt_ = self.time_Bt_ + timer:Elapsed()

    timer:Reset()
    local energy = HighsCDouble.new(0)
    local N_ = self.N_
    local Np, Ni, Nx = N_.colptr_, N_.rowidx_, N_.values_
    for j = 0, N_:cols() - 1 do
        local d = HighsCDouble.new(0)
        for k = Np[j], Np[j + 1] - 1 do d:add(w[Ni[k]] * Nx[k]) end
        -- Accumulation can leave cancelling high/low parts; normalize
        -- before multiplying two HighsCDouble values.
        d:renormalize()
        energy:add(d * d)
        for k = Np[j], Np[j + 1] - 1 do z[Ni[k]]:add(d * Nx[k]) end
    end
    self.time_NNt_ = self.time_NNt_ + timer:Elapsed()

    timer:Reset()
    PreciseSolve(self.L_, z, false, true, true)
    PreciseSolve(self.U_, z, false, false, false)
    self.time_B_ = self.time_B_ + timer:Elapsed()

    for i = 0, m - 1 do
        lhs[i] = (z[i] + rhs[i]):double()
        energy:add(HighsCDouble.new(rhs[i]) * rhs[i])
    end
    local free_positions_ = self.free_positions_
    for k = 0, free_positions_.n - 1 do lhs[free_positions_[k]] = 0.0 end
    if want_dot then return energy:double() end
end
