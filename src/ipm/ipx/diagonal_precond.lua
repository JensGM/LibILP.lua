-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/diagonal_precond.cc and diagonal_precond.h, HiGHS 1.16.0. MIT licence.
--
-- DiagonalPrecond provides inverse operations with the diagonal matrix
--
--   diag(AI*W*AI').                                (1)
--
-- Here AI is the m-by-(n+m) matrix defined by the model, and W is a diagonal
-- (weight) matrix that is provided by the user.
-- Needs linear_operator, model and timer.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable

local DiagonalPrecond = setmetatable({}, { __index = Ipx.LinearOperator })
DiagonalPrecond.__index = DiagonalPrecond
Ipx.DiagonalPrecond = DiagonalPrecond

-- Constructor stores a reference to the model. No data is copied. The model
-- must be valid as long as the preconditioner is used.
function DiagonalPrecond.new(model)
    return setmetatable({
        model_ = model,
        factorized_ = false, -- preconditioner factorized?
        diagonal_ = H.vecNew(model:rows(), 0.0), -- diagonal of normal matrix
        time_ = 0.0,
    }, DiagonalPrecond)
end

-- Factorizes the preconditioner. W must either hold n+m entries, or be
-- NULL, in which case the first n entries are assumed 1.0 and the last
-- m entries are assumed 0.0.
function DiagonalPrecond:Factorize(W, info)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local AI = self.model_:AI()
    local Ap, Ai, Ax = AI.colptr_, AI.rowidx_, AI.values_
    local diagonal_ = self.diagonal_

    self.factorized_ = false

    -- Build diagonal of normal matrix.
    if W then
        for i = 0, m - 1 do diagonal_[i] = W[n + i] end
        for j = 0, n - 1 do
            local w = W[j]
            for p = Ap[j], Ap[j + 1] - 1 do
                local i = Ai[p]
                diagonal_[i] = diagonal_[i] + Ax[p] * w * Ax[p]
            end
        end
    else
        for i = 0, diagonal_.n - 1 do diagonal_[i] = 0.0 end -- rightmost m columns have weight zero
        for j = 0, n - 1 do
            for p = Ap[j], Ap[j + 1] - 1 do
                local i = Ai[p]
                diagonal_[i] = diagonal_[i] + Ax[p] * Ax[p]
            end
        end
    end
    self.factorized_ = true
end

-- Returns computation time for calls to Apply() since last reset_time().
function DiagonalPrecond:time() return self.time_ end
function DiagonalPrecond:reset_time() self.time_ = 0.0 end

function DiagonalPrecond:_Apply(rhs, lhs, want_dot)
    local m = self.model_:rows()
    local diagonal_ = self.diagonal_
    local rldot = 0.0
    local timer = Ipx.Timer.new()
    for i = 0, m - 1 do
        lhs[i] = rhs[i] / diagonal_[i]
        rldot = rldot + lhs[i] * rhs[i]
    end
    self.time_ = self.time_ + timer:Elapsed()
    if want_dot then return rldot end
end
