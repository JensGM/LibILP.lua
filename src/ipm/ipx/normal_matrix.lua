-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/normal_matrix.cc and normal_matrix.h, HiGHS 1.16.0. MIT licence.
--
-- NormalMatrix provides matrix-vector operations with the matrix
--
--   AI*W*AI',
--
-- where AI is the m-by-(n+m) matrix defined by the model, and W is a diagonal
-- (weight) matrix defined by the user.
--
-- Only the method that HiGHS compiles (MATVECMETHOD 1, one pass over A) is
-- ported.
-- Needs linear_operator, model, timer and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable

local NormalMatrix = setmetatable({}, { __index = Ipx.LinearOperator })
NormalMatrix.__index = NormalMatrix
Ipx.NormalMatrix = NormalMatrix

-- Constructor stores a reference to the model. No data is copied. The model
-- must be valid as long as the object is used.
function NormalMatrix.new(model)
    return setmetatable({ model_ = model, W_ = nil, prepared_ = false, time_ = 0.0 }, NormalMatrix)
end

-- Prepares normal matrix for subsequent calls to Apply(). If W is not NULL,
-- then W must hold n+m entries. No data is copied. The array must be valid
-- in each subsequent call to Apply(). If W is NULL, then the first n
-- entries are assumed 1.0 and the last m entries are assumed 0.0.
function NormalMatrix:Prepare(W)
    self.W_ = W
    self.prepared_ = true
end

-- Returns computation time for calls to Apply() since last reset_time().
function NormalMatrix:time() return self.time_ end
function NormalMatrix:reset_time() self.time_ = 0.0 end

function NormalMatrix:_Apply(rhs, lhs, want_dot)
    local model_ = self.model_
    local m = model_:rows()
    local n = model_:cols()
    local AI = model_:AI()
    local Ap, Ai, Ax = AI.colptr_, AI.rowidx_, AI.values_
    local W_ = self.W_
    local timer = Ipx.Timer.new()

    if W_ then
        for i = 0, m - 1 do lhs[i] = rhs[i] * W_[n + i] end
        for j = 0, n - 1 do
            local begin, end_ = Ap[j], Ap[j + 1]
            local d = 0.0
            for p = begin, end_ - 1 do d = d + rhs[Ai[p]] * Ax[p] end
            d = d * W_[j]
            for p = begin, end_ - 1 do
                local i = Ai[p]
                lhs[i] = lhs[i] + d * Ax[p]
            end
        end
    else
        for i = 0, lhs.n - 1 do lhs[i] = 0.0 end
        for j = 0, n - 1 do
            local begin, end_ = Ap[j], Ap[j + 1]
            local d = 0.0
            for p = begin, end_ - 1 do d = d + rhs[Ai[p]] * Ax[p] end
            for p = begin, end_ - 1 do
                local i = Ai[p]
                lhs[i] = lhs[i] + d * Ax[p]
            end
        end
    end
    local rhs_dot_lhs
    if want_dot then rhs_dot_lhs = Ipx.Dot(rhs, lhs) end
    self.time_ = self.time_ + timer:Elapsed()
    return rhs_dot_lhs
end
