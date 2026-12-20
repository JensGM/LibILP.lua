-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/KrylovMethodsIpm.cpp and KrylovMethodsIpm.h, HiGHS 1.16.0. MIT licence.
--
-- IpmMatrix.new(), IpmFactor.new(N), NeDiagPrec.new(): AbstractMatrix objects
-- (an apply(x) method) for Hipo.Gmres and Hipo.Cg. A is a HighsSparseMatrix.
local H = LibILP.highs
local Hipo = H.Hipo

local vecNew = H.vecNew

-- Class to perform matrix-vector products with ipm matrix
local IpmMatrix = setmetatable({}, { __index = Hipo.AbstractMatrix })
IpmMatrix.__index = IpmMatrix
Hipo.IpmMatrix = IpmMatrix

function IpmMatrix.new() return setmetatable({ A_ = nil, scaling_ = nil, use_as_ = false }, IpmMatrix) end

function IpmMatrix:reset(A, scaling, use_as)
    self.A_ = A
    self.scaling_ = scaling
    self.use_as_ = use_as and true or false
end

function IpmMatrix:apply(x)
    local A_, scaling_ = self.A_, self.scaling_
    local n = A_.num_col_
    local m = A_.num_row_

    if self.use_as_ then
        -- compute [y_1; y_2] = [-Theta^-1 * x_1 + A^T * x_2; A * x_1]

        -- split x
        local x_1 = vecNew(n, 0.0)
        for i = 0, n - 1 do x_1[i] = x[i] end
        local x_2 = vecNew(x.n - n, 0.0)
        for i = 0, x.n - n - 1 do x_2[i] = x[n + i] end

        local y_1 = vecNew(n, 0.0)
        local y_2 = vecNew(m, 0.0)

        -- y_1 = A^T * x_2
        A_:alphaProductPlusY(1.0, x_2, y_1, true)

        -- y_1 -= Theta^-1 * x_1
        for i = 0, n - 1 do y_1[i] = y_1[i] - scaling_[i] * x_1[i] end

        -- y_2 = A * x_1
        A_:alphaProductPlusY(1.0, x_1, y_2)

        -- put result back into x
        for i = 0, n - 1 do x[i] = y_1[i] end
        for i = 0, m - 1 do x[n + i] = y_2[i] end
        for i = n + m, x.n - 1 do x[i] = nil end
        x.n = n + m
    else
        -- compute A * Theta * A^T * x

        local w = vecNew(n, 0.0)

        -- w = A^T * x
        A_:alphaProductPlusY(1.0, x, w, true)

        -- w = Theta * w
        for i = 0, n - 1 do w[i] = w[i] / scaling_[i] end

        -- x = A * w
        A_:alphaProductPlusY(1.0, w, x)
    end
end

-- Class to perform solves with the ipm factorisation
local IpmFactor = setmetatable({}, { __index = Hipo.AbstractMatrix })
IpmFactor.__index = IpmFactor
Hipo.IpmFactor = IpmFactor

function IpmFactor.new(N) return setmetatable({ N_ = N }, IpmFactor) end
function IpmFactor:apply(x) self.N_:solve(x) end

-- Class to apply diagonal preconditioner
local NeDiagPrec = setmetatable({}, { __index = Hipo.AbstractMatrix })
NeDiagPrec.__index = NeDiagPrec
Hipo.NeDiagPrec = NeDiagPrec

function NeDiagPrec.new() return setmetatable({ diag = H.vec() }, NeDiagPrec) end

function NeDiagPrec:reset(A, scaling)
    -- prepare diagonal preconditioner
    local diag = self.diag
    H.vecAssign(diag, A.num_row_, 0.0)

    -- build diagonal of normal equations
    for c = 0, A.num_col_ - 1 do
        for el = A.start_[c], A.start_[c + 1] - 1 do
            local r = A.index_[el]
            local v = A.value_[el]

            diag[r] = diag[r] + v * v / scaling[c]
        end
    end

    -- compute inverse of diagonal entries
    for i = 0, diag.n - 1 do
        diag[i] = 1.0 / diag[i]
    end
end

function NeDiagPrec:apply(x)
    -- apply diagonal preconditioner
    local diag = self.diag
    for i = 0, diag.n - 1 do x[i] = x[i] * diag[i] end
end
