-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/power_method.h, HiGHS 1.16.0. MIT licence.
-- Needs utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local abs = math.abs

-- Power method for estimating the maximum eigenvalue of a linear operator f.
-- @func: function object that is called by func(v,fv) to evaluate fv=f(v).
-- @v: vector of dimension of the linear operator. On return holds an
--     approximate eigenvector corresponding to the maximum eigenvalue of f.
-- Returns an estimate for the maximum eigenvalue of f.
function Ipx.PowerMethod(func, v)
    local maxiter = 100
    local tol = 1e-3
    local dim = v.n
    local fv = H.vecNew(dim, 0.0)

    -- Construct starting vector and normalize.
    for i = 0, dim - 1 do v[i] = 1.0 + 1.0 / (i + 1) end
    local norm = Ipx.Twonorm(v)
    for i = 0, dim - 1 do v[i] = v[i] / norm end

    -- Run power method
    local lambda = 0.0
    local iter = 0
    while iter < maxiter do
        iter = iter + 1
        func(v, fv)
        local lambda_old = lambda
        lambda = Ipx.Twonorm(fv)
        for i = 0, dim - 1 do v[i] = fv[i] / lambda end
        if abs(lambda - lambda_old) <= tol * lambda then break end
    end
    return lambda
end
