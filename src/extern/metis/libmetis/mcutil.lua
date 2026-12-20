-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/mcutil.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains various utility functions for the MOC portion of the code. Pointers into
-- the middle of an array are an array and an offset (x, xo). The real_t sums are kept in float.
local H = LibILP.highs
local M = H.metis

local real_t = M.real_t
local rabs = math.abs

-- This function returns true if \forall i, x[i] <= z[i].
function M.ivecle(n, x, xo, z)
    n = n - 1
    while n >= 0 do
        if x[xo + n] > z[n] then
            return 0
        end
        n = n - 1
    end
    return 1
end

-- This function returns true if \forall i, a*x[i]+y[i] <= z[i].
function M.ivecaxpylez(n, a, x, xo, y, yo, z)
    n = n - 1
    while n >= 0 do
        if a * x[xo + n] + y[yo + n] > z[n] then
            return 0
        end
        n = n - 1
    end
    return 1
end

-- This function checks if v+u2 provides a better balance in the weight vector that v+u1
function M.BetterVBalance(ncon, invtvwgt, v_vwgt, vo, u1_vwgt, u1o, u2_vwgt, u2o)
    local sum1, sum2, diff1, diff2 = 0.0, 0.0, 0.0, 0.0

    for i = 0, ncon - 1 do
        sum1 = real_t(sum1 + real_t(real_t(v_vwgt[vo + i] + u1_vwgt[u1o + i]) * invtvwgt[i]))
        sum2 = real_t(sum2 + real_t(real_t(v_vwgt[vo + i] + u2_vwgt[u2o + i]) * invtvwgt[i]))
    end
    sum1 = real_t(sum1 / ncon)
    sum2 = real_t(sum2 / ncon)

    for i = 0, ncon - 1 do
        diff1 = real_t(diff1 + rabs(real_t(sum1 - real_t(real_t(v_vwgt[vo + i] + u1_vwgt[u1o + i]) * invtvwgt[i]))))
        diff2 = real_t(diff2 + rabs(real_t(sum2 - real_t(real_t(v_vwgt[vo + i] + u2_vwgt[u2o + i]) * invtvwgt[i]))))
    end

    return (real_t(diff1 - diff2) >= 0) and 1 or 0
end

-- This function takes two ubfactor-centered load imbalance vectors x & y, and returns true if
-- y is better balanced than x.
function M.BetterBalance2Way(n, x, y)
    local nrm1, nrm2 = 0.0, 0.0

    n = n - 1
    while n >= 0 do
        if x[n] > 0 then nrm1 = real_t(nrm1 + real_t(x[n] * x[n])) end
        if y[n] > 0 then nrm2 = real_t(nrm2 + real_t(y[n] * y[n])) end
        n = n - 1
    end
    return (nrm2 < nrm1) and 1 or 0
end

-- Computes the maximum load imbalance of a partitioning solution over all the constraints.
function M.ComputeLoadImbalance(graph, nparts, pijbm)
    local ncon = graph.ncon
    local pwgts = graph.pwgts

    local max = 1.0
    for i = 0, ncon - 1 do
        for j = 0, nparts - 1 do
            local cur = real_t(real_t(pwgts[j * ncon + i]) * pijbm[j * ncon + i])
            if cur > max then
                max = cur
            end
        end
    end

    return max
end

-- Computes the maximum load imbalance difference of a partitioning solution over all the
-- constraints. The difference is defined with respect to the allowed maximum unbalance for the
-- respective constraint.
function M.ComputeLoadImbalanceDiff(graph, nparts, pijbm, ubvec)
    local ncon = graph.ncon
    local pwgts = graph.pwgts

    local max = -1.0
    for i = 0, ncon - 1 do
        for j = 0, nparts - 1 do
            local cur = real_t(real_t(real_t(pwgts[j * ncon + i]) * pijbm[j * ncon + i]) - ubvec[i])
            if cur > max then
                max = cur
            end
        end
    end

    return max
end

-- Computes the difference between load imbalance of each constraint across the partitions
-- minus the desired upper bound on the load imabalnce. It also returns the maximum load
-- imbalance across the partitions & constraints.
function M.ComputeLoadImbalanceDiffVec(graph, nparts, pijbm, ubfactors, diffvec)
    local ncon = graph.ncon
    local pwgts = graph.pwgts

    local max = -1.0
    for i = 0, ncon - 1 do
        diffvec[i] = real_t(real_t(real_t(pwgts[i]) * pijbm[i]) - ubfactors[i])
        for j = 1, nparts - 1 do
            local cur = real_t(real_t(real_t(pwgts[j * ncon + i]) * pijbm[j * ncon + i]) - ubfactors[i])
            if cur > diffvec[i] then
                diffvec[i] = cur
            end
        end
        if max < diffvec[i] then
            max = diffvec[i]
        end
    end

    return max
end
