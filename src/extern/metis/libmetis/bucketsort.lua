-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/bucketsort.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0
-- licence). MIT licence.
--
-- This file contains code that implement a variety of counting sorting algorithms
local H = LibILP.highs
local M = H.metis

-- This function uses simple counting sort to return a permutation array corresponding to the
-- sorted order. The keys are arsumed to start from 0 and they are positive. This sorting is
-- used during matching.
function M.BucketSortKeysInc(ctrl, n, max, keys, tperm, perm)
    M.wspacepush(ctrl)
    local counts = M.iset(max + 2, 0, M.iwspacemalloc(ctrl, max + 2))

    for i = 0, n - 1 do
        counts[keys[i]] = counts[keys[i]] + 1
    end
    M.MAKECSR(max + 1, counts)

    for ii = 0, n - 1 do
        local i = tperm[ii]
        perm[counts[keys[i]]] = i
        counts[keys[i]] = counts[keys[i]] + 1
    end

    M.wspacepop(ctrl)
end
