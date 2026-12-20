-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/symbolic_invert.cc and symbolic_invert.h, HiGHS 1.16.0. MIT licence.
--
-- std::default_random_engine is minstd_rand0 in libstdc++ (x = 16807 x mod
-- 2^31-1, seed 1), and std::uniform_int_distribution draws from it by
-- libstdc++'s downscaling: both are done here as there.
-- Needs sparse_matrix and sparse_utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local vec, vecNew, vecCopy, vecPush = H.vec, H.vecNew, H.vecCopy, H.vecPush
local math_floor = math.floor

-- minstd_rand0 and uniform_int_distribution<Int>(0, m-1) as libstdc++ has them
local function UniformInt(state, a, b)
    local urngmin, urngrange = 1, 2147483646 - 1
    local urange = b - a
    local ret
    if urngrange > urange then
        local uerange = urange + 1
        local scaling = math_floor(urngrange / uerange)
        local past = uerange * scaling
        repeat
            state.x = (16807 * state.x) % 2147483647
            ret = state.x - urngmin
        until ret < past
        ret = math_floor(ret / scaling)
    elseif urngrange == urange then
        state.x = (16807 * state.x) % 2147483647
        ret = state.x - urngmin
    else
        error("uniform_int_distribution over a range larger than the engine's: not used by IPX")
    end
    return ret + a
end
Ipx.UniformInt = UniformInt

local function RandomPermute(basis)
    local m = basis.n
    local re = { x = 1 } -- std::default_random_engine re;
    local permuted_basis = vecCopy(basis)
    for k = 0, m - 1 do
        local r = UniformInt(re, 0, m - 1)
        permuted_basis[k], permuted_basis[r] = permuted_basis[r], permuted_basis[k]
    end
    return permuted_basis
end

local function Matching(model, basis)
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()
    local Ap = AI:colptr()
    local Ai = AI:rowidx()
    local jmatch = vecNew(m, -1)
    local cheap = vecNew(n + m, 0)
    for j = 0, n + m - 1 do cheap[j] = Ap[j] end
    local marked = vecNew(n + m, -1)
    local work, work2, work3 = vecNew(m, 0), vecNew(m + 1, 0), vecNew(m + 1, 0)

    -- Match singletons first, since then they are all cheap matches.
    for k = 0, basis.n - 1 do
        local j = basis[k]
        if Ap[j + 1] == Ap[j] + 1 then
            Ipx.AugmentingPath(j, Ap, Ai, jmatch, cheap, marked, work, work2, work3)
        end
    end
    for k = 0, basis.n - 1 do
        local j = basis[k]
        if Ap[j + 1] ~= Ap[j] + 1 then
            Ipx.AugmentingPath(j, Ap, Ai, jmatch, cheap, marked, work, work2, work3)
        end
    end
    return jmatch
end

-- blocks is a Lua list (1-based) of vectors
local function Blockperm(AI, jmatch, BT)
    local m = AI:rows()
    local Ap = AI:colptr()
    local Ai = AI:rowidx()
    local BTp = BT:colptr()
    local BTi = BT:rowidx()

    -- Put row indices into istack, working from the bottom of the stack (m-1)
    -- to the top (0), so that indices whose depth-first search finished first
    -- appear further down the stack.
    local istack, marked, work = vecNew(m, 0), vecNew(m, 0), vecNew(m, 0)
    local top = m
    for i = 0, m - 1 do
        if marked[i] ~= 1 then
            top = Ipx.DepthFirstSearch(i, Ap, Ai, jmatch, top, istack, marked, 1, work)
        end
    end

    local blocks = {}
    local rowperm = vecNew(m, 0)
    top = m
    for k = 0, m - 1 do
        local i = istack[k]
        if marked[i] ~= 2 then
            -- Node i is not part of any block yet.
            local end_ = top
            top = Ipx.DepthFirstSearch(i, BTp, BTi, nil, top, rowperm, marked, 2, work)
            local block = vec()
            for t = top, end_ - 1 do vecPush(block, rowperm[t]) end
            blocks[#blocks + 1] = block
        end
    end
    -- std::reverse(blocks.begin(), blocks.end())
    local nb = #blocks
    for b = 1, math_floor(nb / 2) do
        blocks[b], blocks[nb + 1 - b] = blocks[nb + 1 - b], blocks[b]
    end
    return blocks
end

local function CoarsenedGraph(BT, blocks)
    local m = BT:rows()
    local nb = #blocks

    local map2block = vecNew(m, -1)
    for b = 0, nb - 1 do
        local block = blocks[b + 1]
        for t = 0, block.n - 1 do map2block[block[t]] = b end
    end

    local C = Ipx.SparseMatrix.new(nb, 0)
    local marked = vecNew(m, -1)
    local BTp, BTi = BT.colptr_, BT.rowidx_
    for k = 0, nb - 1 do
        local block = blocks[k + 1]
        for t = 0, block.n - 1 do
            local i = block[t]
            for p = BTp[i], BTp[i + 1] - 1 do
                local b = map2block[BTi[p]]
                if marked[b] ~= k then
                    marked[b] = k
                    C:push_back(b, 1.0)
                end
            end
        end
        C:add_column()
    end
    return C
end

-- Computes the # structural nonzeros per row and column of inverse(B), where
-- B = AI[:,basis] is the m-by-m matrix defined by the model and basis.
--
-- @basis must have size m and be such that B is structurally nonsingular.
-- @rowcounts must either be NULL or an integer array of size m.
--            If not NULL, then on return rowcounts[p], 0 <= p < m, holds the
--            number of nonzeros in row p of inverse(B). Notice that row p of
--            inverse(B) corresponds to column p of B.
-- @colcounts must either be NULL or an integer array of size m.
--            If not NULL, then on return colcounts[i], 0 <= i < m, holds the
--            number of nonzeros in column i of inverse(B). Notice that column
--            i of inverse(B) corresponds to row p of B.
function Ipx.SymbolicInvert(model, basis, rowcounts, colcounts)
    local AI = model:AI()
    local m = AI:rows()

    -- jmatch is a permutation of basis such that B = AI[:,jmatch] has a
    -- zero-free diagonal.
    local jmatch = Matching(model, RandomPermute(basis))
    local BT = Ipx.CopyColumns(AI, jmatch)
    BT = Ipx.Transpose(BT)

    local blocks = Blockperm(AI, jmatch, BT)
    local C = CoarsenedGraph(BT, blocks)

    local nb = #blocks
    local stack, marked, work = vecNew(nb, 0), vecNew(nb, 0), vecNew(nb, 0)

    if rowcounts then
        local jcount = vecNew(AI:cols(), -1)
        for b = 0, nb - 1 do marked[b] = -1 end
        local Cp = C:colptr()
        local Ci = C:rowidx()
        for b = 0, nb - 1 do
            local top = Ipx.DepthFirstSearch(b, Cp, Ci, nil, nb, stack, marked, b, work)
            local nz = 0
            for t = top, nb - 1 do nz = nz + blocks[stack[t] + 1].n end
            local block = blocks[b + 1]
            for t = 0, block.n - 1 do jcount[jmatch[block[t]]] = nz end
        end
        for p = 0, m - 1 do rowcounts[p] = jcount[basis[p]] end
    end

    if colcounts then
        C = Ipx.Transpose(C)
        for b = 0, nb - 1 do marked[b] = -1 end
        local Cp = C:colptr()
        local Ci = C:rowidx()
        for b = 0, nb - 1 do
            local top = Ipx.DepthFirstSearch(b, Cp, Ci, nil, nb, stack, marked, b, work)
            local nz = 0
            for t = top, nb - 1 do nz = nz + blocks[stack[t] + 1].n end
            local block = blocks[b + 1]
            for t = 0, block.n - 1 do colcounts[block[t]] = nz end
        end
    end
end
