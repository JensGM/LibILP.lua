-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_dfs.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Depth first search in a graph
--
-- Each pointer argument but index is a table and an offset (basiclu.lua): begin is (Bg, begin),
-- end is (En, end_) with En nil for NULL, xi is (X, xi), pstack is (Ps, pstack), marked is
-- (Mk, marked).
local H = LibILP.highs
local basiclu = H.basiclu

-- ==========================================================================
-- dfs_end
--
-- adapted from T. Davis, CSPARSE
-- ==========================================================================

local function dfs_end(i, Bg, begin, En, end_, index, top, X, xi, Ps, pstack, Mk, marked, M)
    local inext, done, p
    local head = 0

    X[xi + 0] = i
    while head >= 0 do
        i = X[xi + head]
        if Mk[marked + i] ~= M then -- node i has not been visited
            Mk[marked + i] = M
            Ps[pstack + head] = Bg[begin + i]
        end
        done = 1
        -- continue dfs at node i
        p = Ps[pstack + head]
        local pend = En[end_ + i]
        while p < pend do
            inext = index[p]
            if Mk[marked + inext] ~= M then -- else skip visited node
                Ps[pstack + head] = p + 1
                head = head + 1
                X[xi + head] = inext -- start dfs at node inext
                done = 0
                break
            end
            p = p + 1
        end
        if done ~= 0 then -- node i has no unvisited neighbours
            head = head - 1
            top = top - 1
            X[xi + top] = i
        end
    end

    return top
end

-- ==========================================================================
-- dfs
--
-- adapted from T. Davis, CSPARSE
-- ==========================================================================

local function dfs(i, Bg, begin, index, top, X, xi, Ps, pstack, Mk, marked, M)
    local inext, done, p
    local head = 0

    X[xi + 0] = i
    while head >= 0 do
        i = X[xi + head]
        if Mk[marked + i] ~= M then -- node i has not been visited
            Mk[marked + i] = M
            Ps[pstack + head] = Bg[begin + i]
        end
        done = 1
        -- continue dfs at node i
        p = Ps[pstack + head]
        while true do
            inext = index[p]
            if inext < 0 then break end
            if Mk[marked + inext] ~= M then -- else skip visited node
                Ps[pstack + head] = p + 1
                head = head + 1
                X[xi + head] = inext -- start dfs at node inext
                done = 0
                break
            end
            p = p + 1
        end
        if done ~= 0 then -- node i has no unvisited neighbours
            head = head - 1
            top = top - 1
            X[xi + top] = i
        end
    end

    return top
end

--
-- lu_dfs() - compute reach(i) in a graph by depth first search
--
-- @begin, @end, @index define the graph. When end is not NULL, then node j
-- has neighbours index[begin[j]..end[j]-1]. When end is NULL, then the
-- neighbour list is terminated by a negative index.
--
-- On return xi[newtop..top-1] hold reach(i) in topological order; newtop is
-- the function return value. Nodes that were already marked are excluded from
-- the reach.
--
-- @pstack is size m workspace (m the number of nodes in the graph); the
-- contents of pstack is undefined on entry/return.
--
-- @marked is size m array. Node j is marked iff marked[j] == M.
-- On return nodes xi[newtop..top-1] are marked.
--
-- If node i is marked on entry, the function does nothing.
--
function basiclu.lu_dfs(i, Bg, begin, En, end_, index, top, X, xi, Ps, pstack, Mk, marked, M)
    if Mk[marked + i] == M then
        return top
    end

    if En then
        return dfs_end(i, Bg, begin, En, end_, index, top, X, xi, Ps, pstack, Mk, marked, M)
    end
    return dfs(i, Bg, begin, index, top, X, xi, Ps, pstack, Mk, marked, M)
end
