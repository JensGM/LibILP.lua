-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/sparse_utils.cc and sparse_utils.h, HiGHS 1.16.0. MIT licence.
--
-- The arrays (const Int* in C++) are vectors, all used from index 0; colmap
-- may be nil.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx

-- Depth-first search in the graph of matrix A.
--
-- @istart starting node, must be unmarked on entry.
-- @Ap, @Ai pattern of matrix A in CSC format.
-- @colmap The neighbours of node i are the entries in col j = @colmap[i] of A.
--         If j is negative, node i has no neighbours. @colmap can be NULL, in
--         which case the identity mapping is assumed.
-- @top, @istack On return @istack[newtop..@top-1] holds the reached nodes that
--               have previously been unmarked; they are marked now and newtop
--               is returned.
-- @marked, @marker Node i is "marked" iff @marked[i] == @marker.
-- @work workspace of size # rows of A.
--
-- The code has been copied and adapted from cs_dfs.c, included in the CSPARSE
-- package [1].
--
-- [1] T. Davis, "Direct methods for sparse linear systems" (2006)
function Ipx.DepthFirstSearch(istart, Ap, Ai, colmap, top, istack, marked, marker, work)
    local pstack = work
    local head = 0
    istack[head] = istart
    while head >= 0 do
        local i = istack[head]
        local j = colmap and colmap[i] or i
        if marked[i] ~= marker then
            marked[i] = marker
            pstack[head] = j >= 0 and Ap[j] or 0
        end
        local done = true
        local pbeg = pstack[head]
        local pend = j >= 0 and Ap[j + 1] or 0
        for p = pbeg, pend - 1 do
            local inext = Ai[p]
            if marked[inext] ~= marker then
                pstack[head] = p + 1
                head = head + 1
                istack[head] = inext
                done = false
                break
            end
        end
        if done then
            head = head - 1
            top = top - 1
            istack[top] = i
        end
    end
    return top
end

-- Alternating augmenting path for extending a matching for an m-by-n matrix A.
--
-- @jstart column of matrix A that should be matched.
-- @Ap, @Ai pattern of matrix A in CSC format.
-- @jmatch array of size m.
--         Row i is matched to column j if @jmatch[i] = j >= 0.
--         Row i is yet unmatched if @jmatch[i] == -1.
--         Row i is unmatched and excluded from being matched if jmatch[i] < -1.
-- @cheap array of size n. On the first call, @cheap must hold @Ap[0..n-1].
--        It must be unchanged between subsequent calls.
-- @marked array of size n. On entry @marked[j] != @jstart for all j.
--         On return some entries were set to @jstart.
-- @work size m workspace.
-- @work2 size m+1 workspace.
-- @work3 size m+1 workspace.
--
-- Returns true if the matching was extended.
--
-- The code has been copied and adapted from cs_augment.c, included in the
-- CSPARSE package [1].
function Ipx.AugmentingPath(jstart, Ap, Ai, jmatch, cheap, marked, work, work2, work3)
    -- istack holds row indices without duplicates.
    -- jstack holds jstart and up to m indices from jmatch.
    -- pstack holds the corresponding column pointers.
    local istack = work
    local jstack = work2
    local pstack = work3
    local found = false
    local head = 0
    jstack[head] = jstart
    while head >= 0 do
        local j = jstack[head]
        if marked[j] ~= jstart then -- first time j visited in this path
            marked[j] = jstart
            local i
            local p = cheap[j]
            local pend = Ap[j + 1]
            while p < pend and not found do
                i = Ai[p]
                found = jmatch[i] == -1
                p = p + 1
            end
            cheap[j] = p
            if found then
                istack[head] = i
                break
            end
            pstack[head] = Ap[j] -- start depth-first search from j
        end
        local pbeg = pstack[head]
        local pend = Ap[j + 1]
        local p = pbeg
        while p < pend do
            local i = Ai[p]
            -- (jmatch[i] < -1: row to be ignored)
            if jmatch[i] >= -1 and marked[jmatch[i]] ~= jstart then
                pstack[head] = p + 1
                istack[head] = i
                head = head + 1
                jstack[head] = jmatch[i] -- continue augmenting path here
                break
            end
            p = p + 1
        end
        if p == Ap[j + 1] then head = head - 1 end
    end
    if found then
        for p = head, 0, -1 do jmatch[istack[p]] = jstack[p] end
    end
    return found
end
