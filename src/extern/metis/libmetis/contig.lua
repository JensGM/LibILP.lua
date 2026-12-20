-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/contig.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- Functions that deal with eliminating disconnected partitions
local H = LibILP.highs
local M = H.metis

-- This function identifies the number of connected components in a graph that result after
-- removing the vertices that belong to the vertex separator (i.e., graph->where[i] == 2). The
-- connected component memberships are returned in the CSR-style pair of arrays cptr, cind.
function M.FindSepInducedComponents(ctrl, graph, cptr, cind)
    local i, k, first, last, nleft, ncmps

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local adjncy = graph.adjncy_orig or graph.adjncy
    local where = graph.where

    local touched = M.ismalloc(nvtxs, 0)

    for i = 0, graph.nbnd - 1 do
        touched[graph.bndind[i]] = 1
    end

    local queue = cind

    nleft = 0
    for i = 0, nvtxs - 1 do
        if where[i] ~= 2 then
            nleft = nleft + 1
        end
    end

    i = 0
    while i < nvtxs do
        if where[i] ~= 2 then
            break
        end
        i = i + 1
    end

    touched[i] = 1
    queue[0] = i
    first = 0
    last = 1

    cptr[0] = 0 -- This actually points to queue
    ncmps = 0
    while first ~= nleft do
        if first == last then -- Find another starting vertex
            ncmps = ncmps + 1
            cptr[ncmps] = first
            i = 0
            while i < nvtxs do
                if touched[i] == 0 then
                    break
                end
                i = i + 1
            end
            queue[last] = i
            last = last + 1
            touched[i] = 1
        end

        i = queue[first]
        first = first + 1
        for j = xadj[i], xadj[i + 1] - 1 do
            k = adjncy[j]
            if touched[k] == 0 then
                queue[last] = k
                last = last + 1
                touched[k] = 1
            end
        end
    end
    ncmps = ncmps + 1
    cptr[ncmps] = first

    touched = M.gk_free(touched)

    return ncmps
end
