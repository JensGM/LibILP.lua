-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/refine.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains the driving routines for multilevel refinement
local H = LibILP.highs
local M = H.metis

-- This function allocates memory for 2-way edge refinement
function M.Allocate2WayPartitionMemory(ctrl, graph)
    local nvtxs = graph.nvtxs
    local ncon = graph.ncon

    graph.pwgts = M.imalloc(2 * ncon)
    graph.where = M.imalloc(nvtxs)
    graph.bndptr = M.imalloc(nvtxs)
    graph.bndind = M.imalloc(nvtxs)
    graph.id = M.imalloc(nvtxs)
    graph.ed = M.imalloc(nvtxs)
end

-- This function computes the initial id/ed
function M.Compute2WayPartitionParams(ctrl, graph)
    local nbnd, mincut, istart, iend, tid, ted, me

    local nvtxs = graph.nvtxs
    local ncon = graph.ncon
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt

    local where = graph.where
    local id = graph.id
    local ed = graph.ed

    local pwgts = M.iset(2 * ncon, 0, graph.pwgts)
    local bndptr = M.iset(nvtxs, -1, graph.bndptr)
    local bndind = graph.bndind

    -- Compute pwgts
    if ncon == 1 then
        for i = 0, nvtxs - 1 do
            pwgts[where[i]] = pwgts[where[i]] + vwgt[i]
        end
    else
        for i = 0, nvtxs - 1 do
            me = where[i]
            for j = 0, ncon - 1 do
                pwgts[me * ncon + j] = pwgts[me * ncon + j] + vwgt[i * ncon + j]
            end
        end
    end

    -- Compute the required info for refinement
    nbnd, mincut = 0, 0
    for i = 0, nvtxs - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        istart = xadj[i]
        iend = xadj[i + 1]

        me = where[i]
        tid, ted = 0, 0

        for j = istart, iend - 1 do
            if me == where[adjncy[j]] then
                tid = tid + adjwgt[j]
            else
                ted = ted + adjwgt[j]
            end
        end
        id[i] = tid
        ed[i] = ted

        if ted > 0 or istart == iend then
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, i)
            mincut = mincut + ted
        end
    end

    graph.mincut = M.idiv(mincut, 2)
    graph.nbnd = nbnd
end
