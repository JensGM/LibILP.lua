-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/srefine.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains code for the separator refinement algorithms
local H = LibILP.highs
local M = H.metis

-- This function is the entry point of the separator refinement. It does not perform any
-- refinement on graph, but it starts by first projecting it to the next level finer graph and
-- proceeds from there.
function M.Refine2WayNode(ctrl, orggraph, graph)
    if graph == orggraph then
        M.Compute2WayNodePartitionParams(ctrl, graph)
    else
        repeat
            graph = graph.finer

            M.Project2WayNodePartition(ctrl, graph)

            M.FM_2WayNodeBalance(ctrl, graph)

            if ctrl.rtype == M.METIS_RTYPE_SEP2SIDED then
                M.FM_2WayNodeRefine2Sided(ctrl, graph, ctrl.niter)
            elseif ctrl.rtype == M.METIS_RTYPE_SEP1SIDED then
                M.FM_2WayNodeRefine1Sided(ctrl, graph, ctrl.niter)
            else
                M.GK_ERREXIT("Unknown rtype of " .. tostring(ctrl.rtype))
            end
        until graph == orggraph
    end
end

-- This function allocates memory for 2-way node-based refinement
function M.Allocate2WayNodePartitionMemory(ctrl, graph)
    local nvtxs = graph.nvtxs

    graph.pwgts = M.imalloc(3)
    graph.where = M.imalloc(nvtxs)
    graph.bndptr = M.imalloc(nvtxs)
    graph.bndind = M.imalloc(nvtxs)
    graph.nrinfo = M.nrinfomalloc(nvtxs)
end

-- (nrinfo_t *)malloc(nvtxs*sizeof(nrinfo_t)): nvtxs tables { edegrees = { [0] = , [1] = } }
function M.nrinfomalloc(nvtxs)
    local nrinfo = { n = nvtxs }
    for i = 0, nvtxs - 1 do nrinfo[i] = { edegrees = { [0] = 0, [1] = 0 } } end
    return nrinfo
end

-- This function computes the edegrees[] to the left & right sides
function M.Compute2WayNodePartitionParams(ctrl, graph)
    local nbnd, me, other
    local edegrees

    local nvtxs = graph.nvtxs

    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy

    local where = graph.where
    local rinfo = graph.nrinfo
    local pwgts = M.iset(3, 0, graph.pwgts)
    local bndind = graph.bndind
    local bndptr = M.iset(nvtxs, -1, graph.bndptr)

    -- Compute now the separator external degrees
    nbnd = 0
    for i = 0, nvtxs - 1 do
        if i % 128 == 127 then H.tick() end -- (the port's yield point)
        me = where[i]
        pwgts[me] = pwgts[me] + vwgt[i]

        if me == 2 then -- If it is on the separator do some computations
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, i)

            edegrees = rinfo[i].edegrees
            edegrees[0] = 0
            edegrees[1] = 0

            for j = xadj[i], xadj[i + 1] - 1 do
                other = where[adjncy[j]]
                if other ~= 2 then
                    edegrees[other] = edegrees[other] + vwgt[adjncy[j]]
                end
            end
        end
    end

    graph.mincut = pwgts[2]
    graph.nbnd = nbnd
end

-- This function projects the node-based bisection
function M.Project2WayNodePartition(ctrl, graph)
    local cgraph = graph.coarser
    local cwhere = cgraph.where

    local nvtxs = graph.nvtxs
    local cmap = graph.cmap

    M.Allocate2WayNodePartitionMemory(ctrl, graph)
    H.tick() -- (the port's yield point)
    local where = graph.where

    -- Project the partition
    for i = 0, nvtxs - 1 do
        where[i] = cwhere[cmap[i]]
    end

    graph.coarser = M.FreeGraph(graph.coarser)
    graph.coarser = nil

    M.Compute2WayNodePartitionParams(ctrl, graph)
end
