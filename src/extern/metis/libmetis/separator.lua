-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/separator.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0
-- licence). MIT licence.
--
-- This file contains code for separator extraction
local H = LibILP.highs
local M = H.metis

-- This function takes a bisection and constructs a minimum weight vertex separator out of it.
-- It uses the node-based separator refinement for it.
function M.ConstructSeparator(ctrl, graph)
    local j

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local nbnd = graph.nbnd
    local bndind = graph.bndind

    local where = M.icopy(nvtxs, graph.where, 0, M.iwspacemalloc(ctrl, nvtxs), 0)

    -- Put the nodes in the boundary into the separator
    for i = 0, nbnd - 1 do
        j = bndind[i]
        if xadj[j + 1] - xadj[j] > 0 then -- Ignore islands
            where[j] = 2
        end
    end

    M.FreeRData(graph)

    M.Allocate2WayNodePartitionMemory(ctrl, graph)
    M.icopy(nvtxs, where, 0, graph.where, 0)

    M.wspacepop(ctrl)

    M.Compute2WayNodePartitionParams(ctrl, graph)

    M.FM_2WayNodeRefine2Sided(ctrl, graph, 1)
    M.FM_2WayNodeRefine1Sided(ctrl, graph, 4)
end
