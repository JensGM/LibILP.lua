-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/graph.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- Functions that deal with setting up the graphs for METIS. A graph_t is a table with the C
-- fields; NULL is nil. FreeGraph(&graph) returns nil for the caller to assign.
local H = LibILP.highs
local M = H.metis

local real_t = M.real_t

-- This function sets up the graph from the user input
function M.SetupGraph(ctrl, nvtxs, ncon, xadj, adjncy, vwgt, vsize, adjwgt)
    -- allocate the graph and fill in the fields
    local graph = M.CreateGraph()

    graph.nvtxs = nvtxs
    graph.nedges = xadj[nvtxs]
    graph.ncon = ncon

    graph.xadj_orig = xadj
    graph.xadj = nil
    graph.free_xadj = 0

    graph.adjncy_orig = adjncy
    graph.adjncy = nil
    graph.free_adjncy = 0

    graph.droppedewgt = 0

    -- setup the vertex weights
    if vwgt then
        graph.vwgt = vwgt
        graph.free_vwgt = 0
    else
        vwgt = M.ismalloc(ncon * nvtxs, 1)
        graph.vwgt = vwgt
    end

    graph.tvwgt = M.imalloc(ncon)
    graph.invtvwgt = M.rmalloc(ncon)
    for i = 0, ncon - 1 do
        graph.tvwgt[i] = M.isum(nvtxs, vwgt, i, ncon)
        graph.invtvwgt[i] = real_t(1.0 / (graph.tvwgt[i] > 0 and graph.tvwgt[i] or 1))
    end

    -- setup the edge weights
    if adjwgt then
        graph.adjwgt = adjwgt
        graph.free_adjwgt = 0
    else
        adjwgt = M.ismalloc(graph.nedges, 1)
        graph.adjwgt = adjwgt
    end

    -- setup various derived info
    M.SetupGraph_tvwgt(graph)

    if ctrl.optype == M.METIS_OP_OMETIS then
        M.SetupGraph_label(graph)
    end

    return graph
end

-- Set's up the tvwgt/invtvwgt info
function M.SetupGraph_tvwgt(graph)
    if graph.tvwgt == nil then
        graph.tvwgt = M.imalloc(graph.ncon)
    end
    if graph.invtvwgt == nil then
        graph.invtvwgt = M.rmalloc(graph.ncon)
    end

    for i = 0, graph.ncon - 1 do
        graph.tvwgt[i] = M.isum(graph.nvtxs, graph.vwgt, i, graph.ncon)
        graph.invtvwgt[i] = real_t(1.0 / (graph.tvwgt[i] > 0 and graph.tvwgt[i] or 1))
    end
end

-- Set's up the label info
function M.SetupGraph_label(graph)
    if graph.label == nil then
        graph.label = M.imalloc(graph.nvtxs)
    end

    for i = 0, graph.nvtxs - 1 do
        graph.label[i] = i
    end
end

-- Setup the various arrays for the split graph
function M.SetupSplitGraph(graph, snvtxs, snedges)
    local sgraph = M.CreateGraph()

    sgraph.nvtxs = snvtxs
    sgraph.nedges = snedges
    sgraph.ncon = graph.ncon

    -- Allocate memory for the split graph
    sgraph.xadj = M.imalloc(snvtxs + 1)
    sgraph.vwgt = M.imalloc(sgraph.ncon * snvtxs)
    sgraph.adjncy = M.imalloc(snedges)
    sgraph.adjwgt = M.imalloc(snedges)
    sgraph.label = M.imalloc(snvtxs)
    sgraph.tvwgt = M.imalloc(sgraph.ncon)
    sgraph.invtvwgt = M.rmalloc(sgraph.ncon)

    if graph.vsize then
        sgraph.vsize = M.imalloc(snvtxs)
    end

    return sgraph
end

-- This function creates and initializes a graph_t data structure
function M.CreateGraph()
    local graph = {}

    M.InitGraph(graph)

    return graph
end

-- This function initializes a graph_t data structure
function M.InitGraph(graph)
    -- memset((void *)graph, 0, sizeof(graph_t)): the fields that are not set below
    graph.droppedewgt = 0

    -- graph size constants
    graph.nvtxs = -1
    graph.nedges = -1
    graph.ncon = -1
    graph.mincut = -1
    graph.minvol = -1
    graph.nbnd = -1

    -- memory for the graph structure
    graph.xadj = nil
    graph.vwgt = nil
    graph.vsize = nil
    graph.adjncy = nil
    graph.adjwgt = nil
    graph.label = nil
    graph.cmap = nil
    graph.tvwgt = nil
    graph.invtvwgt = nil
    graph.xadj_orig = nil
    graph.adjncy_orig = nil

    -- by default these are set to true, but the can be explicitly changed afterwards
    graph.free_xadj = 1
    graph.free_vwgt = 1
    graph.free_vsize = 1
    graph.free_adjncy = 1
    graph.free_adjwgt = 1

    -- memory for the partition/refinement structure
    graph.where = nil
    graph.pwgts = nil
    graph.id = nil
    graph.ed = nil
    graph.bndptr = nil
    graph.bndind = nil
    graph.nrinfo = nil

    -- linked-list structure
    graph.coarser = nil
    graph.finer = nil
end

-- This function frees the memory storing the structure of the graph
function M.FreeSData(graph)
    -- free graph structure
    if graph.free_xadj ~= 0 then
        graph.xadj = M.gk_free(graph.xadj)
    end
    if graph.free_vwgt ~= 0 then
        graph.vwgt = M.gk_free(graph.vwgt)
    end
    if graph.free_vsize ~= 0 then
        graph.vsize = M.gk_free(graph.vsize)
    end
    if graph.free_adjncy ~= 0 then
        graph.adjncy = M.gk_free(graph.adjncy)
    end
    if graph.free_adjwgt ~= 0 then
        graph.adjwgt = M.gk_free(graph.adjwgt)
    end
end

-- This function frees the refinement/partition memory stored in a graph
function M.FreeRData(graph)
    -- free partition/refinement structure
    graph.where = M.gk_free(graph.where)
    graph.pwgts = M.gk_free(graph.pwgts)
    graph.id = M.gk_free(graph.id)
    graph.ed = M.gk_free(graph.ed)
    graph.bndptr = M.gk_free(graph.bndptr)
    graph.bndind = M.gk_free(graph.bndind)
    graph.nrinfo = M.gk_free(graph.nrinfo)
end

-- This function deallocates any memory stored in a graph
function M.FreeGraph(graph)
    -- free the graph structure's fields
    M.FreeSData(graph)

    -- free the partition/refinement fields
    M.FreeRData(graph)

    graph.tvwgt = M.gk_free(graph.tvwgt)
    graph.invtvwgt = M.gk_free(graph.invtvwgt)
    graph.label = M.gk_free(graph.label)
    graph.cmap = M.gk_free(graph.cmap)
    return nil
end
