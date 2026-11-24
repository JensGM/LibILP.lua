-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/compress.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains code for compressing nodes with identical adjacency structure and for
-- prunning dense columns. The key of an adjacency list (the sum of the neighbours plus the
-- vertex) is exact here; in C it is an idx_t and wraps around for sums beyond 2^31 - 1, which
-- needs a graph with more than about 2^31 / n edges per vertex.
local H = LibILP.highs
local M = H.metis

local real_t = M.real_t

-- This function compresses a graph by merging identical vertices. The compression should lead
-- to at least 10% reduction. The compressed graph that is generated has its adjwgts set to 1.
-- returns the compressed graph if compression was performed, otherwise nil.
function M.CompressGraph(ctrl, nvtxs, xadj, adjncy, vwgt, cptr, cind)
    local ii, iii, j, jj, k, l, cnvtxs, cnedges
    local cxadj, cadjncy, cvwgt
    local graph = nil

    local mark = M.ismalloc(nvtxs, -1)
    local map = M.ismalloc(nvtxs, -1)
    local keys = M.ikvmalloc(nvtxs)

    -- Compute a key for each adjacency list
    for i = 0, nvtxs - 1 do
        k = 0
        for j = xadj[i], xadj[i + 1] - 1 do
            k = k + adjncy[j]
        end
        keys[i].key = k + i -- Add the diagonal entry as well
        keys[i].val = i
    end

    M.ikvsorti(nvtxs, keys)

    l = 0
    cptr[0] = 0
    cnvtxs = 0
    for i = 0, nvtxs - 1 do
        ii = keys[i].val
        if map[ii] == -1 then
            mark[ii] = i -- Add the diagonal entry
            for j = xadj[ii], xadj[ii + 1] - 1 do
                mark[adjncy[j]] = i
            end

            map[ii] = cnvtxs
            cind[l] = ii
            l = l + 1

            for j = i + 1, nvtxs - 1 do
                iii = keys[j].val

                if keys[i].key ~= keys[j].key or xadj[ii + 1] - xadj[ii] ~= xadj[iii + 1] - xadj[iii] then
                    break -- Break if keys or degrees are different
                end

                if map[iii] == -1 then -- Do a comparison if iii has not been mapped
                    jj = xadj[iii]
                    while jj < xadj[iii + 1] do
                        if mark[adjncy[jj]] ~= i then
                            break
                        end
                        jj = jj + 1
                    end

                    if jj == xadj[iii + 1] then -- Identical adjacency structure
                        map[iii] = cnvtxs
                        cind[l] = iii
                        l = l + 1
                    end
                end
            end

            cnvtxs = cnvtxs + 1
            cptr[cnvtxs] = l
        end
    end

    -- IFSET(METIS_DBG_INFO): "Compression: reduction in # of vertices"

    if cnvtxs < M.COMPRESSION_FRACTION * nvtxs then
        -- Sufficient compression is possible, so go ahead and create the compressed graph
        graph = M.CreateGraph()

        cnedges = 0
        for i = 0, cnvtxs - 1 do
            ii = cind[cptr[i]]
            cnedges = cnedges + xadj[ii + 1] - xadj[ii]
        end

        -- Allocate memory for the compressed graph
        cxadj = M.imalloc(cnvtxs + 1)
        graph.xadj = cxadj
        cvwgt = M.ismalloc(cnvtxs, 0)
        graph.vwgt = cvwgt
        cadjncy = M.imalloc(cnedges)
        graph.adjncy = cadjncy
        graph.adjwgt = M.ismalloc(cnedges, 1)

        -- Now go and compress the graph
        M.iset(nvtxs, -1, mark)
        l = 0
        cxadj[0] = 0
        for i = 0, cnvtxs - 1 do
            mark[i] = i -- Remove any dioganal entries in the compressed graph
            for j = cptr[i], cptr[i + 1] - 1 do
                ii = cind[j]

                -- accumulate the vertex weights of the constituent vertices
                cvwgt[i] = cvwgt[i] + (vwgt == nil and 1 or vwgt[ii])

                -- generate the combined adjacency list
                for jj = xadj[ii], xadj[ii + 1] - 1 do
                    k = map[adjncy[jj]]
                    if mark[k] ~= i then
                        mark[k] = i
                        cadjncy[l] = k
                        l = l + 1
                    end
                end
            end
            cxadj[i + 1] = l
        end

        graph.nvtxs = cnvtxs
        graph.nedges = l
        graph.ncon = 1

        M.SetupGraph_tvwgt(graph)
        M.SetupGraph_label(graph)
    end

    keys = M.gk_free(keys)
    map = M.gk_free(map)
    mark = M.gk_free(mark)

    return graph
end

-- This function prunes all the vertices in a graph with degree greater than factor*average.
-- returns the prunned graph, or nil if nothing was prunned.
function M.PruneGraph(ctrl, nvtxs, xadj, adjncy, vwgt, iperm, factor)
    local j, k, l, nlarge, pnvtxs, pnedges
    local pxadj, padjncy, pvwgt
    local graph = nil

    local perm = M.imalloc(nvtxs)

    -- factor*xadj[nvtxs]/nvtxs in float
    factor = real_t(real_t(factor * real_t(xadj[nvtxs])) / real_t(nvtxs))

    pnvtxs, pnedges, nlarge = 0, 0, 0
    for i = 0, nvtxs - 1 do
        if xadj[i + 1] - xadj[i] < factor then
            perm[i] = pnvtxs
            iperm[pnvtxs] = i
            pnvtxs = pnvtxs + 1
            pnedges = pnedges + xadj[i + 1] - xadj[i]
        else
            nlarge = nlarge + 1
            perm[i] = nvtxs - nlarge
            iperm[nvtxs - nlarge] = i
        end
    end

    -- IFSET(METIS_DBG_INFO): "Pruned nlarge of nvtxs vertices."

    if nlarge > 0 and nlarge < nvtxs then
        -- Prunning is possible, so go ahead and create the prunned graph
        graph = M.CreateGraph()

        -- Allocate memory for the prunned graph
        pxadj = M.imalloc(pnvtxs + 1)
        graph.xadj = pxadj
        pvwgt = M.imalloc(pnvtxs)
        graph.vwgt = pvwgt
        padjncy = M.imalloc(pnedges)
        graph.adjncy = padjncy
        graph.adjwgt = M.ismalloc(pnedges, 1)

        pxadj[0] = 0
        pnedges = 0
        l = 0
        for i = 0, nvtxs - 1 do
            if xadj[i + 1] - xadj[i] < factor then
                pvwgt[l] = (vwgt == nil and 1 or vwgt[i])

                for j = xadj[i], xadj[i + 1] - 1 do
                    k = perm[adjncy[j]]
                    if k < pnvtxs then
                        padjncy[pnedges] = k
                        pnedges = pnedges + 1
                    end
                end
                l = l + 1
                pxadj[l] = pnedges
            end
        end

        graph.nvtxs = pnvtxs
        graph.nedges = pnedges
        graph.ncon = 1

        M.SetupGraph_tvwgt(graph)
        M.SetupGraph_label(graph)
    elseif nlarge > 0 and nlarge == nvtxs then
        -- IFSET(METIS_DBG_INFO): "Pruning is ignored as it removes all vertices."
        nlarge = 0
    end

    perm = M.gk_free(perm)

    return graph
end
