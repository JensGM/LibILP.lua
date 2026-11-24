-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/ometis.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains the top level routines for the multilevel recursive bisection algorithm
-- PMETIS.
--
-- The entry point, as HiPO calls it (FactorHighs.cpp, FHsolver::reorderMetis):
--
--   local status = H.metis.METIS_NodeND(nvtxs, xadj, adjncy, vwgt, options, perm, iperm)
--
--   nvtxs    the number of vertices (a number; C passes a pointer it only reads)
--   xadj     H.vec of nvtxs+1 entries, adjncy H.vec of xadj[nvtxs] entries: the graph, zero-
--            based, both directions of every edge, no self-loops. Not changed.
--   vwgt     H.vec of nvtxs vertex weights, or nil for unit weights
--   options  H.vec of METIS_NOPTIONS entries (METIS_SetDefaultOptions, then set some), or nil
--   perm, iperm  tables, filled in place at 0 .. nvtxs-1 (their n is left alone): A'[i] =
--            A[perm[i]] and A[i] = A'[iperm[i]]
--   status   METIS_OK, or METIS_ERROR_INPUT for invalid options
--
-- Also reachable as Highs_METIS_NodeND, its name in HiGHS. An empty graph (nvtxs = 0) divides
-- by zero in Match_RM, as in C (where it traps); here it raises an error.
--
-- SplitGraphOrder's outputs *r_lgraph and *r_rgraph are its return values. FreeGraph(&graph)
-- returns nil for the caller to assign.
local H = LibILP.highs
local M = H.metis

local real_t, idx_t, idiv = M.real_t, M.idx_t, M.idiv
local gk_max = M.gk_max
local band = bit.band

-- This function is the entry point for the multilevel nested dissection ordering code. At each
-- bisection, a node-separator is computed using a node-based refinement approach.
--   nvtxs is the number of vertices in the graph.
--   xadj is of length nvtxs+1 marking the start of the adjancy list of each vertex in adjncy.
--   adjncy stores the adjacency lists of the vertices. The adjnacy list of a vertex should not
--     contain the vertex itself.
--   vwgt is an array of size nvtxs storing the weight of each vertex. If vwgt is NULL, then the
--     vertices are considered to have unit weight.
--   options is an array of size METIS_NOPTIONS used to pass various options impacting the of
--     the algorithm. A NULL value indicates use of default options.
--   perm is an array of size nvtxs such that if A and A' are the original and permuted
--     matrices, then A'[i] = A[perm[i]].
--   iperm is an array of size nvtxs such that if A and A' are the original and permuted
--     matrices, then A[i] = A'[iperm[i]].
function M.Highs_METIS_NodeND(nvtxs, xadj, adjncy, vwgt, options, perm, iperm)
    local i, l, nnvtxs = nil, nil, 0
    local graph = nil
    local ctrl
    local cptr, cind, piperm

    -- set up the run time parameters
    ctrl = M.SetupCtrl(M.METIS_OP_OMETIS, options, 1, 3, nil, nil)
    if not ctrl then
        return M.METIS_ERROR_INPUT
    end

    -- prune the dense columns
    if ctrl.pfactor > 0.0 then
        piperm = M.imalloc(nvtxs)

        graph = M.PruneGraph(ctrl, nvtxs, xadj, adjncy, vwgt, piperm, ctrl.pfactor)
        if graph == nil then
            -- if there was no prunning, cleanup the pfactor
            piperm = M.gk_free(piperm)
            ctrl.pfactor = 0.0
        else
            nnvtxs = graph.nvtxs
            ctrl.compress = 0 -- disable compression if prunning took place
        end
    end

    -- compress the graph; note that compression only happens if not prunning has taken place.
    if ctrl.compress ~= 0 then
        cptr = M.imalloc(nvtxs + 1)
        cind = M.imalloc(nvtxs)

        graph = M.CompressGraph(ctrl, nvtxs, xadj, adjncy, vwgt, cptr, cind)
        if graph == nil then
            -- if there was no compression, cleanup the compress flag
            cptr = M.gk_free(cptr)
            cind = M.gk_free(cind)
            ctrl.compress = 0
        else
            nnvtxs = graph.nvtxs
            ctrl.cfactor = real_t(1.0 * nvtxs / nnvtxs)
            if ctrl.cfactor > 1.5 and ctrl.nseps == 1 then
                ctrl.nseps = 2
            end
            -- ctrl->nseps = (idx_t)(ctrl->cfactor*ctrl->nseps);
        end
    end

    -- if no prunning and no compression, setup the graph in the normal way.
    if ctrl.pfactor == 0.0 and ctrl.compress == 0 then
        graph = M.SetupGraph(ctrl, nvtxs, 1, xadj, adjncy, vwgt, nil, nil)
    end

    -- allocate workspace memory
    M.AllocateWorkSpace(ctrl, graph)

    -- do the nested dissection ordering
    if ctrl.ccorder ~= 0 then
        M.MlevelNestedDissectionCC(ctrl, graph, iperm, graph.nvtxs)
    else
        M.MlevelNestedDissection(ctrl, graph, iperm, graph.nvtxs)
    end

    if ctrl.pfactor > 0.0 then -- Order any prunned vertices
        M.icopy(nnvtxs, iperm, 0, perm, 0) -- Use perm as an auxiliary array
        for i = 0, nnvtxs - 1 do
            iperm[piperm[i]] = perm[i]
        end
        for i = nnvtxs, nvtxs - 1 do
            iperm[piperm[i]] = i
        end

        piperm = M.gk_free(piperm)
    elseif ctrl.compress ~= 0 then -- Uncompress the ordering
        -- construct perm from iperm
        for i = 0, nnvtxs - 1 do
            perm[iperm[i]] = i
        end
        l = 0
        for ii = 0, nnvtxs - 1 do
            i = perm[ii]
            for j = cptr[i], cptr[i + 1] - 1 do
                iperm[cind[j]] = l
                l = l + 1
            end
        end

        cptr = M.gk_free(cptr)
        cind = M.gk_free(cind)
    end

    for i = 0, nvtxs - 1 do
        perm[iperm[i]] = i
    end

    -- clean up
    ctrl = M.FreeCtrl(ctrl)

    return M.METIS_OK
end
M.METIS_NodeND = M.Highs_METIS_NodeND

-- This is the driver for the recursive tri-section of a graph into the left, separator, and
-- right partitions. The graphs correspond to the left and right parts are further tri-sected in
-- a recursive fashion. The nodes in the separator are ordered at the end of the left & right
-- nodes.
function M.MlevelNestedDissection(ctrl, graph, order, lastvtx)
    local nbnd
    local label, bndind
    local lgraph, rgraph

    local nvtxs = graph.nvtxs

    M.MlevelNodeBisectionMultiple(ctrl, graph)

    -- (METIS_DBG_SEPINFO report)

    -- Order the nodes in the separator
    nbnd = graph.nbnd
    bndind = graph.bndind
    label = graph.label
    for i = 0, nbnd - 1 do
        lastvtx = lastvtx - 1
        order[label[bndind[i]]] = lastvtx
    end

    lgraph, rgraph = M.SplitGraphOrder(ctrl, graph)

    -- Free the memory of the top level graph
    graph = M.FreeGraph(graph)

    -- Recurse on lgraph first, as its lastvtx depends on rgraph->nvtxs, which will not be
    -- defined upon return from MlevelNestedDissection.
    if lgraph.nvtxs > M.MMDSWITCH and lgraph.nedges > 0 then
        M.MlevelNestedDissection(ctrl, lgraph, order, lastvtx - rgraph.nvtxs)
    else
        M.MMDOrder(ctrl, lgraph, order, lastvtx - rgraph.nvtxs)
        lgraph = M.FreeGraph(lgraph)
    end
    if rgraph.nvtxs > M.MMDSWITCH and rgraph.nedges > 0 then
        M.MlevelNestedDissection(ctrl, rgraph, order, lastvtx)
    else
        M.MMDOrder(ctrl, rgraph, order, lastvtx)
        rgraph = M.FreeGraph(rgraph)
    end
end

-- This routine is similar to its non 'CC' counterpart. The difference is that after each
-- tri-section, the connected components of the original graph that result after removing the
-- separator vertises are ordered independently (i.e., this may lead to more than just the left
-- and the right subgraphs).
function M.MlevelNestedDissectionCC(ctrl, graph, order, lastvtx)
    local nbnd, ncmps, rnvtxs, snvtxs
    local label, bndind
    local cptr, cind
    local sgraphs

    local nvtxs = graph.nvtxs

    M.MlevelNodeBisectionMultiple(ctrl, graph)

    -- (METIS_DBG_SEPINFO report)

    -- Order the nodes in the separator
    nbnd = graph.nbnd
    bndind = graph.bndind
    label = graph.label
    for i = 0, nbnd - 1 do
        lastvtx = lastvtx - 1
        order[label[bndind[i]]] = lastvtx
    end

    M.wspacepush(ctrl)
    cptr = M.iwspacemalloc(ctrl, nvtxs + 1)
    cind = M.iwspacemalloc(ctrl, nvtxs)
    ncmps = M.FindSepInducedComponents(ctrl, graph, cptr, cind)

    -- (METIS_DBG_INFO: "Bisection resulted in ncmps connected components")

    sgraphs = M.SplitGraphOrderCC(ctrl, graph, ncmps, cptr, cind)

    M.wspacepop(ctrl)

    -- Free the memory of the top level graph
    graph = M.FreeGraph(graph)

    -- Go and process the subgraphs
    rnvtxs = 0
    for i = 0, ncmps - 1 do
        -- Save the number of vertices in sgraphs[i] because sgraphs[i] is freed inside
        -- MlevelNestedDissectionCC, and as such it will be undefined.
        snvtxs = sgraphs[i].nvtxs

        if sgraphs[i].nvtxs > M.MMDSWITCH and sgraphs[i].nedges > 0 then
            M.MlevelNestedDissectionCC(ctrl, sgraphs[i], order, lastvtx - rnvtxs)
        else
            M.MMDOrder(ctrl, sgraphs[i], order, lastvtx - rnvtxs)
            sgraphs[i] = M.FreeGraph(sgraphs[i])
        end
        rnvtxs = rnvtxs + snvtxs
    end

    sgraphs = M.gk_free(sgraphs)
end

-- This function performs multilevel node bisection (i.e., tri-section). It performs multiple
-- bisections and selects the best.
function M.MlevelNodeBisectionMultiple(ctrl, graph)
    local mincut
    local bestwhere

    -- if the graph is small, just find a single vertex separator
    if ctrl.nseps == 1 or graph.nvtxs < (ctrl.compress ~= 0 and 1000 or 2000) then
        M.MlevelNodeBisectionL2(ctrl, graph, M.LARGENIPARTS)
        return
    end

    M.wspacepush(ctrl)

    bestwhere = M.iwspacemalloc(ctrl, graph.nvtxs)

    mincut = graph.tvwgt[0]
    for i = 0, ctrl.nseps - 1 do
        M.MlevelNodeBisectionL2(ctrl, graph, M.LARGENIPARTS)

        if i == 0 or graph.mincut < mincut then
            mincut = graph.mincut
            if i < ctrl.nseps - 1 then
                M.icopy(graph.nvtxs, graph.where, 0, bestwhere, 0)
            end
        end

        if mincut == 0 then
            break
        end

        if i < ctrl.nseps - 1 then
            M.FreeRData(graph)
        end
    end

    if mincut ~= graph.mincut then
        M.icopy(graph.nvtxs, bestwhere, 0, graph.where, 0)
        M.Compute2WayNodePartitionParams(ctrl, graph)
    end

    M.wspacepop(ctrl)
end

-- This function performs multilevel node bisection (i.e., tri-section). It performs multiple
-- bisections and selects the best.
function M.MlevelNodeBisectionL2(ctrl, graph, niparts)
    local mincut, nruns = nil, 5
    local cgraph
    local bestwhere

    -- if the graph is small, just find a single vertex separator
    if graph.nvtxs < 5000 then
        M.MlevelNodeBisectionL1(ctrl, graph, niparts)
        return
    end

    M.wspacepush(ctrl)

    ctrl.CoarsenTo = gk_max(100, idiv(graph.nvtxs, 30))

    cgraph = M.CoarsenGraphNlevels(ctrl, graph, 4)

    bestwhere = M.iwspacemalloc(ctrl, cgraph.nvtxs)

    mincut = graph.tvwgt[0]
    for i = 0, nruns - 1 do
        M.MlevelNodeBisectionL1(ctrl, cgraph, idx_t(0.7 * niparts))

        if i == 0 or cgraph.mincut < mincut then
            mincut = cgraph.mincut
            if i < nruns - 1 then
                M.icopy(cgraph.nvtxs, cgraph.where, 0, bestwhere, 0)
            end
        end

        if mincut == 0 then
            break
        end

        if i < nruns - 1 then
            M.FreeRData(cgraph)
        end
    end

    if mincut ~= cgraph.mincut then
        M.icopy(cgraph.nvtxs, bestwhere, 0, cgraph.where, 0)
    end

    M.wspacepop(ctrl)

    M.Refine2WayNode(ctrl, graph, cgraph)
end

-- The top-level routine of the actual multilevel node bisection
function M.MlevelNodeBisectionL1(ctrl, graph, niparts)
    local cgraph

    ctrl.CoarsenTo = idiv(graph.nvtxs, 8)
    if ctrl.CoarsenTo > 100 then
        ctrl.CoarsenTo = 100
    elseif ctrl.CoarsenTo < 40 then
        ctrl.CoarsenTo = 40
    end

    cgraph = M.CoarsenGraph(ctrl, graph)

    niparts = gk_max(1, (cgraph.nvtxs <= ctrl.CoarsenTo and idiv(niparts, 2) or niparts))
    -- niparts = (cgraph->nvtxs <= ctrl->CoarsenTo ? SMALLNIPARTS : LARGENIPARTS);
    M.InitSeparator(ctrl, cgraph, niparts)

    M.Refine2WayNode(ctrl, graph, cgraph)
end

-- This function takes a graph and a tri-section (left, right, separator) and splits it into
-- two graphs. This function relies on the fact that adjwgt is all equal to 1.
-- Returns lgraph, rgraph (*r_lgraph, *r_rgraph).
function M.SplitGraphOrder(ctrl, graph)
    local i, k, l, istart, iend, mypart
    local snvtxs, snedges = {}, {}
    local sxadj, svwgt, sadjncy, sadjwgt, slabel = {}, {}, {}, {}, {}
    local auxadjncy, ao
    local lgraph, rgraph

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local label = graph.label
    local where = graph.where
    local bndptr = graph.bndptr
    local bndind = graph.bndind

    local rename = M.iwspacemalloc(ctrl, nvtxs)

    snvtxs[0], snvtxs[1], snvtxs[2] = 0, 0, 0
    snedges[0], snedges[1], snedges[2] = 0, 0, 0
    for i = 0, nvtxs - 1 do
        k = where[i]
        rename[i] = snvtxs[k]
        snvtxs[k] = snvtxs[k] + 1
        snedges[k] = snedges[k] + xadj[i + 1] - xadj[i]
    end

    lgraph = M.SetupSplitGraph(graph, snvtxs[0], snedges[0])
    sxadj[0] = lgraph.xadj
    svwgt[0] = lgraph.vwgt
    sadjncy[0] = lgraph.adjncy
    sadjwgt[0] = lgraph.adjwgt
    slabel[0] = lgraph.label

    rgraph = M.SetupSplitGraph(graph, snvtxs[1], snedges[1])
    sxadj[1] = rgraph.xadj
    svwgt[1] = rgraph.vwgt
    sadjncy[1] = rgraph.adjncy
    sadjwgt[1] = rgraph.adjwgt
    slabel[1] = rgraph.label

    -- Go and use bndptr to also mark the boundary nodes in the two partitions
    for ii = 0, graph.nbnd - 1 do
        i = bndind[ii]
        for j = xadj[i], xadj[i + 1] - 1 do
            bndptr[adjncy[j]] = 1
        end
    end

    snvtxs[0], snvtxs[1], snedges[0], snedges[1] = 0, 0, 0, 0
    sxadj[0][0] = 0
    sxadj[1][0] = 0
    for i = 0, nvtxs - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        mypart = where[i]
        if mypart ~= 2 then -- else continue
            istart = xadj[i]
            iend = xadj[i + 1]
            if bndptr[i] == -1 then -- This is an interior vertex
                -- auxadjncy = sadjncy[mypart] + snedges[mypart] - istart
                auxadjncy = sadjncy[mypart]
                ao = snedges[mypart] - istart
                for j = istart, iend - 1 do
                    auxadjncy[ao + j] = adjncy[j]
                end
                snedges[mypart] = snedges[mypart] + iend - istart
            else
                auxadjncy = sadjncy[mypart]
                l = snedges[mypart]
                for j = istart, iend - 1 do
                    k = adjncy[j]
                    if where[k] == mypart then
                        auxadjncy[l] = k
                        l = l + 1
                    end
                end
                snedges[mypart] = l
            end

            svwgt[mypart][snvtxs[mypart]] = vwgt[i]
            slabel[mypart][snvtxs[mypart]] = label[i]
            snvtxs[mypart] = snvtxs[mypart] + 1
            sxadj[mypart][snvtxs[mypart]] = snedges[mypart]
        end
    end

    for mypart = 0, 1 do
        iend = snedges[mypart]
        M.iset(iend, 1, sadjwgt[mypart])

        auxadjncy = sadjncy[mypart]
        for i = 0, iend - 1 do
            auxadjncy[i] = rename[auxadjncy[i]]
        end
    end

    lgraph.nvtxs = snvtxs[0]
    lgraph.nedges = snedges[0]
    rgraph.nvtxs = snvtxs[1]
    rgraph.nedges = snedges[1]

    M.SetupGraph_tvwgt(lgraph)
    M.SetupGraph_tvwgt(rgraph)

    M.wspacepop(ctrl)

    return lgraph, rgraph
end

-- This function takes a graph and generates a set of graphs, each of which is a connected
-- component in the original graph. This function relies on the fact that adjwgt is all equal
-- to 1.
--   ctrl stores run state info.
--   graph is the graph to be split.
--   ncmps is the number of connected components.
--   cptr is an array of size ncmps+1 that marks the start and end locations of the vertices in
--     cind that make up the respective components (i.e., cptr, cind is in CSR format).
--   cind is an array of size equal to the number of vertices in the original graph and stores
--     the vertices that belong to each connected component.
-- returns an array of subgraphs corresponding to the extracted subgraphs.
function M.SplitGraphOrderCC(ctrl, graph, ncmps, cptr, cind)
    local i, k, l, istart, iend, snvtxs, snedges
    local sxadj, svwgt, sadjncy, sadjwgt, slabel
    local auxadjncy, ao
    local sgraphs

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local label = graph.label
    local where = graph.where
    local bndptr = graph.bndptr
    local bndind = graph.bndind

    -- Go and use bndptr to also mark the boundary nodes in the two partitions
    for ii = 0, graph.nbnd - 1 do
        i = bndind[ii]
        for j = xadj[i], xadj[i + 1] - 1 do
            bndptr[adjncy[j]] = 1
        end
    end

    local rename = M.iwspacemalloc(ctrl, nvtxs)

    sgraphs = { n = ncmps }

    -- Go and split the graph a component at a time
    for iii = 0, ncmps - 1 do
        ctrl.rng_state = M.irandArrayPermute(cptr[iii + 1] - cptr[iii], cind, cptr[iii],
            cptr[iii + 1] - cptr[iii], 0, ctrl.rng_state)
        snvtxs = 0
        snedges = 0
        for j = cptr[iii], cptr[iii + 1] - 1 do
            i = cind[j]
            rename[i] = snvtxs
            snvtxs = snvtxs + 1
            snedges = snedges + xadj[i + 1] - xadj[i]
        end

        sgraphs[iii] = M.SetupSplitGraph(graph, snvtxs, snedges)

        sxadj = sgraphs[iii].xadj
        svwgt = sgraphs[iii].vwgt
        sadjncy = sgraphs[iii].adjncy
        sadjwgt = sgraphs[iii].adjwgt
        slabel = sgraphs[iii].label

        snvtxs = 0
        snedges = 0
        sxadj[0] = 0
        for ii = cptr[iii], cptr[iii + 1] - 1 do
            i = cind[ii]

            istart = xadj[i]
            iend = xadj[i + 1]
            if bndptr[i] == -1 then -- This is an interior vertex
                -- auxadjncy = sadjncy + snedges - istart
                auxadjncy = sadjncy
                ao = snedges - istart
                for j = istart, iend - 1 do
                    auxadjncy[ao + j] = adjncy[j]
                end
                snedges = snedges + iend - istart
            else
                l = snedges
                for j = istart, iend - 1 do
                    k = adjncy[j]
                    if where[k] ~= 2 then
                        sadjncy[l] = k
                        l = l + 1
                    end
                end
                snedges = l
            end

            svwgt[snvtxs] = vwgt[i]
            slabel[snvtxs] = label[i]
            snvtxs = snvtxs + 1
            sxadj[snvtxs] = snedges
        end

        M.iset(snedges, 1, sadjwgt)
        for i = 0, snedges - 1 do
            sadjncy[i] = rename[sadjncy[i]]
        end

        sgraphs[iii].nvtxs = snvtxs
        sgraphs[iii].nedges = snedges

        M.SetupGraph_tvwgt(sgraphs[iii])
    end

    M.wspacepop(ctrl)

    return sgraphs
end

-- This function uses MMD to order the graph. The vertices are numbered from lastvtx downwards.
function M.MMDOrder(ctrl, graph, order, lastvtx)
    local k, nofsub, firstvtx
    local label

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj
    local adjncy = graph.adjncy

    -- Relabel the vertices so that it starts from 1
    k = xadj[nvtxs]
    for i = 0, k - 1 do
        adjncy[i] = adjncy[i] + 1
    end
    for i = 0, nvtxs + 1 - 1 do
        xadj[i] = xadj[i] + 1
    end

    local perm = M.iwspacemalloc(ctrl, nvtxs + 5)
    local iperm = M.iwspacemalloc(ctrl, nvtxs + 5)
    local head = M.iwspacemalloc(ctrl, nvtxs + 5)
    local qsize = M.iwspacemalloc(ctrl, nvtxs + 5)
    local list = M.iwspacemalloc(ctrl, nvtxs + 5)
    local marker = M.iwspacemalloc(ctrl, nvtxs + 5)

    nofsub = M.genmmd(nvtxs, xadj, adjncy, iperm, perm, 1, head, qsize, list, marker, M.IDX_MAX)

    label = graph.label
    firstvtx = lastvtx - nvtxs
    for i = 0, nvtxs - 1 do
        order[label[i]] = firstvtx + iperm[i] - 1
    end

    -- Relabel the vertices so that it starts from 0
    for i = 0, nvtxs + 1 - 1 do
        xadj[i] = xadj[i] - 1
    end
    k = xadj[nvtxs]
    for i = 0, k - 1 do
        adjncy[i] = adjncy[i] - 1
    end

    M.wspacepop(ctrl)
end
