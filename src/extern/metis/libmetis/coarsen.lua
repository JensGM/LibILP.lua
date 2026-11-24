-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/coarsen.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- Functions for computing matchings during graph coarsening.
--
-- Match_2HopAny and Match_2HopAll take *r_nunmatched in and return it after cnvtxs:
--   cnvtxs, nunmatched = Match_2HopAny(ctrl, graph, perm, match, cnvtxs, nunmatched, maxdegree)
-- CreateCoarseGraph moves the pointers cadjncy and cadjwgt along the arrays of the coarse
-- graph; here they are the arrays and an offset, co.
local H = LibILP.highs
local M = H.metis

local real_t, idx_t, idiv, imod = M.real_t, M.idx_t, M.idiv, M.imod
local gk_max, gk_min = M.gk_max, M.gk_min
local band = bit.band
local sqrt = math.sqrt

local UNMATCHEDFOR2HOP = 0.10 -- The fraction of unmatched vertices that triggers 2-hop

-- This function takes a graph and creates a sequence of coarser graphs. It implements the
-- coarsening phase of the multilevel paradigm.
function M.CoarsenGraph(ctrl, graph)
    local eqewgts, level = 1, 0

    -- determine if the weights on the edges are all the same
    for i = 1, graph.nedges - 1 do
        if graph.adjwgt[0] ~= graph.adjwgt[i] then
            eqewgts = 0
            break
        end
    end

    -- set the maximum allowed coarsest vertex weight
    for i = 0, graph.ncon - 1 do
        ctrl.maxvwgt[i] = idx_t(1.5 * graph.tvwgt[i] / ctrl.CoarsenTo)
    end

    repeat
        if band(ctrl.dbglvl, M.METIS_DBG_COARSEN) ~= 0 then M.PrintCGraphStats(ctrl, graph) end

        -- allocate memory for cmap, if it has not already been done due to multiple cuts
        if graph.cmap == nil then
            graph.cmap = M.imalloc(graph.nvtxs)
        end

        -- determine which matching scheme you will use
        if ctrl.ctype == M.METIS_CTYPE_RM then
            M.Match_RM(ctrl, graph)
        elseif ctrl.ctype == M.METIS_CTYPE_SHEM then
            if eqewgts ~= 0 or graph.nedges == 0 then
                M.Match_RM(ctrl, graph)
            else
                M.Match_SHEM(ctrl, graph)
            end
        else
            M.GK_ERREXIT("Unknown ctype: " .. tostring(ctrl.ctype))
        end

        graph = graph.coarser
        eqewgts = 0
        level = level + 1
    until not (graph.nvtxs > ctrl.CoarsenTo and
        graph.nvtxs < M.COARSEN_FRACTION * graph.finer.nvtxs and
        graph.nedges > idiv(graph.nvtxs, 2))

    if band(ctrl.dbglvl, M.METIS_DBG_COARSEN) ~= 0 then M.PrintCGraphStats(ctrl, graph) end

    return graph
end

-- This function takes a graph and creates a sequence of nlevels coarser graphs, where nlevels
-- is an input parameter.
function M.CoarsenGraphNlevels(ctrl, graph, nlevels)
    local eqewgts = 1

    -- determine if the weights on the edges are all the same
    for i = 1, graph.nedges - 1 do
        if graph.adjwgt[0] ~= graph.adjwgt[i] then
            eqewgts = 0
            break
        end
    end

    -- set the maximum allowed coarsest vertex weight
    for i = 0, graph.ncon - 1 do
        ctrl.maxvwgt[i] = idx_t(1.5 * graph.tvwgt[i] / ctrl.CoarsenTo)
    end

    for level = 0, nlevels - 1 do
        if band(ctrl.dbglvl, M.METIS_DBG_COARSEN) ~= 0 then M.PrintCGraphStats(ctrl, graph) end

        -- allocate memory for cmap, if it has not already been done due to multiple cuts
        if graph.cmap == nil then
            graph.cmap = M.imalloc(graph.nvtxs)
        end

        -- determine which matching scheme you will use
        if ctrl.ctype == M.METIS_CTYPE_RM then
            M.Match_RM(ctrl, graph)
        elseif ctrl.ctype == M.METIS_CTYPE_SHEM then
            if eqewgts ~= 0 or graph.nedges == 0 then
                M.Match_RM(ctrl, graph)
            else
                M.Match_SHEM(ctrl, graph)
            end
        else
            M.GK_ERREXIT("Unknown ctype: " .. tostring(ctrl.ctype))
        end

        graph = graph.coarser
        eqewgts = 0

        if graph.nvtxs < ctrl.CoarsenTo or
            graph.nvtxs > M.COARSEN_FRACTION * graph.finer.nvtxs or
            graph.nedges < idiv(graph.nvtxs, 2) then
            break
        end
    end

    if band(ctrl.dbglvl, M.METIS_DBG_COARSEN) ~= 0 then M.PrintCGraphStats(ctrl, graph) end

    return graph
end

-- This function finds a matching by randomly selecting one of the unmatched adjacent vertices.
function M.Match_RM(ctrl, graph)
    local i, j, k, maxidx, cnvtxs, last_unmatched, avgdegree, bnum
    local nunmatched = 0

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local ncon = graph.ncon
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local cmap = graph.cmap

    local maxvwgt = ctrl.maxvwgt

    local match = M.iset(nvtxs, M.UNMATCHED, M.iwspacemalloc(ctrl, nvtxs))
    local perm = M.iwspacemalloc(ctrl, nvtxs)
    local tperm = M.iwspacemalloc(ctrl, nvtxs)
    local degrees = M.iwspacemalloc(ctrl, nvtxs)

    -- Determine a "random" traversal order that is biased towards low-degree vertices
    ctrl.rng_state = M.irandArrayPermute(nvtxs, tperm, 0, idiv(nvtxs, 8), 1, ctrl.rng_state)

    avgdegree = idx_t(4.0 * idiv(xadj[nvtxs], nvtxs))
    for i = 0, nvtxs - 1 do
        bnum = idx_t(sqrt(1 + xadj[i + 1] - xadj[i]))
        degrees[i] = (bnum > avgdegree and avgdegree or bnum)
    end
    M.BucketSortKeysInc(ctrl, nvtxs, avgdegree, degrees, tperm, perm)

    -- Traverse the vertices and compute the matching
    cnvtxs, last_unmatched = 0, 0
    for pi = 0, nvtxs - 1 do
        if pi % 64 == 63 then H.tick() end -- (the port's yield point)
        i = perm[pi]

        if match[i] == M.UNMATCHED then -- Unmatched
            maxidx = i

            local fits
            if ncon == 1 then fits = vwgt[i] < maxvwgt[0] else fits = M.ivecle(ncon, vwgt, i * ncon, maxvwgt) ~= 0 end
            if fits then
                -- Deal with island vertices. Find a non-island and match it with. The matching
                -- ignores ctrl->maxvwgt requirements
                if xadj[i] == xadj[i + 1] then
                    last_unmatched = gk_max(pi, last_unmatched) + 1
                    while last_unmatched < nvtxs do
                        j = perm[last_unmatched]
                        if match[j] == M.UNMATCHED then
                            maxidx = j
                            break
                        end
                        last_unmatched = last_unmatched + 1
                    end
                else
                    -- Find a random matching, subject to maxvwgt constraints
                    if ncon == 1 then
                        -- single constraint version
                        for jj = xadj[i], xadj[i + 1] - 1 do
                            k = adjncy[jj]
                            if match[k] == M.UNMATCHED and vwgt[i] + vwgt[k] <= maxvwgt[0] then
                                maxidx = k
                                break
                            end
                        end

                        -- If it did not match, record for a 2-hop matching.
                        if maxidx == i and 2 * vwgt[i] < maxvwgt[0] then
                            nunmatched = nunmatched + 1
                            maxidx = M.UNMATCHED
                        end
                    else
                        -- multi-constraint version
                        for jj = xadj[i], xadj[i + 1] - 1 do
                            k = adjncy[jj]
                            if match[k] == M.UNMATCHED and
                                M.ivecaxpylez(ncon, 1, vwgt, i * ncon, vwgt, k * ncon, maxvwgt) ~= 0 then
                                maxidx = k
                                break
                            end
                        end

                        -- If it did not match, record for a 2-hop matching.
                        if maxidx == i and M.ivecaxpylez(ncon, 2, vwgt, i * ncon, vwgt, i * ncon, maxvwgt) ~= 0 then
                            nunmatched = nunmatched + 1
                            maxidx = M.UNMATCHED
                        end
                    end
                end
            end

            if maxidx ~= M.UNMATCHED then
                cmap[maxidx] = cnvtxs
                cmap[i] = cnvtxs
                cnvtxs = cnvtxs + 1
                match[i] = maxidx
                match[maxidx] = i
            end
        end
    end

    -- see if a 2-hop matching is required/allowed
    if ctrl.no2hop == 0 and nunmatched > UNMATCHEDFOR2HOP * nvtxs then
        cnvtxs = M.Match_2Hop(ctrl, graph, perm, match, cnvtxs, nunmatched)
    end

    -- match the final unmatched vertices with themselves and reorder the vertices of the coarse
    -- graph for memory-friendly contraction
    cnvtxs = 0
    for i = 0, nvtxs - 1 do
        if match[i] == M.UNMATCHED then
            match[i] = i
            cmap[i] = cnvtxs
            cnvtxs = cnvtxs + 1
        else
            if i <= match[i] then
                cmap[match[i]] = cnvtxs
                cmap[i] = cnvtxs
                cnvtxs = cnvtxs + 1
            end
        end
    end

    M.CreateCoarseGraph(ctrl, graph, cnvtxs, match)

    M.wspacepop(ctrl)

    return cnvtxs
end

-- This function finds a matching using the HEM heuristic. The vertices are visited based on
-- increasing degree to ensure that all vertices are given a chance to match with something.
function M.Match_SHEM(ctrl, graph)
    local i, j, k, maxidx, maxwgt, cnvtxs, last_unmatched, avgdegree, bnum
    local nunmatched = 0

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local ncon = graph.ncon
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local cmap = graph.cmap

    local maxvwgt = ctrl.maxvwgt

    local match = M.iset(nvtxs, M.UNMATCHED, M.iwspacemalloc(ctrl, nvtxs))
    local perm = M.iwspacemalloc(ctrl, nvtxs)
    local tperm = M.iwspacemalloc(ctrl, nvtxs)
    local degrees = M.iwspacemalloc(ctrl, nvtxs)

    -- Determine a "random" traversal order that is biased towards low-degree vertices
    ctrl.rng_state = M.irandArrayPermute(nvtxs, tperm, 0, idiv(nvtxs, 8), 1, ctrl.rng_state)

    avgdegree = idx_t(4.0 * idiv(xadj[nvtxs], nvtxs))
    for i = 0, nvtxs - 1 do
        bnum = idx_t(sqrt(1 + xadj[i + 1] - xadj[i]))
        degrees[i] = (bnum > avgdegree and avgdegree or bnum)
    end
    M.BucketSortKeysInc(ctrl, nvtxs, avgdegree, degrees, tperm, perm)

    -- Traverse the vertices and compute the matching
    cnvtxs, last_unmatched = 0, 0
    for pi = 0, nvtxs - 1 do
        if pi % 64 == 63 then H.tick() end -- (the port's yield point)
        i = perm[pi]

        if match[i] == M.UNMATCHED then -- Unmatched
            maxidx = i
            maxwgt = -1

            local fits
            if ncon == 1 then fits = vwgt[i] < maxvwgt[0] else fits = M.ivecle(ncon, vwgt, i * ncon, maxvwgt) ~= 0 end
            if fits then
                -- Deal with island vertices. Find a non-island and match it with. The matching
                -- ignores ctrl->maxvwgt requirements
                if xadj[i] == xadj[i + 1] then
                    last_unmatched = gk_max(pi, last_unmatched) + 1
                    while last_unmatched < nvtxs do
                        j = perm[last_unmatched]
                        if match[j] == M.UNMATCHED then
                            maxidx = j
                            break
                        end
                        last_unmatched = last_unmatched + 1
                    end
                else
                    -- Find a heavy-edge matching, subject to maxvwgt constraints
                    if ncon == 1 then
                        -- single constraint version
                        for jj = xadj[i], xadj[i + 1] - 1 do
                            k = adjncy[jj]
                            if match[k] == M.UNMATCHED and
                                maxwgt < adjwgt[jj] and vwgt[i] + vwgt[k] <= maxvwgt[0] then
                                maxidx = k
                                maxwgt = adjwgt[jj]
                            end
                        end

                        -- If it did not match, record for a 2-hop matching.
                        if maxidx == i and 2 * vwgt[i] < maxvwgt[0] then
                            nunmatched = nunmatched + 1
                            maxidx = M.UNMATCHED
                        end
                    else
                        -- multi-constraint version
                        for jj = xadj[i], xadj[i + 1] - 1 do
                            k = adjncy[jj]
                            if match[k] == M.UNMATCHED and
                                M.ivecaxpylez(ncon, 1, vwgt, i * ncon, vwgt, k * ncon, maxvwgt) ~= 0 and
                                (maxwgt < adjwgt[jj] or
                                    (maxwgt == adjwgt[jj] and
                                        M.BetterVBalance(ncon, graph.invtvwgt, vwgt, i * ncon,
                                            vwgt, maxidx * ncon, vwgt, k * ncon) ~= 0)) then
                                maxidx = k
                                maxwgt = adjwgt[jj]
                            end
                        end

                        -- If it did not match, record for a 2-hop matching.
                        if maxidx == i and M.ivecaxpylez(ncon, 2, vwgt, i * ncon, vwgt, i * ncon, maxvwgt) ~= 0 then
                            nunmatched = nunmatched + 1
                            maxidx = M.UNMATCHED
                        end
                    end
                end
            end

            if maxidx ~= M.UNMATCHED then
                cmap[maxidx] = cnvtxs
                cmap[i] = cnvtxs
                cnvtxs = cnvtxs + 1
                match[i] = maxidx
                match[maxidx] = i
            end
        end
    end

    -- see if a 2-hop matching is required/allowed
    if ctrl.no2hop == 0 and nunmatched > UNMATCHEDFOR2HOP * nvtxs then
        cnvtxs = M.Match_2Hop(ctrl, graph, perm, match, cnvtxs, nunmatched)
    end

    -- match the final unmatched vertices with themselves and reorder the vertices of the coarse
    -- graph for memory-friendly contraction
    cnvtxs = 0
    for i = 0, nvtxs - 1 do
        if match[i] == M.UNMATCHED then
            match[i] = i
            cmap[i] = cnvtxs
            cnvtxs = cnvtxs + 1
        else
            if i <= match[i] then
                cmap[match[i]] = cnvtxs
                cmap[i] = cnvtxs
                cnvtxs = cnvtxs + 1
            end
        end
    end

    M.CreateCoarseGraph(ctrl, graph, cnvtxs, match)

    M.wspacepop(ctrl)

    return cnvtxs
end

-- This function matches the unmatched vertices using a 2-hop matching that involves vertices
-- that are two hops away from each other.
function M.Match_2Hop(ctrl, graph, perm, match, cnvtxs, nunmatched)
    cnvtxs, nunmatched = M.Match_2HopAny(ctrl, graph, perm, match, cnvtxs, nunmatched, 2)
    cnvtxs, nunmatched = M.Match_2HopAll(ctrl, graph, perm, match, cnvtxs, nunmatched, 64)
    if nunmatched > 1.5 * UNMATCHEDFOR2HOP * graph.nvtxs then
        cnvtxs, nunmatched = M.Match_2HopAny(ctrl, graph, perm, match, cnvtxs, nunmatched, 3)
    end
    if nunmatched > 2.0 * UNMATCHEDFOR2HOP * graph.nvtxs then
        cnvtxs, nunmatched = M.Match_2HopAny(ctrl, graph, perm, match, cnvtxs, nunmatched, graph.nvtxs)
    end

    return cnvtxs
end

-- This function matches the unmatched vertices whose degree is less than maxdegree using a
-- 2-hop matching that involves vertices that are two hops away from each other. The
-- requirement of the 2-hop matching is a simple non-empty overlap between the adjacency lists
-- of the vertices.
function M.Match_2HopAny(ctrl, graph, perm, match, cnvtxs, r_nunmatched, maxdegree)
    local i, j, jj

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local adjncy = graph.adjncy_orig or graph.adjncy
    local cmap = graph.cmap

    local nunmatched = r_nunmatched

    -- create the inverted index
    M.wspacepush(ctrl)
    local colptr = M.iset(nvtxs, 0, M.iwspacemalloc(ctrl, nvtxs + 1))
    for i = 0, nvtxs - 1 do
        if match[i] == M.UNMATCHED and xadj[i + 1] - xadj[i] < maxdegree then
            for j = xadj[i], xadj[i + 1] - 1 do
                colptr[adjncy[j]] = colptr[adjncy[j]] + 1
            end
        end
    end
    M.MAKECSR(nvtxs, colptr)

    local rowind = M.iwspacemalloc(ctrl, colptr[nvtxs])
    for pi = 0, nvtxs - 1 do
        i = perm[pi]
        if match[i] == M.UNMATCHED and xadj[i + 1] - xadj[i] < maxdegree then
            for j = xadj[i], xadj[i + 1] - 1 do
                rowind[colptr[adjncy[j]]] = i
                colptr[adjncy[j]] = colptr[adjncy[j]] + 1
            end
        end
    end
    M.SHIFTCSR(nvtxs, colptr)

    -- compute matchings by going down the inverted index
    for pi = 0, nvtxs - 1 do
        i = perm[pi]
        if not (colptr[i + 1] - colptr[i] < 2) then
            jj = colptr[i + 1]
            j = colptr[i]
            while j < jj do
                if match[rowind[j]] == M.UNMATCHED then
                    jj = jj - 1
                    while jj > j do
                        if match[rowind[jj]] == M.UNMATCHED then
                            cmap[rowind[jj]] = cnvtxs
                            cmap[rowind[j]] = cnvtxs
                            cnvtxs = cnvtxs + 1
                            match[rowind[j]] = rowind[jj]
                            match[rowind[jj]] = rowind[j]
                            nunmatched = nunmatched - 2
                            break
                        end
                        jj = jj - 1
                    end
                end
                j = j + 1
            end
        end
    end
    M.wspacepop(ctrl)

    r_nunmatched = nunmatched
    return cnvtxs, r_nunmatched
end

-- This function matches the unmatched vertices whose degree is less than maxdegree using a
-- 2-hop matching that involves vertices that are two hops away from each other. The
-- requirement of the 2-hop matching is that of identical adjacency lists.
function M.Match_2HopAll(ctrl, graph, perm, match, cnvtxs, r_nunmatched, maxdegree)
    local i, j, jj, k, mask, idegree, ncand
    local keys, mark

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local adjncy = graph.adjncy_orig or graph.adjncy
    local cmap = graph.cmap

    -- Avoid compiler warning in iset below
    if nvtxs < 0 then return cnvtxs, r_nunmatched end

    local nunmatched = r_nunmatched
    mask = idiv(M.IDX_MAX, maxdegree)

    M.wspacepush(ctrl)

    -- collapse vertices with identical adjacency lists
    keys = M.ikvwspacemalloc(ctrl, nunmatched)
    ncand = 0
    for pi = 0, nvtxs - 1 do
        i = perm[pi]
        idegree = xadj[i + 1] - xadj[i]
        if match[i] == M.UNMATCHED and idegree > 1 and idegree < maxdegree then
            k = 0
            for j = xadj[i], xadj[i + 1] - 1 do
                k = k + imod(adjncy[j], mask)
            end
            keys[ncand].val = i
            keys[ncand].key = imod(k, mask) * maxdegree + idegree
            ncand = ncand + 1
        end
    end
    M.ikvsorti(ncand, keys)

    mark = M.iset(nvtxs, 0, M.iwspacemalloc(ctrl, nvtxs))
    for pi = 0, ncand - 1 do
        i = keys[pi].val
        if match[i] == M.UNMATCHED then
            for j = xadj[i], xadj[i + 1] - 1 do
                mark[adjncy[j]] = i
            end

            for pk = pi + 1, ncand - 1 do
                k = keys[pk].val
                if match[k] == M.UNMATCHED then
                    if keys[pi].key ~= keys[pk].key then
                        break
                    end
                    if xadj[i + 1] - xadj[i] ~= xadj[k + 1] - xadj[k] then
                        break
                    end

                    jj = xadj[k]
                    while jj < xadj[k + 1] do
                        if mark[adjncy[jj]] ~= i then
                            break
                        end
                        jj = jj + 1
                    end
                    if jj == xadj[k + 1] then
                        cmap[k] = cnvtxs
                        cmap[i] = cnvtxs
                        cnvtxs = cnvtxs + 1
                        match[i] = k
                        match[k] = i
                        nunmatched = nunmatched - 2
                        break
                    end
                end
            end
        end
    end
    M.wspacepop(ctrl)

    r_nunmatched = nunmatched
    return cnvtxs, r_nunmatched
end

-- This function prints various stats for each graph during coarsening
function M.PrintCGraphStats(ctrl, graph)
end

-- This function creates the coarser graph. Depending on the size of the candidate adjacency
-- lists it either uses a hash table or an array to do duplicate detection.
function M.CreateCoarseGraph(ctrl, graph, cnvtxs, match)
    local j, k, kk, m, istart, iend, nedges, cnedges, v, u, mask
    local cgraph
    local dovsize, dropedges
    local nkeys, droppedewgt
    local keys, medianewgts, noise = nil, nil, nil

    M.wspacepush(ctrl)

    dovsize = 0
    dropedges = ctrl.dropedges

    mask = M.HTLENGTH

    local nvtxs = graph.nvtxs
    local ncon = graph.ncon
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local vsize = graph.vsize
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local cmap = graph.cmap

    -- Setup structures for dropedges
    if dropedges ~= 0 then
        nkeys = 0
        for v = 0, nvtxs - 1 do
            nkeys = gk_max(nkeys, xadj[v + 1] - xadj[v])
        end
        nkeys = 2 * nkeys + 1

        keys = M.iwspacemalloc(ctrl, nkeys)
        noise = M.iwspacemalloc(ctrl, cnvtxs)
        medianewgts = M.iset(cnvtxs, -1, M.iwspacemalloc(ctrl, cnvtxs))

        for v = 0, cnvtxs - 1 do
            noise[v], ctrl.rng_state = M.irandInRange(128, ctrl.rng_state)
        end
    end

    -- Initialize the coarser graph
    cgraph = M.SetupCoarseGraph(graph, cnvtxs, dovsize)
    local cxadj = cgraph.xadj
    local cvwgt = cgraph.vwgt
    local cvsize = cgraph.vsize
    local cadjncy = cgraph.adjncy
    local cadjwgt = cgraph.adjwgt
    local co = 0 -- where the pointers cadjncy and cadjwgt point

    local htable = M.iset(mask + 1, -1, M.iwspacemalloc(ctrl, mask + 1)) -- hash table
    local dtable = M.iset(cnvtxs, -1, M.iwspacemalloc(ctrl, cnvtxs)) -- direct table

    cxadj[0] = 0
    cnvtxs = 0
    cnedges = 0
    for v = 0, nvtxs - 1 do
        if v % 64 == 63 then H.tick() end -- (the port's yield point)
        u = match[v]
        if not (u < v) then
            -- take care of the vertices
            if ncon == 1 then
                cvwgt[cnvtxs] = vwgt[v]
            else
                M.icopy(ncon, vwgt, v * ncon, cvwgt, cnvtxs * ncon)
            end
            if dovsize ~= 0 then
                cvsize[cnvtxs] = vsize[v]
            end

            if v ~= u then
                if ncon == 1 then
                    cvwgt[cnvtxs] = cvwgt[cnvtxs] + vwgt[u]
                else
                    M.iaxpy(ncon, 1, vwgt, u * ncon, 1, cvwgt, cnvtxs * ncon, 1)
                end

                if dovsize ~= 0 then
                    cvsize[cnvtxs] = cvsize[cnvtxs] + vsize[u]
                end
            end

            -- take care of the edges
            if (xadj[v + 1] - xadj[v] + xadj[u + 1] - xadj[u]) < (mask - mask % 4) / 4 then -- use mask
                -- put the ID of the contracted node itself at the start, so that it can be
                -- removed easily
                htable[band(cnvtxs, mask)] = 0
                cadjncy[co + 0] = cnvtxs
                -- C leaves cadjwgt[0] as it is and adds the weight of the edge (u, v) to it;
                -- the entry is overwritten below, so its value does not matter, but Lua cannot
                -- add to nothing.
                cadjwgt[co + 0] = 0
                nedges = 1

                istart = xadj[v]
                iend = xadj[v + 1]
                for j = istart, iend - 1 do
                    k = cmap[adjncy[j]]
                    kk = band(k, mask)
                    while htable[kk] ~= -1 and cadjncy[co + htable[kk]] ~= k do
                        kk = band(kk + 1, mask)
                    end
                    m = htable[kk]
                    if m == -1 then
                        cadjncy[co + nedges] = k
                        cadjwgt[co + nedges] = adjwgt[j]
                        htable[kk] = nedges
                        nedges = nedges + 1
                    else
                        cadjwgt[co + m] = cadjwgt[co + m] + adjwgt[j]
                    end
                end

                if v ~= u then
                    istart = xadj[u]
                    iend = xadj[u + 1]
                    for j = istart, iend - 1 do
                        k = cmap[adjncy[j]]
                        kk = band(k, mask)
                        while htable[kk] ~= -1 and cadjncy[co + htable[kk]] ~= k do
                            kk = band(kk + 1, mask)
                        end
                        m = htable[kk]
                        if m == -1 then
                            cadjncy[co + nedges] = k
                            cadjwgt[co + nedges] = adjwgt[j]
                            htable[kk] = nedges
                            nedges = nedges + 1
                        else
                            cadjwgt[co + m] = cadjwgt[co + m] + adjwgt[j]
                        end
                    end
                end

                -- reset the htable -- reverse order (LIFO) is critical to prevent cadjncy[-1]
                -- indexing due to a remove of an earlier entry
                for j = nedges - 1, 0, -1 do
                    k = cadjncy[co + j]
                    kk = band(k, mask)
                    while cadjncy[co + htable[kk]] ~= k do
                        kk = band(kk + 1, mask)
                    end
                    htable[kk] = -1
                end

                -- remove the contracted vertex from the list
                nedges = nedges - 1
                cadjncy[co + 0] = cadjncy[co + nedges]
                cadjwgt[co + 0] = cadjwgt[co + nedges]
            else
                nedges = 0
                istart = xadj[v]
                iend = xadj[v + 1]
                for j = istart, iend - 1 do
                    k = cmap[adjncy[j]]
                    m = dtable[k]
                    if m == -1 then
                        cadjncy[co + nedges] = k
                        cadjwgt[co + nedges] = adjwgt[j]
                        dtable[k] = nedges
                        nedges = nedges + 1
                    else
                        cadjwgt[co + m] = cadjwgt[co + m] + adjwgt[j]
                    end
                end

                if v ~= u then
                    istart = xadj[u]
                    iend = xadj[u + 1]
                    for j = istart, iend - 1 do
                        k = cmap[adjncy[j]]
                        m = dtable[k]
                        if m == -1 then
                            cadjncy[co + nedges] = k
                            cadjwgt[co + nedges] = adjwgt[j]
                            dtable[k] = nedges
                            nedges = nedges + 1
                        else
                            cadjwgt[co + m] = cadjwgt[co + m] + adjwgt[j]
                        end
                    end

                    -- Remove the contracted self-loop, when present
                    j = dtable[cnvtxs]
                    if j ~= -1 then
                        nedges = nedges - 1
                        cadjncy[co + j] = cadjncy[co + nedges]
                        cadjwgt[co + j] = cadjwgt[co + nedges]
                        dtable[cnvtxs] = -1
                    end
                end

                -- Zero out the dtable
                for j = 0, nedges - 1 do
                    dtable[cadjncy[co + j]] = -1
                end
            end

            -- Determine the median weight of the incident edges, which will be used to keep an
            -- edge (u, v) iff wgt(u, v) >= min(medianewgts[u], medianewgts[v])
            if dropedges ~= 0 then
                medianewgts[cnvtxs] = 8 -- default for island nodes
                if nedges > 0 then
                    for j = 0, nedges - 1 do
                        keys[j] = cadjwgt[co + j] * 256 + noise[cnvtxs] + noise[cadjncy[co + j]] -- <<8
                    end
                    M.isortd(nedges, keys)
                    medianewgts[cnvtxs] = keys[gk_min(nedges - 1,
                        idiv(xadj[v + 1] - xadj[v] + xadj[u + 1] - xadj[u], 2))] -- >>1
                end
            end

            co = co + nedges
            cnedges = cnedges + nedges
            cnvtxs = cnvtxs + 1
            cxadj[cnvtxs] = cnedges
        end
    end

    -- compact the adjacency structure of the coarser graph to keep only +ve edges
    if dropedges ~= 0 then
        droppedewgt = 0

        cadjncy = cgraph.adjncy
        cadjwgt = cgraph.adjwgt

        cnedges = 0
        for u = 0, cnvtxs - 1 do
            istart = cxadj[u]
            iend = cxadj[u + 1]
            for j = istart, iend - 1 do
                v = cadjncy[j]
                if cadjwgt[j] * 256 + noise[u] + noise[v] >= gk_min(medianewgts[u], medianewgts[v]) then
                    cadjncy[cnedges] = cadjncy[j]
                    cadjwgt[cnedges] = cadjwgt[j]
                    cnedges = cnedges + 1
                else
                    droppedewgt = droppedewgt + cadjwgt[j]
                end
            end
            cxadj[u] = cnedges
        end
        M.SHIFTCSR(cnvtxs, cxadj)

        cgraph.droppedewgt = droppedewgt
    end

    cgraph.nedges = cnedges

    for j = 0, ncon - 1 do
        cgraph.tvwgt[j] = M.isum(cgraph.nvtxs, cgraph.vwgt, j, ncon)
        cgraph.invtvwgt[j] = real_t(1.0 / (cgraph.tvwgt[j] > 0 and cgraph.tvwgt[j] or 1))
    end

    M.ReAdjustMemory(ctrl, graph, cgraph)

    M.wspacepop(ctrl)
end

-- Setup the various arrays for the coarse graph
function M.SetupCoarseGraph(graph, cnvtxs, dovsize)
    local cgraph = M.CreateGraph()

    cgraph.nvtxs = cnvtxs
    cgraph.ncon = graph.ncon

    cgraph.finer = graph
    graph.coarser = cgraph

    -- Allocate memory for the coarser graph.
    -- NOTE: The +1 in the adjwgt/adjncy is to allow the optimization of self-loop detection by
    -- adding ahead of time the self-loop. That optimization requires a +1 adjncy/adjwgt array
    -- for the limit case where the coarser graph is of the same size of the previous graph.
    cgraph.xadj = M.imalloc(cnvtxs + 1)
    cgraph.adjncy = M.imalloc(graph.nedges + 1)
    cgraph.adjwgt = M.imalloc(graph.nedges + 1)
    cgraph.vwgt = M.imalloc(cgraph.ncon * cnvtxs)
    cgraph.tvwgt = M.imalloc(cgraph.ncon)
    cgraph.invtvwgt = M.rmalloc(cgraph.ncon)

    if dovsize ~= 0 then
        cgraph.vsize = M.imalloc(cnvtxs)
    end

    return cgraph
end

-- This function re-adjusts the amount of memory that was allocated if it will lead to
-- significant savings
function M.ReAdjustMemory(ctrl, graph, cgraph)
    if cgraph.nedges > 10000 and cgraph.nedges < 0.9 * graph.nedges then
        cgraph.adjncy = M.irealloc(cgraph.adjncy, cgraph.nedges)
        cgraph.adjwgt = M.irealloc(cgraph.adjwgt, cgraph.nedges)
    end
end
