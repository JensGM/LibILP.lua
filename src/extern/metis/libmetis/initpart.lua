-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/initpart.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains code that performs the initial partition of the coarsest graph
local H = LibILP.highs
local M = H.metis

local real_t, idx_t, idiv = M.real_t, M.idx_t, M.idiv
local band = bit.band

-- This function computes the initial separator of the coarsest graph
function M.InitSeparator(ctrl, graph, niparts)
    local ntpwgts = { [0] = real_t(0.5), [1] = real_t(0.5) }
    local dbglvl

    dbglvl = ctrl.dbglvl
    if band(ctrl.dbglvl, M.METIS_DBG_REFINE) ~= 0 then ctrl.dbglvl = ctrl.dbglvl - M.METIS_DBG_REFINE end
    if band(ctrl.dbglvl, M.METIS_DBG_MOVEINFO) ~= 0 then ctrl.dbglvl = ctrl.dbglvl - M.METIS_DBG_MOVEINFO end

    -- this is required for the cut-based part of the refinement
    M.Setup2WayBalMultipliers(ctrl, graph, ntpwgts)

    if ctrl.iptype == M.METIS_IPTYPE_EDGE then
        if graph.nedges == 0 then
            M.RandomBisection(ctrl, graph, ntpwgts, niparts)
        else
            M.GrowBisection(ctrl, graph, ntpwgts, niparts)
        end

        M.Compute2WayPartitionParams(ctrl, graph)
        M.ConstructSeparator(ctrl, graph)
    elseif ctrl.iptype == M.METIS_IPTYPE_NODE then
        M.GrowBisectionNode(ctrl, graph, ntpwgts, niparts)
    else
        M.GK_ERREXIT("Unknown iptype of " .. tostring(ctrl.iptype))
    end

    -- (METIS_DBG_IPART: "Initial Sep")

    ctrl.dbglvl = dbglvl
end

-- This function computes a bisection of a graph by randomly assigning the vertices followed by
-- a bisection refinement. The resulting partition is returned in graph->where.
function M.RandomBisection(ctrl, graph, ntpwgts, niparts)
    local i, zeromaxpwgt
    local bestcut = 0
    local pwgts = {}

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt

    M.Allocate2WayPartitionMemory(ctrl, graph)
    local where = graph.where

    local bestwhere = M.iwspacemalloc(ctrl, nvtxs)
    local perm = M.iwspacemalloc(ctrl, nvtxs)

    zeromaxpwgt = idx_t(real_t(real_t(ctrl.ubfactors[0] * real_t(graph.tvwgt[0])) * ntpwgts[0]))

    for inbfs = 0, niparts - 1 do
        M.iset(nvtxs, 1, where)

        if inbfs > 0 then
            ctrl.rng_state = M.irandArrayPermute(nvtxs, perm, 0, idiv(nvtxs, 2), 1, ctrl.rng_state)
            pwgts[1] = graph.tvwgt[0]
            pwgts[0] = 0

            for ii = 0, nvtxs - 1 do
                i = perm[ii]
                if pwgts[0] + vwgt[i] < zeromaxpwgt then
                    where[i] = 0
                    pwgts[0] = pwgts[0] + vwgt[i]
                    pwgts[1] = pwgts[1] - vwgt[i]
                    if pwgts[0] > zeromaxpwgt then
                        break
                    end
                end
            end
        end

        -- Do some partition refinement
        M.Compute2WayPartitionParams(ctrl, graph)

        M.Balance2Way(ctrl, graph, ntpwgts)

        M.FM_2WayRefine(ctrl, graph, ntpwgts, 4)

        if inbfs == 0 or bestcut > graph.mincut then
            bestcut = graph.mincut
            M.icopy(nvtxs, where, 0, bestwhere, 0)
            if bestcut == 0 then
                break
            end
        end
    end

    graph.mincut = bestcut
    M.icopy(nvtxs, bestwhere, 0, where, 0)

    M.wspacepop(ctrl)
end

-- This function takes a graph and produces a bisection by using a region growing algorithm.
-- The resulting bisection is refined using FM. The resulting partition is returned in
-- graph->where.
function M.GrowBisection(ctrl, graph, ntpwgts, niparts)
    local i, k, drain, nleft, first, last, oneminpwgt, onemaxpwgt
    local bestcut = 0
    local pwgts = {}

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt

    M.Allocate2WayPartitionMemory(ctrl, graph)
    local where = graph.where

    local bestwhere = M.iwspacemalloc(ctrl, nvtxs)
    local queue = M.iwspacemalloc(ctrl, nvtxs)
    local touched = M.iwspacemalloc(ctrl, nvtxs)

    onemaxpwgt = idx_t(real_t(real_t(ctrl.ubfactors[0] * real_t(graph.tvwgt[0])) * ntpwgts[1]))
    oneminpwgt = idx_t((1.0 / ctrl.ubfactors[0]) * graph.tvwgt[0] * ntpwgts[1])

    for inbfs = 0, niparts - 1 do
        M.iset(nvtxs, 1, where)

        M.iset(nvtxs, 0, touched)

        pwgts[1] = graph.tvwgt[0]
        pwgts[0] = 0

        queue[0], ctrl.rng_state = M.irandInRange(nvtxs, ctrl.rng_state)
        touched[queue[0]] = 1
        first = 0
        last = 1
        nleft = nvtxs - 1
        drain = 0

        -- Start the BFS from queue to get a partition
        while true do
            if first % 64 == 63 then H.tick() end -- (the port's yield point)
            local skip = false -- continue
            if first == last then -- Empty. Disconnected graph!
                if nleft == 0 or drain ~= 0 then
                    break
                end

                k, ctrl.rng_state = M.irandInRange(nleft, ctrl.rng_state)
                i = 0
                while i < nvtxs do
                    if touched[i] == 0 then
                        if k == 0 then
                            break
                        else
                            k = k - 1
                        end
                    end
                    i = i + 1
                end

                queue[0] = i
                touched[i] = 1
                first = 0
                last = 1
                nleft = nleft - 1
            end

            i = queue[first]
            first = first + 1
            if pwgts[0] > 0 and pwgts[1] - vwgt[i] < oneminpwgt then
                drain = 1
                skip = true
            end

            if not skip then
                where[i] = 0
                pwgts[0] = pwgts[0] + vwgt[i]
                pwgts[1] = pwgts[1] - vwgt[i]
                if pwgts[1] <= onemaxpwgt then
                    break
                end

                drain = 0
                for j = xadj[i], xadj[i + 1] - 1 do
                    k = adjncy[j]
                    if touched[k] == 0 then
                        queue[last] = k
                        last = last + 1
                        touched[k] = 1
                        nleft = nleft - 1
                    end
                end
            end
        end

        -- Check to see if we hit any bad limiting cases
        if pwgts[1] == 0 then
            local r
            r, ctrl.rng_state = M.irandInRange(nvtxs, ctrl.rng_state)
            where[r] = 1
        end
        if pwgts[0] == 0 then
            local r
            r, ctrl.rng_state = M.irandInRange(nvtxs, ctrl.rng_state)
            where[r] = 0
        end

        -- Do some partition refinement
        M.Compute2WayPartitionParams(ctrl, graph)

        M.Balance2Way(ctrl, graph, ntpwgts)

        M.FM_2WayRefine(ctrl, graph, ntpwgts, ctrl.niter)

        if inbfs == 0 or bestcut > graph.mincut then
            bestcut = graph.mincut
            M.icopy(nvtxs, where, 0, bestwhere, 0)
            if bestcut == 0 then
                break
            end
        end
    end

    graph.mincut = bestcut
    M.icopy(nvtxs, bestwhere, 0, where, 0)

    M.wspacepop(ctrl)
end

-- This function takes a graph and produces a tri-section into left, right, and separator using
-- a region growing algorithm. The resulting separator is refined using node FM. The resulting
-- partition is returned in graph->where.
function M.GrowBisectionNode(ctrl, graph, ntpwgts, niparts)
    local i, j, k, drain, nleft, first, last, oneminpwgt, onemaxpwgt
    local bestcut = 0
    local pwgts = {}

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt

    local bestwhere = M.iwspacemalloc(ctrl, nvtxs)
    local queue = M.iwspacemalloc(ctrl, nvtxs)
    local touched = M.iwspacemalloc(ctrl, nvtxs)

    onemaxpwgt = idx_t(real_t(ctrl.ubfactors[0] * real_t(graph.tvwgt[0])) * 0.5)
    oneminpwgt = idx_t((1.0 / ctrl.ubfactors[0]) * graph.tvwgt[0] * 0.5)

    -- Allocate refinement memory. Allocate sufficient memory for both edge and node
    graph.pwgts = M.imalloc(3)
    graph.where = M.imalloc(nvtxs)
    graph.bndptr = M.imalloc(nvtxs)
    graph.bndind = M.imalloc(nvtxs)
    graph.id = M.imalloc(nvtxs)
    graph.ed = M.imalloc(nvtxs)
    graph.nrinfo = M.nrinfomalloc(nvtxs)

    local where = graph.where
    local bndind = graph.bndind

    for inbfs = 0, niparts - 1 do
        M.iset(nvtxs, 1, where)
        M.iset(nvtxs, 0, touched)

        pwgts[1] = graph.tvwgt[0]
        pwgts[0] = 0

        queue[0], ctrl.rng_state = M.irandInRange(nvtxs, ctrl.rng_state)
        touched[queue[0]] = 1
        first = 0
        last = 1
        nleft = nvtxs - 1
        drain = 0

        -- Start the BFS from queue to get a partition
        while true do
            if first % 64 == 63 then H.tick() end -- (the port's yield point)
            local skip = false -- continue
            if first == last then -- Empty. Disconnected graph!
                if nleft == 0 or drain ~= 0 then
                    break
                end

                k, ctrl.rng_state = M.irandInRange(nleft, ctrl.rng_state)
                i = 0
                while i < nvtxs do -- select the kth untouched vertex
                    if touched[i] == 0 then
                        if k == 0 then
                            break
                        else
                            k = k - 1
                        end
                    end
                    i = i + 1
                end

                queue[0] = i
                touched[i] = 1
                first = 0
                last = 1
                nleft = nleft - 1
            end

            i = queue[first]
            first = first + 1
            if pwgts[1] - vwgt[i] < oneminpwgt then
                drain = 1
                skip = true
            end

            if not skip then
                where[i] = 0
                pwgts[0] = pwgts[0] + vwgt[i]
                pwgts[1] = pwgts[1] - vwgt[i]
                if pwgts[1] <= onemaxpwgt then
                    break
                end

                drain = 0
                for j = xadj[i], xadj[i + 1] - 1 do
                    k = adjncy[j]
                    if touched[k] == 0 then
                        queue[last] = k
                        last = last + 1
                        touched[k] = 1
                        nleft = nleft - 1
                    end
                end
            end
        end

        -- Do some partition refinement
        M.Compute2WayPartitionParams(ctrl, graph)
        M.Balance2Way(ctrl, graph, ntpwgts)
        M.FM_2WayRefine(ctrl, graph, ntpwgts, 4)

        -- Construct and refine the vertex separator
        for i = 0, graph.nbnd - 1 do
            j = bndind[i]
            if xadj[j + 1] - xadj[j] > 0 then -- ignore islands
                where[j] = 2
            end
        end

        M.Compute2WayNodePartitionParams(ctrl, graph)
        M.FM_2WayNodeRefine2Sided(ctrl, graph, 1)
        M.FM_2WayNodeRefine1Sided(ctrl, graph, 4)

        if inbfs == 0 or bestcut > graph.mincut then
            bestcut = graph.mincut
            M.icopy(nvtxs, where, 0, bestwhere, 0)
        end
    end

    graph.mincut = bestcut
    M.icopy(nvtxs, bestwhere, 0, where, 0)

    M.wspacepop(ctrl)
end
