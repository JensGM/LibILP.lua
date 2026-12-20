-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/balance.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- Functions for the edge-based balancing
local H = LibILP.highs
local M = H.metis

local real_t, idx_t, idiv = M.real_t, M.idx_t, M.idiv
local gk_max, gk_min = M.gk_max, M.gk_min
local iabs, rabs = math.abs, math.abs
local band = bit.band

-- This function is the entry point of the bisection balancing algorithms.
function M.Balance2Way(ctrl, graph, ntpwgts)
    if M.ComputeLoadImbalanceDiff(graph, 2, ctrl.pijbm, ctrl.ubfactors) <= 0 then
        return
    end

    if graph.ncon == 1 then
        -- return right away if the balance is OK
        if rabs(real_t(real_t(ntpwgts[0] * real_t(graph.tvwgt[0])) - real_t(graph.pwgts[0]))) <
            real_t(idiv(3 * graph.tvwgt[0], graph.nvtxs)) then
            return
        end

        if graph.nbnd > 0 then
            M.Bnd2WayBalance(ctrl, graph, ntpwgts)
        else
            M.General2WayBalance(ctrl, graph, ntpwgts)
        end
    else
        M.McGeneral2WayBalance(ctrl, graph, ntpwgts)
    end
end

-- This function balances two partitions by moving boundary nodes from the domain that is
-- overweight to the one that is underweight.
function M.Bnd2WayBalance(ctrl, graph, ntpwgts)
    local i, k, kwgt, nbnd, from, to, tmp
    local higain, mincut, mindiff
    local tpwgts = {}

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local where = graph.where
    local id = graph.id
    local ed = graph.ed
    local pwgts = graph.pwgts
    local bndptr = graph.bndptr
    local bndind = graph.bndind

    local moved = M.iwspacemalloc(ctrl, nvtxs)
    local perm = M.iwspacemalloc(ctrl, nvtxs)

    -- Determine from which domain you will be moving data
    tpwgts[0] = idx_t(real_t(real_t(graph.tvwgt[0]) * ntpwgts[0]))
    tpwgts[1] = graph.tvwgt[0] - tpwgts[0]
    mindiff = iabs(tpwgts[0] - pwgts[0])
    from = (pwgts[0] < tpwgts[0] and 1 or 0)
    to = (from + 1) % 2

    local queue = M.rpqCreate(nvtxs)

    M.iset(nvtxs, -1, moved)

    -- Insert the boundary nodes of the proper partition whose size is OK in the priority queue
    nbnd = graph.nbnd
    ctrl.rng_state = M.irandArrayPermute(nbnd, perm, 0, idiv(nbnd, 5), 1, ctrl.rng_state)
    for ii = 0, nbnd - 1 do
        i = perm[ii]
        if where[bndind[i]] == from and vwgt[bndind[i]] <= mindiff then
            M.rpqInsert(queue, bndind[i], ed[bndind[i]] - id[bndind[i]])
        end
    end

    mincut = graph.mincut
    for nswaps = 0, nvtxs - 1 do
        higain = M.rpqGetTop(queue)
        if higain == -1 then
            break
        end

        if pwgts[to] + vwgt[higain] > tpwgts[to] then
            break
        end

        mincut = mincut - (ed[higain] - id[higain])
        pwgts[to] = pwgts[to] + vwgt[higain]
        pwgts[from] = pwgts[from] - vwgt[higain]

        where[higain] = to
        moved[higain] = nswaps

        -- Update the id[i]/ed[i] values of the affected nodes
        tmp = id[higain]; id[higain] = ed[higain]; ed[higain] = tmp
        if ed[higain] == 0 and xadj[higain] < xadj[higain + 1] then
            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
        end

        for j = xadj[higain], xadj[higain + 1] - 1 do
            k = adjncy[j]

            kwgt = (to == where[k] and adjwgt[j] or -adjwgt[j])
            id[k] = id[k] + kwgt
            ed[k] = ed[k] - kwgt

            -- Update its boundary information and queue position
            if bndptr[k] ~= -1 then -- If k was a boundary vertex
                if ed[k] == 0 then -- Not a boundary vertex any more
                    nbnd = M.BNDDelete(nbnd, bndind, bndptr, k)
                    if moved[k] == -1 and where[k] == from and vwgt[k] <= mindiff then -- Remove it if in the queues
                        M.rpqDelete(queue, k)
                    end
                else -- If it has not been moved, update its position in the queue
                    if moved[k] == -1 and where[k] == from and vwgt[k] <= mindiff then
                        M.rpqUpdate(queue, k, ed[k] - id[k])
                    end
                end
            else
                if ed[k] > 0 then -- It will now become a boundary vertex
                    nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)
                    if moved[k] == -1 and where[k] == from and vwgt[k] <= mindiff then
                        M.rpqInsert(queue, k, ed[k] - id[k])
                    end
                end
            end
        end
    end

    graph.mincut = mincut
    graph.nbnd = nbnd

    M.rpqDestroy(queue)

    M.wspacepop(ctrl)
end

-- This function balances two partitions by moving the highest gain (including negative gain)
-- vertices to the other domain. It is used only when the unbalance is due to non contiguous
-- subdomains. That is, the are no boundary vertices. It moves vertices from the domain that is
-- overweight to the one that is underweight.
function M.General2WayBalance(ctrl, graph, ntpwgts)
    local i, k, kwgt, nbnd, from, to, tmp
    local higain, mincut, mindiff
    local tpwgts = {}

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local where = graph.where
    local id = graph.id
    local ed = graph.ed
    local pwgts = graph.pwgts
    local bndptr = graph.bndptr
    local bndind = graph.bndind

    local moved = M.iwspacemalloc(ctrl, nvtxs)
    local perm = M.iwspacemalloc(ctrl, nvtxs)

    -- Determine from which domain you will be moving data
    tpwgts[0] = idx_t(real_t(real_t(graph.tvwgt[0]) * ntpwgts[0]))
    tpwgts[1] = graph.tvwgt[0] - tpwgts[0]
    mindiff = iabs(tpwgts[0] - pwgts[0])
    from = (pwgts[0] < tpwgts[0] and 1 or 0)
    to = (from + 1) % 2

    local queue = M.rpqCreate(nvtxs)

    M.iset(nvtxs, -1, moved)

    -- Insert the nodes of the proper partition whose size is OK in the priority queue
    ctrl.rng_state = M.irandArrayPermute(nvtxs, perm, 0, idiv(nvtxs, 5), 1, ctrl.rng_state)
    for ii = 0, nvtxs - 1 do
        i = perm[ii]
        if where[i] == from and vwgt[i] <= mindiff then
            M.rpqInsert(queue, i, ed[i] - id[i])
        end
    end

    mincut = graph.mincut
    nbnd = graph.nbnd
    for nswaps = 0, nvtxs - 1 do
        higain = M.rpqGetTop(queue)
        if higain == -1 then
            break
        end

        if pwgts[to] + vwgt[higain] > tpwgts[to] then
            break
        end

        mincut = mincut - (ed[higain] - id[higain])
        pwgts[to] = pwgts[to] + vwgt[higain]
        pwgts[from] = pwgts[from] - vwgt[higain]

        where[higain] = to
        moved[higain] = nswaps

        -- Update the id[i]/ed[i] values of the affected nodes
        tmp = id[higain]; id[higain] = ed[higain]; ed[higain] = tmp
        if ed[higain] == 0 and bndptr[higain] ~= -1 and xadj[higain] < xadj[higain + 1] then
            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
        end
        if ed[higain] > 0 and bndptr[higain] == -1 then
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, higain)
        end

        for j = xadj[higain], xadj[higain + 1] - 1 do
            k = adjncy[j]

            kwgt = (to == where[k] and adjwgt[j] or -adjwgt[j])
            id[k] = id[k] + kwgt
            ed[k] = ed[k] - kwgt

            -- Update the queue position
            if moved[k] == -1 and where[k] == from and vwgt[k] <= mindiff then
                M.rpqUpdate(queue, k, ed[k] - id[k])
            end

            -- Update its boundary information
            if ed[k] == 0 and bndptr[k] ~= -1 then
                nbnd = M.BNDDelete(nbnd, bndind, bndptr, k)
            elseif ed[k] > 0 and bndptr[k] == -1 then
                nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)
            end
        end
    end

    graph.mincut = mincut
    graph.nbnd = nbnd

    M.rpqDestroy(queue)

    M.wspacepop(ctrl)
end

-- This function performs an edge-based FM refinement
function M.McGeneral2WayBalance(ctrl, graph, ntpwgts)
    local i, k, kwgt, nbnd, from, to, limit, tmp, cnum
    local higain, mincut, newcut, mincutorder
    local minbal, newbal
    local nswaps

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local ncon = graph.ncon
    local xadj = graph.xadj_orig or graph.xadj
    local vwgt = graph.vwgt
    local adjncy = graph.adjncy_orig or graph.adjncy
    local adjwgt = graph.adjwgt
    local invtvwgt = graph.invtvwgt
    local where = graph.where
    local id = graph.id
    local ed = graph.ed
    local pwgts = graph.pwgts
    local bndptr = graph.bndptr
    local bndind = graph.bndind

    local moved = M.iwspacemalloc(ctrl, nvtxs)
    local swaps = M.iwspacemalloc(ctrl, nvtxs)
    local perm = M.iwspacemalloc(ctrl, nvtxs)
    local qnum = M.iwspacemalloc(ctrl, nvtxs)
    local newbalv = M.rwspacemalloc(ctrl, ncon)
    local minbalv = M.rwspacemalloc(ctrl, ncon)
    local qsizes = M.iwspacemalloc(ctrl, 2 * ncon)

    limit = idx_t(gk_min(gk_max(0.01 * nvtxs, 15), 100))

    -- Initialize the queues
    local queues = M.wspacemalloc(ctrl, 2 * ncon * M.SIZEOF_POINTER)
    for i = 0, 2 * ncon - 1 do
        queues[i] = M.rpqCreate(nvtxs)
        qsizes[i] = 0
    end

    for i = 0, nvtxs - 1 do
        qnum[i] = M.iargmax_nrm(ncon, vwgt, i * ncon, invtvwgt)
        qsizes[2 * qnum[i] + where[i]] = qsizes[2 * qnum[i] + where[i]] + 1
    end

    -- for the empty queues, move into them vertices from other queues
    for from = 0, 1 do
        for j = 0, ncon - 1 do
            if qsizes[2 * j + from] == 0 then
                for i = 0, nvtxs - 1 do
                    if where[i] == from then
                        k = M.iargmax2_nrm(ncon, vwgt, i * ncon, invtvwgt)
                        if k == j and
                            qsizes[2 * qnum[i] + from] > qsizes[2 * j + from] and
                            real_t(real_t(vwgt[i * ncon + qnum[i]]) * invtvwgt[qnum[i]]) <
                            1.3 * vwgt[i * ncon + j] * invtvwgt[j] then
                            qsizes[2 * qnum[i] + from] = qsizes[2 * qnum[i] + from] - 1
                            qsizes[2 * j + from] = qsizes[2 * j + from] + 1
                            qnum[i] = j
                        end
                    end
                end
            end
        end
    end

    minbal = M.ComputeLoadImbalanceDiffVec(graph, 2, ctrl.pijbm, ctrl.ubfactors, minbalv)
    mincut = graph.mincut
    newcut = mincut
    mincutorder = -1

    -- (METIS_DBG_REFINE report)

    M.iset(nvtxs, -1, moved)

    -- Insert all nodes in the priority queues
    nbnd = graph.nbnd
    ctrl.rng_state = M.irandArrayPermute(nvtxs, perm, 0, idiv(nvtxs, 10), 1, ctrl.rng_state)
    for ii = 0, nvtxs - 1 do
        i = perm[ii]
        M.rpqInsert(queues[2 * qnum[i] + where[i]], i, ed[i] - id[i])
    end

    nswaps = 0
    while nswaps < nvtxs do
        if minbal <= 0.0 then
            break
        end

        from, cnum = M.SelectQueue(graph, ctrl.pijbm, ctrl.ubfactors, queues)
        to = (from + 1) % 2

        if from == -1 then break end
        higain = M.rpqGetTop(queues[2 * cnum + from])
        if higain == -1 then
            break
        end

        newcut = newcut - (ed[higain] - id[higain])

        M.iaxpy(ncon, 1, vwgt, higain * ncon, 1, pwgts, to * ncon, 1)
        M.iaxpy(ncon, -1, vwgt, higain * ncon, 1, pwgts, from * ncon, 1)
        newbal = M.ComputeLoadImbalanceDiffVec(graph, 2, ctrl.pijbm, ctrl.ubfactors, newbalv)

        if newbal < minbal or (newbal == minbal and
                (newcut < mincut or
                    (newcut == mincut and M.BetterBalance2Way(ncon, minbalv, newbalv) ~= 0))) then
            mincut = newcut
            minbal = newbal
            mincutorder = nswaps
            M.rcopy(ncon, newbalv, minbalv)
        elseif nswaps - mincutorder > limit then -- We hit the limit, undo last move
            newcut = newcut + (ed[higain] - id[higain])
            M.iaxpy(ncon, 1, vwgt, higain * ncon, 1, pwgts, from * ncon, 1)
            M.iaxpy(ncon, -1, vwgt, higain * ncon, 1, pwgts, to * ncon, 1)
            break
        end

        where[higain] = to
        moved[higain] = nswaps
        swaps[nswaps] = higain

        -- (METIS_DBG_MOVEINFO report)

        -- Update the id[i]/ed[i] values of the affected nodes
        tmp = id[higain]; id[higain] = ed[higain]; ed[higain] = tmp
        if ed[higain] == 0 and bndptr[higain] ~= -1 and xadj[higain] < xadj[higain + 1] then
            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
        end
        if ed[higain] > 0 and bndptr[higain] == -1 then
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, higain)
        end

        for j = xadj[higain], xadj[higain + 1] - 1 do
            k = adjncy[j]

            kwgt = (to == where[k] and adjwgt[j] or -adjwgt[j])
            id[k] = id[k] + kwgt
            ed[k] = ed[k] - kwgt

            -- Update the queue position
            if moved[k] == -1 then
                M.rpqUpdate(queues[2 * qnum[k] + where[k]], k, ed[k] - id[k])
            end

            -- Update its boundary information
            if ed[k] == 0 and bndptr[k] ~= -1 then
                nbnd = M.BNDDelete(nbnd, bndind, bndptr, k)
            elseif ed[k] > 0 and bndptr[k] == -1 then
                nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)
            end
        end
        nswaps = nswaps + 1
    end

    -- Roll back computations
    nswaps = nswaps - 1
    while nswaps > mincutorder do
        higain = swaps[nswaps]

        where[higain] = (where[higain] + 1) % 2
        to = where[higain]
        tmp = id[higain]; id[higain] = ed[higain]; ed[higain] = tmp
        if ed[higain] == 0 and bndptr[higain] ~= -1 and xadj[higain] < xadj[higain + 1] then
            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
        elseif ed[higain] > 0 and bndptr[higain] == -1 then
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, higain)
        end

        M.iaxpy(ncon, 1, vwgt, higain * ncon, 1, pwgts, to * ncon, 1)
        M.iaxpy(ncon, -1, vwgt, higain * ncon, 1, pwgts, ((to + 1) % 2) * ncon, 1)
        for j = xadj[higain], xadj[higain + 1] - 1 do
            k = adjncy[j]

            kwgt = (to == where[k] and adjwgt[j] or -adjwgt[j])
            id[k] = id[k] + kwgt
            ed[k] = ed[k] - kwgt

            if bndptr[k] ~= -1 and ed[k] == 0 then
                nbnd = M.BNDDelete(nbnd, bndind, bndptr, k)
            end
            if bndptr[k] == -1 and ed[k] > 0 then
                nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)
            end
        end
        nswaps = nswaps - 1
    end

    -- (METIS_DBG_REFINE report)

    graph.mincut = mincut
    graph.nbnd = nbnd

    for i = 0, 2 * ncon - 1 do
        M.rpqDestroy(queues[i])
    end

    M.wspacepop(ctrl)
end
