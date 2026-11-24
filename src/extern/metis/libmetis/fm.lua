-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/fm.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- Functions for the edge-based FM refinement. SelectQueue's outputs *from and *cnum are its
-- return values: from, cnum = SelectQueue(graph, pijbm, ubfactors, queues).
local H = LibILP.highs
local M = H.metis

local real_t, idx_t, idiv = M.real_t, M.idx_t, M.idiv
local gk_max, gk_min = M.gk_max, M.gk_min
local iabs = math.abs

-- This function performs an edge-based FM refinement
function M.FM_2WayRefine(ctrl, graph, ntpwgts, niter)
    if graph.ncon == 1 then
        M.FM_2WayCutRefine(ctrl, graph, ntpwgts, niter)
    else
        M.FM_Mc2WayCutRefine(ctrl, graph, ntpwgts, niter)
    end
end

-- This function performs a cut-focused FM refinement
function M.FM_2WayCutRefine(ctrl, graph, ntpwgts, niter)
    local i, k, kwgt, nbnd, nswaps, from, to, limit, tmp
    local higain, mincut, mindiff, origdiff, initcut, newcut, mincutorder, avgvwgt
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
    local swaps = M.iwspacemalloc(ctrl, nvtxs)
    local perm = M.iwspacemalloc(ctrl, nvtxs)

    tpwgts[0] = idx_t(real_t(real_t(graph.tvwgt[0]) * ntpwgts[0]))
    tpwgts[1] = graph.tvwgt[0] - tpwgts[0]

    limit = idx_t(gk_min(gk_max(0.01 * nvtxs, 15), 100))
    avgvwgt = gk_min(idiv(pwgts[0] + pwgts[1], 20), idiv(2 * (pwgts[0] + pwgts[1]), nvtxs))

    local queues = {}
    queues[0] = M.rpqCreate(nvtxs)
    queues[1] = M.rpqCreate(nvtxs)

    -- (METIS_DBG_REFINE: Print2WayRefineStats)

    origdiff = iabs(tpwgts[0] - pwgts[0])
    M.iset(nvtxs, -1, moved)
    for pass = 0, niter - 1 do -- Do a number of passes
        M.rpqReset(queues[0])
        M.rpqReset(queues[1])

        mincutorder = -1
        initcut = graph.mincut
        mincut = initcut
        newcut = initcut
        mindiff = iabs(tpwgts[0] - pwgts[0])

        -- Insert boundary nodes in the priority queues
        nbnd = graph.nbnd
        ctrl.rng_state = M.irandArrayPermute(nbnd, perm, 0, nbnd, 1, ctrl.rng_state)
        for ii = 0, nbnd - 1 do
            i = perm[ii]
            M.rpqInsert(queues[where[bndind[i]]], bndind[i], ed[bndind[i]] - id[bndind[i]])
        end

        nswaps = 0
        while nswaps < nvtxs do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            from = (tpwgts[0] - pwgts[0] < tpwgts[1] - pwgts[1] and 0 or 1)
            to = (from + 1) % 2

            higain = M.rpqGetTop(queues[from])
            if higain == -1 then
                break
            end

            newcut = newcut - (ed[higain] - id[higain])
            pwgts[to] = pwgts[to] + vwgt[higain]
            pwgts[from] = pwgts[from] - vwgt[higain]

            if (newcut < mincut and iabs(tpwgts[0] - pwgts[0]) <= origdiff + avgvwgt) or
                (newcut == mincut and iabs(tpwgts[0] - pwgts[0]) < mindiff) then
                mincut = newcut
                mindiff = iabs(tpwgts[0] - pwgts[0])
                mincutorder = nswaps
            elseif nswaps - mincutorder > limit then -- We hit the limit, undo last move
                newcut = newcut + (ed[higain] - id[higain])
                pwgts[from] = pwgts[from] + vwgt[higain]
                pwgts[to] = pwgts[to] - vwgt[higain]
                break
            end

            where[higain] = to
            moved[higain] = nswaps
            swaps[nswaps] = higain

            -- (METIS_DBG_MOVEINFO report)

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
                        if moved[k] == -1 then -- Remove it if in the queues
                            M.rpqDelete(queues[where[k]], k)
                        end
                    else -- If it has not been moved, update its position in the queue
                        if moved[k] == -1 then
                            M.rpqUpdate(queues[where[k]], k, ed[k] - id[k])
                        end
                    end
                else
                    if ed[k] > 0 then -- It will now become a boundary vertex
                        nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)
                        if moved[k] == -1 then
                            M.rpqInsert(queues[where[k]], k, ed[k] - id[k])
                        end
                    end
                end
            end
            nswaps = nswaps + 1
        end

        -- Roll back computations
        for i = 0, nswaps - 1 do
            moved[swaps[i]] = -1 -- reset moved array
        end
        nswaps = nswaps - 1
        while nswaps > mincutorder do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            higain = swaps[nswaps]

            where[higain] = (where[higain] + 1) % 2
            to = where[higain]
            tmp = id[higain]; id[higain] = ed[higain]; ed[higain] = tmp
            if ed[higain] == 0 and bndptr[higain] ~= -1 and xadj[higain] < xadj[higain + 1] then
                nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
            elseif ed[higain] > 0 and bndptr[higain] == -1 then
                nbnd = M.BNDInsert(nbnd, bndind, bndptr, higain)
            end

            pwgts[to] = pwgts[to] + vwgt[higain]
            pwgts[(to + 1) % 2] = pwgts[(to + 1) % 2] - vwgt[higain]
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

        graph.mincut = mincut
        graph.nbnd = nbnd

        -- (METIS_DBG_REFINE: Print2WayRefineStats)

        if mincutorder <= 0 or mincut == initcut then
            break
        end
    end

    M.rpqDestroy(queues[0])
    M.rpqDestroy(queues[1])

    M.wspacepop(ctrl)
end

-- This function performs a cut-focused multi-constraint FM refinement
function M.FM_Mc2WayCutRefine(ctrl, graph, ntpwgts, niter)
    local i, k, kwgt, nbnd, nswaps, from, to, limit, tmp, cnum
    local higain, mincut, initcut, newcut, mincutorder
    local origbal, minbal, newbal, rgain, ffactor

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
    local ubfactors = M.rwspacemalloc(ctrl, ncon)
    local newbalv = M.rwspacemalloc(ctrl, ncon)
    local minbalv = M.rwspacemalloc(ctrl, ncon)

    limit = idx_t(gk_min(gk_max(0.01 * nvtxs, 25), 150))

    -- Determine a fudge factor to allow the refinement routines to get out of tight balancing
    -- constraints.
    ffactor = real_t(.5 / gk_max(20, nvtxs))

    -- Initialize the queues
    local queues = M.wspacemalloc(ctrl, 2 * ncon * M.SIZEOF_POINTER)
    for i = 0, 2 * ncon - 1 do
        queues[i] = M.rpqCreate(nvtxs)
    end
    for i = 0, nvtxs - 1 do
        qnum[i] = M.iargmax_nrm(ncon, vwgt, i * ncon, invtvwgt)
    end

    -- Determine the unbalance tolerance for each constraint. The tolerance is equal to the
    -- maximum of the original load imbalance and the user-supplied allowed tolerance. The
    -- rationale behind this approach is to allow the refinement routine to improve the cut,
    -- without having to worry about fixing load imbalance problems. The load imbalance is
    -- addressed by the balancing routines.
    origbal = M.ComputeLoadImbalanceDiffVec(graph, 2, ctrl.pijbm, ctrl.ubfactors, ubfactors)
    for i = 0, ncon - 1 do
        ubfactors[i] = (ubfactors[i] > 0 and real_t(ctrl.ubfactors[i] + ubfactors[i]) or ctrl.ubfactors[i])
    end

    -- (METIS_DBG_REFINE: Print2WayRefineStats)

    M.iset(nvtxs, -1, moved)
    for pass = 0, niter - 1 do -- Do a number of passes
        for i = 0, 2 * ncon - 1 do
            M.rpqReset(queues[i])
        end

        mincutorder = -1
        initcut = graph.mincut
        mincut = initcut
        newcut = initcut

        minbal = M.ComputeLoadImbalanceDiffVec(graph, 2, ctrl.pijbm, ubfactors, minbalv)

        -- Insert boundary nodes in the priority queues
        nbnd = graph.nbnd
        ctrl.rng_state = M.irandArrayPermute(nbnd, perm, 0, idiv(nbnd, 5), 1, ctrl.rng_state)
        for ii = 0, nbnd - 1 do
            i = bndind[perm[ii]]
            rgain = real_t(ed[i] - id[i])
            M.rpqInsert(queues[2 * qnum[i] + where[i]], i, rgain)
        end

        nswaps = 0
        while nswaps < nvtxs do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            from, cnum = M.SelectQueue(graph, ctrl.pijbm, ubfactors, queues)

            to = (from + 1) % 2

            if from == -1 then break end
            higain = M.rpqGetTop(queues[2 * cnum + from])
            if higain == -1 then
                break
            end

            newcut = newcut - (ed[higain] - id[higain])

            M.iaxpy(ncon, 1, vwgt, higain * ncon, 1, pwgts, to * ncon, 1)
            M.iaxpy(ncon, -1, vwgt, higain * ncon, 1, pwgts, from * ncon, 1)
            newbal = M.ComputeLoadImbalanceDiffVec(graph, 2, ctrl.pijbm, ubfactors, newbalv)

            if (newcut < mincut and newbal <= ffactor) or
                (newcut == mincut and (newbal < minbal or
                    (newbal == minbal and M.BetterBalance2Way(ncon, minbalv, newbalv) ~= 0))) then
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
                        if moved[k] == -1 then -- Remove it if in the queues
                            M.rpqDelete(queues[2 * qnum[k] + where[k]], k)
                        end
                    else -- If it has not been moved, update its position in the queue
                        if moved[k] == -1 then
                            rgain = real_t(ed[k] - id[k])
                            M.rpqUpdate(queues[2 * qnum[k] + where[k]], k, rgain)
                        end
                    end
                else
                    if ed[k] > 0 then -- It will now become a boundary vertex
                        nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)
                        if moved[k] == -1 then
                            rgain = real_t(ed[k] - id[k])
                            M.rpqInsert(queues[2 * qnum[k] + where[k]], k, rgain)
                        end
                    end
                end
            end
            nswaps = nswaps + 1
        end

        -- Roll back computations
        for i = 0, nswaps - 1 do
            moved[swaps[i]] = -1 -- reset moved array
        end
        nswaps = nswaps - 1
        while nswaps > mincutorder do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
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

        graph.mincut = mincut
        graph.nbnd = nbnd

        -- (METIS_DBG_REFINE: Print2WayRefineStats)

        if mincutorder <= 0 or mincut == initcut then
            break
        end
    end

    for i = 0, 2 * ncon - 1 do
        M.rpqDestroy(queues[i])
    end

    M.wspacepop(ctrl)
end

-- This function selects the partition number and the queue from which we will move vertices
-- out. Returns from, cnum.
function M.SelectQueue(graph, pijbm, ubfactors, queues)
    local i, max, tmp
    local from, cnum

    local ncon = graph.ncon

    from = -1
    cnum = -1

    -- First determine the side and the queue, irrespective of the presence of nodes. The side &
    -- queue is determined based on the most violated balancing constraint.
    max = 0.0
    for part = 0, 1 do
        for i = 0, ncon - 1 do
            tmp = real_t(real_t(real_t(graph.pwgts[part * ncon + i]) * pijbm[part * ncon + i]) - ubfactors[i])
            -- the '=' in the test below is to ensure that under tight constraints the partition
            -- that is at the max is selected
            if tmp >= max then
                max = tmp
                from = part
                cnum = i
            end
        end
    end

    if from ~= -1 then
        -- in case the desired queue is empty, select a queue from the same side
        if M.rpqLength(queues[2 * cnum + from]) == 0 then
            i = 0
            while i < ncon do
                if M.rpqLength(queues[2 * i + from]) > 0 then
                    max = real_t(real_t(real_t(graph.pwgts[from * ncon + i]) * pijbm[from * ncon + i]) - ubfactors[i])
                    cnum = i
                    break
                end
                i = i + 1
            end

            i = i + 1
            while i < ncon do
                tmp = real_t(real_t(real_t(graph.pwgts[from * ncon + i]) * pijbm[from * ncon + i]) - ubfactors[i])
                if tmp > max and M.rpqLength(queues[2 * i + from]) > 0 then
                    max = tmp
                    cnum = i
                end
                i = i + 1
            end
        end
    else
        -- the partitioning does not violate balancing constraints, in which case select a
        -- queue based on cut criteria
        for part = 0, 1 do
            for i = 0, ncon - 1 do
                if M.rpqLength(queues[2 * i + part]) > 0 and
                    (from == -1 or M.rpqSeeTopKey(queues[2 * i + part]) > max) then
                    max = M.rpqSeeTopKey(queues[2 * i + part])
                    from = part
                    cnum = i
                end
            end
        end
    end

    return from, cnum
end

-- Prints statistics about the refinement
function M.Print2WayRefineStats(ctrl, graph, ntpwgts, deltabal, mincutorder)
end
