-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/sfm.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains code that implements an FM-based separator refinement
local H = LibILP.highs
local M = H.metis

local real_t, idx_t, idiv = M.real_t, M.idx_t, M.idiv
local gk_max, gk_min = M.gk_max, M.gk_min
local iabs = math.abs

-- This function performs a node-based FM refinement
function M.FM_2WayNodeRefine2Sided(ctrl, graph, niter)
    local i, j, k, jj, kk, nbnd, nswaps, nmind
    local edegrees
    local higain, oldgain, mincut, initcut, mincutorder
    local to, other, limit
    local badmaxpwgt, mindiff, newdiff
    local u, g = {}, {}
    local mult

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local adjncy = graph.adjncy_orig or graph.adjncy
    local vwgt = graph.vwgt

    local bndind = graph.bndind
    local bndptr = graph.bndptr
    local where = graph.where
    local pwgts = graph.pwgts
    local rinfo = graph.nrinfo

    local queues = {}
    queues[0] = M.rpqCreate(nvtxs)
    queues[1] = M.rpqCreate(nvtxs)

    local moved = M.iwspacemalloc(ctrl, nvtxs)
    local swaps = M.iwspacemalloc(ctrl, nvtxs)
    local mptr = M.iwspacemalloc(ctrl, nvtxs + 1)
    local mind = M.iwspacemalloc(ctrl, 2 * nvtxs)

    mult = real_t(0.5 * ctrl.ubfactors[0])
    badmaxpwgt = idx_t(real_t(mult * real_t(pwgts[0] + pwgts[1] + pwgts[2])))

    -- (METIS_DBG_REFINE report)

    for pass = 0, niter - 1 do
        M.iset(nvtxs, -1, moved)
        M.rpqReset(queues[0])
        M.rpqReset(queues[1])

        mincutorder = -1
        initcut = graph.mincut
        mincut = initcut
        nbnd = graph.nbnd

        -- use the swaps array in place of the traditional perm array to save memory
        ctrl.rng_state = M.irandArrayPermute(nbnd, swaps, 0, nbnd, 1, ctrl.rng_state)
        for ii = 0, nbnd - 1 do
            i = bndind[swaps[ii]]
            M.rpqInsert(queues[0], i, vwgt[i] - rinfo[i].edegrees[1])
            M.rpqInsert(queues[1], i, vwgt[i] - rinfo[i].edegrees[0])
        end

        limit = (ctrl.compress ~= 0 and gk_min(5 * nbnd, 400) or gk_min(2 * nbnd, 300))

        -- Get into the FM loop
        mptr[0] = 0
        nmind = 0
        mindiff = iabs(pwgts[0] - pwgts[1])
        to = (pwgts[0] < pwgts[1] and 0 or 1)
        nswaps = 0
        while nswaps < nvtxs do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            u[0] = M.rpqSeeTopVal(queues[0])
            u[1] = M.rpqSeeTopVal(queues[1])
            local stop = false
            if u[0] ~= -1 and u[1] ~= -1 then
                g[0] = vwgt[u[0]] - rinfo[u[0]].edegrees[1]
                g[1] = vwgt[u[1]] - rinfo[u[1]].edegrees[0]

                to = (g[0] > g[1] and 0 or (g[0] < g[1] and 1 or pass % 2))

                if pwgts[to] + vwgt[u[to]] > badmaxpwgt then
                    to = (to + 1) % 2
                end
            elseif u[0] == -1 and u[1] == -1 then
                stop = true
            elseif u[0] ~= -1 and pwgts[0] + vwgt[u[0]] <= badmaxpwgt then
                to = 0
            elseif u[1] ~= -1 and pwgts[1] + vwgt[u[1]] <= badmaxpwgt then
                to = 1
            else
                stop = true
            end
            if stop then break end

            other = (to + 1) % 2

            higain = M.rpqGetTop(queues[to])
            if moved[higain] == -1 then -- Delete if it was in the separator originally
                M.rpqDelete(queues[other], higain)
            end

            -- The following check is to ensure we break out if there is a possibility of
            -- over-running the mind array.
            if nmind + xadj[higain + 1] - xadj[higain] >= 2 * nvtxs - 1 then
                break
            end

            pwgts[2] = pwgts[2] - (vwgt[higain] - rinfo[higain].edegrees[other])

            newdiff = iabs(pwgts[to] + vwgt[higain] - (pwgts[other] - rinfo[higain].edegrees[other]))
            if pwgts[2] < mincut or (pwgts[2] == mincut and newdiff < mindiff) then
                mincut = pwgts[2]
                mincutorder = nswaps
                mindiff = newdiff
            else
                if nswaps - mincutorder > 2 * limit or
                    (nswaps - mincutorder > limit and pwgts[2] > 1.10 * mincut) then
                    pwgts[2] = pwgts[2] + (vwgt[higain] - rinfo[higain].edegrees[other])
                    break -- No further improvement, break out
                end
            end

            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
            pwgts[to] = pwgts[to] + vwgt[higain]
            where[higain] = to
            moved[higain] = nswaps
            swaps[nswaps] = higain

            -- Update the degrees of the affected nodes
            for j = xadj[higain], xadj[higain + 1] - 1 do
                k = adjncy[j]
                if where[k] == 2 then -- For the in-separator vertices modify their edegree[to]
                    oldgain = vwgt[k] - rinfo[k].edegrees[to]
                    rinfo[k].edegrees[to] = rinfo[k].edegrees[to] + vwgt[higain]
                    if moved[k] == -1 or moved[k] == -(2 + other) then
                        M.rpqUpdate(queues[other], k, oldgain - vwgt[higain])
                    end
                elseif where[k] == other then -- This vertex is pulled into the separator
                    nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)

                    mind[nmind] = k -- Keep track for rollback
                    nmind = nmind + 1
                    where[k] = 2
                    pwgts[other] = pwgts[other] - vwgt[k]

                    edegrees = rinfo[k].edegrees
                    edegrees[0] = 0
                    edegrees[1] = 0
                    for jj = xadj[k], xadj[k + 1] - 1 do
                        kk = adjncy[jj]
                        if where[kk] ~= 2 then
                            edegrees[where[kk]] = edegrees[where[kk]] + vwgt[kk]
                        else
                            oldgain = vwgt[kk] - rinfo[kk].edegrees[other]
                            rinfo[kk].edegrees[other] = rinfo[kk].edegrees[other] - vwgt[k]
                            if moved[kk] == -1 or moved[kk] == -(2 + to) then
                                M.rpqUpdate(queues[to], kk, oldgain + vwgt[k])
                            end
                        end
                    end

                    -- Insert the new vertex into the priority queue. Only one side!
                    if moved[k] == -1 then
                        M.rpqInsert(queues[to], k, vwgt[k] - edegrees[other])
                        moved[k] = -(2 + to)
                    end
                end
            end
            mptr[nswaps + 1] = nmind

            -- (METIS_DBG_MOVEINFO report)
            nswaps = nswaps + 1
        end

        -- Roll back computation
        nswaps = nswaps - 1
        while nswaps > mincutorder do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            higain = swaps[nswaps]

            to = where[higain]
            other = (to + 1) % 2
            pwgts[2] = pwgts[2] + vwgt[higain]
            pwgts[to] = pwgts[to] - vwgt[higain]
            where[higain] = 2
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, higain)

            edegrees = rinfo[higain].edegrees
            edegrees[0] = 0
            edegrees[1] = 0
            for j = xadj[higain], xadj[higain + 1] - 1 do
                k = adjncy[j]
                if where[k] == 2 then
                    rinfo[k].edegrees[to] = rinfo[k].edegrees[to] - vwgt[higain]
                else
                    edegrees[where[k]] = edegrees[where[k]] + vwgt[k]
                end
            end

            -- Push nodes out of the separator
            for j = mptr[nswaps], mptr[nswaps + 1] - 1 do
                k = mind[j]
                where[k] = other
                pwgts[other] = pwgts[other] + vwgt[k]
                pwgts[2] = pwgts[2] - vwgt[k]
                nbnd = M.BNDDelete(nbnd, bndind, bndptr, k)
                for jj = xadj[k], xadj[k + 1] - 1 do
                    kk = adjncy[jj]
                    if where[kk] == 2 then
                        rinfo[kk].edegrees[other] = rinfo[kk].edegrees[other] + vwgt[k]
                    end
                end
            end
            nswaps = nswaps - 1
        end

        -- (METIS_DBG_REFINE report)

        graph.mincut = mincut
        graph.nbnd = nbnd

        if mincutorder == -1 or mincut >= initcut then
            break
        end
    end

    M.rpqDestroy(queues[0])
    M.rpqDestroy(queues[1])

    M.wspacepop(ctrl)
end

-- This function performs a node-based FM refinement. Each refinement iteration is split into
-- two sub-iterations. In each sub-iteration only moves to one of the left/right partitions is
-- allowed; hence, it is one-sided.
function M.FM_2WayNodeRefine1Sided(ctrl, graph, niter)
    local i, j, k, jj, kk, nbnd, nswaps, nmind, iend
    local edegrees
    local higain, mincut, initcut, mincutorder
    local to, other, limit
    local badmaxpwgt, mindiff, newdiff
    local mult

    M.wspacepush(ctrl)

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local adjncy = graph.adjncy_orig or graph.adjncy
    local vwgt = graph.vwgt

    local bndind = graph.bndind
    local bndptr = graph.bndptr
    local where = graph.where
    local pwgts = graph.pwgts
    local rinfo = graph.nrinfo

    local queue = M.rpqCreate(nvtxs)

    local swaps = M.iwspacemalloc(ctrl, nvtxs)
    local mptr = M.iwspacemalloc(ctrl, nvtxs + 1)
    local mind = M.iwspacemalloc(ctrl, 2 * nvtxs)

    mult = real_t(0.5 * ctrl.ubfactors[0])
    badmaxpwgt = idx_t(real_t(mult * real_t(pwgts[0] + pwgts[1] + pwgts[2])))

    -- (METIS_DBG_REFINE report)

    to = (pwgts[0] < pwgts[1] and 1 or 0)
    for pass = 0, 2 * niter - 1 do -- the 2*niter is for the two sides
        other = to
        to = (to + 1) % 2

        M.rpqReset(queue)

        mincutorder = -1
        initcut = graph.mincut
        mincut = initcut
        nbnd = graph.nbnd

        -- use the swaps array in place of the traditional perm array to save memory
        ctrl.rng_state = M.irandArrayPermute(nbnd, swaps, 0, nbnd, 1, ctrl.rng_state)
        for ii = 0, nbnd - 1 do
            i = bndind[swaps[ii]]
            M.rpqInsert(queue, i, vwgt[i] - rinfo[i].edegrees[other])
        end

        limit = (ctrl.compress ~= 0 and gk_min(5 * nbnd, 500) or gk_min(3 * nbnd, 300))

        -- Get into the FM loop
        mptr[0] = 0
        nmind = 0
        mindiff = iabs(pwgts[0] - pwgts[1])
        nswaps = 0
        while nswaps < nvtxs do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            higain = M.rpqGetTop(queue)
            if higain == -1 then
                break
            end

            -- The following check is to ensure we break out if there is a possibility of
            -- over-running the mind array.
            if nmind + xadj[higain + 1] - xadj[higain] >= 2 * nvtxs - 1 then
                break
            end

            if pwgts[to] + vwgt[higain] > badmaxpwgt then
                break -- No point going any further. Balance will be bad
            end

            pwgts[2] = pwgts[2] - (vwgt[higain] - rinfo[higain].edegrees[other])

            newdiff = iabs(pwgts[to] + vwgt[higain] - (pwgts[other] - rinfo[higain].edegrees[other]))
            if pwgts[2] < mincut or (pwgts[2] == mincut and newdiff < mindiff) then
                mincut = pwgts[2]
                mincutorder = nswaps
                mindiff = newdiff
            else
                if nswaps - mincutorder > 3 * limit or
                    (nswaps - mincutorder > limit and pwgts[2] > 1.10 * mincut) then
                    pwgts[2] = pwgts[2] + (vwgt[higain] - rinfo[higain].edegrees[other])
                    break -- No further improvement, break out
                end
            end

            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
            pwgts[to] = pwgts[to] + vwgt[higain]
            where[higain] = to
            swaps[nswaps] = higain

            -- Update the degrees of the affected nodes
            for j = xadj[higain], xadj[higain + 1] - 1 do
                k = adjncy[j]

                if where[k] == 2 then -- For the in-separator vertices modify their edegree[to]
                    rinfo[k].edegrees[to] = rinfo[k].edegrees[to] + vwgt[higain]
                elseif where[k] == other then -- This vertex is pulled into the separator
                    nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)

                    mind[nmind] = k -- Keep track for rollback
                    nmind = nmind + 1
                    where[k] = 2
                    pwgts[other] = pwgts[other] - vwgt[k]

                    edegrees = rinfo[k].edegrees
                    edegrees[0] = 0
                    edegrees[1] = 0
                    jj = xadj[k]
                    iend = xadj[k + 1]
                    while jj < iend do
                        kk = adjncy[jj]
                        if where[kk] ~= 2 then
                            edegrees[where[kk]] = edegrees[where[kk]] + vwgt[kk]
                        else
                            rinfo[kk].edegrees[other] = rinfo[kk].edegrees[other] - vwgt[k]

                            -- Since the moves are one-sided this vertex has not been moved yet
                            M.rpqUpdate(queue, kk, vwgt[kk] - rinfo[kk].edegrees[other])
                        end
                        jj = jj + 1
                    end

                    -- Insert the new vertex into the priority queue. Safe due to one-sided
                    -- moves
                    M.rpqInsert(queue, k, vwgt[k] - edegrees[other])
                end
            end
            mptr[nswaps + 1] = nmind

            -- (METIS_DBG_MOVEINFO report)
            nswaps = nswaps + 1
        end

        -- Roll back computation
        nswaps = nswaps - 1
        while nswaps > mincutorder do
            if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
            higain = swaps[nswaps]

            pwgts[2] = pwgts[2] + vwgt[higain]
            pwgts[to] = pwgts[to] - vwgt[higain]
            where[higain] = 2
            nbnd = M.BNDInsert(nbnd, bndind, bndptr, higain)

            edegrees = rinfo[higain].edegrees
            edegrees[0] = 0
            edegrees[1] = 0
            for j = xadj[higain], xadj[higain + 1] - 1 do
                k = adjncy[j]
                if where[k] == 2 then
                    rinfo[k].edegrees[to] = rinfo[k].edegrees[to] - vwgt[higain]
                else
                    edegrees[where[k]] = edegrees[where[k]] + vwgt[k]
                end
            end

            -- Push nodes out of the separator
            for j = mptr[nswaps], mptr[nswaps + 1] - 1 do
                k = mind[j]
                where[k] = other
                pwgts[other] = pwgts[other] + vwgt[k]
                pwgts[2] = pwgts[2] - vwgt[k]
                nbnd = M.BNDDelete(nbnd, bndind, bndptr, k)
                jj = xadj[k]
                iend = xadj[k + 1]
                while jj < iend do
                    kk = adjncy[jj]
                    if where[kk] == 2 then
                        rinfo[kk].edegrees[other] = rinfo[kk].edegrees[other] + vwgt[k]
                    end
                    jj = jj + 1
                end
            end
            nswaps = nswaps - 1
        end

        -- (METIS_DBG_REFINE report)

        graph.mincut = mincut
        graph.nbnd = nbnd

        if pass % 2 == 1 and (mincutorder == -1 or mincut >= initcut) then
            break
        end
    end

    M.rpqDestroy(queue)

    M.wspacepop(ctrl)
end

-- This function balances the left/right partitions of a separator tri-section
function M.FM_2WayNodeBalance(ctrl, graph)
    local i, j, k, jj, kk, nbnd, gain
    local badmaxpwgt, higain, oldgain, to, other
    local edegrees
    local mult

    local nvtxs = graph.nvtxs
    local xadj = graph.xadj_orig or graph.xadj
    local adjncy = graph.adjncy_orig or graph.adjncy
    local vwgt = graph.vwgt

    local bndind = graph.bndind
    local bndptr = graph.bndptr
    local where = graph.where
    local pwgts = graph.pwgts
    local rinfo = graph.nrinfo

    mult = real_t(0.5 * ctrl.ubfactors[0])

    badmaxpwgt = idx_t(real_t(mult * real_t(pwgts[0] + pwgts[1])))
    if gk_max(pwgts[0], pwgts[1]) < badmaxpwgt then
        return
    end
    if iabs(pwgts[0] - pwgts[1]) < idiv(3 * graph.tvwgt[0], nvtxs) then
        return
    end

    M.wspacepush(ctrl)

    to = (pwgts[0] < pwgts[1] and 0 or 1)
    other = (to + 1) % 2

    local queue = M.rpqCreate(nvtxs)

    local perm = M.iwspacemalloc(ctrl, nvtxs)
    local moved = M.iset(nvtxs, -1, M.iwspacemalloc(ctrl, nvtxs))

    -- (METIS_DBG_REFINE report)

    nbnd = graph.nbnd
    ctrl.rng_state = M.irandArrayPermute(nbnd, perm, 0, nbnd, 1, ctrl.rng_state)
    for ii = 0, nbnd - 1 do
        i = bndind[perm[ii]]
        M.rpqInsert(queue, i, vwgt[i] - rinfo[i].edegrees[other])
    end

    -- Get into the FM loop
    for nswaps = 0, nvtxs - 1 do
        if nswaps % 32 == 31 then H.tick() end -- (the port's yield point)
        higain = M.rpqGetTop(queue)
        if higain == -1 then
            break
        end

        moved[higain] = 1

        gain = vwgt[higain] - rinfo[higain].edegrees[other]
        badmaxpwgt = idx_t(real_t(mult * real_t(pwgts[0] + pwgts[1])))

        -- break if other is now underwight
        if pwgts[to] > pwgts[other] then
            break
        end

        -- break if balance is achieved and no +ve or zero gain
        if gain < 0 and pwgts[other] < badmaxpwgt then
            break
        end

        -- skip this vertex if it will violate balance on the other side
        if not (pwgts[to] + vwgt[higain] > badmaxpwgt) then -- else: continue
            pwgts[2] = pwgts[2] - gain

            nbnd = M.BNDDelete(nbnd, bndind, bndptr, higain)
            pwgts[to] = pwgts[to] + vwgt[higain]
            where[higain] = to

            -- (METIS_DBG_MOVEINFO report)

            -- Update the degrees of the affected nodes
            for j = xadj[higain], xadj[higain + 1] - 1 do
                k = adjncy[j]
                if where[k] == 2 then -- For the in-separator vertices modify their edegree[to]
                    rinfo[k].edegrees[to] = rinfo[k].edegrees[to] + vwgt[higain]
                elseif where[k] == other then -- This vertex is pulled into the separator
                    nbnd = M.BNDInsert(nbnd, bndind, bndptr, k)

                    where[k] = 2
                    pwgts[other] = pwgts[other] - vwgt[k]

                    edegrees = rinfo[k].edegrees
                    edegrees[0] = 0
                    edegrees[1] = 0
                    for jj = xadj[k], xadj[k + 1] - 1 do
                        kk = adjncy[jj]
                        if where[kk] ~= 2 then
                            edegrees[where[kk]] = edegrees[where[kk]] + vwgt[kk]
                        else
                            oldgain = vwgt[kk] - rinfo[kk].edegrees[other]
                            rinfo[kk].edegrees[other] = rinfo[kk].edegrees[other] - vwgt[k]

                            if moved[kk] == -1 then
                                M.rpqUpdate(queue, kk, oldgain + vwgt[k])
                            end
                        end
                    end

                    -- Insert the new vertex into the priority queue
                    M.rpqInsert(queue, k, vwgt[k] - edegrees[other])
                end
            end
        end
    end

    -- (METIS_DBG_REFINE report)

    graph.mincut = pwgts[2]
    graph.nbnd = nbnd

    M.rpqDestroy(queue)

    M.wspacepop(ctrl)
end
