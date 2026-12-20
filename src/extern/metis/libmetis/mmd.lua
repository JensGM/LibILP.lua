-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/mmd.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- The following C function was developed from a FORTRAN subroutine in SPARSPAK written by
-- Eleanor Chu, Alan George, Joseph Liu and Esmond Ng. The FORTRAN-to-C transformation and
-- modifications such as dynamic memory allocation and deallocation were performed by Chunguang
-- Sun. Taken from SMMS, George 12/13/94. The meaning of invperm, and perm vectors is different
-- from that in genqmd_ of SparsPak.
--
-- How the C is carried over:
--   * genmmd works on one-based arrays: the C decrements its pointers ("adjust from C to
--     Fortran") and increments them again at the end. The port copies the arrays it is given
--     into one-based tables (entry i+1 holds the C array's entry i) and, at the end, copies
--     back those the caller sees (xadj, adjncy, invp, perm; head, qsize, list and marker are
--     the caller's workspace and are copied back too). mmdelm, mmdint, mmdnum and mmdupd are
--     called with the one-based tables, as in C.
--   * The goto statements become loops: a "goto nX" that restarts a scan of a linked list of
--     elements is a repeat of that scan (restart = true); the state machine of mmdupd is a loop
--     over a label variable.
--   * *ncsub, an output, is genmmd's return value; mmdupd's *mdeg and *tag are passed and
--     returned: mdeg, tag = mmdupd(...).
local H = LibILP.highs
local M = H.metis

local gk_min = M.gk_min

-- one-based copy of a[0 .. count-1]
local function toFortran(a, count)
    local f = {}
    for i = 0, count - 1 do f[i + 1] = a[i] end
    return f
end

-- back into the caller's zero-based array
local function fromFortran(f, a, count)
    for i = 0, count - 1 do a[i] = f[i + 1] end
end

--  genmmd  -- multiple minimum external degree
--  purpose -- this routine implements the minimum degree algorithm. it makes use of the
--     implicit representation of elimination graphs by quotient graphs, and the notion of
--     indistinguishable nodes. It also implements the modifications by multiple elimination and
--     minimum external degree. Caution -- the adjacency vector adjncy will be destroyed.
--  Input parameters --
--     neqns -- number of equations.
--     (xadj, adjncy) -- the adjacency structure.
--     delta  -- tolerance value for multiple elimination.
--     maxint -- maximum machine representable (short) integer (any smaller estimate will do)
--               for marking nodes.
--  Output parameters --
--     perm -- the minimum degree ordering.
--     invp -- the inverse of perm.
--     *ncsub -- an upper bound on the number of nonzero subscripts for the compressed storage
--               scheme (the return value; nil when neqns <= 0, where C leaves it alone).
--  Working parameters --
--     head -- vector for head of degree lists.
--     invp  -- used temporarily for degree forward link.
--     perm  -- used temporarily for degree backward link.
--     qsize -- vector for size of supernodes.
--     list -- vector for temporary linked lists.
--     marker -- a temporary marker vector.
--  Subroutines used -- mmdelm, mmdint, mmdnum, mmdupd.
--  The workspace arrays must have room for neqns+5 entries (as MMDOrder allocates them).
function M.genmmd(neqns, xadj, adjncy, invp, perm, delta, head, qsize, list, marker, maxint)
    local ehead, mdeg, mdlmt, mdeg_node, nextmd, num, tag, ncsub

    if neqns <= 0 then
        return nil
    end

    -- adjust from C to Fortran
    local nadj = xadj[neqns]
    local c_xadj, c_adjncy, c_invp, c_perm = xadj, adjncy, invp, perm
    local c_head, c_qsize, c_list, c_marker = head, qsize, list, marker
    xadj = toFortran(c_xadj, neqns + 1)
    adjncy = toFortran(c_adjncy, nadj - 1) -- the C relabels to one-based: xadj[neqns] is nnz+1
    invp = toFortran(c_invp, neqns + 5)
    perm = toFortran(c_perm, neqns + 5)
    head = toFortran(c_head, neqns + 5)
    qsize = toFortran(c_qsize, neqns + 5)
    list = toFortran(c_list, neqns + 5)
    marker = toFortran(c_marker, neqns + 5)

    -- initialization for the minimum degree algorithm
    ncsub = 0
    M.mmdint(neqns, xadj, adjncy, head, invp, perm, qsize, list, marker)

    -- 'num' counts the number of ordered nodes plus 1
    num = 1

    -- eliminate all isolated nodes
    nextmd = head[1]
    while nextmd > 0 do
        mdeg_node = nextmd
        nextmd = invp[mdeg_node]
        marker[mdeg_node] = maxint
        invp[mdeg_node] = -num
        num = num + 1
    end

    -- search for node of the minimum degree. 'mdeg' is the current minimum degree; 'tag' is
    -- used to facilitate marking nodes.
    if not (num > neqns) then -- else goto n1000
        tag = 1
        head[1] = 0
        mdeg = 2

        -- infinite loop here
        while true do
            while head[mdeg] <= 0 do
                mdeg = mdeg + 1
            end

            -- use value of 'delta' to set up 'mdlmt', which governs when a degree update is to
            -- be performed.
            -- mdlmt = mdeg + delta;
            -- the need for gk_min() was identified by jsf67
            mdlmt = gk_min(neqns, mdeg + delta)
            ehead = 0

            local done = false -- goto n1000
            while true do -- n500:
                mdeg_node = head[mdeg]
                local to900 = false
                while mdeg_node <= 0 do
                    mdeg = mdeg + 1

                    if mdeg > mdlmt then
                        to900 = true -- goto n900
                        break
                    end
                    mdeg_node = head[mdeg]
                end
                if to900 then break end

                -- remove 'mdeg_node' from the degree structure
                nextmd = invp[mdeg_node]
                head[mdeg] = nextmd
                if nextmd > 0 then
                    perm[nextmd] = -mdeg
                end
                invp[mdeg_node] = -num
                ncsub = ncsub + mdeg + qsize[mdeg_node] - 2
                if (num + qsize[mdeg_node]) > neqns then
                    done = true -- goto n1000
                    break
                end

                -- eliminate 'mdeg_node' and perform quotient graph transformation. reset 'tag'
                -- value if necessary.
                tag = tag + 1
                if tag >= maxint then
                    tag = 1
                    for i = 1, neqns do
                        if marker[i] < maxint then
                            marker[i] = 0
                        end
                    end
                end

                if tag % 16 == 0 then H.tick() end -- (the port's yield point)
                M.mmdelm(mdeg_node, xadj, adjncy, head, invp, perm, qsize, list, marker, maxint, tag)

                num = num + qsize[mdeg_node]
                list[mdeg_node] = ehead
                ehead = mdeg_node
                if not (delta >= 0) then -- else goto n500
                    break
                end
            end
            if done then break end

            -- n900:
            -- update degrees of the nodes involved in the minimum degree nodes elimination.
            if num > neqns then
                break -- goto n1000
            end
            mdeg, tag = M.mmdupd(ehead, neqns, xadj, adjncy, delta, mdeg, head, invp, perm, qsize, list,
                marker, maxint, tag)
        end -- end of -- while ( 1 ) --
    end

    -- n1000:
    M.mmdnum(neqns, perm, invp, qsize)

    -- Adjust from Fortran back to C
    fromFortran(xadj, c_xadj, neqns + 1)
    fromFortran(adjncy, c_adjncy, nadj - 1)
    fromFortran(invp, c_invp, neqns + 5)
    fromFortran(perm, c_perm, neqns + 5)
    fromFortran(head, c_head, neqns + 5)
    fromFortran(qsize, c_qsize, neqns + 5)
    fromFortran(list, c_list, neqns + 5)
    fromFortran(marker, c_marker, neqns + 5)

    return ncsub
end

--  mmdelm ...... multiple minimum degree elimination
--  Purpose -- This routine eliminates the node mdeg_node of minimum degree from the adjacency
--     structure, which is stored in the quotient graph format. It also transforms the quotient
--     graph representation of the elimination graph.
--  Input parameters --
--     mdeg_node -- node of minimum degree.
--     maxint -- estimate of maximum representable (short) integer.
--     tag    -- tag value.
--  Updated parameters --
--     (xadj, adjncy) -- updated adjacency structure.
--     (head, forward, backward) -- degree doubly linked structure.
--     qsize -- size of supernode.
--     marker -- marker vector.
--     list -- temporary linked list of eliminated nabors.
function M.mmdelm(mdeg_node, xadj, adjncy, head, forward, backward, qsize, list, marker, maxint, tag)
    local element, istop, istart, jstop, jstart, link, nabor, node, npv, nqnbrs, nxnode,
        pvnode, rlmt, rloc, rnode, xqnbr

    -- find the reachable set of 'mdeg_node' and place it in the data structure.
    marker[mdeg_node] = tag
    istart = xadj[mdeg_node]
    istop = xadj[mdeg_node + 1] - 1

    -- 'element' points to the beginning of the list of eliminated nabors of 'mdeg_node', and
    -- 'rloc' gives the storage location for the next reachable node.
    element = 0
    rloc = istart
    rlmt = istop
    for i = istart, istop do
        nabor = adjncy[i]
        if nabor == 0 then break end
        if marker[nabor] < tag then
            marker[nabor] = tag
            if forward[nabor] < 0 then
                list[nabor] = element
                element = nabor
            else
                adjncy[rloc] = nabor
                rloc = rloc + 1
            end
        end -- end of -- if --
    end -- end of -- for --

    -- merge with reachable nodes from generalized elements.
    while element > 0 do
        adjncy[rlmt] = -element
        link = element

        local restart = true
        while restart do -- n400:
            restart = false
            jstart = xadj[link]
            jstop = xadj[link + 1] - 1
            for j = jstart, jstop do
                node = adjncy[j]
                link = -node
                if node < 0 then
                    restart = true -- goto n400
                    break
                end
                if node == 0 then break end
                if marker[node] < tag and forward[node] >= 0 then
                    marker[node] = tag
                    -- use storage from eliminated nodes if necessary.
                    while rloc >= rlmt do
                        link = -adjncy[rlmt]
                        rloc = xadj[link]
                        rlmt = xadj[link + 1] - 1
                    end
                    adjncy[rloc] = node
                    rloc = rloc + 1
                end
            end -- end of -- for ( j = jstart; --
        end
        element = list[element]
    end -- end of -- while ( element > 0 ) --
    if rloc <= rlmt then adjncy[rloc] = 0 end
    -- for each node in the reachable set, do the following.
    link = mdeg_node

    local restart = true
    while restart do -- n1100:
        restart = false
        istart = xadj[link]
        istop = xadj[link + 1] - 1
        for i = istart, istop do
            rnode = adjncy[i]
            link = -rnode
            if rnode < 0 then
                restart = true -- goto n1100
                break
            end
            if rnode == 0 then return end

            -- 'rnode' is in the degree list structure.
            pvnode = backward[rnode]
            if pvnode ~= 0 and pvnode ~= (-maxint) then
                -- then remove 'rnode' from the structure.
                nxnode = forward[rnode]
                if nxnode > 0 then backward[nxnode] = pvnode end
                if pvnode > 0 then forward[pvnode] = nxnode end
                npv = -pvnode
                if pvnode < 0 then head[npv] = nxnode end
            end

            -- purge inactive quotient nabors of 'rnode'.
            jstart = xadj[rnode]
            jstop = xadj[rnode + 1] - 1
            xqnbr = jstart
            for j = jstart, jstop do
                nabor = adjncy[j]
                if nabor == 0 then break end
                if marker[nabor] < tag then
                    adjncy[xqnbr] = nabor
                    xqnbr = xqnbr + 1
                end
            end

            -- no active nabor after the purging.
            nqnbrs = xqnbr - jstart
            if nqnbrs <= 0 then
                -- merge 'rnode' with 'mdeg_node'.
                qsize[mdeg_node] = qsize[mdeg_node] + qsize[rnode]
                qsize[rnode] = 0
                marker[rnode] = maxint
                forward[rnode] = -mdeg_node
                backward[rnode] = -maxint
            else
                -- flag 'rnode' for degree update, and add 'mdeg_node' as a nabor of 'rnode'.
                forward[rnode] = nqnbrs + 1
                backward[rnode] = 0
                adjncy[xqnbr] = mdeg_node
                xqnbr = xqnbr + 1
                if xqnbr <= jstop then adjncy[xqnbr] = 0 end
            end
        end -- end of -- for ( i = istart; --
    end
    return
end

--  mmdint ---- mult minimum degree initialization
--  purpose -- this routine performs initialization for the multiple elimination version of
--     the minimum degree algorithm.
--  input parameters --
--     neqns  -- number of equations.
--     (xadj, adjncy) -- adjacency structure.
--  output parameters --
--     (head, dfrow, backward) -- degree doubly linked structure.
--     qsize -- size of supernode ( initialized to one).
--     list -- linked list.
--     marker -- marker vector.
function M.mmdint(neqns, xadj, adjncy, head, forward, backward, qsize, list, marker)
    local fnode, ndeg

    for node = 1, neqns do
        head[node] = 0
        qsize[node] = 1
        marker[node] = 0
        list[node] = 0
    end

    -- initialize the degree doubly linked lists.
    for node = 1, neqns do
        ndeg = xadj[node + 1] - xadj[node] + 1
        fnode = head[ndeg]
        forward[node] = fnode
        head[ndeg] = node
        if fnode > 0 then
            backward[fnode] = node
        end
        backward[node] = -ndeg
    end

    return 0
end

-- mmdnum --- multi minimum degree numbering
-- purpose -- this routine performs the final step in producing the permutation and inverse
--    permutation vectors in the multiple elimination version of the minimum degree ordering
--    algorithm.
-- input parameters --
--     neqns -- number of equations.
--     qsize -- size of supernodes at elimination.
-- updated parameters --
--     invp -- inverse permutation vector. on input, if qsize[node] = 0, then node has been
--             merged into the node -invp[node]; otherwise, -invp[node] is its inverse
--             labelling.
-- output parameters --
--     perm -- the permutation vector.
function M.mmdnum(neqns, perm, invp, qsize)
    local father, nextf, nqsize, num, root

    for node = 1, neqns do
        nqsize = qsize[node]
        if nqsize <= 0 then perm[node] = invp[node] end
        if nqsize > 0 then perm[node] = -invp[node] end
    end

    -- for each node which has been merged, do the following.
    for node = 1, neqns do
        if perm[node] <= 0 then
            -- trace the merged tree until one which has not been merged, call it root.
            father = node
            while perm[father] <= 0 do
                father = -perm[father]
            end

            -- number node after root.
            root = father
            num = perm[root] + 1
            invp[node] = -num
            perm[root] = num

            -- shorten the merged tree.
            father = node
            nextf = -perm[father]
            while nextf > 0 do
                perm[father] = -root
                father = nextf
                nextf = -perm[father]
            end
        end -- end of -- if ( perm[node] <= 0 ) --
    end -- end of -- for ( node = 1; --

    -- ready to compute perm.
    for node = 1, neqns do
        num = -invp[node]
        invp[node] = num
        perm[num] = node
    end
    return
end

-- mmdupd ---- multiple minimum degree update
-- purpose -- this routine updates the degrees of nodes after a multiple elimination step.
-- input parameters --
--    ehead -- the beginning of the list of eliminated nodes (i.e., newly formed elements).
--    neqns -- number of equations.
--    (xadj, adjncy) -- adjacency structure.
--    delta -- tolerance value for multiple elimination.
--    maxint -- maximum machine representable (short) integer.
-- updated parameters --
--    mdeg -- new minimum degree after degree update.
--    (head, forward, backward) -- degree doubly linked structure.
--    qsize -- size of supernode.
--    list -- marker vector for degree update.
--    *tag   -- tag value.
-- Returns mdeg, tag.
function M.mmdupd(ehead, neqns, xadj, adjncy, delta, mdeg, head, forward, backward, qsize, list,
                  marker, maxint, tag)
    local deg, deg0, element, enode, fnode, iq2, istop, istart, jstop, jstart, link, mdeg0, mtag,
        nabor, node, q2head, qxhead

    mdeg0 = mdeg + delta
    element = ehead

    local label = 100
    while true do
        if label == 100 then -- n100:
            if element <= 0 then return mdeg, tag end

            -- for each of the newly formed element, do the following. reset tag value if
            -- necessary.
            mtag = tag + mdeg0
            if mtag >= maxint then
                tag = 1
                for i = 1, neqns do
                    if marker[i] < maxint then marker[i] = 0 end
                end
                mtag = tag + mdeg0
            end

            -- create two linked lists from nodes associated with 'element': one with two
            -- nabors (q2head) in the adjacency structure, and the other with more than two
            -- nabors (qxhead). also compute 'deg0', number of nodes in this element.
            q2head = 0
            qxhead = 0
            deg0 = 0
            link = element

            local restart = true
            while restart do -- n400:
                restart = false
                istart = xadj[link]
                istop = xadj[link + 1] - 1
                for i = istart, istop do
                    enode = adjncy[i]
                    link = -enode
                    if enode < 0 then
                        restart = true -- goto n400
                        break
                    end
                    if enode == 0 then break end
                    if qsize[enode] ~= 0 then
                        deg0 = deg0 + qsize[enode]
                        marker[enode] = mtag

                        -- 'enode' requires a degree update
                        if backward[enode] == 0 then
                            -- place either in qxhead or q2head list.
                            if forward[enode] ~= 2 then
                                list[enode] = qxhead
                                qxhead = enode
                            else
                                list[enode] = q2head
                                q2head = enode
                            end
                        end
                    end -- enf of -- if ( qsize[enode] != 0 ) --
                end -- end of -- for ( i = istart; --
            end

            -- for each node in q2 list, do the following.
            enode = q2head
            iq2 = 1
            label = 900
        elseif label == 900 then -- n900:
            if enode <= 0 then
                label = 1500
            elseif backward[enode] ~= 0 then
                label = 2200
            else
                tag = tag + 1
                deg = deg0

                -- identify the other adjacent element nabor.
                istart = xadj[enode]
                nabor = adjncy[istart]
                if nabor == element then nabor = adjncy[istart + 1] end
                link = nabor
                if forward[nabor] >= 0 then
                    -- nabor is uneliminated, increase degree count.
                    deg = deg + qsize[nabor]
                    label = 2100
                else
                    -- the nabor is eliminated. for each node in the 2nd element do the
                    -- following.
                    local restart = true
                    while restart do -- n1000:
                        restart = false
                        istart = xadj[link]
                        istop = xadj[link + 1] - 1
                        for i = istart, istop do
                            node = adjncy[i]
                            link = -node
                            if node ~= enode then
                                if node < 0 then
                                    restart = true -- goto n1000
                                    break
                                end
                                if node == 0 then break end -- goto n2100
                                if qsize[node] ~= 0 then
                                    if marker[node] < tag then
                                        -- 'node' is not yet considered.
                                        marker[node] = tag
                                        deg = deg + qsize[node]
                                    else
                                        if backward[node] == 0 then
                                            if forward[node] == 2 then
                                                -- 'node' is indistinguishable from 'enode'.
                                                -- merge them into a new supernode.
                                                qsize[enode] = qsize[enode] + qsize[node]
                                                qsize[node] = 0
                                                marker[node] = maxint
                                                forward[node] = -enode
                                                backward[node] = -maxint
                                            else
                                                -- 'node' is outmacthed by 'enode'
                                                if backward[node] == 0 then backward[node] = -maxint end
                                            end
                                        end -- end of -- if ( backward[node] == 0 ) --
                                    end -- end of -- if ( marker[node] < *tag ) --
                                end -- end of -- if ( qsize[node] != 0 ) --
                            end -- end of -- if ( node != enode ) --
                        end -- end of -- for ( i = istart; --
                    end
                    label = 2100
                end
            end
        elseif label == 1500 then -- n1500:
            -- for each 'enode' in the 'qx' list, do the following.
            enode = qxhead
            iq2 = 0
            label = 1600
        elseif label == 1600 then -- n1600:
            if enode <= 0 then
                label = 2300
            elseif backward[enode] ~= 0 then
                label = 2200
            else
                tag = tag + 1
                deg = deg0

                -- for each unmarked nabor of 'enode', do the following.
                istart = xadj[enode]
                istop = xadj[enode + 1] - 1
                for i = istart, istop do
                    nabor = adjncy[i]
                    if nabor == 0 then break end
                    if marker[nabor] < tag then
                        marker[nabor] = tag
                        link = nabor
                        if forward[nabor] >= 0 then
                            -- if uneliminated, include it in deg count.
                            deg = deg + qsize[nabor]
                        else
                            local restart = true
                            while restart do -- n1700:
                                restart = false
                                -- if eliminated, include unmarked nodes in this element into
                                -- the degree count.
                                jstart = xadj[link]
                                jstop = xadj[link + 1] - 1
                                for j = jstart, jstop do
                                    node = adjncy[j]
                                    link = -node
                                    if node < 0 then
                                        restart = true -- goto n1700
                                        break
                                    end
                                    if node == 0 then break end
                                    if marker[node] < tag then
                                        marker[node] = tag
                                        deg = deg + qsize[node]
                                    end
                                end -- end of -- for ( j = jstart; --
                            end
                        end -- end of -- if ( forward[nabor] >= 0 ) --
                    end -- end of -- if ( marker[nabor] < *tag ) --
                end -- end of -- for ( i = istart; --
                label = 2100
            end
        elseif label == 2100 then -- n2100:
            -- update external degree of 'enode' in degree structure, and '*mdeg' if necessary.
            deg = deg - qsize[enode] + 1
            fnode = head[deg]
            forward[enode] = fnode
            backward[enode] = -deg
            if fnode > 0 then backward[fnode] = enode end
            head[deg] = enode
            if deg < mdeg then mdeg = deg end
            label = 2200
        elseif label == 2200 then -- n2200:
            -- get next enode in current element.
            enode = list[enode]
            if iq2 == 1 then label = 900 else label = 1600 end
        else -- n2300:
            -- get next element in the list.
            tag = mtag
            element = list[element]
            label = 100
        end
    end
end
