-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_2.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- AMD_2: performs the AMD ordering on a symmetric sparse matrix A, followed by a postordering
-- (via depth-first search) of the assembly tree using the AMD_postorder routine.
--
--   H.amd.amd_2(n, Pe, Iw, Len, iwlen, pfree, Nv, Next, Last, Head, Elen, Degree, W, Control, Info)
--
-- Given a representation of the nonzero pattern of a symmetric matrix, A, (excluding the
-- diagonal) perform an approximate minimum (UMFPACK/MA38-style) degree ordering to compute a
-- pivot order such that the introduction of nonzeros (fill-in) in the Cholesky factors A = LL'
-- is kept low. At each step, the pivot selected is the one with the minimum UMFAPACK/MA38-style
-- upper-bound on the external degree. This routine can optionally perform aggresive absorption
-- (as done by MC47B in the Harwell Subroutine Library).
--
-- The approximate degree algorithm implemented here is the symmetric analog of the degree
-- update algorithm in MA38 and UMFPACK (the Unsymmetric-pattern MultiFrontal PACKage, both by
-- Davis and Duff). The routine is based on the MA27 minimum degree ordering algorithm by Iain
-- Duff and John Reid.
--
-- This routine is a translation of the original AMDBAR and MC47B routines, in Fortran, with
-- the following modifications:
--
-- (1) dense rows/columns are removed prior to ordering the matrix, and placed last in the
--     output order. The presence of a dense row/column can increase the ordering time by up to
--     O(n^2), unless they are removed prior to ordering.
--
-- (2) the minimum degree ordering is followed by a postordering (depth-first search) of the
--     assembly tree. Note that mass elimination (discussed below) combined with the approximate
--     degree update can lead to the mass elimination of nodes with lower exact degree than the
--     current pivot element. No additional fill-in is caused in the representation of the
--     Schur complement. The mass-eliminated nodes merge with the current pivot element. They
--     are ordered prior to the current pivot element. Because they can have lower exact degree
--     than the current element, the merger of two or more of these nodes in the current pivot
--     element can lead to a single element that is not a "fundamental supernode". The diagonal
--     block can have zeros in it. Thus, the assembly tree used here is not guaranteed to be the
--     precise supernodal elemination tree (with "funadmental" supernodes), and the
--     postordering performed by this routine is not guaranteed to be a precise postordering of
--     the elimination tree.
--
-- (3) input parameters are added, to control aggressive absorption and the detection of
--     "dense" rows/columns of A.
--
-- (4) additional statistical information is returned, such as the number of nonzeros in L,
--     and the flop counts for subsequent LDL' and LU factorizations. These are slight upper
--     bounds, because of the mass elimination issue discussed above.
--
-- (5) additional routines are added to interface this routine to MATLAB to provide a simple
--     C-callable user-interface, to check inputs for errors, compute the symmetry of the
--     pattern of A and the number of nonzeros in each row/column of A+A', to compute the
--     pattern of A+A', to perform the assembly tree postordering, and to provide debugging
--     ouput. Many of these functions are also provided by the Fortran Harwell Subroutine
--     Library routine MC47A.
--
-- The long description of the arguments, of the data structure in Iw, Pe, Len, Elen, Nv,
-- Degree, Head, Next, Last and W, and of the local variables is at the top of amd_2.c (lines
-- 67-558) and is not repeated here. In short: n > 0; Pe [0..n-1] index in Iw of row i on
-- input; Iw workspace of size iwlen, Iw [0..pfree-1] holds the matrix on input; Len [0..n-1]
-- length for row/column i on input; iwlen >= pfree + n; Iw [pfree ... iwlen-1] is empty on
-- input. Seven size-n workspaces, not defined on input: Nv (the size of each supernode on
-- output), Next (the output inverse permutation), Last (the output permutation), Head, Elen
-- (the size columns of L for each supernode), Degree, W. Control: size AMD_CONTROL or nil;
-- Info: size AMD_INFO or nil.
local H = LibILP.highs
local amd = H.amd

local EMPTY, FLIP = amd.EMPTY, amd.FLIP
local AMD_DENSE, AMD_AGGRESSIVE = amd.AMD_DENSE, amd.AMD_AGGRESSIVE
local AMD_DEFAULT_DENSE, AMD_DEFAULT_AGGRESSIVE = amd.AMD_DEFAULT_DENSE, amd.AMD_DEFAULT_AGGRESSIVE
local amd_int_max = amd.amd_int_max
local amd_postorder = amd.amd_postorder
local floor, sqrt, max, min = math.floor, math.sqrt, math.max, math.min

-- amd_uint is 32 bits: hash wraps modulo 2^32
local TWO32 = 4294967296

-- clear_flag (static in HiGHS)
local function amd_clear_flag(wflg, wbig, W, n)
    if wflg < 2 or wflg >= wbig then
        for x = 0, n - 1 do
            if W[x] ~= 0 then W[x] = 1 end
        end
        wflg = 2
    end
    -- at this point, W [0..n-1] < wflg holds
    return wflg
end

function amd.amd_2(n, Pe, Iw, Len, iwlen, pfree, Nv, Next, Last, Head, Elen, Degree, W, Control, Info)
    local deg, degme, dext, lemax, e, elenme, eln, i, ilast, inext, j, jlast, jnext, k, lenj, ln,
        me, mindeg, nel, nleft, nvi, nvj, nvpiv, slenme, wbig, we, wflg, wnvi, ok, ndense, ncmpa,
        dense, aggressive
    local hash -- unsigned, so that hash % n is well defined.
    local f, r, ndiv, s, nms_lu, nms_ldl, dmax, alpha, lnz, lnzme
    local p, p1, p2, p3, p4, pdst, pend, pj, pme, pme1, pme2, pn, psrc

    -- INITIALIZATIONS

    -- Note that this restriction on iwlen is slightly more restrictive than what is actually
    -- required in AMD_2. AMD_2 can operate with no elbow room at all, but it will be slow. For
    -- better performance, at least size-n elbow room is enforced.

    -- initialize output statistics
    lnz = 0
    ndiv = 0
    nms_lu = 0
    nms_ldl = 0
    dmax = 1
    me = EMPTY

    mindeg = 0
    ncmpa = 0
    nel = 0
    lemax = 0

    -- get control parameters
    if Control ~= nil then
        alpha = Control[AMD_DENSE]
        aggressive = (Control[AMD_AGGRESSIVE] ~= 0)
    else
        alpha = AMD_DEFAULT_DENSE
        aggressive = AMD_DEFAULT_AGGRESSIVE ~= 0
    end
    -- Note: if alpha is NaN, this is undefined:
    if alpha < 0 then
        -- only remove completely dense rows/columns
        dense = n - 2
    else
        -- (the conversion to amd_int truncates; alpha >= 0 here)
        dense = floor(alpha * sqrt(n))
    end
    dense = max(16, dense)
    dense = min(n, dense)

    for i = 0, n - 1 do
        Last[i] = EMPTY
        Head[i] = EMPTY
        Next[i] = EMPTY
        -- (a separate Hhead array for hash buckets is not used)
        Nv[i] = 1
        W[i] = 1
        Elen[i] = 0
        Degree[i] = Len[i]
    end

    -- initialize wflg
    wbig = amd_int_max - n
    wflg = amd_clear_flag(0, wbig, W, n)

    -- initialize degree lists and eliminate dense and empty rows

    ndense = 0

    for i = 0, n - 1 do
        deg = Degree[i]

        if deg == 0 then
            -- we have a variable that can be eliminated at once because there is no
            -- off-diagonal non-zero in its row. Note that Nv [i] = 1 for an empty variable i.
            -- It is treated just the same as an eliminated element i.

            Elen[i] = FLIP(1)
            nel = nel + 1
            Pe[i] = EMPTY
            W[i] = 0
        elseif deg > dense then
            -- Dense variables are not treated as elements, but as unordered, non-principal
            -- variables that have no parent. They do not take part in the postorder, since
            -- Nv [i] = 0. Note that the Fortran version does not have this option.

            ndense = ndense + 1
            Nv[i] = 0 -- do not postorder this node
            Elen[i] = EMPTY
            nel = nel + 1
            Pe[i] = EMPTY
        else
            -- place i in the degree list corresponding to its degree

            inext = Head[deg]

            if inext ~= EMPTY then Last[inext] = i end
            Next[i] = inext
            Head[deg] = i
        end
    end

    -- WHILE (selecting pivots) DO

    local pivots = 0 -- (for the port's yield point)
    while nel < n do
        pivots = pivots + 1
        if pivots % 16 == 0 then H.tick() end -- (the port's yield point)
        -- GET PIVOT OF MINIMUM DEGREE

        -- find next supervariable for elimination

        deg = mindeg
        while deg < n do
            me = Head[deg]
            if me ~= EMPTY then break end
            deg = deg + 1
        end
        mindeg = deg

        -- remove chosen variable from link list

        inext = Next[me]

        if inext ~= EMPTY then Last[inext] = EMPTY end
        Head[deg] = inext

        -- me represents the elimination of pivots nel to nel+Nv[me]-1. place me itself as
        -- the first in this set.

        elenme = Elen[me]
        nvpiv = Nv[me]

        nel = nel + nvpiv

        -- CONSTRUCT NEW ELEMENT

        -- At this point, me is the pivotal supervariable. It will be converted into the
        -- current element. Scan list of the pivotal supervariable, me, setting tree pointers
        -- and constructing new list of supervariables for the new element, me. p is a pointer
        -- to the current position in the old list.

        -- flag the variable "me" as being in Lme by negating Nv [me]
        Nv[me] = -nvpiv
        degme = 0

        if elenme == 0 then
            -- construct the new element in place

            pme1 = Pe[me]
            pme2 = pme1 - 1

            for p = pme1, pme1 + Len[me] - 1 do
                i = Iw[p]

                nvi = Nv[i]
                if nvi > 0 then
                    -- i is a principal variable not yet placed in Lme. store i in new list

                    -- flag i as being in Lme by negating Nv [i]
                    degme = degme + nvi
                    Nv[i] = -nvi
                    pme2 = pme2 + 1
                    Iw[pme2] = i

                    -- remove variable i from degree list.

                    ilast = Last[i]
                    inext = Next[i]

                    if inext ~= EMPTY then Last[inext] = ilast end
                    if ilast ~= EMPTY then
                        Next[ilast] = inext
                    else
                        -- i is at the head of the degree list
                        Head[Degree[i]] = inext
                    end
                end
            end
        else
            -- construct the new element in empty space, Iw [pfree ...]

            p = Pe[me]
            pme1 = pfree
            slenme = Len[me] - elenme

            for knt1 = 1, elenme + 1 do
                if knt1 > elenme then
                    -- search the supervariables in me.
                    e = me
                    pj = p
                    ln = slenme
                else
                    -- search the elements in me.
                    e = Iw[p]
                    p = p + 1

                    pj = Pe[e]
                    ln = Len[e]
                end

                -- search for different supervariables and add them to the new list,
                -- compressing when necessary. this loop is executed once for each element in
                -- the list and once for all the supervariables in the list.

                for knt2 = 1, ln do
                    i = Iw[pj]
                    pj = pj + 1

                    nvi = Nv[i]

                    if nvi > 0 then
                        -- compress Iw, if necessary

                        if pfree >= iwlen then
                            -- prepare for compressing Iw by adjusting pointers and lengths so
                            -- that the lists being searched in the inner and outer loops
                            -- contain only the remaining entries.

                            Pe[me] = p
                            Len[me] = Len[me] - knt1
                            -- check if nothing left of supervariable me
                            if Len[me] == 0 then Pe[me] = EMPTY end
                            Pe[e] = pj
                            Len[e] = ln - knt2
                            -- nothing left of element e
                            if Len[e] == 0 then Pe[e] = EMPTY end

                            ncmpa = ncmpa + 1 -- one more garbage collection

                            -- store first entry of each object in Pe
                            -- FLIP the first entry in each object
                            for j = 0, n - 1 do
                                pn = Pe[j]
                                if pn >= 0 then
                                    Pe[j] = Iw[pn]
                                    Iw[pn] = FLIP(j)
                                end
                            end

                            -- psrc/pdst point to source/destination
                            psrc = 0
                            pdst = 0
                            pend = pme1 - 1

                            while psrc <= pend do
                                -- search for next FLIP'd entry
                                j = FLIP(Iw[psrc])
                                psrc = psrc + 1
                                if j >= 0 then
                                    Iw[pdst] = Pe[j]
                                    Pe[j] = pdst
                                    pdst = pdst + 1
                                    lenj = Len[j]
                                    -- copy from source to destination
                                    for knt3 = 0, lenj - 2 do
                                        Iw[pdst] = Iw[psrc]
                                        pdst = pdst + 1
                                        psrc = psrc + 1
                                    end
                                end
                            end

                            -- move the new partially-constructed element
                            p1 = pdst
                            for psrc = pme1, pfree - 1 do
                                Iw[pdst] = Iw[psrc]
                                pdst = pdst + 1
                            end
                            pme1 = p1
                            pfree = pdst
                            pj = Pe[e]
                            p = Pe[me]
                        end

                        -- i is a principal variable not yet placed in Lme store i in new list

                        -- flag i as being in Lme by negating Nv [i]
                        degme = degme + nvi
                        Nv[i] = -nvi
                        Iw[pfree] = i
                        pfree = pfree + 1

                        -- remove variable i from degree link list

                        ilast = Last[i]
                        inext = Next[i]

                        if inext ~= EMPTY then Last[inext] = ilast end
                        if ilast ~= EMPTY then
                            Next[ilast] = inext
                        else
                            -- i is at the head of the degree list
                            Head[Degree[i]] = inext
                        end
                    end
                end

                if e ~= me then
                    -- set tree pointer and flag to indicate element e is absorbed into new
                    -- element me (the parent of e is me)

                    Pe[e] = FLIP(me)
                    W[e] = 0
                end
            end

            pme2 = pfree - 1
        end

        -- me has now been converted into an element in Iw [pme1..pme2]

        -- degme holds the external degree of new element
        Degree[me] = degme
        Pe[me] = pme1
        Len[me] = pme2 - pme1 + 1

        Elen[me] = FLIP(nvpiv + degme)
        -- FLIP (Elen (me)) is now the degree of pivot (including diagonal part).

        -- make sure that wflg is not too large.

        -- With the current value of wflg, wflg+n must not cause integer overflow

        wflg = amd_clear_flag(wflg, wbig, W, n)

        -- COMPUTE (W [e] - wflg) = |Le\Lme| FOR ALL ELEMENTS

        -- Scan 1: compute the external degrees of previous elements with respect to the
        -- current element. That is:
        --       (W [e] - wflg) = |Le \ Lme|
        -- for each element e that appears in any supervariable in Lme. The notation Le refers
        -- to the pattern (list of supervariables) of a previous element e, where e is not yet
        -- absorbed, stored in Iw [Pe [e] + 1 ... Pe [e] + Len [e]]. The notation Lme refers to
        -- the pattern of the current element (stored in Iw [pme1..pme2]). If aggressive
        -- absorption is enabled, and (W [e] - wflg) becomes zero, then the element e will be
        -- absorbed in Scan 2.

        for pme = pme1, pme2 do
            i = Iw[pme]

            eln = Elen[i]

            if eln > 0 then
                -- note that Nv [i] has been negated to denote i in Lme:
                nvi = -Nv[i]

                wnvi = wflg - nvi
                for p = Pe[i], Pe[i] + eln - 1 do
                    e = Iw[p]

                    we = W[e]

                    if we >= wflg then
                        -- unabsorbed element e has been seen in this loop
                        we = we - nvi
                    elseif we ~= 0 then
                        -- e is an unabsorbed element
                        -- this is the first we have seen e in all of Scan 1
                        we = Degree[e] + wnvi
                    end

                    W[e] = we
                end
            end
        end

        -- DEGREE UPDATE AND ELEMENT ABSORPTION

        -- Scan 2: for each i in Lme, sum up the degree of Lme (which is degme), plus the sum
        -- of the external degrees of each Le for the elements e appearing within i, plus the
        -- supervariables in i. Place i in hash list.

        for pme = pme1, pme2 do
            i = Iw[pme]

            p1 = Pe[i]
            p2 = p1 + Elen[i] - 1
            pn = p1
            hash = 0
            deg = 0

            -- scan the element list associated with supervariable i

            -- UMFPACK/MA38-style approximate degree:
            if aggressive then
                for p = p1, p2 do
                    e = Iw[p]

                    we = W[e]
                    if we ~= 0 then
                        -- e is an unabsorbed element
                        -- dext = | Le \ Lme |
                        dext = we - wflg
                        if dext > 0 then
                            deg = deg + dext
                            Iw[pn] = e
                            pn = pn + 1
                            hash = (hash + e) % TWO32
                        else
                            -- external degree of e is zero, absorb e into me

                            Pe[e] = FLIP(me)
                            W[e] = 0
                        end
                    end
                end
            else
                for p = p1, p2 do
                    e = Iw[p]

                    we = W[e]
                    if we ~= 0 then
                        -- e is an unabsorbed element
                        dext = we - wflg

                        deg = deg + dext
                        Iw[pn] = e
                        pn = pn + 1
                        hash = (hash + e) % TWO32
                    end
                end
            end

            -- count the number of elements in i (including me):
            Elen[i] = pn - p1 + 1

            -- scan the supervariables in the list associated with i

            -- The bulk of the AMD run time is typically spent in this loop, particularly if the
            -- matrix has many dense rows that are not removed prior to ordering.
            p3 = pn
            p4 = p1 + Len[i]
            for p = p2 + 1, p4 - 1 do
                j = Iw[p]

                nvj = Nv[j]
                if nvj > 0 then
                    -- j is unabsorbed, and not in Lme.
                    -- add to degree and add to new list
                    deg = deg + nvj
                    Iw[pn] = j
                    pn = pn + 1
                    hash = (hash + j) % TWO32
                end
            end

            -- update the degree and check for mass elimination

            -- with aggressive absorption, deg==0 is identical to the Elen [i] == 1 && p3 == pn
            -- test, below.

            if Elen[i] == 1 and p3 == pn then
                -- mass elimination

                -- There is nothing left of this node except for an edge to the current pivot
                -- element. Elen [i] is 1, and there are no variables adjacent to node i. Absorb
                -- i into the current pivot element, me. Note that if there are two or more mass
                -- eliminations, fillin due to mass elimination is possible within the
                -- nvpiv-by-nvpiv pivot block. It is this step that causes AMD's analysis to be
                -- an upper bound.
                --
                -- The reason is that the selected pivot has a lower approximate degree than the
                -- true degree of the two mass eliminated nodes. There is no edge between the
                -- two mass eliminated nodes. They are merged with the current pivot anyway.
                --
                -- No fillin occurs in the Schur complement, in any case, and this effect does
                -- not decrease the quality of the ordering itself, just the quality of the
                -- nonzero and flop count analysis. It also means that the post-ordering is not
                -- an exact elimination tree post-ordering.

                Pe[i] = FLIP(me)
                nvi = -Nv[i]
                degme = degme - nvi
                nvpiv = nvpiv + nvi
                nel = nel + nvi
                Nv[i] = 0
                Elen[i] = EMPTY
            else
                -- update the upper-bound degree of i

                -- the following degree does not yet include the size of the current element,
                -- which is added later:

                Degree[i] = min(Degree[i], deg)

                -- add me to the list for i

                -- move first supervariable to end of list
                Iw[pn] = Iw[p3]
                -- move first element to end of element part of list
                Iw[p3] = Iw[p1]
                -- add new element, me, to front of list.
                Iw[p1] = me
                -- store the new length of the list in Len [i]
                Len[i] = pn - p1 + 1

                -- place in hash bucket. Save hash key of i in Last [i].

                -- NOTE: this can fail if hash is negative, because the ANSI C standard does not
                -- define a % b when a and/or b are negative. That's why hash is defined as an
                -- unsigned Int, to avoid this problem.
                hash = hash % n

                -- if the Hhead array is not used:
                j = Head[hash]
                if j <= EMPTY then
                    -- degree list is empty, hash head is FLIP (j)
                    Next[i] = FLIP(j)
                    Head[hash] = FLIP(i)
                else
                    -- degree list is not empty, use Last [Head [hash]] as hash head.
                    Next[i] = Last[j]
                    Last[j] = i
                end

                -- (a separate Hhead array is not used)

                Last[i] = hash
            end
        end

        Degree[me] = degme

        -- Clear the counter array, W [...], by incrementing wflg.

        -- make sure that wflg+n does not cause integer overflow
        lemax = max(lemax, degme)
        wflg = wflg + lemax
        wflg = amd_clear_flag(wflg, wbig, W, n)
        -- at this point, W [0..n-1] < wflg holds

        -- SUPERVARIABLE DETECTION

        for pme = pme1, pme2 do
            i = Iw[pme]

            if Nv[i] < 0 then
                -- i is a principal variable in Lme

                -- examine all hash buckets with 2 or more variables. We do this by examing all
                -- unique hash keys for supervariables in the pattern Lme of the current
                -- element, me

                -- let i = head of hash bucket, and empty the hash bucket

                hash = Last[i]

                -- if Hhead array is not used:
                j = Head[hash]
                if j == EMPTY then
                    -- hash bucket and degree list are both empty
                    i = EMPTY
                elseif j < EMPTY then
                    -- degree list is empty
                    i = FLIP(j)
                    Head[hash] = EMPTY
                else
                    -- degree list is not empty, restore Last [j] of head j
                    i = Last[j]
                    Last[j] = EMPTY
                end

                -- (a separate Hhead array is not used)

                while i ~= EMPTY and Next[i] ~= EMPTY do
                    -- this bucket has one or more variables following i. scan all of them to
                    -- see if i can absorb any entries that follow i in hash bucket. Scatter i
                    -- into w.

                    ln = Len[i]
                    eln = Elen[i]

                    -- do not flag the first element in the list (me)
                    for p = Pe[i] + 1, Pe[i] + ln - 1 do
                        W[Iw[p]] = wflg
                    end

                    -- scan every other entry j following i in bucket

                    jlast = i
                    j = Next[i]

                    while j ~= EMPTY do
                        -- check if j and i have identical nonzero pattern

                        -- check if i and j have the same Len and Elen
                        ok = (Len[j] == ln) and (Elen[j] == eln)
                        -- skip the first element in the list (me)
                        p = Pe[j] + 1
                        while ok and p <= Pe[j] + ln - 1 do
                            if W[Iw[p]] ~= wflg then ok = false end
                            p = p + 1
                        end
                        if ok then
                            -- found it! j can be absorbed into i

                            Pe[j] = FLIP(i)
                            -- both Nv [i] and Nv [j] are negated since they are in Lme, and the
                            -- absolute values of each are the number of variables in i and j:
                            Nv[i] = Nv[i] + Nv[j]
                            Nv[j] = 0
                            Elen[j] = EMPTY
                            -- delete j from hash bucket

                            j = Next[j]
                            Next[jlast] = j
                        else
                            -- j cannot be absorbed into i
                            jlast = j

                            j = Next[j]
                        end
                    end

                    -- no more variables can be absorbed into i go to next i in bucket and clear
                    -- flag array

                    wflg = wflg + 1
                    i = Next[i]
                end
            end
        end

        -- RESTORE DEGREE LISTS AND REMOVE NONPRINCIPAL SUPERVARIABLES FROM ELEMENT

        p = pme1
        nleft = n - nel
        for pme = pme1, pme2 do
            i = Iw[pme]

            nvi = -Nv[i]

            if nvi > 0 then
                -- i is a principal variable in Lme
                -- restore Nv [i] to signify that i is principal
                Nv[i] = nvi

                -- compute the external degree (add size of current element)

                deg = Degree[i] + degme - nvi
                deg = min(deg, nleft - nvi)

                -- place the supervariable at the head of the degree list

                inext = Head[deg]

                if inext ~= EMPTY then Last[inext] = i end
                Next[i] = inext
                Last[i] = EMPTY
                Head[deg] = i

                -- save the new degree, and find the minimum degree

                mindeg = min(mindeg, deg)
                Degree[i] = deg

                -- place the supervariable in the element pattern

                Iw[p] = i
                p = p + 1
            end
        end

        -- FINALIZE THE NEW ELEMENT

        Nv[me] = nvpiv
        -- save the length of the list for the new element me
        Len[me] = p - pme1
        if Len[me] == 0 then
            -- there is nothing left of the current pivot element
            -- it is a root of the assembly tree
            Pe[me] = EMPTY
            W[me] = 0
        end
        if elenme ~= 0 then
            -- element was not constructed in place: deallocate part of it since newly
            -- nonprincipal variables may have been removed
            pfree = p
        end

        -- The new element has nvpiv pivots and the size of the contribution block for a
        -- multifrontal method is degme-by-degme, not including the "dense" rows/columns. If the
        -- "dense" rows/columns are included, the frontal matrix is no larger than
        -- (degme+ndense)-by-(degme+ndense).

        if Info ~= nil then
            f = nvpiv
            r = degme + ndense
            dmax = max(dmax, f + r)

            -- number of nonzeros in L (excluding the diagonal)
            lnzme = f * r + (f - 1) * f / 2
            lnz = lnz + lnzme

            -- number of divide operations for LDL' and for LU
            ndiv = ndiv + lnzme

            -- number of multiply-subtract pairs for LU
            s = f * r * r + r * (f - 1) * f + (f - 1) * f * (2 * f - 1) / 6
            nms_lu = nms_lu + s

            -- number of multiply-subtract pairs for LDL'
            nms_ldl = nms_ldl + (s + lnzme) / 2
        end
    end

    -- DONE SELECTING PIVOTS

    if Info ~= nil then
        -- count the work to factorize the ndense-by-ndense submatrix
        f = ndense
        dmax = max(dmax, ndense)

        -- number of nonzeros in L (excluding the diagonal)
        lnzme = (f - 1) * f / 2
        lnz = lnz + lnzme

        -- number of divide operations for LDL' and for LU
        ndiv = ndiv + lnzme

        -- number of multiply-subtract pairs for LU
        s = (f - 1) * f * (2 * f - 1) / 6
        nms_lu = nms_lu + s

        -- number of multiply-subtract pairs for LDL'
        nms_ldl = nms_ldl + (s + lnzme) / 2

        -- number of nz's in L (excl. diagonal)
        Info[amd.AMD_LNZ] = lnz

        -- number of divide ops for LU and LDL'
        Info[amd.AMD_NDIV] = ndiv

        -- number of multiply-subtract pairs for LDL'
        Info[amd.AMD_NMULTSUBS_LDL] = nms_ldl

        -- number of multiply-subtract pairs for LU
        Info[amd.AMD_NMULTSUBS_LU] = nms_lu

        -- number of "dense" rows/columns
        Info[amd.AMD_NDENSE] = ndense

        -- largest front is dmax-by-dmax
        Info[amd.AMD_DMAX] = dmax

        -- number of garbage collections in AMD
        Info[amd.AMD_NCMPA] = ncmpa

        -- successful ordering
        Info[amd.AMD_STATUS] = amd.AMD_OK
    end

    -- POST-ORDERING

    -- Variables at this point:
    --
    -- Pe: holds the elimination tree. The parent of j is FLIP (Pe [j]), or EMPTY if j is a
    --     root. The tree holds both elements and non-principal (unordered) variables absorbed
    --     into them. Dense variables are non-principal and unordered.
    --
    -- Elen: holds the size of each element, including the diagonal part. FLIP (Elen [e]) > 0
    --     if e is an element. For unordered variables i, Elen [i] is EMPTY.
    --
    -- Nv: Nv [e] > 0 is the number of pivots represented by the element e. For unordered
    --     variables i, Nv [i] is zero.
    --
    -- Contents no longer needed: W, Iw, Len, Degree, Head, Next, Last.
    --
    -- The matrix itself has been destroyed.
    --
    -- n: the size of the matrix. No other scalars needed (pfree, iwlen, etc.)

    -- restore Pe
    for i = 0, n - 1 do
        Pe[i] = FLIP(Pe[i])
    end

    -- restore Elen, for output information, and for postordering
    for i = 0, n - 1 do
        Elen[i] = FLIP(Elen[i])
    end

    -- Now the parent of j is Pe [j], or EMPTY if j is a root. Elen [e] > 0 is the size of
    -- element e. Elen [i] is EMPTY for unordered variable i.

    -- compress the paths of the variables

    for i = 0, n - 1 do
        if Nv[i] == 0 then
            -- i is an un-ordered row. Traverse the tree from i until reaching an element, e.
            -- The element, e, was the principal supervariable of i and all nodes in the path
            -- from i to when e was selected as pivot.

            j = Pe[i]

            -- if (j == EMPTY): skip a dense variable. It has no parent. (continue in C)
            if j ~= EMPTY then
                -- while (j is a variable)
                while Nv[j] == 0 do
                    j = Pe[j]
                end
                -- got to an element e
                e = j

                -- traverse the path again from i to e, and compress the path (all nodes point
                -- to e). Path compression allows this code to compute in O(n) time.

                j = i
                -- while (j is a variable)
                while Nv[j] == 0 do
                    jnext = Pe[j]

                    Pe[j] = e
                    j = jnext
                end
            end
        end
    end

    -- postorder the assembly tree

    amd_postorder(n, Pe, Nv, Elen,
        W, -- output order
        Head, Next, Last) -- workspace

    -- compute output permutation and inverse permutation

    -- W [e] = k means that element e is the kth element in the new order. e is in the range
    -- 0 to n-1, and k is in the range 0 to the number of elements. Use Head for inverse order.

    for k = 0, n - 1 do
        Head[k] = EMPTY
        Next[k] = EMPTY
    end
    for e = 0, n - 1 do
        k = W[e]

        if k ~= EMPTY then
            Head[k] = e
        end
    end

    -- construct output inverse permutation in Next, and permutation in Last
    nel = 0
    for k = 0, n - 1 do
        e = Head[k]
        if e == EMPTY then break end

        Next[e] = nel
        nel = nel + Nv[e]
    end

    -- order non-principal variables (dense, & those merged into supervar's)
    for i = 0, n - 1 do
        if Nv[i] == 0 then
            e = Pe[i]

            if e ~= EMPTY then
                -- This is an unordered variable that was merged into element e via supernode
                -- detection or mass elimination of i when e became the pivot element. Place i
                -- in order just before e.

                Next[i] = Next[e]
                Next[e] = Next[e] + 1
            else
                -- This is a dense unordered variable, with no parent. Place it last in the
                -- output order.
                Next[i] = nel
                nel = nel + 1
            end
        end
    end

    for i = 0, n - 1 do
        k = Next[i]

        Last[k] = i
    end
end
