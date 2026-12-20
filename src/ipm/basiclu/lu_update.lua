-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_update.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Forrest-Tomlin update with reordering
--
-- I is istore and X is xstore; the pointers into them are offsets (basiclu.lua). The static
-- helpers take each pointer argument as a table and an offset. check_consistency, compiled only
-- with DEBUG_EXTRA, is not ported.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local trunc, fmax, fmin = basiclu.trunc, basiclu.fmax, basiclu.fmin
local lu_list_swap = basiclu.lu_list_swap
local lu_file_reappend, lu_file_compress = basiclu.lu_file_reappend, basiclu.lu_file_compress
local lu_dfs = basiclu.lu_dfs
local lu_garbage_perm = basiclu.lu_garbage_perm
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_REALLOCATE = basiclu.BASICLU_REALLOCATE
local BASICLU_ERROR_singular_update = basiclu.BASICLU_ERROR_singular_update

local GAP = -1
local function FLIP(i) return -i - 1 end

--
-- find()
--
-- Find position of index j in index[start..end-1].
-- If end < 0, then the search stops at the first nonnegative index.
-- Return end if not found.
--
-- (index is a user array, from position 0)
local function find(j, index, start, end_)
    if end_ >= 0 then
        while start < end_ and index[start] ~= j do
            start = start + 1
        end
        return start
    else
        while index[start] ~= j and index[start] >= 0 do
            start = start + 1
        end
        if index[start] == j then return start end
        return end_
    end
end

--
-- bfs_path()
--
-- Find a path from j0 to j0 by a breadth first search. When top < m is
-- returned, then the indices in the path (excluding the final j0) are
-- jlist[top..m-1]. When top == m is returned, then no such path exists.
--
-- The neighbours of node j are index[begin[j]..end[j]-1]. On entry
-- marked[j] >= 0 for all nodes j. On return some elements of marked
-- are set to zero.
--
-- (begin, end, jlist, marked, queue are offsets into istore I; index is a user array)
local function bfs_path(m, j0, I, begin, end_, index, jlist, marked, queue)
    local j, k, front
    local tail, top, found = 1, m, false

    I[queue + 0] = j0
    front = 0
    while front < tail and not found do
        j = I[queue + front]
        for pos = I[begin + j], I[end_ + j] - 1 do
            k = index[pos]
            if k == j0 then
                found = true
                break
            end
            if I[marked + k] >= 0 then -- not in queue yet
                I[marked + k] = FLIP(j) -- parent[k] = j
                I[queue + tail] = k -- append to queue
                tail = tail + 1
            end
        end
        front = front + 1
    end
    if found then -- build path (j0,..,j)
        while j ~= j0 do
            top = top - 1
            I[jlist + top] = j
            j = FLIP(I[marked + j]) -- go to parent
        end
        top = top - 1
        I[jlist + top] = j0
    end
    for pos = 0, tail - 1 do
        I[marked + I[queue + pos]] = 0 -- reset
    end

    return top
end

--
-- compress_packed()
--
-- Compress matrix file to reuse memory gaps. Data line 0 <= i < m begins at
-- position begin[i] and ends before the first slot with index[slot] == GAP.
-- begin[m] points to the beginning of unused space at file end.
--
-- An unused slot in the file must have index[slot] == GAP. All other slots
-- must have index[slot] > GAP. index[0] must be unused. On return
-- index[1..begin[m]-1] contains the data of nonempty lines. All empty lines
-- begin at slot 0. Each two subsequent lines are separated by one gap.
--
-- (begin is an offset into istore I; index and value are user arrays)
local function compress_packed(m, I, begin, index, value)
    local i, p, put
    local nz = 0
    local end_ = I[begin + m]

    -- Mark the beginning of each nonempty line.
    for i = 0, m - 1 do
        p = I[begin + i]
        if index[p] == GAP then
            I[begin + i] = 0
        else
            I[begin + i] = index[p] -- temporarily store index here
            index[p] = GAP - i - 1 -- mark beginning of line i
        end
    end

    -- Compress nonempty lines.
    i = -1
    put = 1
    for get = 1, end_ - 1 do
        if index[get] > GAP then -- shift entry of line i
            index[put] = index[get]
            value[put] = value[get]
            put = put + 1
            nz = nz + 1
        elseif index[get] < GAP then -- beginning of line i
            i = GAP - index[get] - 1
            index[put] = I[begin + i] -- store back
            I[begin + i] = put
            value[put] = value[get]
            put = put + 1
            nz = nz + 1
        elseif i >= 0 then -- line i ended at a gap
            i = -1
            index[put] = GAP
            put = put + 1
        end
    end
    I[begin + m] = put
    return nz
end

--
-- permute()
--
-- Change row-column mappings for columns jlist[0..nswap]. When row i was
-- mapped to column jlist[n], then it will be mapped to column jlist[n+1].
-- When row i was mapped to column jlist[nswap], then it will be mapped to
-- column jlist[0].
--
-- This requires to update pmap, qmap and the rowwise and columnwise storage
-- of U. It also changes the pivot elements.
--
-- Note: This is the most ugly part of the update code and looks horribly
--       inefficient (in particular the list swaps). However, usually nswap
--       is a small number (2, 3, 4, ..), so we don't need to give too much
--       attention to it.
--
-- (jlist is an offset into istore)
local function permute(this, jlist, nswap)
    local I             = this.istore
    local X             = this.xstore
    local pmap          = this.pmap
    local qmap          = this.qmap
    local Ubegin        = this.Ubegin
    local Wbegin        = this.Wbegin
    local Wend          = this.Wend
    local Wflink        = this.Wflink
    local Wblink        = this.Wblink
    local col_pivot     = this.col_pivot
    local row_pivot     = this.row_pivot
    local Uindex        = this.Uindex
    local Uvalue        = this.Uvalue
    local Windex        = this.Windex
    local Wvalue        = this.Wvalue

    local j0 = I[jlist + 0]
    local jn = I[jlist + nswap]
    local i0 = I[pmap + j0]
    local in_ = I[pmap + jn]

    local begin, end_, i, inext, j, jprev, where
    local piv

    -- ---------------
    -- Update row file
    -- ---------------

    begin = I[Wbegin + jn] -- keep for later
    end_ = I[Wend + jn]
    piv = X[col_pivot + jn]

    for n = nswap, 1, -1 do
        j = I[jlist + n]
        jprev = I[jlist + n - 1]

        --
        -- When row i was indexed by jprev in the row file before,
        -- then it is indexed by j now.
        --
        I[Wbegin + j] = I[Wbegin + jprev]
        I[Wend + j] = I[Wend + jprev]
        lu_list_swap(I, Wflink, I, Wblink, j, jprev)

        --
        -- That row must have an entry in column j because (jprev,j) is an
        -- edge in the augmenting path. This entry becomes a pivot element.
        -- If jprev is not the first node in the path, then it has an entry
        -- in the row (the old pivot) which becomes an off-diagonal entry now.
        --
        where = find(j, Windex, I[Wbegin + j], I[Wend + j])
        if n > 1 then
            Windex[where] = jprev
            X[col_pivot + j] = Wvalue[where]
            Wvalue[where] = X[col_pivot + jprev]
        else
            X[col_pivot + j] = Wvalue[where]
            I[Wend + j] = I[Wend + j] - 1
            Windex[where] = Windex[I[Wend + j]]
            Wvalue[where] = Wvalue[I[Wend + j]]
        end
        this.min_pivot = fmin(this.min_pivot, abs(X[col_pivot + j]))
        this.max_pivot = fmax(this.max_pivot, abs(X[col_pivot + j]))
    end

    I[Wbegin + j0] = begin
    I[Wend + j0] = end_
    where = find(j0, Windex, I[Wbegin + j0], I[Wend + j0])
    Windex[where] = jn
    X[col_pivot + j0] = Wvalue[where]
    Wvalue[where] = piv
    this.min_pivot = fmin(this.min_pivot, abs(X[col_pivot + j0]))
    this.max_pivot = fmax(this.max_pivot, abs(X[col_pivot + j0]))

    -- ------------------
    -- Update column file
    -- ------------------

    begin = I[Ubegin + i0] -- keep for later

    for n = 0, nswap - 1 do
        i = I[pmap + I[jlist + n]]
        inext = I[pmap + I[jlist + n + 1]]

        --
        -- When column j indexed by inext in the column file before,
        -- then it is indexed by i now.
        --
        I[Ubegin + i] = I[Ubegin + inext]

        --
        -- That column must have an entry in row i because there is an
        -- edge in the augmenting path. This entry becomes a pivot element.
        -- There is also an entry in row inext (the old pivot), which now
        -- becomes an off-diagonal entry.
        --
        where = find(i, Uindex, I[Ubegin + i], -1)
        Uindex[where] = inext
        X[row_pivot + i] = Uvalue[where]
        Uvalue[where] = X[row_pivot + inext]
    end

    I[Ubegin + in_] = begin
    where = find(in_, Uindex, I[Ubegin + in_], -1)
    X[row_pivot + in_] = Uvalue[where]
    end_ = where
    while Uindex[end_] >= 0 do end_ = end_ + 1 end
    Uindex[where] = Uindex[end_ - 1]
    Uvalue[where] = Uvalue[end_ - 1]
    Uindex[end_ - 1] = -1

    -- --------------------------
    -- Update row-column mappings
    -- --------------------------

    for n = nswap, 1, -1 do
        j = I[jlist + n]
        i = I[pmap + I[jlist + n - 1]]
        I[pmap + j] = i
        I[qmap + i] = j
    end
    I[pmap + j0] = in_
    I[qmap + in_] = j0
end

--
-- lu_update()
--
-- Insert spike into U and restore triangularity. If the spiked matrix
-- is permuted triangular, then only permutations are updated. If the
-- spiked matrix is not permuted triangular, then the Forrest-Tomlin
-- update is used and the number of row eta matrices increases by 1.
--
-- Return:
--
--  BASICLU_OK                      update successfully completed
--  BASICLU_REALLOCATE              require more memory in W
--  BASICLU_ERROR_singular_update   new pivot element is zero or < abstol
--
function basiclu.lu_update(this, xtbl)
    local I             = this.istore
    local X             = this.xstore
    local m             = this.m
    local nforrest      = this.nforrest
    local Unz           = this.Unz
    local pad           = this.pad
    local stretch       = this.stretch
    local pmap          = this.pmap
    local qmap          = this.qmap
    local pivotcol      = this.pivotcol
    local pivotrow      = this.pivotrow
    local Ubegin        = this.Ubegin
    local Rbegin        = this.Rbegin
    local Wbegin        = this.Wbegin
    local Wend          = this.Wend
    local Wflink        = this.Wflink
    local Wblink        = this.Wblink
    local col_pivot     = this.col_pivot
    local row_pivot     = this.row_pivot
    local Lindex        = this.Lindex
    local Lvalue        = this.Lvalue
    local Uindex        = this.Uindex
    local Uvalue        = this.Uvalue
    local Windex        = this.Windex
    local Wvalue        = this.Wvalue
    local marked        = this.marked
    local iwork1        = this.iwork1
    local iwork2        = iwork1 + m
    local work1         = this.work1

    local jpivot = this.btran_for_update
    local ipivot = I[pmap + jpivot]
    local oldpiv = X[col_pivot + jpivot]
    local status = BASICLU_OK

    local i, j, jnext, nz, put, pos, end_, where, room, grow, used, need, M
    local have_diag, intersect, istriangular, nz_roweta, nz_spike
    -- row_reach and col_reach are a table and an offset each (RR, row_reach), (CR, col_reach)
    local nreach, RR, row_reach, CR, col_reach
    local spike_diag, newpiv, piverr

    --
    -- Note: If the singularity test fails or memory is insufficient, then the
    --       update is aborted and the user may call this routine a second time.
    --       Changes made to data structures in the first call must not violate
    --       the logic in the second call.
    --

    -- -------
    -- Prepare
    -- -------

    -- if present, move diagonal element to end of spike
    spike_diag = 0.0
    have_diag = false
    put = I[Ubegin + m]
    pos = put
    i = Uindex[pos]
    while i >= 0 do
        if i ~= ipivot then
            Uindex[put] = i
            Uvalue[put] = Uvalue[pos]
            put = put + 1
        else
            spike_diag = Uvalue[pos]
            have_diag = true
        end
        pos = pos + 1
        i = Uindex[pos]
    end
    if have_diag then
        Uindex[put] = ipivot
        Uvalue[put] = spike_diag
    end
    nz_spike = put - I[Ubegin + m] -- nz excluding diagonal

    nz_roweta = I[Rbegin + nforrest + 1] - I[Rbegin + nforrest]

    -- -------------
    -- Compute pivot
    -- -------------

    --
    -- newpiv is the diagonal element in the spike column after the
    -- Forrest-Tomlin update has been applied. It can be computed as
    --
    --    newpiv = spike_diag - dot(spike,row eta)                (1)
    -- or
    --    newpiv = xtbl * oldpiv,                                 (2)
    --
    -- where spike_diag is the diagonal element in the spike column
    -- before the Forrest-Tomlin update and oldpiv was the pivot element
    -- in column jpivot before inserting the spike. This routine uses
    -- newpiv from (1) and reports the difference to (2) to the user
    -- to monitor numerical stability.
    --
    -- While computing (1), count intersection of patterns of spike and
    -- row eta.
    --

    -- scatter row eta into work1 and mark positions
    this.marker = this.marker + 1
    M = this.marker
    for pos = I[Rbegin + nforrest], I[Rbegin + nforrest + 1] - 1 do
        i = Lindex[pos]
        I[marked + i] = M
        X[work1 + i] = Lvalue[pos]
    end

    -- compute newpiv and count intersection
    newpiv = spike_diag
    intersect = 0
    for pos = I[Ubegin + m], I[Ubegin + m] + nz_spike - 1 do
        i = Uindex[pos]
        if I[marked + i] == M then
            newpiv = newpiv - Uvalue[pos] * X[work1 + i]
            intersect = intersect + 1
        end
    end

    -- singularity test
    if newpiv == 0 or abs(newpiv) < this.abstol then
        status = BASICLU_ERROR_singular_update
        return status
    end

    -- stability measure
    piverr = abs(newpiv - xtbl * oldpiv)

    -- ------------
    -- Insert spike
    -- ------------

    -- calculate bound on file growth
    grow = 0
    for pos = I[Ubegin + m], I[Ubegin + m] + nz_spike - 1 do
        i = Uindex[pos]
        j = I[qmap + i]
        jnext = I[Wflink + j]
        if I[Wend + j] == I[Wbegin + jnext] then
            nz = I[Wend + j] - I[Wbegin + j]
            grow = grow + nz + 1 -- row including spike entry
            grow = trunc(grow + (stretch * (nz + 1) + pad)) -- extra room
        end
    end

    -- reallocate if necessary
    room = I[Wend + m] - I[Wbegin + m]
    if grow > room then
        this.addmemW = grow - room
        status = BASICLU_REALLOCATE
        return status
    end

    -- remove column jpivot from row file
    nz = 0
    pos = I[Ubegin + ipivot]
    i = Uindex[pos]
    while i >= 0 do
        j = I[qmap + i]
        end_ = I[Wend + j]
        I[Wend + j] = end_ - 1
        where = find(jpivot, Windex, I[Wbegin + j], end_)
        Windex[where] = Windex[end_ - 1]
        Wvalue[where] = Wvalue[end_ - 1]
        nz = nz + 1
        pos = pos + 1
        i = Uindex[pos]
    end
    Unz = Unz - nz

    -- erase column jpivot in column file
    pos = I[Ubegin + ipivot]
    while Uindex[pos] >= 0 do
        Uindex[pos] = GAP
        pos = pos + 1
    end

    -- set column pointers to spike, chop off diagonal
    I[Ubegin + ipivot] = I[Ubegin + m]
    I[Ubegin + m] = I[Ubegin + m] + nz_spike
    Uindex[I[Ubegin + m]] = GAP
    I[Ubegin + m] = I[Ubegin + m] + 1

    -- insert spike into row file
    pos = I[Ubegin + ipivot]
    i = Uindex[pos]
    while i >= 0 do
        j = I[qmap + i]
        jnext = I[Wflink + j]
        if I[Wend + j] == I[Wbegin + jnext] then
            nz = I[Wend + j] - I[Wbegin + j]
            room = trunc(1 + stretch * (nz + 1) + pad)
            lu_file_reappend(j, m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Windex, Wvalue, room)
        end
        end_ = I[Wend + j]
        I[Wend + j] = end_ + 1
        Windex[end_] = jpivot
        Wvalue[end_] = Uvalue[pos]
        pos = pos + 1
        i = Uindex[pos]
    end
    Unz = Unz + nz_spike

    -- insert diagonal
    X[col_pivot + jpivot] = spike_diag
    X[row_pivot + ipivot] = spike_diag

    -- ------------------
    -- Test triangularity
    -- ------------------

    RR, row_reach = nil, nil
    CR, col_reach = nil, nil

    if have_diag then
        --
        -- When the spike has a nonzero diagonal element, then the spiked matrix
        -- is (symmetrically) permuted triangular if and only if reach(ipivot)
        -- does not intersect with the spike pattern except for ipivot. Since
        -- reach(ipivot) \ {ipivot} is the structural pattern of the row eta,
        -- the matrix is permuted triangular iff the patterns of the row eta
        -- and the spike do not intersect.
        --
        -- To update the permutations below, we have to provide reach(ipivot)
        -- and the associated column indices in topological order as arrays
        -- row_reach[0..nreach-1] and col_reach[0..nreach-1]. Because the
        -- pattern of the row eta was computed by a dfs, we obtain row_reach
        -- simply by adding ipivot to the front. col_reach can then be obtained
        -- through qmap.
        --
        istriangular = intersect == 0
        if istriangular then
            this.min_pivot = fmin(this.min_pivot, abs(newpiv))
            this.max_pivot = fmax(this.max_pivot, abs(newpiv))

            -- build row_reach and col_reach in topological order
            nreach = nz_roweta + 1
            RR, row_reach = I, iwork1
            CR, col_reach = I, iwork2
            I[row_reach + 0] = ipivot
            I[col_reach + 0] = jpivot
            pos = I[Rbegin + nforrest]
            for n = 1, nreach - 1 do
                i = Lindex[pos]
                pos = pos + 1
                I[row_reach + n] = i
                I[col_reach + n] = I[qmap + i]
            end
            this.nsymperm_total = this.nsymperm_total + 1
        end
    else
        --
        -- The spike has a zero diagonal element, so the spiked matrix may only
        -- be the *un*symmetric permutation of an upper triangular matrix.
        --
        -- Part 1:
        --
        -- Find an augmenting path in U[pmap,:] starting from jpivot.
        -- An augmenting path is a sequence of column indices such that there
        -- is an edge from each node to the next, and an edge from the final
        -- node back to jpivot.
        --
        -- bfs_path computes such a path in path[top..m-1].
        --
        -- Because jpivot has no self-edge, the path must have at least two
        -- nodes. The path must exist because otherwise the spiked matrix was
        -- structurally singular and the singularity test above had failed.
        --
        local path, top = iwork1, nil
        local reach, rtop = iwork2, nil
        local pstack = work1 -- (void *) work1, in xstore

        top = bfs_path(m, jpivot, I, Wbegin, Wend, Windex, path, marked, iwork2)

        --
        -- Part 2a:
        --
        -- For each path index j (except the final one) mark the nodes in
        -- reach(j), where the reach is computed in U[pmap,:] without the path
        -- edges. If a path index is contained in the reach of an index that
        -- comes before it in the path, then U is not permuted triangular.
        --
        -- At the same time assemble the combined reach of all path nodes
        -- (except the final one) in U[pmap_new,:], where pmap_new is the
        -- column-row mapping after applying the permutation associated with
        -- the augmenting path. We only have to replace each index where the
        -- dfs starts by the next index in the path. The combined reach is
        -- then assembled in topological order in
        --
        --    reach[rtop..m-1].
        --
        istriangular = true
        rtop = m
        this.marker = this.marker + 1
        M = this.marker
        local t = top
        while t < m - 1 and istriangular do
            j = I[path + t]
            jnext = I[path + t + 1]
            where = find(jnext, Windex, I[Wbegin + j], I[Wend + j])
            Windex[where] = j -- take out for a moment
            rtop = lu_dfs(j, I, Wbegin, I, Wend, Windex, rtop, I, reach, X, pstack, I, marked, M)
            I[reach + rtop] = jnext
            Windex[where] = jnext -- restore
            istriangular = I[marked + jnext] ~= M
            t = t + 1
        end

        --
        -- Part 2b:
        --
        -- If the matrix looks triangular so far, then also mark the reach of
        -- the final path node, which is reach(jpivot) in U[pmap_new,:].
        -- U is then permuted triangular iff the combined reach does not
        -- intersect the spike pattern except in the final path index.
        --
        if istriangular then
            j = I[path + m - 1]
            rtop = lu_dfs(j, I, Wbegin, I, Wend, Windex, rtop, I, reach, X, pstack, I, marked, M)
            I[reach + rtop] = jpivot
            I[marked + j] = I[marked + j] - 1 -- unmark for a moment
            pos = I[Ubegin + ipivot]
            i = Uindex[pos]
            while i >= 0 do
                if I[marked + I[qmap + i]] == M then istriangular = false end
                pos = pos + 1
                i = Uindex[pos]
            end
            I[marked + j] = I[marked + j] + 1 -- restore
        end

        --
        -- If U is permuted triangular, then permute to zero-free diagonal.
        -- Set up row_reach[0..nreach-1] and col_reach[0..nreach-1] for
        -- updating the permutations below. The column reach is the combined
        -- reach of the path nodes. The row reach is given through pmap.
        --
        if istriangular then
            local nswap = m - top - 1
            permute(this, path + top, nswap)
            Unz = Unz - 1
            CR, col_reach = I, reach + rtop -- stored in iwork2
            RR, row_reach = I, iwork1 + rtop
            nreach = m - rtop
            for n = 0, nreach - 1 do
                I[row_reach + n] = I[pmap + I[col_reach + n]]
            end
        end
    end

    -- ---------------------
    -- Forrest-Tomlin update
    -- ---------------------

    if not istriangular then
        -- remove row ipivot from column file
        for pos = I[Wbegin + jpivot], I[Wend + jpivot] - 1 do
            j = Windex[pos]
            where = -1
            end_ = I[Ubegin + I[pmap + j]]
            i = Uindex[end_]
            while i >= 0 do
                if i == ipivot then where = end_ end
                end_ = end_ + 1
                i = Uindex[end_]
            end
            Uindex[where] = Uindex[end_ - 1]
            Uvalue[where] = Uvalue[end_ - 1]
            Uindex[end_ - 1] = -1
            Unz = Unz - 1
        end

        -- remove row ipivot from row file
        I[Wend + jpivot] = I[Wbegin + jpivot]

        -- replace pivot
        X[col_pivot + jpivot] = newpiv
        X[row_pivot + ipivot] = newpiv
        this.min_pivot = fmin(this.min_pivot, abs(newpiv))
        this.max_pivot = fmax(this.max_pivot, abs(newpiv))

        -- drop zeros from row eta; update max entry of row etas
        nz = 0
        put = I[Rbegin + nforrest]
        local max_eta = 0
        for pos = put, I[Rbegin + nforrest + 1] - 1 do
            if Lvalue[pos] ~= 0 then
                max_eta = fmax(max_eta, abs(Lvalue[pos]))
                Lindex[put] = Lindex[pos]
                Lvalue[put] = Lvalue[pos]
                put = put + 1
                nz = nz + 1
            end
        end
        I[Rbegin + nforrest + 1] = put
        this.Rnz = this.Rnz + nz
        this.max_eta = fmax(this.max_eta, max_eta)

        -- prepare permutation update
        nreach = 1
        RR, row_reach = { [0] = ipivot }, 0 -- &ipivot
        CR, col_reach = { [0] = jpivot }, 0 -- &jpivot
        this.nforrest = this.nforrest + 1
        this.nforrest_total = this.nforrest_total + 1
    end

    -- -------------------
    -- Update permutations
    -- -------------------

    if this.pivotlen + nreach > 2 * m then
        lu_garbage_perm(this)
    end

    -- append row indices row_reach[0..nreach-1] to end of pivot sequence
    put = this.pivotlen
    for n = 0, nreach - 1 do
        I[pivotrow + put] = RR[row_reach + n]
        put = put + 1
    end

    -- append col indices col_reach[0..nreach-1] to end of pivot sequence
    put = this.pivotlen
    for n = 0, nreach - 1 do
        I[pivotcol + put] = CR[col_reach + n]
        put = put + 1
    end

    this.pivotlen = this.pivotlen + nreach

    -- --------
    -- Clean up
    -- --------

    -- compress U if used memory is shrinked sufficiently
    used = I[Ubegin + m]
    if used - Unz - m > this.compress_thres * used then
        nz = compress_packed(m, I, Ubegin, Uindex, Uvalue)
    end

    -- compress W if used memory is shrinked sufficiently
    used = I[Wbegin + m]
    need = trunc(Unz + stretch * Unz + m * pad)
    if (used - need) > this.compress_thres * used then
        nz = lu_file_compress(m, I, Wbegin, I, Wend, I, Wflink, Windex, Wvalue, stretch, pad)
    end

    this.pivot_error = piverr / (1.0 + abs(newpiv))
    this.Unz = Unz
    this.btran_for_update = -1
    this.ftran_for_update = -1
    this.update_cost_numer = this.update_cost_numer + nz_roweta
    this.nupdate = this.nupdate + 1
    this.nupdate_total = this.nupdate_total + 1

    return status
end
