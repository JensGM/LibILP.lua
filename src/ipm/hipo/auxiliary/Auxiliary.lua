-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/auxiliary/Auxiliary.cpp and Auxiliary.h, HiGHS 1.16.0. MIT licence.
--
-- The namespace hipo:: is H.Hipo. This is the first file of HiPO to load: it
-- replaces the shell that src/Shells.lua leaves in H.Hipo (a table with a
-- `new` that raises) with the namespace table, keeps a namespace table that
-- is already there (as the files of src/ipm/hipo/ipm/ do), and sets H.HIPO
-- (the build macro).
--
-- Calling conventions of this file:
--   transpose(n, nz, ptr, rows, ptrT, rowsT)                the four overloads, told apart by the
--   transpose(ptr, rows, ptrT, rowsT)                       type of the first argument (a number for
--   transpose(n, nz, ptr, rows, val, ptrT, rowsT, valT)     the pointer forms) and the number of
--   transpose(ptr, rows, val, ptrT, rowsT, valT)            arguments
--   start = dfsPostorder(node, start, head, next, order)    the in-out start is returned
--   result = getDiagStart(n, k, nb, n_blocks, start [, triang])
--   permuteVector(v, perm [, offset])         with an offset, the pointer form: v + offset, length
--   permuteVectorInverse(v, iperm [, offset]) perm.size(); without, the vector form (length v.n)
--   counts2Ptr(n, ptr, w)                     the template on T (Int or Int64) needs no argument
--   permuteSym(iperm, ptr, rows, val, lower)  ptr, rows, val are replaced in place (std::move)
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local vecNew, vecAssign = H.vecNew, H.vecAssign
local math_min, math_max = math.min, math.max
local select, type = select, type

-- C++ integer division of two Int (truncates toward zero)
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math.floor(q) end
    return math.ceil(q)
end

-- dst = std::move(src), for a vector that the caller holds
local function moveInto(dst, src)
    for i = 0, src.n - 1 do dst[i] = src[i] end
    for i = src.n, dst.n - 1 do dst[i] = nil end
    dst.n = src.n
end

function Hipo.inversePerm(perm, iperm)
    -- Given the permutation perm, produce the inverse permutation iperm.
    -- perm[i] : i-th entry to use in the new order.
    -- iperm[i]: where entry i is located in the new order.

    for i = 0, perm.n - 1 do
        iperm[perm[i]] = i
    end
end

function Hipo.subtreeSize(parent, sizes)
    -- Compute sizes of subtrees of the tree given by parent

    local n = parent.n
    vecAssign(sizes, n, 1)

    for i = 0, n - 1 do
        local k = parent[i]
        if k ~= -1 then sizes[k] = sizes[k] + sizes[i] end
    end
end

-- template <typename T> void counts2Ptr(Int n, T* ptr, T* w)
local function counts2Ptr(n, ptr, w)
    -- Given the column counts in the vector w (of size n),
    -- compute the column pointers in the vector ptr (of size n+1),
    -- and copy the first n pointers back into w.

    local temp_nz = 0
    for j = 0, n - 1 do
        ptr[j] = temp_nz
        temp_nz = temp_nz + w[j]
        w[j] = ptr[j]
    end
    ptr[n] = temp_nz
end
Hipo.counts2Ptr = counts2Ptr

local function transposePattern(n, nz, ptr, rows, ptrT, rowsT)
    -- Compute the transpose of the matrix and return it in rowsT and ptrT

    local work = vecNew(n, 0)

    -- count the entries in each row into work
    for i = 0, nz - 1 do
        work[rows[i]] = work[rows[i]] + 1
    end

    -- sum row sums to obtain pointers
    counts2Ptr(n, ptrT, work)

    for j = 0, n - 1 do
        for el = ptr[j], ptr[j + 1] - 1 do
            local i = rows[el]

            -- entry (i,j) becomes entry (j,i)
            local pos = work[i]
            work[i] = pos + 1
            rowsT[pos] = j
        end
    end
end

local function transposeValues(n, nz, ptr, rows, val, ptrT, rowsT, valT)
    -- Compute the transpose of the matrix and return it in rowsT, ptrT and valT

    local work = vecNew(n, 0)

    -- count the entries in each row into work
    for i = 0, nz - 1 do
        work[rows[i]] = work[rows[i]] + 1
    end

    -- sum row sums to obtain pointers
    counts2Ptr(n, ptrT, work)

    for j = 0, n - 1 do
        for el = ptr[j], ptr[j + 1] - 1 do
            local i = rows[el]

            -- entry (i,j) becomes entry (j,i)
            local pos = work[i]
            work[i] = pos + 1
            rowsT[pos] = j
            valT[pos] = val[el]
        end
    end
end

function Hipo.transpose(...)
    local count = select("#", ...)
    local a = ...
    if type(a) == "number" then
        if count == 8 then return transposeValues(...) end
        return transposePattern(...)
    end
    if count == 6 then
        local ptr, rows, val, ptrT, rowsT, valT = ...
        return transposeValues(ptr.n - 1, rows.n, ptr, rows, val, ptrT, rowsT, valT)
    end
    local ptr, rows, ptrT, rowsT = ...
    return transposePattern(ptr.n - 1, rows.n, ptr, rows, ptrT, rowsT)
end

function Hipo.permuteSym(iperm, ptr, rows, val, lower)
    -- Symmetric permutation of the lower (upper) triangular matrix M based on
    -- inverse permutation iperm. The resulting matrix is lower (upper)
    -- triangular, regardless of the input matrix.

    local n = ptr.n - 1
    local work = vecNew(n, 0)
    local use_val = val.n ~= 0

    -- go through the columns to count the nonzeros
    for j = 0, n - 1 do
        if j % 128 == 127 then H.tick() end -- (the port's yield point)
        -- get new index of column
        local col = iperm[j]

        -- go through elements of column
        for el = ptr[j], ptr[j + 1] - 1 do
            local i = rows[el]

            -- ignore potential entries in upper(lower) triangular part
            if not ((lower and i < j) or (not lower and i > j)) then
                -- get new index of row
                local row = iperm[i]

                -- if only lower triangular part is used, col is smaller than row
                local actual_col = lower and math_min(row, col) or math_max(row, col)
                work[actual_col] = work[actual_col] + 1
            end
        end
    end

    local new_ptr = vecNew(n + 1, 0)

    -- get column pointers by summing the count of nonzeros in each column.
    -- copy column pointers into work
    counts2Ptr(n, new_ptr, work)

    local new_rows = vecNew(new_ptr[new_ptr.n - 1], 0)
    local new_val = { n = 0 }
    if use_val then new_val = vecNew(new_ptr[new_ptr.n - 1], 0) end

    -- go through the columns to assign row indices
    for j = 0, n - 1 do
        if j % 128 == 127 then H.tick() end -- (the port's yield point)
        -- get new index of column
        local col = iperm[j]

        -- go through elements of column
        for el = ptr[j], ptr[j + 1] - 1 do
            local i = rows[el]

            -- ignore potential entries in upper triangular part
            if not ((lower and i < j) or (not lower and i > j)) then
                -- get new index of row
                local row = iperm[i]

                -- if only lower triangular part is used, col is smaller than row
                local actual_col = lower and math_min(row, col) or math_max(row, col)
                local actual_row = lower and math_max(row, col) or math_min(row, col)

                local pos = work[actual_col]
                work[actual_col] = pos + 1
                new_rows[pos] = actual_row
                if use_val then new_val[pos] = val[el] end
            end
        end
    end

    moveInto(ptr, new_ptr)
    moveInto(rows, new_rows)
    if use_val then moveInto(val, new_val) end
end

function Hipo.childrenLinkedList(parent, head, next)
    -- Create linked lists of children in elimination tree.
    -- parent gives the dependencies of the tree,
    -- head[node] is the first child of node,
    -- next[head[node]] is the second child,
    -- next[next[head[node]]] is the third child...
    -- until -1 is reached.

    local n = parent.n
    vecAssign(head, n, -1)
    vecAssign(next, n, -1)
    for node = n - 1, 0, -1 do
        if parent[node] ~= -1 then
            next[node] = head[parent[node]]
            head[parent[node]] = node
        end
    end
end

function Hipo.reverseLinkedList(head, next)
    -- Reverse the linked list of children of each node.
    -- If a node has children (a -> b -> c -> -1), the reverse list contains
    -- children (c -> b -> a -> -1).

    local n = head.n

    for node = 0, n - 1 do
        local prev_node = -1
        local curr_node = head[node]
        local next_node = -1

        while curr_node ~= -1 do
            next_node = next[curr_node]
            next[curr_node] = prev_node
            prev_node = curr_node
            curr_node = next_node
        end

        head[node] = prev_node
    end
end

function Hipo.dfsPostorder(node, start, head, next, order)
    -- Perform depth first search starting from root node and order the nodes
    -- starting from the value start. head and next contain the linked list of
    -- children.

    -- std::stack<Int>
    local stack = { node }
    local top = 1

    while top > 0 do
        local current = stack[top]
        local child = head[current]

        if child == -1 then
            -- no children left to order,
            -- remove from the stack and order
            stack[top] = nil
            top = top - 1
            order[start] = current
            start = start + 1
        else
            -- at least one child left to order,
            -- add it to the stack and remove it from the list of children
            top = top + 1
            stack[top] = child
            head[current] = next[child]
        end
    end
    return start
end

function Hipo.processEdge(j, i, first, maxfirst, delta, prevleaf, ancestor)
    -- Process edge of skeleton matrix.
    -- Taken from Tim Davis "Direct Methods for Sparse Linear Systems".

    -- j not a leaf of ith row subtree
    if i <= j or first[j] <= maxfirst[i] then
        return
    end

    -- max first[j] so far
    maxfirst[i] = first[j]

    -- previous leaf of ith row subtree
    local jprev = prevleaf[i]

    -- A(i,j) is in the skeleton matrix
    delta[j] = delta[j] + 1

    if jprev ~= -1 then
        -- find least common ancestor of jprev and j
        local q = jprev
        while q ~= ancestor[q] do
            q = ancestor[q]
        end

        -- path compression
        local s = jprev
        while s ~= q do
            local sparent = ancestor[s]
            ancestor[s] = q
            s = sparent
        end

        -- consider overlap
        delta[q] = delta[q] - 1
    end

    -- previous leaf of ith subtree set to j
    prevleaf[i] = j
end

function Hipo.getDiagStart(n, k, nb, n_blocks, start, triang)
    -- start position of diagonal blocks for blocked dense formats
    if n_blocks == 0 then return 0 end

    vecAssign(start, n_blocks, 0)
    for i = 1, n_blocks - 1 do
        start[i] = start[i - 1] + nb * (n - (i - 1) * nb)
        if triang then start[i] = start[i] - idiv(nb * (nb - 1), 2) end
    end

    local jb = math_min(nb, k - (n_blocks - 1) * nb)
    local result = start[start.n - 1] + (n - (n_blocks - 1) * nb) * jb
    if triang then result = result - idiv(jb * (jb - 1), 2) end
    return result
end

function Hipo.maxDepthTree(parent)
    local max_depth = 0
    local n = parent.n
    local depth = vecNew(n, -1)
    for i = 0, n - 1 do
        local node = i
        local value = 1
        while node ~= -1 do
            if value > depth[node] then
                depth[node] = value
            else
                break
            end

            value = value + 1
            node = parent[node]
        end
        if parent[i] == -1 then max_depth = math_max(max_depth, depth[i]) end
    end
    return max_depth
end

function Hipo.fullFromLower(n, nz, ptrL, rowsL, ptrF, rowsF)
    -- Given a sparse matrix in lower triangular format, build the same matrix in
    -- full format, without diagonal entries.

    local rowsU = vecNew(nz, 0)
    local ptrU = vecNew(n + 1, 0)
    transposePattern(n, nz, ptrL, rowsL, ptrU, rowsU)

    local work = vecNew(n, 0)
    for j = 0, n - 1 do
        for el = ptrU[j], ptrU[j + 1] - 1 do
            local i = rowsU[el]
            if i ~= j then
                work[j] = work[j] + 1
                work[i] = work[i] + 1
            end
        end
    end

    vecAssign(ptrF, n + 1, 0)
    counts2Ptr(n, ptrF, work)
    vecAssign(rowsF, ptrF[ptrF.n - 1], 0)
    for j = 0, n - 1 do
        for el = ptrU[j], ptrU[j + 1] - 1 do
            local i = rowsU[el]
            if i ~= j then
                rowsF[work[j]] = i
                work[j] = work[j] + 1
                rowsF[work[i]] = j
                work[i] = work[i] + 1
            end
        end
    end
end

function Hipo.snFlops(size, clique_size)
    return (size + clique_size) * (size + clique_size) * size -
        (size + clique_size) * size * (size + 1) +
        size * (size + 1) * (2 * size + 1) / 6
end
function Hipo.snSpops(clique_size)
    return clique_size * (clique_size + 1) / 2
end

function Hipo.permuteVector(v, perm, offset)
    -- Permute vector v according to permutation perm.
    if offset then
        -- template <typename T> void permuteVector(T* v, const std::vector<Int>& perm)
        local n = perm.n
        local temp_v = {}
        for i = 0, n - 1 do temp_v[i] = v[offset + i] end
        for i = 0, n - 1 do v[offset + i] = temp_v[perm[i]] end
    else
        local temp_v = {}
        for i = 0, v.n - 1 do temp_v[i] = v[i] end
        for i = 0, v.n - 1 do v[i] = temp_v[perm[i]] end
    end
end

function Hipo.permuteVectorInverse(v, iperm, offset)
    -- Permute vector v according to inverse permutation iperm.
    if offset then
        local n = iperm.n
        local temp_v = {}
        for i = 0, n - 1 do temp_v[i] = v[offset + i] end
        for i = 0, n - 1 do v[offset + iperm[i]] = temp_v[i] end
    else
        local temp_v = {}
        for i = 0, v.n - 1 do temp_v[i] = v[i] end
        for i = 0, v.n - 1 do v[iperm[i]] = temp_v[i] end
    end
end

function Hipo.printTest(v, s)
    -- writes "<s>.txt", one entry per line (through H.writeFile, if it is there)
    if not H.writeFile then return end
    local lines = {}
    for i = 0, v.n - 1 do lines[#lines + 1] = string.format("%.16g\n", v[i]) end
    H.writeFile(string.format("%s.txt", s), table.concat(lines))
end

function Hipo.freeVector(v)
    -- Give up memory allocated to v.
    for i = 0, v.n - 1 do v[i] = nil end
    v.n = 0
end

-- Clock and TempTimer only measure times, which the port does not report:
-- the clock reads H.getWallTime() if it is there, and TempTimer prints nothing.
local function now() return H.getWallTime and H.getWallTime() or 0 end

local Clock = {}
Clock.__index = Clock
Hipo.Clock = Clock

function Clock.new()
    local self = setmetatable({ t0 = 0 }, Clock)
    self:start()
    return self
end
function Clock:start() self.t0 = now() end
function Clock:stop() return now() - self.t0 end

local TempTimer = {}
TempTimer.__index = TempTimer
Hipo.TempTimer = TempTimer

function TempTimer.new(s) return setmetatable({ name = s, clock = Clock.new(), time = 0.0 }, TempTimer) end
function TempTimer:start() self.clock:start() end
function TempTimer:stop() self.time = self.time + self.clock:stop() end
