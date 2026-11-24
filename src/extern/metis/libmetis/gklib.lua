-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/gklib.c, with the templates it instantiates from
-- GKlib/gk_mkblas.h, gk_mkmemory.h, gk_mkpqueue.h and gk_mkrandom.h, HiGHS 1.16.0 (METIS 5.2.1,
-- Apache 2.0 licence). MIT licence.
--
-- Various helper routines generated using GKlib's templates:
--   BLAS routines: isum, iaxpy (idx_t);
--   memory allocation routines: i (idx_t), r (real_t), ikv (ikv_t), rkv (rkv_t): ?malloc,
--     ?realloc, ?smalloc, ?set, ?copy;
--   priority queue routines: rpq (keys real_t, values idx_t, a max-heap: key_gt);
--   random number generation routines: irand, irandInRange, irandArrayPermute.
--
-- Pointers into the middle of an array are an array and an offset: isum(n, x, xo, incx),
-- iaxpy(n, alpha, x, xo, incx, y, yo, incy), icopy(n, a, ao, b, bo),
-- irandArrayPermute(n, p, po, nshuffles, flag, rng_state).
-- ?malloc returns a new table { n = n } with nothing in it (malloc does not clear); the
-- key-value arrays hold n tables { key = , val = }. ?realloc keeps the table and its entries.
-- The random functions take the generator state and return it after their result.
local H = LibILP.highs
local M = H.metis

local real_t = M.real_t

-- -------------------------------------------------------------------------------------------
-- BLAS routines: GK_MKBLAS(i, idx_t, idx_t)
-- -------------------------------------------------------------------------------------------

-- The macro for gk_?sum()-class of routines
function M.isum(n, x, xo, incx)
    local sum = 0
    for i = 0, n - 1 do
        sum = sum + x[xo]
        xo = xo + incx
    end
    return sum
end

-- The macro for gk_?axpy()-class of routines
function M.iaxpy(n, alpha, x, xo, incx, y, yo, incy)
    for i = 0, n - 1 do
        y[yo] = y[yo] + alpha * x[xo]
        xo = xo + incx
        yo = yo + incy
    end
    return y
end

-- -------------------------------------------------------------------------------------------
-- Memory allocation routines: GK_MKALLOC(i, idx_t), (r, real_t), (ikv, ikv_t), (rkv, rkv_t)
-- -------------------------------------------------------------------------------------------

function M.imalloc(n)
    return { n = n }
end

function M.irealloc(ptr, n)
    ptr.n = n
    return ptr
end

function M.iset(n, val, x)
    for i = 0, n - 1 do x[i] = val end
    return x
end

function M.ismalloc(n, ival)
    local ptr = M.imalloc(n)
    return M.iset(n, ival, ptr)
end

function M.icopy(n, a, ao, b, bo)
    -- memmove: the arrays METIS copies between do not overlap
    for i = 0, n - 1 do b[bo + i] = a[ao + i] end
    return b
end

-- real_t: the values are kept rounded to float; rset and rsmalloc take a real_t argument.
M.rmalloc = M.imalloc
M.rrealloc = M.irealloc

function M.rset(n, val, x)
    val = real_t(val)
    for i = 0, n - 1 do x[i] = val end
    return x
end

function M.rsmalloc(n, ival)
    local ptr = M.rmalloc(n)
    return M.rset(n, ival, ptr)
end

function M.rcopy(n, a, b)
    for i = 0, n - 1 do b[i] = a[i] end
    return b
end

-- ikv_t and rkv_t: arrays of { key = , val = }
local function kvmalloc(n)
    local ptr = { n = n }
    for i = 0, n - 1 do ptr[i] = { key = 0, val = 0 } end
    return ptr
end

local function kvrealloc(ptr, n)
    for i = ptr.n, n - 1 do ptr[i] = { key = 0, val = 0 } end
    ptr.n = n
    return ptr
end

local function kvset(n, val, x)
    for i = 0, n - 1 do
        x[i].key = val.key
        x[i].val = val.val
    end
    return x
end

local function kvcopy(n, a, b)
    for i = 0, n - 1 do
        b[i].key = a[i].key
        b[i].val = a[i].val
    end
    return b
end

M.ikvmalloc = kvmalloc
M.ikvrealloc = kvrealloc
M.ikvset = kvset
M.ikvcopy = kvcopy
function M.ikvsmalloc(n, ival) return kvset(n, ival, kvmalloc(n)) end

M.rkvmalloc = kvmalloc
M.rkvrealloc = kvrealloc
function M.rkvset(n, val, x) return kvset(n, { key = real_t(val.key), val = val.val }, x) end
M.rkvcopy = kvcopy
function M.rkvsmalloc(n, ival) return M.rkvset(n, ival, kvmalloc(n)) end

-- -------------------------------------------------------------------------------------------
-- Priority queues routines:
-- GK_MKPQUEUE(rpq, rpq_t, rkv_t, real_t, idx_t, rkvmalloc, REAL_MAX, key_gt)
-- with key_gt(a, b) ((a) > (b)) as KEY_LT. heap[i] = heap[j] copies the struct's two fields.
-- The keys are real_t: Insert and Update round the key they are given to float.
-- -------------------------------------------------------------------------------------------

-- This function creates and initializes a priority queue
function M.rpqCreate(maxnodes)
    local queue = {}
    M.rpqInit(queue, maxnodes)
    return queue
end

-- This function initializes the data structures of the priority queue
function M.rpqInit(queue, maxnodes)
    queue.nnodes = 0
    queue.maxnodes = maxnodes

    queue.heap = M.rkvmalloc(maxnodes)
    local locator = { n = maxnodes }
    for i = 0, maxnodes - 1 do locator[i] = -1 end
    queue.locator = locator
end

-- This function resets the priority queue
function M.rpqReset(queue)
    local locator = queue.locator
    local heap = queue.heap

    for i = queue.nnodes - 1, 0, -1 do
        locator[heap[i].val] = -1
    end
    queue.nnodes = 0
end

-- This function frees the internal datastructures of the priority queue
function M.rpqFree(queue)
    if queue == nil then return end
    queue.heap = nil
    queue.locator = nil
    queue.maxnodes = 0
end

-- This function frees the internal datastructures of the priority queue and the queue itself
function M.rpqDestroy(queue)
    if queue == nil then return end
    M.rpqFree(queue)
end

-- This function returns the length of the queue
function M.rpqLength(queue)
    return queue.nnodes
end

-- This function adds an item in the priority queue
function M.rpqInsert(queue, node, key)
    key = real_t(key)
    local locator = queue.locator
    local heap = queue.heap

    local i = queue.nnodes
    queue.nnodes = queue.nnodes + 1
    while i > 0 do
        local j = (i - 1 - (i - 1) % 2) / 2 -- (i-1)>>1
        if key > heap[j].key then
            heap[i].key = heap[j].key
            heap[i].val = heap[j].val
            locator[heap[i].val] = i
            i = j
        else
            break
        end
    end
    heap[i].key = key
    heap[i].val = node
    locator[node] = i

    return 0
end

-- This function deletes an item from the priority queue
function M.rpqDelete(queue, node)
    local i, j, nnodes
    local newkey, oldkey
    local locator = queue.locator
    local heap = queue.heap

    i = locator[node]
    locator[node] = -1

    queue.nnodes = queue.nnodes - 1
    if queue.nnodes > 0 and heap[queue.nnodes].val ~= node then
        node = heap[queue.nnodes].val
        newkey = heap[queue.nnodes].key
        oldkey = heap[i].key

        if newkey > oldkey then -- Filter-up
            while i > 0 do
                j = (i - 1 - (i - 1) % 2) / 2
                if newkey > heap[j].key then
                    heap[i].key = heap[j].key
                    heap[i].val = heap[j].val
                    locator[heap[i].val] = i
                    i = j
                else
                    break
                end
            end
        else -- Filter down
            nnodes = queue.nnodes
            while true do
                j = 2 * i + 1
                if not (j < nnodes) then break end
                if heap[j].key > newkey then
                    if j + 1 < nnodes and heap[j + 1].key > heap[j].key then
                        j = j + 1
                    end
                    heap[i].key = heap[j].key
                    heap[i].val = heap[j].val
                    locator[heap[i].val] = i
                    i = j
                elseif j + 1 < nnodes and heap[j + 1].key > newkey then
                    j = j + 1
                    heap[i].key = heap[j].key
                    heap[i].val = heap[j].val
                    locator[heap[i].val] = i
                    i = j
                else
                    break
                end
            end
        end

        heap[i].key = newkey
        heap[i].val = node
        locator[node] = i
    end

    return 0
end

-- This function updates the key values associated for a particular item
function M.rpqUpdate(queue, node, newkey)
    newkey = real_t(newkey)
    local i, j, nnodes
    local oldkey
    local locator = queue.locator
    local heap = queue.heap

    oldkey = heap[locator[node]].key
    if not (newkey > oldkey) and not (oldkey > newkey) then return end

    i = locator[node]

    if newkey > oldkey then -- Filter-up
        while i > 0 do
            j = (i - 1 - (i - 1) % 2) / 2
            if newkey > heap[j].key then
                heap[i].key = heap[j].key
                heap[i].val = heap[j].val
                locator[heap[i].val] = i
                i = j
            else
                break
            end
        end
    else -- Filter down
        nnodes = queue.nnodes
        while true do
            j = 2 * i + 1
            if not (j < nnodes) then break end
            if heap[j].key > newkey then
                if j + 1 < nnodes and heap[j + 1].key > heap[j].key then
                    j = j + 1
                end
                heap[i].key = heap[j].key
                heap[i].val = heap[j].val
                locator[heap[i].val] = i
                i = j
            elseif j + 1 < nnodes and heap[j + 1].key > newkey then
                j = j + 1
                heap[i].key = heap[j].key
                heap[i].val = heap[j].val
                locator[heap[i].val] = i
                i = j
            else
                break
            end
        end
    end

    heap[i].key = newkey
    heap[i].val = node
    locator[node] = i
end

-- This function returns the item at the top of the queue and removes it from the priority
-- queue
function M.rpqGetTop(queue)
    local i, j
    local locator
    local heap
    local vtx, node
    local key

    if queue.nnodes == 0 then
        return -1
    end

    queue.nnodes = queue.nnodes - 1

    heap = queue.heap
    locator = queue.locator

    vtx = heap[0].val
    locator[vtx] = -1

    i = queue.nnodes
    if i > 0 then
        key = heap[i].key
        node = heap[i].val
        i = 0
        while true do
            j = 2 * i + 1
            if not (j < queue.nnodes) then break end
            if heap[j].key > key then
                if j + 1 < queue.nnodes and heap[j + 1].key > heap[j].key then
                    j = j + 1
                end
                heap[i].key = heap[j].key
                heap[i].val = heap[j].val
                locator[heap[i].val] = i
                i = j
            elseif j + 1 < queue.nnodes and heap[j + 1].key > key then
                j = j + 1
                heap[i].key = heap[j].key
                heap[i].val = heap[j].val
                locator[heap[i].val] = i
                i = j
            else
                break
            end
        end

        heap[i].key = key
        heap[i].val = node
        locator[node] = i
    end

    return vtx
end

-- This function returns the item at the top of the queue. The item is not deleted from the
-- queue.
function M.rpqSeeTopVal(queue)
    if queue.nnodes == 0 then return -1 end
    return queue.heap[0].val
end

-- This function returns the key of the top item. The item is not deleted from the queue.
function M.rpqSeeTopKey(queue)
    if queue.nnodes == 0 then return M.REAL_MAX end
    return queue.heap[0].key
end

-- -------------------------------------------------------------------------------------------
-- Random number generation routines: GK_MKRANDOM(i, idx_t, idx_t)
-- -------------------------------------------------------------------------------------------

-- Returns a random number
function M.irand(rng_state)
    if M.IDXTYPEWIDTH <= 32 then -- sizeof(RNGT) <= sizeof(int32_t)
        return M.gk_randint32(rng_state) -- (RNGT): below 2^31, the same value
    else
        local hi, lo
        hi, lo, rng_state = M.gk_randint64(rng_state)
        return hi * 4294967296 + lo, rng_state -- (RNGT); an int64 idx_t is not ported
    end
end

-- Returns a random number between [0, max)
function M.irandInRange(max, rng_state)
    local r
    r, rng_state = M.irand(rng_state)
    return M.imod(r, max), rng_state
end

-- Randomly permutes the elements of an array p[]. flag == 1, p[i] = i prior to permutation,
-- flag == 0, p[] is not initialized. p[po ...] is the array the C code is given.
function M.irandArrayPermute(n, p, po, nshuffles, flag, rng_state)
    local u, v, tmp

    if flag == 1 then
        for i = 0, n - 1 do
            p[po + i] = i
        end
    end

    if n < 10 then
        for i = 0, n - 1 do
            v, rng_state = M.irandInRange(n, rng_state)
            u, rng_state = M.irandInRange(n, rng_state)
            p[po + v], p[po + u] = p[po + u], p[po + v]
        end
    else
        for i = 0, nshuffles - 1 do
            v, rng_state = M.irandInRange(n - 3, rng_state)
            u, rng_state = M.irandInRange(n - 3, rng_state)
            -- gk_SWAP(p[v+0], p[u+2], tmp); ... in this order
            tmp = p[po + v + 0]; p[po + v + 0] = p[po + u + 2]; p[po + u + 2] = tmp
            tmp = p[po + v + 1]; p[po + v + 1] = p[po + u + 3]; p[po + u + 3] = tmp
            tmp = p[po + v + 2]; p[po + v + 2] = p[po + u + 0]; p[po + u + 0] = tmp
            tmp = p[po + v + 3]; p[po + v + 3] = p[po + u + 1]; p[po + u + 1] = tmp
        end
    end
    return rng_state
end
