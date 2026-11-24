-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/sort.cpp, HiGHS 1.16.0 (METIS 5.2.1 as changed for HiGHS,
-- Apache 2.0 licence). MIT licence.
--
-- isortd and ikvsorti call std::sort. std::sort is not stable, and ikvsorti sorts key-value
-- pairs by key only, so the order of pairs with equal keys is that of the library's algorithm,
-- and the ordering METIS computes depends on it. The algorithm here is that of GCC's libstdc++
-- (bits/stl_algo.h and bits/stl_heap.h: introsort with the median of three moved to the
-- front, a depth limit of 2 floor(log2 n) after which the range is heap-sorted, and a final
-- insertion sort over runs of 16), on which HiGHS is built on Linux with GCC. With another
-- standard library (libc++, MSVC) the C++ itself orders ties differently.
--
-- The functions below sort a[first .. last-1] of a zero-based table with comp(x, y) as
-- operator<, moving the elements (for ikv_t, the tables) as std::sort moves them.
local H = LibILP.highs
local M = H.metis

local floor = math.floor

local S_THRESHOLD = 16 -- _S_threshold

-- std::__lg
local function lg(n)
    local k = 0
    while n > 1 do
        n = floor(n / 2)
        k = k + 1
    end
    return k
end

-- std::__push_heap
local function push_heap(a, first, holeIndex, topIndex, value, comp)
    local parent = floor((holeIndex - 1) / 2)
    while holeIndex > topIndex and comp(a[first + parent], value) do
        a[first + holeIndex] = a[first + parent]
        holeIndex = parent
        parent = floor((holeIndex - 1) / 2)
    end
    a[first + holeIndex] = value
end

-- std::__adjust_heap
local function adjust_heap(a, first, holeIndex, len, value, comp)
    local topIndex = holeIndex
    local secondChild = holeIndex
    while secondChild < floor((len - 1) / 2) do
        secondChild = 2 * (secondChild + 1)
        if comp(a[first + secondChild], a[first + secondChild - 1]) then
            secondChild = secondChild - 1
        end
        a[first + holeIndex] = a[first + secondChild]
        holeIndex = secondChild
    end
    if len % 2 == 0 and secondChild == floor((len - 2) / 2) then
        secondChild = 2 * (secondChild + 1)
        a[first + holeIndex] = a[first + secondChild - 1]
        holeIndex = secondChild - 1
    end
    push_heap(a, first, holeIndex, topIndex, value, comp)
end

-- std::__make_heap
local function make_heap(a, first, last, comp)
    local len = last - first
    if len < 2 then return end
    local parent = floor((len - 2) / 2)
    while true do
        local value = a[first + parent]
        adjust_heap(a, first, parent, len, value, comp)
        if parent == 0 then return end
        parent = parent - 1
    end
end

-- std::__pop_heap
local function pop_heap(a, first, last, result, comp)
    local value = a[result]
    a[result] = a[first]
    adjust_heap(a, first, 0, last - first, value, comp)
end

-- std::__heap_select
local function heap_select(a, first, middle, last, comp)
    make_heap(a, first, middle, comp)
    for i = middle, last - 1 do
        if comp(a[i], a[first]) then pop_heap(a, first, middle, i, comp) end
    end
end

-- std::__sort_heap
local function sort_heap(a, first, last, comp)
    while last - first > 1 do
        last = last - 1
        pop_heap(a, first, last, last, comp)
    end
end

-- std::__partial_sort
local function partial_sort(a, first, middle, last, comp)
    heap_select(a, first, middle, last, comp)
    sort_heap(a, first, middle, comp)
end

-- std::__move_median_to_first
local function move_median_to_first(a, result, x, y, z, comp)
    local s
    if comp(a[x], a[y]) then
        if comp(a[y], a[z]) then
            s = y
        elseif comp(a[x], a[z]) then
            s = z
        else
            s = x
        end
    elseif comp(a[x], a[z]) then
        s = x
    elseif comp(a[y], a[z]) then
        s = z
    else
        s = y
    end
    a[result], a[s] = a[s], a[result] -- std::iter_swap
end

-- std::__unguarded_partition
local function unguarded_partition(a, first, last, pivot, comp)
    while true do
        while comp(a[first], a[pivot]) do first = first + 1 end
        last = last - 1
        while comp(a[pivot], a[last]) do last = last - 1 end
        if not (first < last) then return first end
        a[first], a[last] = a[last], a[first]
        first = first + 1
    end
end

-- std::__unguarded_partition_pivot
local function unguarded_partition_pivot(a, first, last, comp)
    local mid = first + floor((last - first) / 2)
    move_median_to_first(a, first, first + 1, mid, last - 1, comp)
    return unguarded_partition(a, first + 1, last, first, comp)
end

-- std::__introsort_loop
local function introsort_loop(a, first, last, depth_limit, comp)
    while last - first > S_THRESHOLD do
        if depth_limit == 0 then
            partial_sort(a, first, last, last, comp)
            return
        end
        depth_limit = depth_limit - 1
        local cut = unguarded_partition_pivot(a, first, last, comp)
        introsort_loop(a, cut, last, depth_limit, comp)
        last = cut
    end
end

-- std::__unguarded_linear_insert
local function unguarded_linear_insert(a, last, comp)
    local val = a[last]
    local next = last - 1
    while comp(val, a[next]) do
        a[last] = a[next]
        last = next
        next = next - 1
    end
    a[last] = val
end

-- std::__insertion_sort
local function insertion_sort(a, first, last, comp)
    if first == last then return end
    for i = first + 1, last - 1 do
        if comp(a[i], a[first]) then
            local val = a[i]
            for k = i, first + 1, -1 do a[k] = a[k - 1] end -- std::move_backward
            a[first] = val
        else
            unguarded_linear_insert(a, i, comp)
        end
    end
end

-- std::__unguarded_insertion_sort
local function unguarded_insertion_sort(a, first, last, comp)
    for i = first, last - 1 do unguarded_linear_insert(a, i, comp) end
end

-- std::__final_insertion_sort
local function final_insertion_sort(a, first, last, comp)
    if last - first > S_THRESHOLD then
        insertion_sort(a, first, first + S_THRESHOLD, comp)
        unguarded_insertion_sort(a, first + S_THRESHOLD, last, comp)
    else
        insertion_sort(a, first, last, comp)
    end
end

-- std::sort(first, last, comp)
local function std_sort(a, first, last, comp)
    if first ~= last then
        introsort_loop(a, first, last, lg(last - first) * 2, comp)
        final_insertion_sort(a, first, last, comp)
    end
end
M.std_sort = std_sort

local function greater(x, y) return x > y end -- std::greater<idx_t>
local function keyLess(x, y) return x.key < y.key end

function M.isortd(n, base)
    std_sort(base, 0, n, greater)
end

function M.ikvsorti(n, base)
    std_sort(base, 0, n, keyLess)
end
