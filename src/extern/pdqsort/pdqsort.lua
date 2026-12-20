-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/pdqsort/pdqsort.h, HiGHS 1.16.0 (pdqsort by Orson Peters,
-- zlib licence: see the notice below). MIT licence.
--
-- Pattern-defeating quicksort, as HiGHS sorts with it. pdqsort is not stable:
-- where the comparator has ties (elements neither of which goes before the
-- other), the order they end in is that of this algorithm, and the solver's
-- path can depend on it. These functions move the elements exactly as the C++
-- does, so for the same input and the same comparator they give the same
-- order, ties included. The heapsort that pdqsort falls back on after too many
-- bad partitions is std::make_heap and std::sort_heap as in GCC's libstdc++
-- (bits/stl_heap.h), which HiGHS is built with on Linux.
--
--   pdqsort(v.begin() + first, v.begin() + last, comp)      H.pdqsort(v, first, last, comp)
--   pdqsort(v.begin() + first, v.begin() + last)            H.pdqsort(v, first, last)
--   pdqsort_branchless(v.begin() + first, ..., comp)        H.pdqsort_branchless(v, first, last, comp)
--   pdqsort_branchless(v.begin() + first, ...)              H.pdqsort_branchless(v, first, last)
--
-- v is a zero-based table (an H.vec or a plain array), sorted in place from
-- v[first] to v[last - 1]. comp(a, b) is true when a goes before b (a strict
-- weak order, as in C++). Without comp, the order is std::less: `<` for
-- numbers and strings, and for a pair { first = , second = } the order of
-- std::pair (by first, then by second).
--
-- Which partition is used decides the order of ties, so the choice is the
-- C++'s: pdqsort uses the branchless partition only for the default compare
-- (std::less or std::greater) on an arithmetic type, that is H.pdqsort(v,
-- first, last) on numbers, or H.pdqsort(v, first, last, H.pdqsort_greater)
-- for std::greater<T>() on numbers; pdqsort_branchless always uses it.
--
--[[
    pdqsort.h - Pattern-defeating quicksort.

    Copyright (c) 2021 Orson Peters

    This software is provided 'as-is', without any express or implied warranty. In no event will the
    authors be held liable for any damages arising from the use of this software.

    Permission is granted to anyone to use this software for any purpose, including commercial
    applications, and to alter it and redistribute it freely, subject to the following restrictions:

    1. The origin of this software must not be misrepresented; you must not claim that you wrote the
       original software. If you use this software in a product, an acknowledgment in the product
       documentation would be appreciated but is not required.

    2. Altered source versions must be plainly marked as such, and must not be misrepresented as
       being the original software.

    3. This notice may not be removed or altered from any source distribution.
--]]
local H = LibILP.highs

local math_floor = math.floor
local type = type

-- Partitions below this size are sorted using insertion sort.
local insertion_sort_threshold = 24
-- Partitions above this size use Tukey's ninther to select the pivot.
local ninther_threshold = 128
-- When we detect an already sorted partition, attempt an insertion sort that allows this
-- amount of element moves before giving up.
local partial_insertion_sort_limit = 8
-- Must be multiple of 8 due to loop unrolling, and < 256 to fit in unsigned char.
local block_size = 64

-- Offset blocks of partition_right_branchless not in use (offsetPool[1 ..
-- offsetPoolN]), so that a partition does not make two tables each time.
local offsetPool, offsetPoolN = {}, 0

-- std::less and std::greater
local function less(a, b)
    if type(a) == "table" then
        -- std::pair's operator<
        if a.first < b.first then return true end
        if b.first < a.first then return false end
        return a.second < b.second
    end
    return a < b
end
local function greater(a, b) return less(b, a) end
H.pdqsort_less = less
H.pdqsort_greater = greater

-- Returns floor(log2(n)), assumes n > 0.
local function log2(n)
    local log = 0
    n = math_floor(n / 2)
    while n ~= 0 do
        log = log + 1
        n = math_floor(n / 2)
    end
    return log
end

-- Sorts [begin, end) using insertion sort with the given comparison function.
local function insertion_sort(v, begin, end_, comp)
    if begin == end_ then return end
    for cur = begin + 1, end_ - 1 do
        local sift = cur
        local sift_1 = cur - 1
        -- Compare first so we can avoid 2 moves for an element already positioned correctly.
        if comp(v[sift], v[sift_1]) then
            local tmp = v[sift]
            repeat
                v[sift] = v[sift_1]
                sift = sift - 1
                local again = false
                if sift ~= begin then
                    sift_1 = sift_1 - 1
                    again = comp(tmp, v[sift_1])
                end
            until not again
            v[sift] = tmp
        end
    end
end

-- Sorts [begin, end) using insertion sort with the given comparison function. Assumes
-- *(begin - 1) is an element smaller than or equal to any element in [begin, end).
local function unguarded_insertion_sort(v, begin, end_, comp)
    if begin == end_ then return end
    for cur = begin + 1, end_ - 1 do
        local sift = cur
        local sift_1 = cur - 1
        -- Compare first so we can avoid 2 moves for an element already positioned correctly.
        if comp(v[sift], v[sift_1]) then
            local tmp = v[sift]
            repeat
                v[sift] = v[sift_1]
                sift = sift - 1
                sift_1 = sift_1 - 1
            until not comp(tmp, v[sift_1])
            v[sift] = tmp
        end
    end
end

-- Attempts to use insertion sort on [begin, end). Will return false if more than
-- partial_insertion_sort_limit elements were moved, and abort sorting. Otherwise it will
-- successfully sort and return true.
local function partial_insertion_sort(v, begin, end_, comp)
    if begin == end_ then return true end
    local limit = 0
    for cur = begin + 1, end_ - 1 do
        local sift = cur
        local sift_1 = cur - 1
        -- Compare first so we can avoid 2 moves for an element already positioned correctly.
        if comp(v[sift], v[sift_1]) then
            local tmp = v[sift]
            repeat
                v[sift] = v[sift_1]
                sift = sift - 1
                local again = false
                if sift ~= begin then
                    sift_1 = sift_1 - 1
                    again = comp(tmp, v[sift_1])
                end
            until not again
            v[sift] = tmp
            limit = limit + (cur - sift)
        end
        if limit > partial_insertion_sort_limit then return false end
    end
    return true
end

local function sort2(v, a, b, comp)
    if comp(v[b], v[a]) then v[a], v[b] = v[b], v[a] end
end

-- Sorts the elements *a, *b and *c using comparison function comp.
local function sort3(v, a, b, c, comp)
    sort2(v, a, b, comp)
    sort2(v, b, c, comp)
    sort2(v, a, b, comp)
end

-- swap_offsets(first, last, offsets_l, offsets_r, num, use_swaps): the offsets
-- are offsets_l[start_l + i] and offsets_r[start_r + i] (the C++ passes the
-- pointers offsets_l + start_l and offsets_r + start_r)
local function swap_offsets(v, first, last, offsets_l, start_l, offsets_r, start_r, num, use_swaps)
    if use_swaps then
        -- This case is needed for the descending distribution, where we need
        -- to have proper swapping for pdqsort to remain O(n).
        for i = 0, num - 1 do
            local l, r = first + offsets_l[start_l + i], last - offsets_r[start_r + i]
            v[l], v[r] = v[r], v[l]
        end
    elseif num > 0 then
        local l = first + offsets_l[start_l]
        local r = last - offsets_r[start_r]
        local tmp = v[l]
        v[l] = v[r]
        for i = 1, num - 1 do
            l = first + offsets_l[start_l + i]
            v[r] = v[l]
            r = last - offsets_r[start_r + i]
            v[l] = v[r]
        end
        v[r] = tmp
    end
end

-- Partitions [begin, end) around pivot *begin using comparison function comp. Elements equal
-- to the pivot are put in the right-hand partition. Returns the position of the pivot after
-- partitioning and whether the passed sequence already was correctly partitioned. Assumes the
-- pivot is a median of at least 3 elements and that [begin, end) is at least
-- insertion_sort_threshold long. Uses branchless partitioning.
local function partition_right_branchless(v, begin, end_, comp)
    -- Move pivot into local for speed.
    local pivot = v[begin]
    local first = begin
    local last = end_

    -- Find the first element greater than or equal than the pivot (the median of 3 guarantees
    -- this exists).
    repeat first = first + 1 until not comp(v[first], pivot)

    -- Find the first element strictly smaller than the pivot. We have to guard this search if
    -- there was no element before *first.
    if first - 1 == begin then
        while first < last do
            last = last - 1
            if comp(v[last], pivot) then break end
        end
    else
        repeat last = last - 1 until comp(v[last], pivot)
    end

    -- If the first pair of elements that should be swapped to partition are the same element,
    -- the passed in sequence already was correctly partitioned.
    local already_partitioned = first >= last
    if not already_partitioned then
        v[first], v[last] = v[last], v[first]
        first = first + 1

        -- The following branchless partitioning is derived from "BlockQuicksort: How Branch
        -- Mispredictions don't affect Quicksort" by Stefan Edelkamp and Armin Weiss, but
        -- heavily micro-optimized.
        -- (the two offset blocks are taken from a pool and given back below:
        -- every entry is written before it is read, as in the C++'s
        -- uninitialised arrays, so what a block held before does not matter;
        -- a sort cut short by an error or an abandoned coroutine just does
        -- not give its blocks back)
        local offsets_l, offsets_r
        if offsetPoolN >= 2 then
            offsets_l, offsets_r = offsetPool[offsetPoolN], offsetPool[offsetPoolN - 1]
            offsetPool[offsetPoolN], offsetPool[offsetPoolN - 1] = nil, nil
            offsetPoolN = offsetPoolN - 2
        else
            offsets_l, offsets_r = {}, {}
        end

        local offsets_l_base = first
        local offsets_r_base = last
        local num_l, num_r, start_l, start_r = 0, 0, 0, 0

        while first < last do
            H.tick() -- (the port's yield point: once per block of comparisons)
            -- Fill up offset blocks with elements that are on the wrong side.
            -- First we determine how much elements are considered for each offset block.
            local num_unknown = last - first
            local left_split
            if num_l == 0 then
                if num_r == 0 then left_split = math_floor(num_unknown / 2) else left_split = num_unknown end
            else
                left_split = 0
            end
            local right_split
            if num_r == 0 then right_split = num_unknown - left_split else right_split = 0 end

            -- Fill the offset blocks.
            local count_l = left_split >= block_size and block_size or left_split
            for i = 0, count_l - 1 do
                offsets_l[num_l] = i
                if not comp(v[first], pivot) then num_l = num_l + 1 end
                first = first + 1
            end

            local count_r = right_split >= block_size and block_size or right_split
            for i = 1, count_r do
                offsets_r[num_r] = i
                last = last - 1
                if comp(v[last], pivot) then num_r = num_r + 1 end
            end

            -- Swap elements and update block sizes and first/last boundaries.
            local num = num_l < num_r and num_l or num_r
            swap_offsets(v, offsets_l_base, offsets_r_base, offsets_l, start_l, offsets_r, start_r,
                num, num_l == num_r)
            num_l = num_l - num
            num_r = num_r - num
            start_l = start_l + num
            start_r = start_r + num

            if num_l == 0 then
                start_l = 0
                offsets_l_base = first
            end

            if num_r == 0 then
                start_r = 0
                offsets_r_base = last
            end
        end

        -- We have now fully identified [first, last)'s proper position. Swap the last elements.
        if num_l ~= 0 then
            while num_l > 0 do
                num_l = num_l - 1
                last = last - 1
                local l = offsets_l_base + offsets_l[start_l + num_l]
                v[l], v[last] = v[last], v[l]
            end
            first = last
        end
        if num_r ~= 0 then
            while num_r > 0 do
                num_r = num_r - 1
                local r = offsets_r_base - offsets_r[start_r + num_r]
                v[r], v[first] = v[first], v[r]
                first = first + 1
            end
            last = first
        end

        if offsetPoolN < 8 then
            offsetPool[offsetPoolN + 1], offsetPool[offsetPoolN + 2] = offsets_r, offsets_l
            offsetPoolN = offsetPoolN + 2
        end
    end

    -- Put the pivot in the right place.
    local pivot_pos = first - 1
    v[begin] = v[pivot_pos]
    v[pivot_pos] = pivot

    return pivot_pos, already_partitioned
end

-- Partitions [begin, end) around pivot *begin using comparison function comp. Elements equal
-- to the pivot are put in the right-hand partition. Returns the position of the pivot after
-- partitioning and whether the passed sequence already was correctly partitioned. Assumes the
-- pivot is a median of at least 3 elements and that [begin, end) is at least
-- insertion_sort_threshold long.
local function partition_right(v, begin, end_, comp)
    -- Move pivot into local for speed.
    local pivot = v[begin]

    local first = begin
    local last = end_

    -- Find the first element greater than or equal than the pivot (the median of 3 guarantees
    -- this exists).
    repeat first = first + 1 until not comp(v[first], pivot)

    -- Find the first element strictly smaller than the pivot. We have to guard this search if
    -- there was no element before *first.
    if first - 1 == begin then
        while first < last do
            last = last - 1
            if comp(v[last], pivot) then break end
        end
    else
        repeat last = last - 1 until comp(v[last], pivot)
    end

    -- If the first pair of elements that should be swapped to partition are the same element,
    -- the passed in sequence already was correctly partitioned.
    local already_partitioned = first >= last

    -- Keep swapping pairs of elements that are on the wrong side of the pivot. Previously
    -- swapped pairs guard the searches, which is why the first iteration is special-cased
    -- above.
    local swaps = 0 -- (for the port's yield point: a comparator may be costly)
    while first < last do
        swaps = swaps + 1
        if swaps % 32 == 0 then H.tick() end -- (the port's yield point)
        v[first], v[last] = v[last], v[first]
        repeat first = first + 1 until not comp(v[first], pivot)
        repeat last = last - 1 until comp(v[last], pivot)
    end

    -- Put the pivot in the right place.
    local pivot_pos = first - 1
    v[begin] = v[pivot_pos]
    v[pivot_pos] = pivot

    return pivot_pos, already_partitioned
end

-- Similar function to the one above, except elements equal to the pivot are put to the left of
-- the pivot and it doesn't check or return if the passed sequence already was partitioned.
-- Since this is rarely used (the many equal case), and in that case pdqsort already has O(n)
-- performance, no block quicksort is applied here for simplicity.
local function partition_left(v, begin, end_, comp)
    local pivot = v[begin]
    local first = begin
    local last = end_

    repeat last = last - 1 until not comp(pivot, v[last])

    if last + 1 == end_ then
        while first < last do
            first = first + 1
            if comp(pivot, v[first]) then break end
        end
    else
        repeat first = first + 1 until comp(pivot, v[first])
    end

    local swaps = 0 -- (for the port's yield point: a comparator may be costly)
    while first < last do
        swaps = swaps + 1
        if swaps % 32 == 0 then H.tick() end -- (the port's yield point)
        v[first], v[last] = v[last], v[first]
        repeat last = last - 1 until not comp(pivot, v[last])
        repeat first = first + 1 until comp(pivot, v[first])
    end

    local pivot_pos = last
    v[begin] = v[pivot_pos]
    v[pivot_pos] = pivot

    return pivot_pos
end

-- std::make_heap and std::sort_heap of libstdc++ (bits/stl_heap.h)

-- std::__push_heap
local function push_heap(v, first, holeIndex, topIndex, value, comp)
    local parent = math_floor((holeIndex - 1) / 2)
    while holeIndex > topIndex and comp(v[first + parent], value) do
        v[first + holeIndex] = v[first + parent]
        holeIndex = parent
        parent = math_floor((holeIndex - 1) / 2)
    end
    v[first + holeIndex] = value
end

-- std::__adjust_heap
local function adjust_heap(v, first, holeIndex, len, value, comp)
    local topIndex = holeIndex
    local secondChild = holeIndex
    while secondChild < math_floor((len - 1) / 2) do
        secondChild = 2 * (secondChild + 1)
        if comp(v[first + secondChild], v[first + secondChild - 1]) then
            secondChild = secondChild - 1
        end
        v[first + holeIndex] = v[first + secondChild]
        holeIndex = secondChild
    end
    if len % 2 == 0 and secondChild == math_floor((len - 2) / 2) then
        secondChild = 2 * (secondChild + 1)
        v[first + holeIndex] = v[first + secondChild - 1]
        holeIndex = secondChild - 1
    end
    push_heap(v, first, holeIndex, topIndex, value, comp)
end

-- std::make_heap
local function make_heap(v, first, last, comp)
    local len = last - first
    if len < 2 then return end
    local parent = math_floor((len - 2) / 2)
    while true do
        local value = v[first + parent]
        adjust_heap(v, first, parent, len, value, comp)
        if parent == 0 then return end
        parent = parent - 1
    end
end

-- std::sort_heap (std::__pop_heap for each element)
local function sort_heap(v, first, last, comp)
    while last - first > 1 do
        last = last - 1
        if last % 256 == 0 then H.tick() end -- (the port's yield point)
        local value = v[last]
        v[last] = v[first]
        adjust_heap(v, first, 0, last - first, value, comp)
    end
end

local function pdqsort_loop(v, begin, end_, comp, bad_allowed, leftmost, branchless)
    if leftmost == nil then leftmost = true end
    -- Use a while loop for tail recursion elimination.
    while true do
        local size = end_ - begin

        -- Insertion sort is faster for small arrays.
        if size < insertion_sort_threshold then
            if leftmost then
                insertion_sort(v, begin, end_, comp)
            else
                unguarded_insertion_sort(v, begin, end_, comp)
            end
            return
        end
        H.tick() -- (the port's yield point: once per partition, a pass over `size` elements)

        -- Choose pivot as median of 3 or pseudomedian of 9.
        local s2 = math_floor(size / 2)
        if size > ninther_threshold then
            sort3(v, begin, begin + s2, end_ - 1, comp)
            sort3(v, begin + 1, begin + (s2 - 1), end_ - 2, comp)
            sort3(v, begin + 2, begin + (s2 + 1), end_ - 3, comp)
            sort3(v, begin + (s2 - 1), begin + s2, begin + (s2 + 1), comp)
            v[begin], v[begin + s2] = v[begin + s2], v[begin]
        else
            sort3(v, begin + s2, begin, end_ - 1, comp)
        end

        -- If *(begin - 1) is the end of the right partition of a previous partition operation
        -- there is no element in [begin, end) that is smaller than *(begin - 1). Then if our
        -- pivot compares equal to *(begin - 1) we change strategy, putting equal elements in
        -- the left partition, greater elements in the right partition. We do not have to
        -- recurse on the left partition, since it's sorted (all equal).
        if not leftmost and not comp(v[begin - 1], v[begin]) then
            begin = partition_left(v, begin, end_, comp) + 1
        else
            -- Partition and get results.
            local pivot_pos, already_partitioned
            if branchless then
                pivot_pos, already_partitioned = partition_right_branchless(v, begin, end_, comp)
            else
                pivot_pos, already_partitioned = partition_right(v, begin, end_, comp)
            end

            -- Check for a highly unbalanced partition.
            local l_size = pivot_pos - begin
            local r_size = end_ - (pivot_pos + 1)
            local highly_unbalanced = l_size < math_floor(size / 8) or r_size < math_floor(size / 8)

            local done = false
            -- If we got a highly unbalanced partition we shuffle elements to break many patterns.
            if highly_unbalanced then
                -- If we had too many bad partitions, switch to heapsort to guarantee O(n log n).
                bad_allowed = bad_allowed - 1
                if bad_allowed == 0 then
                    make_heap(v, begin, end_, comp)
                    sort_heap(v, begin, end_, comp)
                    return
                end

                if l_size >= insertion_sort_threshold then
                    local q = math_floor(l_size / 4)
                    v[begin], v[begin + q] = v[begin + q], v[begin]
                    v[pivot_pos - 1], v[pivot_pos - q] = v[pivot_pos - q], v[pivot_pos - 1]

                    if l_size > ninther_threshold then
                        v[begin + 1], v[begin + (q + 1)] = v[begin + (q + 1)], v[begin + 1]
                        v[begin + 2], v[begin + (q + 2)] = v[begin + (q + 2)], v[begin + 2]
                        v[pivot_pos - 2], v[pivot_pos - (q + 1)] = v[pivot_pos - (q + 1)], v[pivot_pos - 2]
                        v[pivot_pos - 3], v[pivot_pos - (q + 2)] = v[pivot_pos - (q + 2)], v[pivot_pos - 3]
                    end
                end

                if r_size >= insertion_sort_threshold then
                    local q = math_floor(r_size / 4)
                    v[pivot_pos + 1], v[pivot_pos + (1 + q)] = v[pivot_pos + (1 + q)], v[pivot_pos + 1]
                    v[end_ - 1], v[end_ - q] = v[end_ - q], v[end_ - 1]

                    if r_size > ninther_threshold then
                        v[pivot_pos + 2], v[pivot_pos + (2 + q)] = v[pivot_pos + (2 + q)], v[pivot_pos + 2]
                        v[pivot_pos + 3], v[pivot_pos + (3 + q)] = v[pivot_pos + (3 + q)], v[pivot_pos + 3]
                        v[end_ - 2], v[end_ - (1 + q)] = v[end_ - (1 + q)], v[end_ - 2]
                        v[end_ - 3], v[end_ - (2 + q)] = v[end_ - (2 + q)], v[end_ - 3]
                    end
                end
            else
                -- If we were decently balanced and we tried to sort an already partitioned
                -- sequence try to use insertion sort.
                if already_partitioned and partial_insertion_sort(v, begin, pivot_pos, comp)
                    and partial_insertion_sort(v, pivot_pos + 1, end_, comp) then
                    done = true
                end
            end
            if done then return end

            -- Sort the left partition first using recursion and do tail recursion elimination for
            -- the right-hand partition.
            pdqsort_loop(v, begin, pivot_pos, comp, bad_allowed, leftmost, branchless)
            begin = pivot_pos + 1
            leftmost = false
        end
    end
end

-- template<class Iter, class Compare> void pdqsort(Iter begin, Iter end, Compare comp)
-- template<class Iter> void pdqsort(Iter begin, Iter end)
function H.pdqsort(v, first, last, comp)
    if first == last then return end
    -- is_default_compare<Compare> && is_arithmetic<value_type>
    local default_compare = comp == nil or comp == less or comp == greater
    if comp == nil then comp = less end
    local branchless = default_compare and type(v[first]) == "number"
    pdqsort_loop(v, first, last, comp, log2(last - first), true, branchless)
end

-- template<class Iter, class Compare> void pdqsort_branchless(Iter begin, Iter end, Compare comp)
-- template<class Iter> void pdqsort_branchless(Iter begin, Iter end)
function H.pdqsort_branchless(v, first, last, comp)
    if first == last then return end
    if comp == nil then comp = less end
    pdqsort_loop(v, first, last, comp, log2(last - first), true, true)
end

--------------------------------------------------------------------------
-- The sorts of GNU libstdc++ (bits/stl_algo.h, bits/stl_heap.h), for where
-- HiGHS calls the standard library instead of pdqsort. Their order of ties
-- is that of libstdc++ (HiGHS on Linux); comp as above, `<` when left out.
--
--   std::sort(v.begin() + first, v.begin() + last, comp)        H.std_sort(v, first, last, comp)
--   std::partial_sort(v.begin() + first, v.begin() + middle,
--                     v.begin() + last, comp)                   H.std_partial_sort(v, first, middle, last, comp)
--   std::make_heap / std::sort_heap(v.begin() + first, ...)     H.std_make_heap(v, first, last, comp), H.std_sort_heap
--------------------------------------------------------------------------
local kStdSortThreshold = 16 -- _S_threshold

-- std::__move_median_to_first
local function move_median_to_first(v, result, a, b, c, comp)
    local pick
    if comp(v[a], v[b]) then
        if comp(v[b], v[c]) then
            pick = b
        elseif comp(v[a], v[c]) then
            pick = c
        else
            pick = a
        end
    elseif comp(v[a], v[c]) then
        pick = a
    elseif comp(v[b], v[c]) then
        pick = c
    else
        pick = b
    end
    v[result], v[pick] = v[pick], v[result]
end

-- std::__unguarded_partition, the pivot at position pivot
local function unguarded_partition(v, first, last, pivot, comp)
    while true do
        while comp(v[first], v[pivot]) do first = first + 1 end
        last = last - 1
        while comp(v[pivot], v[last]) do last = last - 1 end
        if not (first < last) then return first end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

-- std::__introsort_loop
local function introsort_loop(v, first, last, depth_limit, comp)
    while last - first > kStdSortThreshold do
        H.tick() -- (the port's yield point: once per partition)
        if depth_limit == 0 then
            -- std::__partial_sort(first, last, last): make_heap, then sort_heap
            make_heap(v, first, last, comp)
            sort_heap(v, first, last, comp)
            return
        end
        depth_limit = depth_limit - 1
        local mid = first + math_floor((last - first) / 2)
        move_median_to_first(v, first, first + 1, mid, last - 1, comp)
        local cut = unguarded_partition(v, first + 1, last, first, comp)
        introsort_loop(v, cut, last, depth_limit, comp)
        last = cut
    end
end

-- std::__unguarded_linear_insert
local function std_unguarded_linear_insert(v, last, comp)
    local val = v[last]
    local next = last - 1
    while comp(val, v[next]) do
        v[last] = v[next]
        last = next
        next = next - 1
    end
    v[last] = val
end

-- std::__insertion_sort
local function std_insertion_sort(v, first, last, comp)
    if first == last then return end
    for i = first + 1, last - 1 do
        if comp(v[i], v[first]) then
            local val = v[i]
            for k = i, first + 1, -1 do v[k] = v[k - 1] end
            v[first] = val
        else
            std_unguarded_linear_insert(v, i, comp)
        end
    end
end

function H.std_sort(v, first, last, comp)
    if first == last then return end
    if comp == nil then comp = less end
    introsort_loop(v, first, last, log2(last - first) * 2, comp)
    -- std::__final_insertion_sort
    if last - first > kStdSortThreshold then
        std_insertion_sort(v, first, first + kStdSortThreshold, comp)
        for i = first + kStdSortThreshold, last - 1 do std_unguarded_linear_insert(v, i, comp) end
    else
        std_insertion_sort(v, first, last, comp)
    end
end

function H.std_partial_sort(v, first, middle, last, comp)
    if comp == nil then comp = less end
    -- std::__heap_select
    make_heap(v, first, middle, comp)
    for i = middle, last - 1 do
        if comp(v[i], v[first]) then
            -- std::__pop_heap(first, middle, i)
            local value = v[i]
            v[i] = v[first]
            adjust_heap(v, first, 0, middle - first, value, comp)
        end
    end
    sort_heap(v, first, middle, comp)
end

function H.std_make_heap(v, first, last, comp) make_heap(v, first, last, comp or less) end
function H.std_sort_heap(v, first, last, comp) sort_heap(v, first, last, comp or less) end
