-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsSort.cpp and HighsSort.h, HiGHS 1.16.0. MIT licence.
--
-- Sorting routines for HiGHS: free functions, fields of H. The heaps are
-- one-based inside their arrays as in the C++ (entry 0 is not part of the heap).
--
-- Overloads. The C++ overloads on the element type (HighsInt or double) do the
-- same thing in Lua and are one function. Those with and without the index
-- array are told apart by the arguments:
--   maxheapsort(heap_v, n)                  maxheapsort(heap_v, heap_i, n)
--   buildMaxheap(heap_v, n)                 buildMaxheap(heap_v, heap_i, n)
--   maxHeapsort(heap_v, n)                  maxHeapsort(heap_v, heap_i, n)
--   maxHeapify(heap_v, i, n)                maxHeapify(heap_v, heap_i, i, n)
-- increasingSetOk is one function for both element types. sortSetData with
-- HighsVarType data is sortSetData(num_entries, set, data0, nil, nil, sorted_data0, nil, nil).
--
-- addToDecreasingHeap(n, mx_n, heap_v, heap_ix, v, ix) has n as an in-out
-- argument in C++: here n is passed in and the new n is returned.
local H = LibILP.highs

local math_floor = math.floor

function H.addToDecreasingHeap(n, mx_n, heap_v, heap_ix, v, ix)
    local cd_p, pa_p
    if n < mx_n then
        -- The heap is not full so put the new value at the bottom of the
        -- heap and let it rise up to its correct level.
        n = n + 1
        cd_p = n
        pa_p = math_floor(cd_p / 2)
        while true do
            if pa_p > 0 and v < heap_v[pa_p] then
                heap_v[cd_p] = heap_v[pa_p]
                heap_ix[cd_p] = heap_ix[pa_p]
                cd_p = pa_p
                pa_p = math_floor(pa_p / 2)
            else
                break
            end
        end
        heap_v[cd_p] = v
        heap_ix[cd_p] = ix
    elseif v > heap_v[1] then
        -- The heap is full so replace the least value with the new value
        -- and let it sink down to its correct level.
        pa_p = 1
        cd_p = pa_p + pa_p
        while true do
            if cd_p <= n then
                if cd_p < n then
                    if heap_v[cd_p] > heap_v[cd_p + 1] then cd_p = cd_p + 1 end
                end
                if v > heap_v[cd_p] then
                    heap_v[pa_p] = heap_v[cd_p]
                    heap_ix[pa_p] = heap_ix[cd_p]
                    pa_p = cd_p
                    cd_p = cd_p + cd_p
                else
                    break
                end
            else
                break
            end
        end
        heap_v[pa_p] = v
        heap_ix[pa_p] = ix
    end
    -- Set heap_ix[0]=1 to indicate that the values form a heap.
    heap_ix[0] = 1
    return n
end

function H.sortDecreasingHeap(n, heap_v, heap_ix)
    local fo_p, srt_p
    local cd_p, pa_p
    local ix
    local v
    if n <= 1 then return end
    if heap_ix[0] ~= 1 then
        -- The data are assumed to be completely unordered. A heap will be formed
        -- and sorted.
        fo_p = math_floor(n / 2) + 1
        srt_p = n
    else
        -- The data are assumed to form a heap which is to be sorted.
        fo_p = 1
        srt_p = n
    end
    while true do
        if fo_p > 1 then
            fo_p = fo_p - 1
            v = heap_v[fo_p]
            ix = heap_ix[fo_p]
        else
            v = heap_v[srt_p]
            ix = heap_ix[srt_p]
            heap_v[srt_p] = heap_v[1]
            heap_ix[srt_p] = heap_ix[1]
            srt_p = srt_p - 1
            if srt_p == 1 then
                heap_v[1] = v
                heap_ix[1] = ix
                return
            end
        end
        pa_p = fo_p
        cd_p = fo_p + fo_p
        while true do
            if cd_p <= srt_p then
                if cd_p < srt_p then
                    if heap_v[cd_p] > heap_v[cd_p + 1] then cd_p = cd_p + 1 end
                end
                if v > heap_v[cd_p] then
                    heap_v[pa_p] = heap_v[cd_p]
                    heap_ix[pa_p] = heap_ix[cd_p]
                    pa_p = cd_p
                    cd_p = cd_p + cd_p
                else
                    break
                end
            else
                break
            end
        end
        heap_v[pa_p] = v
        heap_ix[pa_p] = ix
    end
end

local function maxHeapify(heap_v, heap_i, i, n)
    if n == nil then
        -- void maxHeapify(HighsInt* heap_v, HighsInt i, HighsInt n)
        i, n = heap_i, i
        local temp_v
        local j
        temp_v = heap_v[i]
        j = 2 * i
        while j <= n do
            if j < n and heap_v[j + 1] > heap_v[j] then j = j + 1 end
            if temp_v > heap_v[j] then
                break
            elseif temp_v <= heap_v[j] then
                heap_v[math_floor(j / 2)] = heap_v[j]
                j = 2 * j
            end
        end
        heap_v[math_floor(j / 2)] = temp_v
        return
    end
    local temp_v
    local j, temp_i
    temp_v = heap_v[i]
    temp_i = heap_i[i]
    j = 2 * i
    while j <= n do
        if j < n and heap_v[j + 1] > heap_v[j] then j = j + 1 end
        if temp_v > heap_v[j] then
            break
        elseif temp_v <= heap_v[j] then
            heap_v[math_floor(j / 2)] = heap_v[j]
            heap_i[math_floor(j / 2)] = heap_i[j]
            j = 2 * j
        end
    end
    heap_v[math_floor(j / 2)] = temp_v
    heap_i[math_floor(j / 2)] = temp_i
end
H.maxHeapify = maxHeapify

local function buildMaxheap(heap_v, heap_i, n)
    if n == nil then
        -- void buildMaxheap(HighsInt* heap_v, HighsInt n)
        n = heap_i
        for i = math_floor(n / 2), 1, -1 do
            maxHeapify(heap_v, i, n)
        end
        return
    end
    for i = math_floor(n / 2), 1, -1 do
        maxHeapify(heap_v, heap_i, i, n)
    end
end
H.buildMaxheap = buildMaxheap

local function maxHeapsort(heap_v, heap_i, n)
    if n == nil then
        -- void maxHeapsort(HighsInt* heap_v, HighsInt n)
        n = heap_i
        local temp_v
        for i = n, 2, -1 do
            temp_v = heap_v[i]
            heap_v[i] = heap_v[1]
            heap_v[1] = temp_v
            maxHeapify(heap_v, 1, i - 1)
        end
        return
    end
    local temp_v
    local temp_i
    for i = n, 2, -1 do
        temp_v = heap_v[i]
        heap_v[i] = heap_v[1]
        heap_v[1] = temp_v
        temp_i = heap_i[i]
        heap_i[i] = heap_i[1]
        heap_i[1] = temp_i
        maxHeapify(heap_v, heap_i, 1, i - 1)
    end
end
H.maxHeapsort = maxHeapsort

function H.maxheapsort(heap_v, heap_i, n)
    if n == nil then
        -- void maxheapsort(HighsInt* heap_v, HighsInt n)
        n = heap_i
        buildMaxheap(heap_v, n)
        maxHeapsort(heap_v, n)
        return
    end
    buildMaxheap(heap_v, heap_i, n)
    maxHeapsort(heap_v, heap_i, n)
end

-- bool increasingSetOk(const vector<HighsInt>& set, const HighsInt set_entry_lower,
--                      const HighsInt set_entry_upper, bool strict)
-- bool increasingSetOk(const vector<double>& set, const double set_entry_lower,
--                      const double set_entry_upper, bool strict)
-- Lua cannot tell the two apart by the type of their arguments. The integer
-- one is increasingSetOk, the one for doubles (whose strict test starts just
-- below the lower bound) is increasingSetOkDouble; increasingSetOk takes the
-- double form itself when a value or a bound is not a whole number.
local function isWhole(x) return x == math_floor(x) end

function H.increasingSetOkDouble(set, set_entry_lower, set_entry_upper, strict)
    local kHighsTiny, kHighsInf = H.kHighsTiny, H.kHighsInf
    local set_num_entries = set.n
    local check_bounds = set_entry_lower <= set_entry_upper
    local previous_entry
    if check_bounds then
        if strict then
            if set_entry_lower < 0 then
                previous_entry = (1 + kHighsTiny) * set_entry_lower
            elseif set_entry_lower > 0 then
                previous_entry = (1 - kHighsTiny) * set_entry_lower
            else
                previous_entry = -kHighsTiny
            end
        else
            previous_entry = set_entry_lower
        end
    else
        previous_entry = -kHighsInf
    end
    for k = 0, set_num_entries - 1 do
        local entry = set[k]
        if strict then
            if entry <= previous_entry then return false end
        else
            if entry < previous_entry then return false end
        end
        if check_bounds and entry > set_entry_upper then return false end
        previous_entry = entry
    end
    return true
end

function H.increasingSetOk(set, set_entry_lower, set_entry_upper, strict)
    local set_num_entries = set.n
    if not (isWhole(set_entry_lower) and isWhole(set_entry_upper)) then
        return H.increasingSetOkDouble(set, set_entry_lower, set_entry_upper, strict)
    end
    for k = 0, set_num_entries - 1 do
        if not isWhole(set[k]) then return H.increasingSetOkDouble(set, set_entry_lower, set_entry_upper, strict) end
    end
    local check_bounds = set_entry_lower <= set_entry_upper
    local previous_entry
    if check_bounds then
        if strict then
            previous_entry = set_entry_lower - 1
        else
            previous_entry = set_entry_lower
        end
    else
        previous_entry = -H.kHighsIInf
    end
    for k = 0, set_num_entries - 1 do
        local entry = set[k]
        if strict then
            if entry <= previous_entry then return false end
        else
            if entry < previous_entry then return false end
        end
        if check_bounds and entry > set_entry_upper then return false end
        previous_entry = entry
    end
    return true
end

-- void sortSetData(const HighsInt num_entries, vector<HighsInt>& set, const double* data0, const double* data1,
--                  const double* data2, double* sorted_data0, double* sorted_data1, double* sorted_data2)
-- void sortSetData(const HighsInt num_entries, vector<HighsInt>& set, const HighsVarType* data0,
--                  HighsVarType* sorted_data0)
function H.sortSetData(num_entries, set, data0, data1, data2, sorted_data0, sorted_data1, sorted_data2)
    if num_entries <= 0 then return end
    if sorted_data0 == nil and sorted_data1 == nil and sorted_data2 == nil and data1 ~= nil and data2 == nil then
        -- the overload for HighsVarType: (num_entries, set, data0, sorted_data0)
        data1, sorted_data0 = nil, data1
    end
    local sort_set = {}
    local perm = {}

    for ix = 0, num_entries - 1 do
        sort_set[1 + ix] = set[ix]
        perm[1 + ix] = ix
    end
    H.maxheapsort(sort_set, perm, num_entries)
    for ix = 0, num_entries - 1 do
        set[ix] = sort_set[1 + ix]
        if data0 ~= nil then sorted_data0[ix] = data0[perm[1 + ix]] end
        if data1 ~= nil then sorted_data1[ix] = data1[perm[1 + ix]] end
        if data2 ~= nil then sorted_data2[ix] = data2[perm[1 + ix]] end
    end
end
