-- Ported from check/TestSort.cpp, HiGHS 1.16.0.
local H = dofile("tests/load.lua")("lp_data/HConst", "util/HighsHash", "util/HighsRandom", "util/HighsSort")

local HighsRandom = H.HighsRandom
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf

-- No commas in test case name.
local function getRandomValues(num_values, values, indices)
    -- Set up a vector of random number and their corresponding indices
    local random = HighsRandom.new()
    for ix = 0, num_values - 1 do
        values[1 + ix] = random:fraction()
        indices[1 + ix] = ix
    end
end

local function doFullSort(num_values, values, indices)
    -- Sort the vector of random number and their corresponding indices
    H.maxheapsort(values, indices, num_values)
end

-- num_values_sorted is an in-out argument in the original: it is returned here
local function doAddSort(max_num_values_sorted, best_double_values, best_indices, num_values, values, indices)
    local num_values_sorted = 0
    for ix = 1, num_values do
        num_values_sorted = H.addToDecreasingHeap(num_values_sorted, max_num_values_sorted, best_double_values,
            best_indices, values[ix], indices[ix])
    end
    H.sortDecreasingHeap(num_values_sorted, best_double_values, best_indices)
    return num_values_sorted
end

local function checkIncreasingSort(num_sorted, values, indices, original_values)
    -- Check that the random numbers are ascending and that the indices
    -- point from the original values to their new positions
    local error0 = false
    local error1 = false
    local previous = -kHighsInf
    for ix = 0, num_sorted - 1 do
        if values[1 + ix] < previous then error0 = true end
        previous = values[1 + ix]
        if values[1 + ix] ~= original_values[1 + indices[1 + ix]] then error1 = true end
    end

    REQUIRE(error0 == false)
    REQUIRE(error1 == false)
end

local function checkDecreasingSort(num_sorted, values, indices, original_values)
    -- Check that the random numbers are ascending and that the indices
    -- point from the original values to their new positions
    local error0 = false
    local error1 = false
    local previous = kHighsInf
    for ix = 0, num_sorted - 1 do
        if values[1 + ix] > previous then error0 = true end
        previous = values[1 + ix]
        if values[1 + ix] ~= original_values[1 + indices[1 + ix]] then error1 = true end
    end

    REQUIRE(error0 == false)
    REQUIRE(error1 == false)
end

TEST_CASE("HiGHS_sort", "[highs_test_sort]", function()
    local num_values = 10
    local indices = H.vec()
    local int_values = H.vec()
    local double_values = H.vec()
    local original_double_values = H.vec()
    H.vecResize(indices, 1 + num_values)
    H.vecResize(int_values, num_values)
    H.vecResize(double_values, 1 + num_values)
    H.vecResize(original_double_values, 1 + num_values)

    getRandomValues(num_values, double_values, indices)
    original_double_values = H.vecCopy(double_values)
    doFullSort(num_values, double_values, indices)
    checkIncreasingSort(num_values, double_values, indices, original_double_values)

    -- Use the indices of the previous sort as a vector of integers to sort
    for ix = 0, num_values - 1 do
        double_values[ix] = double_values[ix + 1]
        int_values[ix] = indices[1 + ix]
    end
    H.vecResize(double_values, num_values)
    H.vecResize(int_values, num_values)
    -- std::make_heap and std::sort_heap in the original: sorted with table.sort here
    do
        local list = {}
        for ix = 0, num_values - 1 do list[ix + 1] = int_values[ix] end
        table.sort(list)
        for ix = 0, num_values - 1 do int_values[ix] = list[ix + 1] end
    end

    local ok
    -- Check that the values in the vector of doubles are ascending - can do
    -- strict test
    ok = H.increasingSetOk(double_values, 0, 1, true)
    REQUIRE(ok == true)

    -- Check that the values in the vector of integers are ascending - maybe can't
    -- do strict test
    ok = H.increasingSetOk(int_values, 0, num_values, false)
    REQUIRE(ok == true)

    num_values = 14
    local set = H.vec()
    local lb = H.vec()
    local ub = H.vec()
    H.vecResize(set, num_values)
    H.vecResize(lb, num_values)
    H.vecResize(ub, num_values)

    set[0] = 6
    lb[0] = 60
    ub[0] = 60
    set[1] = 7
    lb[1] = 6
    ub[1] = 6
    set[2] = 8
    lb[2] = 60
    ub[2] = 60
    set[3] = 13
    lb[3] = 600
    ub[3] = 1200
    set[4] = 4
    lb[4] = 70
    ub[4] = 70
    set[5] = 5
    lb[5] = 16
    ub[5] = 16
    set[6] = 2
    lb[6] = 70
    ub[6] = 70
    set[7] = 3
    lb[7] = 7
    ub[7] = 7
    set[8] = 11
    lb[8] = 200
    ub[8] = 1400
    set[9] = 0
    lb[9] = 75
    ub[9] = 75
    set[10] = 1
    lb[10] = 12
    ub[10] = 12
    set[11] = 14
    lb[11] = 0
    ub[11] = 1400
    set[12] = 9
    lb[12] = 6
    ub[12] = 6
    set[13] = 15
    lb[13] = 600
    ub[13] = 1200

    local sorted_set = H.vecCopy(set)
    local sorted_lb = H.vec()
    local sorted_ub = H.vec()
    H.vecResize(sorted_lb, num_values)
    H.vecResize(sorted_ub, num_values)

    H.sortSetData(num_values, sorted_set, lb, ub, nil, sorted_lb, sorted_ub, nil)

    local prev_ix = -kHighsIInf
    for k0 = 0, num_values - 1 do
        local ix = sorted_set[k0]
        REQUIRE(ix >= prev_ix)
        local k1 = -kHighsIInf
        for k_1 = 0, num_values - 1 do
            if set[k_1] == ix then
                k1 = k_1
                break
            end
        end
        REQUIRE(k1 > -kHighsIInf)
        REQUIRE(sorted_lb[k0] == lb[k1])
        REQUIRE(sorted_ub[k0] == ub[k1])
    end

    num_values = 10
    local max_num_values_sorted = 5
    local best_indices = H.vec()
    local best_double_values = H.vec()
    H.vecAssign(indices, 1 + num_values, 0)
    H.vecAssign(double_values, 1 + num_values, 0)
    H.vecAssign(best_indices, 1 + max_num_values_sorted, 0)
    H.vecAssign(best_double_values, 1 + max_num_values_sorted, 0)
    local num_values_sorted
    getRandomValues(num_values, double_values, indices)
    num_values_sorted = doAddSort(max_num_values_sorted, best_double_values, best_indices, num_values, double_values,
        indices)
    checkDecreasingSort(num_values_sorted, best_double_values, best_indices, double_values)
end)
