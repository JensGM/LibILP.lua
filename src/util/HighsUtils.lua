-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsUtils.cpp and HighsUtils.h, HiGHS 1.16.0. MIT licence.
--
-- Class-independent utilities for HiGHS: free functions and structs, fields of H.
--
-- Calling conventions of this file:
--   create(index_collection, from_col, to_col, dimension)       the three overloads are told apart by their
--   create(index_collection, num_set_entries, set, dimension)   arguments (set and mask are zero-based tables)
--   create(index_collection, mask, dimension)
--   from_k, to_k = limits(index_collection)
--   out_from_ix, out_to_ix, in_from_ix, in_to_ix, current_set_entry =
--       updateOutInIndex(index_collection, out_from_ix, out_to_ix, in_from_ix, in_to_ix, current_set_entry)
--   ok, predicted_value1 = predictFromScatterData(scatter_data, value0, log_regression)
--   fraction, intval = fractionality(input)                     input a number or a HighsCDouble
--   infeasibility, residual = infeasibility(lower, value, upper, tolerance)
--
-- The functions that only write a report (analyseVectorValues,
-- analyseMatrixSparsity, logValueDistribution, printScatterData,
-- printScatterDataRegressionComparison) do nothing, as the port has no output.
local H = LibILP.highs

local vec, vecNew, vecResize, vecAssign = H.vec, H.vecNew, H.vecResize, H.vecAssign
local math_abs, math_floor, math_max, math_min, math_log, math_exp = math.abs, math.floor, math.max, math.min,
    math.log, math.exp
local stdmax, stdmin = H.stdmax, H.stdmin

H.kIndexCollectionCreateOk = 0
H.kIndexCollectionCreateIllegalInterval = 1
H.kIndexCollectionCreateIllegalSetSize = 1
H.kIndexCollectionCreateIllegalSetDimension = 2
H.kIndexCollectionCreateIllegalSetOrder = 3
H.kIndexCollectionCreateIllegalMaskSize = 1

local function struct(name, init)
    local class = {}
    class.__index = class
    H[name] = class
    function class.new()
        local self = setmetatable({}, class)
        init(self)
        return self
    end
    return class
end

struct("HighsIndexCollection", function(self)
    self.dimension_ = -1
    self.is_interval_ = false
    self.from_ = -1
    self.to_ = -2
    self.is_set_ = false
    self.set_num_entries_ = -1
    self.set_ = vec()
    self.is_mask_ = false
    self.mask_ = vec()
end)

struct("HighsValueDistribution", function(self)
    self.distribution_name_ = ""
    self.value_name_ = ""
    self.num_count_ = 0
    self.num_zero_ = 0
    self.num_one_ = 0
    self.min_value_ = 0
    self.max_value_ = 0
    self.limit_ = vec()
    self.count_ = vec()
    self.sum_count_ = 0
end)

struct("HighsScatterData", function(self)
    self.max_num_point_ = 0
    self.num_point_ = 0
    self.last_point_ = 0
    self.value0_ = vec()
    self.value1_ = vec()
    self.have_regression_coeff_ = false
    self.linear_coeff0_ = 0
    self.linear_coeff1_ = 0
    self.linear_regression_error_ = 0
    self.log_coeff0_ = 0
    self.log_coeff1_ = 0
    self.log_regression_error_ = 0
    self.num_error_comparison_ = 0
    self.num_awful_linear_ = 0
    self.num_awful_log_ = 0
    self.num_bad_linear_ = 0
    self.num_bad_log_ = 0
    self.num_fair_linear_ = 0
    self.num_fair_log_ = 0
    self.num_better_linear_ = 0
    self.num_better_log_ = 0
end)

H.awful_regression_error = 2.0
H.bad_regression_error = 0.2
H.fair_regression_error = 0.02

function H.create(index_collection, a, b, dimension)
    if dimension == nil then
        -- HighsInt create(HighsIndexCollection& index_collection, const HighsInt* mask, const HighsInt dimension)
        local mask
        mask, dimension = a, b
        -- Create an index collection for the given mask
        if dimension < 0 then return H.kIndexCollectionCreateIllegalMaskSize end
        index_collection.dimension_ = dimension
        index_collection.is_mask_ = true
        local mask_ = { n = dimension }
        for ix = 0, dimension - 1 do mask_[ix] = mask[ix] end
        index_collection.mask_ = mask_
        return H.kIndexCollectionCreateOk
    elseif type(b) ~= "number" then
        -- HighsInt create(HighsIndexCollection& index_collection, const HighsInt num_set_entries,
        --                 const HighsInt* set, const HighsInt dimension)
        -- (set may be nil, a null pointer in C++, when there are no entries)
        local num_set_entries, set = a, b or {}
        -- Create an index collection for the given set - so long as it is strictly
        -- ordered
        if num_set_entries < 0 then return H.kIndexCollectionCreateIllegalSetSize end
        if dimension < 0 then return H.kIndexCollectionCreateIllegalSetDimension end
        index_collection.dimension_ = dimension
        index_collection.is_set_ = true
        local set_ = { n = num_set_entries }
        for ix = 0, num_set_entries - 1 do set_[ix] = set[ix] end
        index_collection.set_ = set_
        index_collection.set_num_entries_ = num_set_entries
        if not H.increasingSetOk(index_collection.set_, 1, 0, true) then
            return H.kIndexCollectionCreateIllegalSetOrder
        end
        for ix = 0, num_set_entries - 1 do
            if set[ix] < 0 or set[ix] >= dimension then return -(ix + 1) end
        end
        return H.kIndexCollectionCreateOk
    else
        -- HighsInt create(HighsIndexCollection& index_collection, const HighsInt from_col, const HighsInt to_col,
        --                 const HighsInt dimension)
        local from_col, to_col = a, b
        if from_col < 0 then return H.kIndexCollectionCreateIllegalInterval end
        if to_col >= dimension then return H.kIndexCollectionCreateIllegalInterval end
        index_collection.dimension_ = dimension
        index_collection.is_interval_ = true
        index_collection.from_ = from_col
        index_collection.to_ = to_col
        return H.kIndexCollectionCreateOk
    end
end

function H.highsSparseTranspose(numRow, numCol, Astart, Aindex, Avalue, ARstart, ARindex, ARvalue)
    -- Make a AR copy
    local iwork = vecNew(numRow, 0)
    vecResize(ARstart, numRow + 1, 0)
    local AcountX = Astart[numCol]
    vecResize(ARindex, AcountX)
    vecResize(ARvalue, AcountX)
    for k = 0, AcountX - 1 do
        iwork[Aindex[k]] = iwork[Aindex[k]] + 1
    end
    for i = 1, numRow do ARstart[i] = ARstart[i - 1] + iwork[i - 1] end
    for i = 0, numRow - 1 do iwork[i] = ARstart[i] end
    for iCol = 0, numCol - 1 do
        if iCol % 128 == 127 then H.tick() end -- (the port's yield point)
        for k = Astart[iCol], Astart[iCol + 1] - 1 do
            local iRow = Aindex[k]
            local iPut = iwork[iRow]
            iwork[iRow] = iPut + 1
            ARindex[iPut] = iCol
            ARvalue[iPut] = Avalue[k]
        end
    end
end

function H.ok(index_collection)
    -- Check parameter for each technique of defining an index collection
    if index_collection.is_interval_ then
        -- Changing by interval: check the parameters and that check set and mask
        -- are false
        if index_collection.is_set_ then return false end
        if index_collection.is_mask_ then return false end
        if index_collection.from_ < 0 then return false end
        if index_collection.to_ > index_collection.dimension_ - 1 then return false end
    elseif index_collection.is_set_ then
        -- Changing by set: check the parameters and check that interval and mask
        -- are false
        if index_collection.is_interval_ then return false end
        if index_collection.is_mask_ then return false end
        if index_collection.set_.n == 0 then return false end
        -- Check that the values in the vector of integers are ascending
        local set = index_collection.set_
        local num_entries = index_collection.set_num_entries_
        local entry_upper = index_collection.dimension_ - 1
        local prev_set_entry = -1
        for k = 0, num_entries - 1 do
            if set[k] < 0 or set[k] > entry_upper then return false end
            if set[k] <= prev_set_entry then return false end
            prev_set_entry = set[k]
        end
    elseif index_collection.is_mask_ then
        -- Changing by mask: check the parameters and check that set and interval
        -- are false
        if index_collection.mask_.n == 0 then return false end
        if index_collection.is_interval_ then return false end
        if index_collection.is_set_ then return false end
    else
        -- No method defined
        return false
    end
    return true
end

function H.limits(index_collection)
    local from_k, to_k
    if index_collection.is_interval_ then
        from_k = index_collection.from_
        to_k = index_collection.to_
    elseif index_collection.is_set_ then
        from_k = 0
        to_k = index_collection.set_num_entries_ - 1
    elseif index_collection.is_mask_ then
        from_k = 0
        to_k = index_collection.dimension_ - 1
    else
        error("limits: undefined index collection")
    end
    return from_k, to_k
end

function H.updateOutInIndex(index_collection, out_from_ix, out_to_ix, in_from_ix, in_to_ix, current_set_entry)
    if index_collection.is_interval_ then
        out_from_ix = index_collection.from_
        out_to_ix = index_collection.to_
        in_from_ix = index_collection.to_ + 1
        in_to_ix = index_collection.dimension_ - 1
    elseif index_collection.is_set_ then
        local set_ = index_collection.set_
        out_from_ix = set_[current_set_entry]
        out_to_ix = out_from_ix
        current_set_entry = current_set_entry + 1
        local current_set_entry0 = current_set_entry
        for set_entry = current_set_entry0, index_collection.set_num_entries_ - 1 do
            local ix = set_[set_entry]
            if ix > out_to_ix + 1 then break end
            out_to_ix = set_[current_set_entry]
            current_set_entry = current_set_entry + 1
        end
        in_from_ix = out_to_ix + 1
        if current_set_entry < index_collection.set_num_entries_ then
            in_to_ix = set_[current_set_entry] - 1
        else
            -- Account for getting to the end of the set
            in_to_ix = index_collection.dimension_ - 1
        end
    else
        local mask_ = index_collection.mask_
        -- a mask entry is an integer in C++ (non-zero is true); booleans are accepted too
        out_from_ix = in_to_ix + 1
        out_to_ix = index_collection.dimension_ - 1
        for ix = in_to_ix + 1, index_collection.dimension_ - 1 do
            local m = mask_[ix]
            if not (m and m ~= 0) then
                out_to_ix = ix - 1
                break
            end
        end
        in_from_ix = out_to_ix + 1
        in_to_ix = index_collection.dimension_ - 1
        for ix = out_to_ix + 1, index_collection.dimension_ - 1 do
            local m = mask_[ix]
            if m and m ~= 0 then
                in_to_ix = ix - 1
                break
            end
        end
    end
    return out_from_ix, out_to_ix, in_from_ix, in_to_ix, current_set_entry
end

function H.dataSize(index_collection)
    if index_collection.is_set_ then
        return index_collection.set_num_entries_
    else
        if index_collection.is_interval_ then
            return index_collection.to_ - index_collection.from_ + 1
        else
            return index_collection.dimension_
        end
    end
end

-- These return true if the data are null (sic)
function H.highsVarTypeUserDataNotNull(log_options, user_data, name)
    local null_data = false
    if user_data == nil then null_data = true end
    return null_data
end

function H.intUserDataNotNull(log_options, user_data, name)
    local null_data = false
    if user_data == nil then null_data = true end
    return null_data
end

function H.doubleUserDataNotNull(log_options, user_data, name)
    local null_data = false
    if user_data == nil then null_data = true end
    return null_data
end

function H.getNorm2(values)
    local sum = 0
    local values_size = values.n
    for i = 0, values_size - 1 do sum = sum + values[i] * values[i] end
    return sum
end

-- Logical check of double being +Infinity
function H.highs_isInfinity(val)
    -- (a NaN is not: C++'s `>=` is false; tested first, as the game's Lua
    -- compares a NaN as true)
    if H.isnan(val) then return false end
    if val >= H.kHighsInf then return true end
    return false
end

-- Returns the relative difference of two doubles
function H.highsRelativeDifference(v0, v1) return math_abs(v0 - v1) / stdmax(v0, stdmax(v1, 1.0)) end

-- Analyse the values of a vector: a report only
function H.analyseVectorValues(log_options, message, vecDim, values, analyseValueList, model_name) end

-- a report only
function H.analyseMatrixSparsity(log_options, message, numCol, numRow, Astart, Aindex) end

function H.initialiseValueDistribution(distribution_name, value_name, min_value_limit, max_value_limit,
                                       base_value_limit, value_distribution)
    value_distribution.distribution_name_ = distribution_name
    value_distribution.value_name_ = value_name
    if min_value_limit <= 0 then return false end
    if max_value_limit < min_value_limit then return false end
    local num_count
    if min_value_limit == max_value_limit then
        -- For counting values below and above a value
        num_count = 1
    else
        if base_value_limit <= 0 then return false end
        local log_ratio = math_log(max_value_limit / min_value_limit)
        local log_base_value_limit = math_log(base_value_limit)
        -- the assignment to a HighsInt truncates
        -- (towards zero: the quotient is negative when base_value_limit < 1)
        num_count = log_ratio / log_base_value_limit + 1
        if num_count >= 0 then num_count = math_floor(num_count) else num_count = -math_floor(-num_count) end
    end
    vecAssign(value_distribution.count_, num_count + 1, 0)
    vecAssign(value_distribution.limit_, num_count, 0)
    value_distribution.limit_[0] = min_value_limit
    for i = 1, num_count - 1 do
        value_distribution.limit_[i] = base_value_limit * value_distribution.limit_[i - 1]
    end
    value_distribution.num_count_ = num_count
    value_distribution.num_zero_ = 0
    value_distribution.num_one_ = 0
    value_distribution.min_value_ = H.kHighsInf
    value_distribution.max_value_ = 0
    value_distribution.sum_count_ = 0
    return true
end

function H.updateValueDistribution(value, value_distribution)
    if value_distribution.num_count_ < 0 then return false end
    value_distribution.sum_count_ = value_distribution.sum_count_ + 1
    local abs_value = math_abs(value)
    value_distribution.min_value_ = stdmin(abs_value, value_distribution.min_value_)
    value_distribution.max_value_ = stdmax(abs_value, value_distribution.max_value_)
    if abs_value == 0 then
        value_distribution.num_zero_ = value_distribution.num_zero_ + 1
        return true
    end
    if abs_value == 1.0 then
        value_distribution.num_one_ = value_distribution.num_one_ + 1
        return true
    end
    for i = 0, value_distribution.num_count_ - 1 do
        if abs_value < value_distribution.limit_[i] then
            value_distribution.count_[i] = value_distribution.count_[i] + 1
            return true
        end
    end
    local last = value_distribution.num_count_
    value_distribution.count_[last] = value_distribution.count_[last] + 1
    return true
end

-- the argument called `in` in C++ is a keyword in Lua
function H.doublePercentage(of, in_) return ((100.0 * of) / in_) end

function H.integerPercentage(of, in_)
    local double_percentage = ((100.0 * of) / in_) + 0.4999
    if double_percentage >= 0 then return math_floor(double_percentage) end
    return -math_floor(-double_percentage)
end

-- a report only: the C++ returns false when there is nothing to report
function H.logValueDistribution(log_options, value_distribution, mu)
    if value_distribution.sum_count_ <= 0 then return false end
    local num_count = value_distribution.num_count_
    if num_count < 0 then return false end
    return true
end

function H.initialiseScatterData(max_num_point, scatter_data)
    if max_num_point < 1 then return false end
    scatter_data.max_num_point_ = max_num_point
    scatter_data.num_point_ = 0
    scatter_data.last_point_ = -1
    vecResize(scatter_data.value0_, max_num_point)
    vecResize(scatter_data.value1_, max_num_point)
    scatter_data.have_regression_coeff_ = false
    scatter_data.num_error_comparison_ = 0
    scatter_data.num_awful_linear_ = 0
    scatter_data.num_awful_log_ = 0
    scatter_data.num_bad_linear_ = 0
    scatter_data.num_bad_log_ = 0
    scatter_data.num_fair_linear_ = 0
    scatter_data.num_fair_log_ = 0
    scatter_data.num_better_linear_ = 0
    scatter_data.num_better_log_ = 0
    return true
end

function H.updateScatterData(value0, value1, scatter_data)
    if value0 <= 0 or value1 <= 0 then return false end
    scatter_data.num_point_ = scatter_data.num_point_ + 1
    scatter_data.last_point_ = scatter_data.last_point_ + 1
    if scatter_data.last_point_ == scatter_data.max_num_point_ then scatter_data.last_point_ = 0 end
    scatter_data.value0_[scatter_data.last_point_] = value0
    scatter_data.value1_[scatter_data.last_point_] = value1
    return true
end

function H.regressScatterData(scatter_data)
    if scatter_data.num_point_ < 5 then return true end
    local log_x
    local log_y
    local sum_log_x = 0
    local sum_log_y = 0
    local sum_log_xlog_x = 0
    local sum_log_xlog_y = 0
    local x
    local y
    local sum_x = 0
    local sum_y = 0
    local sum_xx = 0
    local sum_xy = 0
    local point_num = 0
    for pass = 0, 1 do
        local from_point
        local to_point
        if pass == 0 then
            from_point = scatter_data.last_point_
            to_point = math_min(scatter_data.num_point_, scatter_data.max_num_point_)
        else
            from_point = 0
            to_point = scatter_data.last_point_
        end
        for point = from_point, to_point - 1 do
            point_num = point_num + 1
            x = scatter_data.value0_[point]
            y = scatter_data.value1_[point]
            sum_x = sum_x + x
            sum_y = sum_y + y
            sum_xx = sum_xx + x * x
            sum_xy = sum_xy + x * y
            log_x = math_log(x)
            log_y = math_log(y)
            sum_log_x = sum_log_x + log_x
            sum_log_y = sum_log_y + log_y
            sum_log_xlog_x = sum_log_xlog_x + log_x * log_x
            sum_log_xlog_y = sum_log_xlog_y + log_x * log_y
        end
    end
    local double_num = 1.0 * point_num
    -- Linear regression
    local det = double_num * sum_xx - sum_x * sum_x
    if math_abs(det) < 1e-8 then return true end
    scatter_data.linear_coeff0_ = (sum_xx * sum_y - sum_x * sum_xy) / det
    scatter_data.linear_coeff1_ = (-sum_x * sum_y + double_num * sum_xy) / det
    -- Log regression
    det = double_num * sum_log_xlog_x - sum_log_x * sum_log_x
    if math_abs(det) < 1e-8 then return true end
    scatter_data.log_coeff0_ = (sum_log_xlog_x * sum_log_y - sum_log_x * sum_log_xlog_y) / det
    scatter_data.log_coeff0_ = math_exp(scatter_data.log_coeff0_)
    scatter_data.log_coeff1_ = (-sum_log_x * sum_log_y + double_num * sum_log_xlog_y) / det
    -- Look at the errors in the two approaches
    scatter_data.have_regression_coeff_ = true
    if scatter_data.num_point_ < scatter_data.max_num_point_ then return true end

    scatter_data.num_error_comparison_ = scatter_data.num_error_comparison_ + 1
    H.computeScatterDataRegressionError(scatter_data)
    local linear_error = scatter_data.linear_regression_error_
    local log_error = scatter_data.log_regression_error_

    if linear_error > H.awful_regression_error or log_error > H.awful_regression_error then
        if linear_error > H.awful_regression_error then
            scatter_data.num_awful_linear_ = scatter_data.num_awful_linear_ + 1
        end
        if log_error > H.awful_regression_error then scatter_data.num_awful_log_ = scatter_data.num_awful_log_ + 1 end
    end
    if linear_error > H.bad_regression_error then scatter_data.num_bad_linear_ = scatter_data.num_bad_linear_ + 1 end
    if log_error > H.bad_regression_error then scatter_data.num_bad_log_ = scatter_data.num_bad_log_ + 1 end
    if linear_error > H.fair_regression_error then scatter_data.num_fair_linear_ = scatter_data.num_fair_linear_ + 1 end
    if log_error > H.fair_regression_error then scatter_data.num_fair_log_ = scatter_data.num_fair_log_ + 1 end
    if linear_error < log_error then
        scatter_data.num_better_linear_ = scatter_data.num_better_linear_ + 1
    elseif linear_error > log_error then
        scatter_data.num_better_log_ = scatter_data.num_better_log_ + 1
    end
    return true
end

-- bool predictFromScatterData(const HighsScatterData& scatter_data, const double value0,
--                             double& predicted_value1, const bool log_regression = false)
function H.predictFromScatterData(scatter_data, value0, log_regression)
    if not scatter_data.have_regression_coeff_ then return false, nil end
    if log_regression then
        return true, scatter_data.log_coeff0_ * math.pow(value0, scatter_data.log_coeff1_)
    else
        return true, scatter_data.linear_coeff0_ + scatter_data.linear_coeff1_ * value0
    end
end

function H.computeScatterDataRegressionError(scatter_data, print)
    if not scatter_data.have_regression_coeff_ then return false end
    if scatter_data.num_point_ < scatter_data.max_num_point_ then return false end
    local sum_log_error = 0
    for point = 0, scatter_data.max_num_point_ - 1 do
        local value0 = scatter_data.value0_[point]
        local value1 = scatter_data.value1_[point]
        local ok, predicted_value1 = H.predictFromScatterData(scatter_data, value0, true)
        if ok then
            local error = math_abs(predicted_value1 - value1)
            sum_log_error = sum_log_error + error
        end
    end
    local sum_linear_error = 0
    for point = 0, scatter_data.max_num_point_ - 1 do
        local value0 = scatter_data.value0_[point]
        local value1 = scatter_data.value1_[point]
        local ok, predicted_value1 = H.predictFromScatterData(scatter_data, value0)
        if ok then
            local error = math_abs(predicted_value1 - value1)
            sum_linear_error = sum_linear_error + error
        end
    end
    scatter_data.log_regression_error_ = sum_log_error
    scatter_data.linear_regression_error_ = sum_linear_error
    return true
end

-- a report only: the C++ returns false when there is nothing to report
function H.printScatterData(name, scatter_data)
    if scatter_data.num_point_ == 0 then return true end
    return true
end

-- a report only
function H.printScatterDataRegressionComparison(name, scatter_data) end

function H.nearestPowerOfTwoScale(value)
    -- Decompose value into a normalized fraction and an integral power
    -- of two.
    --
    -- If arg is zero, returns zero and stores zero in *exp. Otherwise
    -- (if arg is not zero), if no errors occur, returns the value x in
    -- the range (-1;-0.5], [0.5; 1) and stores an integer value in *exp
    -- such that x×2(*exp)=arg
    local check_x, exp_scale = math.frexp(value)
    if math_abs(check_x) == 0.5 then
        check_x = check_x * 2
        exp_scale = exp_scale - 1
    end
    exp_scale = -exp_scale
    -- Multiply a floating point value x(=1) by the number 2 raised to
    -- the exp power
    local scale = math.ldexp(1, exp_scale)
    return scale
end

function H.termIsZero(val, lb, ub, epsilon)
    local absVal = math_abs(val)
    -- std::numeric_limits<double>::min()
    if absVal <= 2.2250738585072014e-308 then return true end
    return absVal <= epsilon and absVal * stdmax(math_abs(lb), math_abs(ub)) <= epsilon
end

-- The C++ aborts: an error here
function H.highsAssert(assert_condition, message)
    if assert_condition then return end
    error(("Failing highsAssert(\"%s\")"):format(message or ""), 2)
end

-- The C++ waits for a line on stdin: not here
function H.highsPause(pause_condition, message)
    return pause_condition
end

-- std::round: halfway cases away from zero
local function round(x)
    if x >= 0 then
        local r = math_floor(x)
        if x - r >= 0.5 then r = r + 1 end
        return r
    end
    local r = math_floor(-x)
    if -x - r >= 0.5 then r = r + 1 end
    return -r
end

-- template <typename T> inline T fractionality(T input, T* intval = nullptr):
-- returns the fractionality and intval; T is double or HighsCDouble
function H.fractionality(input)
    if type(input) == "number" then
        local val = round(input)
        return math_abs(input - val), val
    end
    local HighsCDouble = H.HighsCDouble
    local val = HighsCDouble.round(input)
    return HighsCDouble.abs(input - val), val
end

-- inline std::pair<double, double> infeasibility(lower, value, upper, tolerance): returns the two
function H.infeasibility(lower, value, upper, tolerance)
    local residual = 0
    local infeasibility = 0
    if value < lower - tolerance then infeasibility = lower - value end
    if value > upper + tolerance then infeasibility = value - upper end
    if tolerance > 0 then
        if value < lower then residual = lower - value end
        if value > upper then residual = value - upper end
    else
        residual = infeasibility
    end
    if infeasibility == 0 then residual = stdmin(residual, tolerance) end
    return infeasibility, residual
end

-- The port has no exceptions: `exception` is the text of what(), from the few
-- places that report one as a value (solveLpIpx). An out-of-memory error cannot
-- be caught in the port, so it is never std::bad_alloc.
function H.handleExceptionIsOom(log_options, source, exception)
    H.highsLogUser(log_options, H.HighsLogType.kError, "Exception %s in %s\n", tostring(exception), source)
    return false
end
