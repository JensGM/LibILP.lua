-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/model/HighsHessian.cpp and HighsHessian.h, HiGHS 1.16.0. MIT licence.
--
-- Also holds, as HighsHessian.cpp does, the methods of HessianOracle (the
-- struct is declared in lp_data/HStruct.lua).
--
-- Calling conventions of this file:
--   hessian:equal(other), and hessian == other     bool operator==(const HighsHessian&) const
--   hessian:copy()                                 the copy constructor
--   hessian:assign(other)                          the copy assignment
--   hessian:assess(options, col_names) calls assessHessian, which is in model/HighsHessianUtils
--
-- The oracle. HighsHessianFunctionType is, in C++,
--   HighsInt call(call_type, const HighsInt* x_num_entries, const HighsInt* x_index, const double* x_value,
--                 HighsInt* hessian_x_num_entries, HighsInt* hessian_x_index, double* hessian_x_value, void* data)
-- and in Lua
--   status, hessian_x_num_entries =
--       call_(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
-- with zero-based tables for the arrays, nil where the C++ passes nullptr,
-- and a pointer to a single number passed as a table holding it at [0]:
--   kHessianOracleCallTypeEntry     x_index = { [0] = i }, hessian_x_index = { [0] = j }; the entry goes to
--                                   hessian_x_value[0]
--   kHessianOracleCallTypeColumn    x_index = { [0] = col }; the packed column goes to hessian_x_index and
--                                   hessian_x_value, its number of entries is the second return value
--   kHessianOracleCallTypeProduct   x_value (and, for a sparse x, x_num_entries and x_index); Q x goes to
--                                   hessian_x_value
-- A status other than 0 says that the oracle does not provide that call.
--
-- Overloads of HessianOracle::product:
--   oracle:product(x_value, hessian_x_value)                           full x (vectors or plain tables)
--   oracle:product(x_num_entries, x_index, x_value, hessian_x_value)   scattered, sparse x; x_index may be nil
--   col_num_entries = oracle:getPackedColumn(col, col_index, col_value)
--   col_num_entries = oracle:getScatteredColumn(col, col_index, col_value)
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HessianFormat = H.HessianFormat
local HighsCDouble = H.HighsCDouble
local HessianOracle = H.HessianOracle
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy, vecEqual = H.vec, H.vecNew, H.vecResize,
    H.vecAssign, H.vecPush, H.vecClear, H.vecCopy, H.vecEqual
local math_abs, math_pow = math.abs, math.pow
local stdmin, stdmax = H.stdmin, H.stdmax
local type, setmetatable = type, setmetatable

local HighsHessian = {}
HighsHessian.__index = HighsHessian
H.HighsHessian = HighsHessian

function HighsHessian.new()
    local self = setmetatable({
        name_ = "",
        dim_ = 0,
        format_ = HessianFormat.kTriangular,
        start_ = vec(),
        index_ = vec(),
        value_ = vec(),
        oracle_ = HessianOracle.new(),
    }, HighsHessian)
    self:clear()
    return self
end

local function copyOracle(oracle)
    local copy = HessianOracle.new()
    copy.dim_ = oracle.dim_
    copy.multiplier_ = oracle.multiplier_
    copy.shift_ = oracle.shift_
    copy.call_ = oracle.call_
    copy.data_ = oracle.data_
    return copy
end

-- HighsHessian& operator=(const HighsHessian&)
function HighsHessian:assign(hessian)
    self.name_ = hessian.name_
    self.dim_ = hessian.dim_
    self.format_ = hessian.format_
    self.start_ = vecCopy(hessian.start_)
    self.index_ = vecCopy(hessian.index_)
    self.value_ = vecCopy(hessian.value_)
    self.oracle_ = copyOracle(hessian.oracle_)
    return self
end

-- HighsHessian(const HighsHessian&)
function HighsHessian:copy() return setmetatable({}, HighsHessian):assign(self) end

function HighsHessian:clear()
    self.name_ = "Hessian"
    self.dim_ = 0
    vecClear(self.start_)
    vecClear(self.index_)
    vecClear(self.value_)
    self.format_ = HessianFormat.kTriangular
    vecAssign(self.start_, 1, 0)
    self.oracle_:clear()
end

function HighsHessian:isOracle() return self.oracle_.call_ ~= nil end

function HighsHessian:exactResize()
    if self.dim_ ~= 0 then
        vecResize(self.start_, self.dim_ + 1)
        local num_nz = self.start_[self.dim_]
        vecResize(self.index_, num_nz)
        vecResize(self.value_, num_nz)
    elseif not self:isOracle() then
        self:clear()
    end
end

function HighsHessian:deleteCols(index_collection)
    if self.dim_ == 0 or self:isOracle() then return end
    -- Can't handle non-triangular matrices yet
    local from_k, to_k = H.limits(index_collection)
    if from_k > to_k then return end

    local delete_from_col
    local delete_to_col
    local keep_from_col
    local keep_to_col = -1
    local current_set_entry = 0
    -- Initial pass creates a look-up to for the new index of columns
    -- being retained, and -1 for columns being deleted
    local new_index = vecNew(self.dim_, -1)
    local new_dim = 0
    for k = from_k, to_k do
        delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry)
        if k == from_k then
            -- Account for the initial columns being kept
            for iCol = 0, delete_from_col - 1 do
                new_index[iCol] = new_dim
                new_dim = new_dim + 1
            end
        end
        for iCol = keep_from_col, keep_to_col do
            new_index[iCol] = new_dim
            new_dim = new_dim + 1
        end
        -- When using a mask, to_k = this->dim_, but consecutive
        -- keep/delete entries are accumulated, so may not need all passes
        if keep_to_col >= self.dim_ - 1 then break end
    end
    -- Now perform the pass that deletes rows/columns
    keep_to_col = -1
    current_set_entry = 0
    -- Have to accumulate new number of entries from the outset, as
    -- entries may be lost from columns being kept before any are
    -- deleted. Also keep a count of the number of nonzeros, in case the new
    new_dim = 0
    local new_num_nz = 0
    local new_num_entries = 0
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local save_start = vecCopy(start_)
    for k = from_k, to_k do
        delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry)
        if k == from_k then
            -- Account for the initial columns being kept
            for iCol = 0, delete_from_col - 1 do
                for iEl = save_start[iCol], save_start[iCol + 1] - 1 do
                    local iRow = new_index[index_[iEl]]
                    if iRow >= 0 then
                        index_[new_num_entries] = iRow
                        value_[new_num_entries] = value_[iEl]
                        if value_[new_num_entries] ~= 0 then new_num_nz = new_num_nz + 1 end
                        new_num_entries = new_num_entries + 1
                    end
                end
                new_dim = new_dim + 1
                start_[new_dim] = new_num_entries
            end
        end
        for iCol = keep_from_col, keep_to_col do
            for iEl = save_start[iCol], save_start[iCol + 1] - 1 do
                local iRow = new_index[index_[iEl]]
                if iRow >= 0 then
                    index_[new_num_entries] = iRow
                    value_[new_num_entries] = value_[iEl]
                    if value_[new_num_entries] ~= 0 then new_num_nz = new_num_nz + 1 end
                    new_num_entries = new_num_entries + 1
                end
            end
            new_dim = new_dim + 1
            start_[new_dim] = new_num_entries
        end
        if keep_to_col >= self.dim_ - 1 then break end
    end
    self.dim_ = new_dim
    if new_num_nz == 0 then
        self:clear()
    else
        self:exactResize()
    end
end

function HighsHessian:formatOk()
    return (self.format_ == HessianFormat.kTriangular or self.format_ == HessianFormat.kSquare)
end

function HighsHessian:scaleOk(hessian_scale, small_matrix_value, large_matrix_value)
    if self.dim_ == 0 then return true end
    if self:isOracle() then return false end
    local hessian_scale_value = math_pow(2, hessian_scale)
    for iEl = 0, self.start_[self.dim_] - 1 do
        local abs_new_value = math_abs(self.value_[iEl] * hessian_scale_value)
        if abs_new_value >= large_matrix_value then return false end
        if abs_new_value <= small_matrix_value then return false end
    end
    return true
end

function HighsHessian:dim() return self:isOracle() and self.oracle_.dim_ or self.dim_ end

function HighsHessian:numNz()
    if self:isOracle() then return 0 end
    return self.start_[self.dim_]
end

function HighsHessian:empty() return self:isEmpty() end

function HighsHessian:isEmpty() return self:dim() <= 0 end

-- no output in the port
function HighsHessian:print(message) end

function HighsHessian:equal(hessian)
    local equal = true
    equal = self.dim_ == hessian.dim_ and equal
    equal = vecEqual(self.start_, hessian.start_) and equal
    equal = vecEqual(self.index_, hessian.index_) and equal
    equal = vecEqual(self.value_, hessian.value_) and equal
    return equal
end
HighsHessian.__eq = HighsHessian.equal

function HighsHessian:formFromOracle()
    vecClear(self.start_)
    vecClear(self.index_)
    vecClear(self.value_)
    local col_nnz
    local dim = self.oracle_.dim_
    local index = vecNew(dim, 0)
    local value = vecNew(dim, 0)
    local hessian_nnz = 0
    self.dim_ = dim
    self.format_ = HessianFormat.kTriangular
    vecPush(self.start_, hessian_nnz)
    for iCol = 0, dim - 1 do
        col_nnz = self.oracle_:getPackedColumn(iCol, index, value)
        -- Set the iagonal value to zero in case it's not set to a nonzero
        -- value by passing through the packed values
        local diag_el = hessian_nnz
        hessian_nnz = hessian_nnz + 1
        vecPush(self.index_, iCol)
        vecPush(self.value_, 0.0)
        for iX = 0, col_nnz - 1 do
            local iRow = index[iX]
            local entry = value[iX]
            value[iX] = 0
            if iRow == iCol then
                self.value_[diag_el] = entry
            elseif iRow > iCol then
                vecPush(self.index_, iRow)
                vecPush(self.value_, entry)
                hessian_nnz = hessian_nnz + 1
            end
        end
        vecPush(self.start_, hessian_nnz)
    end
end

function HighsHessian:product(solution, product)
    local dim = self:dim()
    if dim <= 0 then return end
    vecAssign(product, dim, 0)
    if self:isOracle() then
        self.oracle_:product(solution, product)
        return
    end
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local triangular = self.format_ == HessianFormat.kTriangular
    for iCol = 0, dim - 1 do
        for iEl = start_[iCol], start_[iCol + 1] - 1 do
            local iRow = index_[iEl]
            product[iRow] = product[iRow] + value_[iEl] * solution[iCol]
            if triangular and iRow ~= iCol then product[iCol] = product[iCol] + value_[iEl] * solution[iRow] end
        end
    end
end

function HighsHessian:alphaProductPlusY(alpha, x, y)
    if self.dim_ <= 0 then return end

    local start_, index_, value_ = self.start_, self.index_, self.value_
    local triangular = self.format_ == HessianFormat.kTriangular
    for iCol = 0, self.dim_ - 1 do
        for iEl = start_[iCol], start_[iCol + 1] - 1 do
            local iRow = index_[iEl]
            y[iRow] = y[iRow] + alpha * value_[iEl] * x[iCol]
            if triangular and iRow ~= iCol then y[iCol] = y[iCol] + alpha * value_[iEl] * x[iRow] end
        end
    end
end

function HighsHessian:objectiveValue(solution)
    local dim = self:dim()
    local q_solution = vecNew(dim, 0)
    self:product(solution, q_solution)
    local objective_function_value = 0
    for iCol = 0, dim - 1 do objective_function_value = objective_function_value + solution[iCol] * q_solution[iCol] end
    objective_function_value = objective_function_value * 0.5
    return objective_function_value
end

function HighsHessian:objectiveCDoubleValue(solution)
    if self:isOracle() then return HighsCDouble.new(self:objectiveValue(solution)) end
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local objective_function_value = HighsCDouble.new(0)
    for iCol = 0, self.dim_ - 1 do
        local iEl = start_[iCol]
        -- Assumes Hessian format is triangular
        objective_function_value:add(0.5 * solution[iCol] * value_[iEl] * solution[iCol])
        for iEl2 = start_[iCol] + 1, start_[iCol + 1] - 1 do
            objective_function_value:add(solution[iCol] * value_[iEl2] * solution[index_[iEl2]])
        end
    end
    return objective_function_value
end

function HighsHessian:isDiagonal()
    if self:isOracle() then return false end
    local start_, index_ = self.start_, self.index_
    for iCol = 0, self.dim_ - 1 do
        for iEl = start_[iCol], start_[iCol + 1] - 1 do
            local iRow = index_[iEl]
            if iRow ~= iCol then return false end
        end
    end
    return true
end

function HighsHessian:diag(i) return self:diagonal(i) end

function HighsHessian:diagonal(i)
    if self:isOracle() then return self.oracle_:diagonal(i) end
    -- Assumes that the diagonal entry is always first, possibly with explicit
    -- zero value
    return self.value_[self.start_[i]]
end

function HighsHessian:toSquare()
    if self:isOracle() then return self:copy() end
    if self.format_ == HessianFormat.kSquare then return self:copy() end
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local iwork = vecNew(self.dim_, 0)
    for iCol = 0, self.dim_ - 1 do
        local iEl = start_[iCol]
        iEl = iEl + 1
        while iEl < start_[iCol + 1] do
            local iRow = index_[iEl]
            iwork[iRow] = iwork[iRow] + 1
            iEl = iEl + 1
        end
    end
    local square_hessian = HighsHessian.new()
    square_hessian.format_ = HessianFormat.kSquare
    square_hessian.dim_ = self.dim_
    square_hessian.start_[0] = 0
    for iCol = 0, self.dim_ - 1 do
        local square_hessian_col_nnz = iwork[iCol] + start_[iCol + 1] - start_[iCol]
        vecPush(square_hessian.start_, square_hessian.start_[iCol] + square_hessian_col_nnz)
        iwork[iCol] = square_hessian.start_[iCol] + 1
    end
    local square_hessian_nnz = square_hessian:numNz()
    vecResize(square_hessian.index_, square_hessian_nnz)
    vecResize(square_hessian.value_, square_hessian_nnz)
    for iCol = 0, self.dim_ - 1 do
        local iEl = start_[iCol]
        local square_iEl = square_hessian.start_[iCol]
        square_hessian.index_[square_iEl] = iCol
        square_hessian.value_[square_iEl] = value_[iEl]
        iEl = iEl + 1
        while iEl < start_[iCol + 1] do
            local iRow = index_[iEl]
            local value = value_[iEl]
            square_iEl = iwork[iCol]
            square_hessian.index_[square_iEl] = iRow
            square_hessian.value_[square_iEl] = value
            iwork[iCol] = iwork[iCol] + 1
            square_iEl = iwork[iRow]
            square_hessian.index_[square_iEl] = iCol
            square_hessian.value_[square_iEl] = value
            iwork[iRow] = iwork[iRow] + 1
            iEl = iEl + 1
        end
    end
    return square_hessian
end

function HighsHessian:legalDimensions(log_options)
    -- Assess the Hessian dimensions and vector sizes
    local hessian_p_end = vec()
    local partitioned = false
    return H.legalMatrixDimensions(log_options, "HighsHessian", self.name_, self.dim_, partitioned, self.start_,
        hessian_p_end, self.index_, self.value_)
end

function HighsHessian:trimDimensions(log_options)
    local hessian_p_end = vec()
    local partitioned = false
    return H.trimMatrixDimensions(log_options, "HighsHessian", self.name_, self.dim_, partitioned, self.start_,
        hessian_p_end, self.index_, self.value_)
end

function HighsHessian:assess(options, col_names)
    -- assessHessian is in model/HighsHessianUtils
    return H.assessHessian(self, options, col_names)
end

function HighsHessian:checkOracle(log_options, exit_on_first_error)
    if not self:isOracle() then return HighsStatus.kError end
    local oracle = self.oracle_
    local dim = oracle.dim_

    local num_nz
    local index = vecNew(dim, 0)
    local value = vecNew(dim, 0)
    local oracle_value = vecNew(dim, 0)

    num_nz = 0
    -- A Hessian oracle product call is necessary
    if not oracle:hasProductCall() then return HighsStatus.kError end

    local warning_found = false
    local error_found = false
    -- Set up a square Hessian corresponding to the oracle (naturally)
    -- assuming that oracle.entry is implemented correctly
    local hessian = HighsHessian.new()
    hessian.dim_ = dim
    hessian.format_ = HessianFormat.kSquare
    for iCol = 0, dim - 1 do
        for iRow = 0, dim - 1 do
            local entry = oracle:entry(iCol, iRow)
            if entry ~= 0 then
                vecPush(hessian.index_, iRow)
                vecPush(hessian.value_, entry)
            end
        end
        vecPush(hessian.start_, hessian.index_.n)
    end

    -- Check for symmetry
    local asymmetry
    local num_illegal_asymmetry = 0
    local min_illegal_asymmetry = H.kHighsInf
    local max_illegal_asymmetry = 0
    local num_ok_asymmetry = 0
    local min_ok_asymmetry = H.kHighsInf
    local max_ok_asymmetry = 0

    local function asymmetryCheck()
        if asymmetry > H.kSquareHessianAsymmetryTolerance then
            num_illegal_asymmetry = num_illegal_asymmetry + 1
            min_illegal_asymmetry = stdmin(asymmetry, min_illegal_asymmetry)
            max_illegal_asymmetry = stdmax(asymmetry, max_illegal_asymmetry)
        elseif asymmetry ~= 0 then
            num_ok_asymmetry = num_ok_asymmetry + 1
            min_ok_asymmetry = stdmin(asymmetry, min_ok_asymmetry)
            max_ok_asymmetry = stdmax(asymmetry, max_ok_asymmetry)
        end
    end

    local function columnValuesEqual(iCol, iRow, oracle_v, true_v)
        if oracle_v == true_v then return true end
        return false
    end

    local function productValuesClose(iCol, iRow, oracle_v, true_v, tolerance)
        if tolerance == nil then tolerance = 0.0 end
        local delta = math_abs(oracle_v - true_v) / (1.0 + math_abs(true_v))
        if delta <= tolerance then return true end
        return false
    end

    local column = vecNew(dim, 0)
    for iCol = 0, dim - 1 do
        -- Scatter the entries below the diagonal
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            if iRow > iCol then column[iRow] = hessian.value_[iEl] end
        end
        -- Inspect the entries above the diagonal in the row corresponding
        -- to this column
        for iX = iCol + 1, dim - 1 do
            for iEl = hessian.start_[iX], hessian.start_[iX + 1] - 1 do
                local iRow = hessian.index_[iEl]
                if iRow == iCol then
                    -- Found an entry above the diagonal in the row
                    -- corresponding to this column
                    asymmetry = math_abs(column[iX] - hessian.value_[iEl])
                    asymmetryCheck()
                    column[iX] = 0
                    break
                end
            end
        end
        -- Check for missing values in the row corresponding to this column
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            if iRow > iCol then
                asymmetry = math_abs(column[iRow])
                asymmetryCheck()
            end
        end
    end
    if num_ok_asymmetry ~= 0 then warning_found = true end
    if num_illegal_asymmetry ~= 0 then
        if exit_on_first_error then return HighsStatus.kError end
        error_found = true
    end

    local check = vecNew(dim, 0)
    local random = H.HighsRandom.new()
    -- Test a full matrix-vector product
    for iCol = 0, dim - 1 do
        value[iCol] = random:fraction()
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            check[hessian.index_[iEl]] = check[hessian.index_[iEl]] + hessian.value_[iEl] * value[iCol]
        end
    end
    -- Firstly in one sensible call
    oracle:product(dim, nil, value, oracle_value)
    for iCol = 0, dim - 1 do
        if not productValuesClose(-1, iCol, oracle_value[iCol], check[iCol]) then
            if exit_on_first_error then return HighsStatus.kError end
            error_found = true
        end
        oracle_value[iCol] = 0
    end
    -- Secondly in another sensible call
    oracle:product(value, oracle_value)
    for iCol = 0, dim - 1 do
        if not productValuesClose(-1, iCol, oracle_value[iCol], check[iCol]) then
            if exit_on_first_error then return HighsStatus.kError end
            error_found = true
        end
        check[iCol] = 0
        value[iCol] = 0
        oracle_value[iCol] = 0
    end
    -- Test column extraction, then use the column to check product
    local oracle_num_el
    local oracle_index = vecNew(dim, 0)
    for iCol = 0, dim - 1 do
        local column_error_found = false
        -- Get the scattered column from the local Hessian and the oracle
        num_nz = 0
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            index[num_nz] = iRow
            value[iRow] = hessian.value_[iEl]
            num_nz = num_nz + 1
        end
        oracle_num_el = oracle:getScatteredColumn(iCol, oracle_index, oracle_value)
        -- NB Oracle may return explicit zeros, so cannot expect
        -- oracle_num_el to equal num_nz
        --
        -- Check oracle values are the same as column values (ie oracle
        -- hasn't inserted any values)
        for iX = 0, oracle_num_el - 1 do
            local iRow = oracle_index[iX]
            if not columnValuesEqual(iCol, iRow, oracle_value[iRow], value[iRow]) then
                if exit_on_first_error then return HighsStatus.kError end
                error_found = true
                column_error_found = true
            end
        end
        -- Check column values are the same as oracle values (ie oracle
        -- hasn't missed any values), zeroing oracle_value
        for iX = 0, num_nz - 1 do
            local iRow = index[iX]
            if not columnValuesEqual(iCol, iRow, oracle_value[iRow], value[iRow]) then
                if exit_on_first_error then return HighsStatus.kError end
                error_found = true
                column_error_found = true
            end
            oracle_value[iRow] = 0
        end
        -- Check remaining oracle values are zero
        for iRow = 0, dim - 1 do
            if not columnValuesEqual(iCol, iRow, oracle_value[iRow], 0.0) then
                if exit_on_first_error then return HighsStatus.kError end
                error_found = true
                column_error_found = true
            end
        end
        -- Reinstate oracle nonzeros, scaling with a random number for
        -- product experiement and zero value
        for iX = 0, num_nz - 1 do
            local iRow = index[iX]
            oracle_value[iRow] = value[iRow] * random:fraction()
            value[iRow] = 0
        end
        if not column_error_found then
            -- Compute the product in check directly,
            for iX = 0, num_nz - 1 do
                local iCol1 = index[iX]
                for iEl = hessian.start_[iCol1], hessian.start_[iCol1 + 1] - 1 do
                    check[hessian.index_[iEl]] = check[hessian.index_[iEl]] + hessian.value_[iEl] * oracle_value[iCol1]
                end
            end
            -- Compute the product in value using the oracle
            oracle:product(oracle_num_el, oracle_index, oracle_value, value)
            -- Check results are close
            for iRow = 0, dim - 1 do
                if not productValuesClose(iCol, iRow, value[iRow], check[iRow], 1e-12) then
                    if exit_on_first_error then return HighsStatus.kError end
                    error_found = true
                end
            end
            -- Zero value and check
            for iRow = 0, dim - 1 do
                value[iRow] = 0
                check[iRow] = 0
            end
        end
        -- Zero oracle entries
        for iX = 0, num_nz - 1 do oracle_value[index[iX]] = 0 end
    end

    if error_found then return HighsStatus.kError end
    if warning_found then return HighsStatus.kWarning end
    return HighsStatus.kOk
end

--------------------------------------------------------------------------
-- HessianOracle
--------------------------------------------------------------------------
function HessianOracle:clear()
    self.dim_ = 0
    self.multiplier_ = 1
    self.shift_ = 0
    self.call_ = nil
    self.data_ = nil
end

function HessianOracle:hasProductCall()
    if not self.call_ then return false end
    -- A Hessian oracle is valid if it has product call
    local num_nz = 0
    local index = { [0] = 0 }
    local value = { [0] = 0.0 }
    return self.call_(H.kHessianOracleCallTypeProduct, num_nz, index, value, nil, value, self.data_) == 0
end

function HessianOracle:diagonal(i) return self:entry(i, i) end

function HessianOracle:entry(i, j)
    local entry
    local hessian_x_index = { [0] = j }
    local hessian_x_value = {}
    local status = self.call_(H.kHessianOracleCallTypeEntry, nil, { [0] = i }, nil, hessian_x_index, hessian_x_value,
        self.data_)
    entry = hessian_x_value[0]
    if status ~= 0 then
        local index = vecNew(self.dim_, 0)
        local value = vecNew(self.dim_, 0)
        self:getScatteredColumn(i, index, value)
        entry = value[j]
    end
    entry = entry * self.multiplier_
    if i == j then entry = entry + self.shift_ end
    return entry
end

-- void getPackedColumn(const HighsInt col, HighsInt& col_num_entries, HighsInt* col_index, double* col_value) const:
-- returns col_num_entries
function HessianOracle:getPackedColumn(col, col_index, col_value)
    local status, col_num_entries = self.call_(H.kHessianOracleCallTypeColumn, nil, { [0] = col }, nil, col_index,
        col_value, self.data_)
    if status ~= 0 then
        -- (As in HiGHS: product() already applies multiplier_ and shift_, and they are applied
        -- once more below, so that a column got this way is scaled and shifted twice.)
        local x_value = vecNew(self.dim_, 0)
        x_value[col] = 1.0
        self:product(1, { [0] = col }, x_value, col_value)
        col_num_entries = 0
        for iRow = 0, self.dim_ - 1 do
            if col_value[iRow] ~= 0 then
                col_value[col_num_entries] = col_value[iRow]
                col_index[col_num_entries] = iRow
                col_num_entries = col_num_entries + 1
            end
        end
    end
    if self.multiplier_ ~= 1.0 then
        for iX = 0, col_num_entries - 1 do col_value[iX] = col_value[iX] * self.multiplier_ end
    end
    if self.shift_ ~= 0 then
        local found = false
        for iX = 0, col_num_entries - 1 do
            if col_index[iX] == col then
                col_value[iX] = col_value[iX] + self.shift_ -- Exploits value = 1
                found = true
                break
            end
        end
        if not found then
            col_index[col_num_entries] = col
            col_value[col_num_entries] = self.shift_
            col_num_entries = col_num_entries + 1
        end
    end
    return col_num_entries
end

-- void getScatteredColumn(const HighsInt col, HighsInt& col_num_entries, HighsInt* col_index,
--                         double* col_value) const: returns col_num_entries
function HessianOracle:getScatteredColumn(col, col_index, col_value)
    -- Get the packed column values using col_value to avoid allocating
    -- a full vector
    local col_num_entries = self:getPackedColumn(col, col_index, col_value)
    -- Copy col_value into col_packed and zero col_value
    local col_packed = {}
    for iEl = 0, col_num_entries - 1 do
        col_packed[iEl] = col_value[iEl]
        col_value[iEl] = 0
    end
    -- Now scatter into col_value
    for iEl = 0, col_num_entries - 1 do
        local iRow = col_index[iEl]
        col_value[iRow] = col_packed[iEl]
    end
    return col_num_entries
end

-- void product(const std::vector<double>& x_value, std::vector<double>& hessian_x_value) const;
-- void product(const double* x_value, double* hessian_x_value) const;                              (for full x)
-- void product(const HighsInt x_num_entries, const HighsInt* x_index, const double* x_value,
--              double* hessian_x_value) const;
function HessianOracle:product(x_num_entries, x_index, x_value, hessian_x_value)
    if type(x_num_entries) == "table" then
        -- For full x
        x_value, hessian_x_value = x_num_entries, x_index
        self.call_(H.kHessianOracleCallTypeProduct, nil, nil, x_value, nil, hessian_x_value, self.data_)
        self:scaleAndShift(nil, nil, x_value, hessian_x_value)
        return
    end
    -- For scattered, sparse, x. Also reasonable to call this with x_index
    -- as null pointer for full x
    if x_num_entries == 0 then return end
    if x_index then
        -- Scattered, sparse, x
        self.call_(H.kHessianOracleCallTypeProduct, x_num_entries, x_index, x_value, nil, hessian_x_value, self.data_)
    else
        -- Passed x_index as null pointer, so assume full x
        -- (As in HiGHS: that call scales and shifts, and so does the line after this block.)
        self:product(x_value, hessian_x_value)
    end
    self:scaleAndShift(x_num_entries, x_index, x_value, hessian_x_value)
end

function HessianOracle:scaleAndShift(x_num_entries, x_index, x_value, hessian_x_value)
    -- Compute multiplier_*Qx + scale_*x
    if self.multiplier_ ~= 1.0 then
        for iRow = 0, self.dim_ - 1 do hessian_x_value[iRow] = hessian_x_value[iRow] * self.multiplier_ end
    end
    if self.shift_ ~= 0.0 then
        if x_index ~= nil then
            for iX = 0, x_num_entries - 1 do
                local iRow = x_index[iX]
                hessian_x_value[iRow] = hessian_x_value[iRow] + self.shift_ * x_value[iRow]
            end
        else
            for iRow = 0, self.dim_ - 1 do
                hessian_x_value[iRow] = hessian_x_value[iRow] + self.shift_ * x_value[iRow]
            end
        end
    end
end
