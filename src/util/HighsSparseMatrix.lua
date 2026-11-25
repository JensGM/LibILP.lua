-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsSparseMatrix.cpp and HighsSparseMatrix.h, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--   a:equal(b), and a == b              bool operator==(const HighsSparseMatrix&) const
--   a:copy()                            the copy constructor: HighsSparseMatrix b = a;
--   a:assign(b)                         the copy assignment: a = b;
--   min_value, max_value = a:range(min_value, max_value)
--   num_nz = a:getRow(iRow, index, value)        index and value are filled, num_nz is returned
--   num_nz = a:getCol(iCol, index, value)
--   extreme, min_abs_value, max_abs_value = a:hasExtremeValues(small_matrix_value, large_matrix_value)
--   a:assess(options [, structure_only])                 the two overloads of assess are told apart by
--   a:assess(log_options, small_matrix_value,            their second argument (a number in the second)
--            large_matrix_value, sum_duplicates [, col_names, row_names])
--   a:productTransposeQuad(result, x)                    x a vector
--   a:productTransposeQuad(result_value, result_index, column)    column an HVector
--   a:computeDot(column_or_array, use_col)               an HVector or its array
--   in_partition (const int8_t*) is a zero-based table of numbers (0 or not) or booleans, or nil
--
-- An HVector is used through the fields declared in util/HVectorBase.h:
-- size, count, index, array, and its method tight().
--
-- util/HighsSparseVectorSum.h is not ported yet: what this file needs of it
-- is the local SparseVectorSum below, which keeps the compensated values as
-- two arrays of doubles rather than an array of HighsCDouble.
--
-- debug_report arguments are accepted and ignored: the reports are output.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local MatrixFormat = H.MatrixFormat
local kColwise, kRowwise, kRowwisePartitioned = MatrixFormat.kColwise, MatrixFormat.kRowwise,
    MatrixFormat.kRowwisePartitioned
local kHighsTiny, kHighsZero, kHighsInf = H.kHighsTiny, H.kHighsZero, H.kHighsInf
-- Hand-tuned (tests/bench/tuning-factor.md): in PRICE and collectAj, abs(x) < kHighsTiny is
-- written x < kHighsTiny and x > kMinusHighsTiny, and abs(x) > kHighsTiny is written
-- x > kHighsTiny or x < kMinusHighsTiny: the same answer for every x (for a NaN both are false
-- under IEEE comparisons and both true in the game's), without the call of math.abs.
local kMinusHighsTiny = -kHighsTiny
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy, vecEqual = H.vec, H.vecNew, H.vecResize,
    H.vecAssign, H.vecPush, H.vecClear, H.vecCopy, H.vecEqual
local math_abs, math_floor, math_log, math_pow = math.abs, math.floor, math.log, math.pow
local stdmax, stdmin = H.stdmax, H.stdmin
local type, setmetatable = type, setmetatable

H.kHyperPriceDensity = 0.1
H.kDebugReportOff = -2
H.kDebugReportAll = -1
local kHyperPriceDensity = H.kHyperPriceDensity

-- std::numeric_limits<double>::min()
local kDoubleMin = 2.2250738585072014e-308

local HighsSparseMatrix = {}
HighsSparseMatrix.__index = HighsSparseMatrix
H.HighsSparseMatrix = HighsSparseMatrix

-- a mask entry of a const int8_t* in_partition: a number or a boolean
local function isSet(flag) return flag and flag ~= 0 end

--------------------------------------------------------------------------
-- What is used of HighsSparseVectorSum (util/HighsSparseVectorSum.h)
--------------------------------------------------------------------------
-- values is std::vector<HighsCDouble>: values_hi[i] + values_lo[i]
local function sumNew(dimension)
    local sum = { values_hi = {}, values_lo = {}, dimension = 0, nonzeroinds = vec() }
    if dimension then
        -- void setDimension(HighsInt dimension)
        for i = 0, dimension - 1 do
            sum.values_hi[i] = 0.0
            sum.values_lo[i] = 0.0
        end
        sum.dimension = dimension
    end
    return sum
end

-- void add(HighsInt index, double value)
local function sumAdd(sum, index, value)
    local values_hi, values_lo = sum.values_hi, sum.values_lo
    local hi, lo = values_hi[index], values_lo[index]
    if hi + lo ~= 0.0 then
        -- values[index] += value;
        local x = value + hi
        local z = x - value
        lo = lo + ((value - (x - z)) + (hi - z))
        hi = x
    else
        hi, lo = value, 0.0
        local nonzeroinds = sum.nonzeroinds
        nonzeroinds[nonzeroinds.n] = index
        nonzeroinds.n = nonzeroinds.n + 1
    end
    if hi + lo == 0.0 then hi, lo = kDoubleMin, 0.0 end
    values_hi[index], values_lo[index] = hi, lo
end

-- void cleanup(IsZero&& isZero) with isZero = [](HighsInt, double x) { return std::abs(x) <= kHighsTiny; }
local function sumCleanupTiny(sum)
    local values_hi, values_lo, nonzeroinds = sum.values_hi, sum.values_lo, sum.nonzeroinds
    local numNz = nonzeroinds.n
    for i = numNz - 1, 0, -1 do
        local pos = nonzeroinds[i]
        local val = values_hi[pos] + values_lo[pos]
        if math_abs(val) <= kHighsTiny then
            values_hi[pos], values_lo[pos] = 0.0, 0.0
            numNz = numNz - 1
            nonzeroinds[numNz], nonzeroinds[i] = nonzeroinds[i], nonzeroinds[numNz]
        end
    end
    vecResize(nonzeroinds, numNz)
end

--------------------------------------------------------------------------

function HighsSparseMatrix.new()
    local self = setmetatable({
        name_ = "",
        format_ = kColwise,
        num_col_ = 0,
        num_row_ = 0,
        start_ = vec(),
        p_end_ = vec(),
        index_ = vec(),
        value_ = vec(),
    }, HighsSparseMatrix)
    self:clear()
    return self
end

-- HighsSparseMatrix(const HighsSparseMatrix&)
function HighsSparseMatrix:copy()
    return setmetatable({
        name_ = self.name_,
        format_ = self.format_,
        num_col_ = self.num_col_,
        num_row_ = self.num_row_,
        start_ = vecCopy(self.start_),
        p_end_ = vecCopy(self.p_end_),
        index_ = vecCopy(self.index_),
        value_ = vecCopy(self.value_),
    }, HighsSparseMatrix)
end

-- HighsSparseMatrix& operator=(const HighsSparseMatrix&)
function HighsSparseMatrix:assign(matrix)
    self.name_ = matrix.name_
    self.format_ = matrix.format_
    self.num_col_ = matrix.num_col_
    self.num_row_ = matrix.num_row_
    self.start_ = vecCopy(matrix.start_)
    self.p_end_ = vecCopy(matrix.p_end_)
    self.index_ = vecCopy(matrix.index_)
    self.value_ = vecCopy(matrix.value_)
    return self
end

-- HighsSparseMatrix& operator=(HighsSparseMatrix&&): takes the vectors of a temporary
local function moveAssign(self, matrix)
    self.name_ = matrix.name_
    self.format_ = matrix.format_
    self.num_col_ = matrix.num_col_
    self.num_row_ = matrix.num_row_
    self.start_ = matrix.start_
    self.p_end_ = matrix.p_end_
    self.index_ = matrix.index_
    self.value_ = matrix.value_
end

function HighsSparseMatrix:equal(matrix)
    local equal = true
    equal = self.format_ == matrix.format_ and equal
    equal = self.num_col_ == matrix.num_col_ and equal
    equal = self.num_row_ == matrix.num_row_ and equal
    equal = vecEqual(self.start_, matrix.start_) and equal
    equal = vecEqual(self.index_, matrix.index_) and equal
    equal = vecEqual(self.value_, matrix.value_) and equal
    return equal
end
HighsSparseMatrix.__eq = HighsSparseMatrix.equal

function HighsSparseMatrix:equivalent(matrix)
    -- Use this to test when the matrices may be in opposite format
    if self:equal(matrix) then return true end
    -- Creat a local copy in of matrix in the same format as this and
    -- test for it being equal to this
    local lc_matrix
    if self:isColwise() then
        lc_matrix = matrix:getColwise()
    else
        lc_matrix = matrix:getRowwise()
    end
    return self:equal(lc_matrix)
end

function HighsSparseMatrix:clear()
    self.name_ = ""
    self.num_col_ = 0
    self.num_row_ = 0
    vecClear(self.start_)
    vecClear(self.p_end_)
    vecClear(self.index_)
    vecClear(self.value_)
    self.format_ = kColwise
    vecAssign(self.start_, 1, 0)
end

function HighsSparseMatrix:exactResize()
    if self:isColwise() then
        vecResize(self.start_, self.num_col_ + 1)
    else
        vecResize(self.start_, self.num_row_ + 1)
    end
    local num_nz = self:isColwise() and self.start_[self.num_col_] or self.start_[self.num_row_]
    if self.format_ == kRowwisePartitioned then
        vecResize(self.p_end_, self.num_row_)
    else
        vecClear(self.p_end_)
    end
    vecResize(self.index_, num_nz)
    vecResize(self.value_, num_nz)
end

function HighsSparseMatrix:formatOk() return (self:isColwise() or self:isRowwise()) end

function HighsSparseMatrix:isRowwise() return self.format_ == kRowwise or self.format_ == kRowwisePartitioned end

function HighsSparseMatrix:isColwise() return self.format_ == kColwise end

function HighsSparseMatrix:numNz()
    if self.format_ == kColwise then
        return self.start_[self.num_col_]
    else
        return self.start_[self.num_row_]
    end
end

-- void range(double& min_value, double& max_value) const: both are passed in and returned
function HighsSparseMatrix:range(min_value, max_value)
    local value_ = self.value_
    for iEl = 0, self:numNz() - 1 do
        local value = math_abs(value_[iEl])
        min_value = stdmin(min_value, value)
        max_value = stdmax(max_value, value)
    end
    return min_value, max_value
end

function HighsSparseMatrix:setFormat(desired_format)
    if desired_format == kColwise then
        self:ensureColwise()
    else
        self:ensureRowwise()
    end
end

function HighsSparseMatrix:ensureColwise()
    -- If a change of format is needed, the result of oppositeFormat() is built
    -- in a temporary and move-assigned into *this, so no extra copy is made.
    if self:isColwise() then return end

    moveAssign(self, self:oppositeFormat())
end

function HighsSparseMatrix:ensureRowwise()
    -- If a change of format is needed, the result of oppositeFormat() is built
    -- in a temporary and move-assigned into *this, so no extra copy is made.
    if self:isRowwise() then return end

    moveAssign(self, self:oppositeFormat())
end

function HighsSparseMatrix:setEmptyColwise(num_col)
    self:clear()
    vecAssign(self.start_, num_col + 1, 0)
    self.num_col_ = num_col
    self.num_row_ = 0
end

function HighsSparseMatrix:addVec(num_nz, index, value, multiple)
    if multiple == nil then multiple = 1 end
    local num_vec = 0
    if self:isColwise() then
        num_vec = self.num_col_
    else
        num_vec = self.num_row_
    end
    for iEl = 0, num_nz - 1 do
        vecPush(self.index_, index[iEl])
        vecPush(self.value_, multiple * value[iEl])
    end
    vecPush(self.start_, self.start_[num_vec] + num_nz)
    if self:isColwise() then
        self.num_col_ = self.num_col_ + 1
    else
        self.num_row_ = self.num_row_ + 1
    end
end

function HighsSparseMatrix:addCols(new_cols, in_partition)
    local num_new_col = new_cols.num_col_
    local num_new_nz = new_cols:numNz()
    local new_matrix_start = new_cols.start_
    local new_matrix_index = new_cols.index_
    local new_matrix_value = new_cols.value_

    -- Adding columns to a row-wise partitioned matrix needs the
    -- partition information
    -- Cannot handle the row-wise partitioned case
    if num_new_col == 0 then
        -- No columns are being added, so check that no nonzeros are being
        -- added
        return
    end
    -- Adding a positive number of columns to a matrix
    local num_col = self.num_col_
    local num_row = self.num_row_
    local num_nz = self:numNz()

    -- If matrix is currently a standard row-wise matrix and there are
    -- more new nonzeros than current nonzeros so flip column-wise
    if self.format_ == kRowwise and num_new_nz > num_nz then self:ensureColwise() end

    -- Determine the new number of columns and nonzeros in the matrix
    local new_num_col = num_col + num_new_col
    local new_num_nz = num_nz + num_new_nz

    local start_, index_, value_ = self.start_, self.index_, self.value_
    if self:isColwise() then
        -- Matrix is column-wise
        vecResize(start_, new_num_col + 1)
        -- Append the starts of the new columns
        if num_new_nz ~= 0 then
            -- Nontrivial number of nonzeros being added, so use new_matrix_start
            for iNewCol = 0, num_new_col - 1 do start_[num_col + iNewCol] = num_nz + new_matrix_start[iNewCol] end
        else
            -- No nonzeros being added, so new_matrix_start may be null, but entries
            -- of zero are implied.
            for iNewCol = 0, num_new_col - 1 do start_[num_col + iNewCol] = num_nz end
        end
        start_[num_col + num_new_col] = new_num_nz
        -- Update the number of columns
        self.num_col_ = self.num_col_ + num_new_col
        -- If no nonzeros are being added then there's nothing else to do
        if num_new_nz <= 0 then return end
        -- Adding a non-trivial matrix: resize the column-wise matrix arrays
        -- accordingly
        vecResize(index_, new_num_nz)
        vecResize(value_, new_num_nz)
        -- Copy in the new indices and values
        for iEl = 0, num_new_nz - 1 do
            index_[num_nz + iEl] = new_matrix_index[iEl]
            value_[num_nz + iEl] = new_matrix_value[iEl]
        end
    else
        -- Matrix is row-wise
        if num_new_nz ~= 0 then
            -- Adding a positive number of nonzeros
            vecResize(index_, new_num_nz)
            vecResize(value_, new_num_nz)
            -- Determine the row lengths of the new columns being added
            local new_row_length = vecNew(num_row, 0)
            for iEl = 0, num_new_nz - 1 do
                new_row_length[new_matrix_index[iEl]] = new_row_length[new_matrix_index[iEl]] + 1
            end
            -- Now shift the indices and values to make space
            local entry_offset = num_new_nz
            local to_original_el = start_[num_row]
            start_[num_row] = new_num_nz
            for iRow = num_row - 1, 0, -1 do
                entry_offset = entry_offset - new_row_length[iRow]
                local from_original_el = start_[iRow]
                -- Can now use this new_row_length to store the start for the
                -- new entries
                new_row_length[iRow] = to_original_el + entry_offset
                for iEl = to_original_el - 1, from_original_el, -1 do
                    index_[iEl + entry_offset] = index_[iEl]
                    value_[iEl + entry_offset] = value_[iEl]
                end
                to_original_el = from_original_el
                start_[iRow] = entry_offset + from_original_el
            end
            -- Now insert the indices and values for the new columns
            for iCol = 0, num_new_col - 1 do
                for iEl = new_matrix_start[iCol], new_matrix_start[iCol + 1] - 1 do
                    local iRow = new_matrix_index[iEl]
                    index_[new_row_length[iRow]] = num_col + iCol
                    value_[new_row_length[iRow]] = new_matrix_value[iEl]
                    new_row_length[iRow] = new_row_length[iRow] + 1
                end
            end
        end
        -- Have to increase the number of columns, even if no nonzeros are being
        -- added
        self.num_col_ = self.num_col_ + num_new_col
    end
end

function HighsSparseMatrix:addRows(new_rows, in_partition)
    local num_new_row = new_rows.num_row_
    local num_new_nz = new_rows:numNz()
    local new_matrix_start = new_rows.start_
    local new_matrix_index = new_rows.index_
    local new_matrix_value = new_rows.value_

    -- Adding rows to a row-wise partitioned matrix needs the
    -- partition information
    local partitioned = self.format_ == kRowwisePartitioned
    if num_new_row == 0 then
        -- No rows are being added, so check that no nonzeros are being
        -- added
        return
    end
    -- Adding a positive number of rows to a matrix
    local num_col = self.num_col_
    local num_row = self.num_row_
    local num_nz = self:numNz()

    if self:isColwise() then
        -- Matrix is currently a standard col-wise matrix, so flip
        -- row-wise if there are more new nonzeros than current nonzeros
        if num_new_nz > num_nz then self:ensureRowwise() end
    end
    -- Determine the new number of rows and nonzeros in the matrix
    local new_num_nz = num_nz + num_new_nz
    local new_num_row = num_row + num_new_row

    local start_, index_, value_ = self.start_, self.index_, self.value_
    if self:isRowwise() then
        -- Matrix is row-wise
        vecResize(start_, new_num_row + 1)
        -- Append the starts of the new rows
        if num_new_nz ~= 0 then
            -- Nontrivial number of nonzeros being added, so use new_matrix_start
            for iNewRow = 0, num_new_row - 1 do start_[num_row + iNewRow] = num_nz + new_matrix_start[iNewRow] end
        else
            -- No nonzeros being added, so new_matrix_start may be NULL, but entries
            -- of zero are implied.
            for iNewRow = 0, num_new_row - 1 do start_[num_row + iNewRow] = num_nz end
        end
        start_[new_num_row] = new_num_nz
        if num_new_nz > 0 then
            -- Adding a non-trivial matrix: resize the matrix arrays accordingly
            vecResize(index_, new_num_nz)
            vecResize(value_, new_num_nz)
            -- Copy in the new indices and values
            if partitioned then
                -- Insert the entries in the partition
                -- (the C++ asserts that this is never reached)
                local p_end_ = self.p_end_
                for iNewRow = 0, num_new_row - 1 do
                    local iRow = num_row + iNewRow
                    for iNewEl = new_matrix_start[iNewRow], new_matrix_start[iNewRow + 1] - 1 do
                        local iCol = new_matrix_index[iNewEl]
                        if isSet(in_partition[iCol]) then
                            local iEl = start_[iRow]
                            index_[iEl] = new_matrix_index[iNewEl]
                            value_[iEl] = new_matrix_value[iNewEl]
                            start_[iRow] = start_[iRow] + 1
                        end
                    end
                end
                -- Use the incremented starts to initialise p_end, save these
                -- values and reset the starts
                local save_p_end = vecNew(num_new_row, 0)
                for iNewRow = 0, num_new_row - 1 do
                    local iRow = num_row + iNewRow
                    start_[iRow] = num_nz + new_matrix_start[iNewRow]
                    p_end_[iRow] = start_[iRow]
                    save_p_end[iNewRow] = p_end_[iRow]
                end
                -- Insert the entries not in the partition
                for iNewRow = 0, num_new_row - 1 do
                    local iRow = num_row + iNewRow
                    for iNewEl = new_matrix_start[iNewRow], new_matrix_start[iNewRow + 1] - 1 do
                        local iCol = new_matrix_index[iNewEl]
                        if not isSet(in_partition[iCol]) then
                            local iEl = p_end_[iRow]
                            index_[iEl] = new_matrix_index[iNewEl]
                            value_[iEl] = new_matrix_value[iNewEl]
                            p_end_[iRow] = p_end_[iRow] + 1
                        end
                    end
                end
                -- Reset p_end using the saved values
                for iNewRow = 0, num_new_row - 1 do p_end_[num_row + iNewRow] = save_p_end[iNewRow] end
            else
                for iNewEl = 0, num_new_nz - 1 do
                    index_[num_nz + iNewEl] = new_matrix_index[iNewEl]
                    value_[num_nz + iNewEl] = new_matrix_value[iNewEl]
                end
            end
        end
    else
        -- Storing the matrix column-wise, so have to insert the new rows
        if num_new_nz ~= 0 then
            local length = vecNew(num_col, 0)
            for iEl = 0, num_new_nz - 1 do length[new_matrix_index[iEl]] = length[new_matrix_index[iEl]] + 1 end
            -- Determine the new number of nonzeros and resize the column-wise matrix
            -- arrays
            vecResize(index_, new_num_nz)
            vecResize(value_, new_num_nz)
            -- Append the new rows
            -- Shift the existing columns to make space for the new entries
            local new_iEl = new_num_nz
            for iCol = num_col - 1, 0, -1 do
                local start_col_plus_1 = new_iEl
                new_iEl = new_iEl - length[iCol]
                for iEl = start_[iCol + 1] - 1, start_[iCol], -1 do
                    new_iEl = new_iEl - 1
                    index_[new_iEl] = index_[iEl]
                    value_[new_iEl] = value_[iEl]
                end
                start_[iCol + 1] = start_col_plus_1
            end
            -- Insert the new entries
            for iNewRow = 0, num_new_row - 1 do
                local first_el = new_matrix_start[iNewRow]
                local last_el = (iNewRow < num_new_row - 1) and new_matrix_start[iNewRow + 1] or num_new_nz
                for iEl = first_el, last_el - 1 do
                    local iCol = new_matrix_index[iEl]
                    new_iEl = start_[iCol + 1] - length[iCol]
                    length[iCol] = length[iCol] - 1
                    index_[new_iEl] = num_row + iNewRow
                    value_[new_iEl] = new_matrix_value[iEl]
                end
            end
        end
    end
    -- Update the number of rows
    self.num_row_ = self.num_row_ + num_new_row
end

-- void getCol(const HighsInt iCol, HighsInt& num_nz, HighsInt* index, double* value) const: returns num_nz
function HighsSparseMatrix:getCol(iCol, index, value)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local num_nz = 0
    if self:isColwise() then
        for iEl = start_[iCol], start_[iCol + 1] - 1 do
            index[num_nz] = index_[iEl]
            value[num_nz] = value_[iEl]
            num_nz = num_nz + 1
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                if index_[iEl] == iCol then
                    index[num_nz] = iRow
                    value[num_nz] = value_[iEl]
                    num_nz = num_nz + 1
                    break
                end
            end
        end
    end
    return num_nz
end

-- void getRow(const HighsInt iRow, HighsInt& num_nz, HighsInt* index, double* value) const: returns num_nz
function HighsSparseMatrix:getRow(iRow, index, value)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local num_nz = 0
    if self:isRowwise() then
        for iEl = start_[iRow], start_[iRow + 1] - 1 do
            index[num_nz] = index_[iEl]
            value[num_nz] = value_[iEl]
            num_nz = num_nz + 1
        end
    else
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                if index_[iEl] == iRow then
                    index[num_nz] = iCol
                    value[num_nz] = value_[iEl]
                    num_nz = num_nz + 1
                    break
                end
            end
        end
    end
    return num_nz
end

function HighsSparseMatrix:deleteCols(index_collection)
    -- Can't handle rowwise matrices yet
    local from_k, to_k = H.limits(index_collection)
    if from_k > to_k then return end

    local delete_from_col
    local delete_to_col
    local keep_from_col
    local keep_to_col = -1
    local current_set_entry = 0

    local start_, index_, value_ = self.start_, self.index_, self.value_
    local col_dim = self.num_col_
    local new_num_col = 0
    local new_num_nz = 0
    for k = from_k, to_k do
        delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry)
        if k == from_k then
            -- Account for the initial columns being kept
            new_num_col = delete_from_col
            new_num_nz = start_[delete_from_col]
        end
        -- Ensure that the starts of the deleted columns are zeroed to
        -- avoid redundant start information for columns whose indices
        -- aren't used after the deletion takes place. In particular, if
        -- all columns are deleted then something must be done to ensure
        -- that the matrix isn't magically recreated by increasing the
        -- number of columns from zero when there are no rows in the
        -- matrix.
        for col = delete_from_col, delete_to_col do start_[col] = 0 end
        -- Shift the starts - both in place and value - to account for the
        -- columns and nonzeros removed
        local keep_from_el = start_[keep_from_col]
        for col = keep_from_col, keep_to_col do
            start_[new_num_col] = new_num_nz + start_[col] - keep_from_el
            new_num_col = new_num_col + 1
        end
        for el = keep_from_el, start_[keep_to_col + 1] - 1 do
            index_[new_num_nz] = index_[el]
            value_[new_num_nz] = value_[el]
            new_num_nz = new_num_nz + 1
        end
        if keep_to_col >= col_dim - 1 then break end
    end
    -- Ensure that the start of the spurious last column is zeroed so
    -- that it doesn't give a positive number of matrix entries if the
    -- number of columns in the matrix is increased when there are no
    -- rows in the matrix.
    start_[self.num_col_] = 0
    start_[new_num_col] = new_num_nz
    vecResize(start_, new_num_col + 1)
    vecResize(index_, new_num_nz)
    vecResize(value_, new_num_nz)
    -- Update the number of columns
    self.num_col_ = new_num_col
end

function HighsSparseMatrix:deleteRows(index_collection)
    local from_k, to_k = H.limits(index_collection)
    if from_k > to_k then return end

    local delete_from_row
    local delete_to_row
    local keep_from_row
    local row_dim = self.num_row_
    local keep_to_row = -1
    local current_set_entry = 0

    -- Set up a row mask to indicate the new row index of kept rows and
    -- -1 for deleted rows so that the kept entries in the column-wise
    -- matrix can be identified and have their correct row index.
    local new_index = vecNew(self.num_row_, 0)
    local new_num_row = 0
    local mask = index_collection.is_mask_
    local row_mask = index_collection.mask_
    if not mask then
        keep_to_row = -1
        current_set_entry = 0
        for k = from_k, to_k do
            delete_from_row, delete_to_row, keep_from_row, keep_to_row, current_set_entry = H.updateOutInIndex(
                index_collection, delete_from_row, delete_to_row, keep_from_row, keep_to_row, current_set_entry)
            if k == from_k then
                -- Account for any initial rows being kept
                for row = 0, delete_from_row - 1 do
                    new_index[row] = new_num_row
                    new_num_row = new_num_row + 1
                end
            end
            for row = delete_from_row, delete_to_row do
                new_index[row] = -1
            end
            for row = keep_from_row, keep_to_row do
                new_index[row] = new_num_row
                new_num_row = new_num_row + 1
            end
            if keep_to_row >= row_dim - 1 then break end
        end
    else
        for row = 0, self.num_row_ - 1 do
            if isSet(row_mask[row]) then
                new_index[row] = -1
            else
                new_index[row] = new_num_row
                new_num_row = new_num_row + 1
            end
        end
    end
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local new_num_nz = 0
    for col = 0, self.num_col_ - 1 do
        local from_el = start_[col]
        start_[col] = new_num_nz
        for el = from_el, start_[col + 1] - 1 do
            local row = index_[el]
            local new_row = new_index[row]
            if new_row >= 0 then
                index_[new_num_nz] = new_row
                value_[new_num_nz] = value_[el]
                new_num_nz = new_num_nz + 1
            end
        end
    end
    start_[self.num_col_] = new_num_nz
    vecResize(start_, self.num_col_ + 1)
    vecResize(index_, new_num_nz)
    vecResize(value_, new_num_nz)
    -- Update the number of rows
    self.num_row_ = new_num_row
end

-- Used only in Highs::writeLocalModel but (ToDo) why can't this
-- used assess?
function HighsSparseMatrix:assessStart(log_options)
    -- Identify main dimensions
    local num_vec = self:numVec()
    local start_ = self.start_
    if start_[0] ~= 0 then return HighsStatus.kError end
    local num_nz = self:numNz()
    for iVec = 1, num_vec - 1 do
        if start_[iVec] < start_[iVec - 1] then return HighsStatus.kError end
        if start_[iVec] > num_nz then return HighsStatus.kError end
    end
    return HighsStatus.kOk
end

function HighsSparseMatrix:assessIndexBounds(log_options)
    -- Identify main dimensions
    local vec_dim = self:vecDim()
    local index_ = self.index_
    for iEl = 0, self:numNz() - 1 do
        if index_[iEl] < 0 or index_[iEl] >= vec_dim then return HighsStatus.kError end
    end
    return HighsStatus.kOk
end

function HighsSparseMatrix:numVec() return self:isColwise() and self.num_col_ or self.num_row_ end

function HighsSparseMatrix:vecDim() return self:isColwise() and self.num_row_ or self.num_col_ end

-- HighsStatus assess(const HighsOptions& options, const bool structure_only = false);
-- HighsStatus assess(const HighsLogOptions& log_options, const double small_matrix_value,
--                    const double large_matrix_value, const bool sum_duplicates,
--                    const std::string* col_names = nullptr, const std::string* row_names = nullptr);
function HighsSparseMatrix:assess(options, small_matrix_value, large_matrix_value, sum_duplicates, col_names,
                                  row_names)
    if type(small_matrix_value) ~= "number" then
        local structure_only = small_matrix_value
        sum_duplicates = false
        small_matrix_value = structure_only and 0 or options.small_matrix_value
        large_matrix_value = structure_only and kHighsInf or options.large_matrix_value
        return self:assess(options.log_options, small_matrix_value, large_matrix_value, sum_duplicates)
    end
    local log_options = options
    return H.assessMatrix(log_options, "HighsSparseMatrix", self.name_, self:vecDim(), self:numVec(),
        self.format_ == kRowwisePartitioned, self.start_, self.p_end_, self.index_, self.value_,
        small_matrix_value, large_matrix_value, sum_duplicates, col_names, row_names)
end

function HighsSparseMatrix:assessStructure(options) return self:assess(options, true) end

function HighsSparseMatrix:assessExtremeValues(name, options)
    -- Returns HighsStatus::kError if the matrix contains zeros or large
    -- values, and HighsStatus::kWarning if the matrix contains small
    -- nonzero values, otherwise returns HighsStatus::kOk
    local extreme, min_abs_value, max_abs_value = self:hasExtremeValues(options.small_matrix_value,
        options.large_matrix_value)
    if not extreme then return HighsStatus.kOk end
    local error_found = false
    local warning_found = false
    if min_abs_value <= options.small_matrix_value then
        warning_found = true
        error_found = min_abs_value == 0
    end
    if max_abs_value >= options.large_matrix_value then error_found = true end
    return error_found and HighsStatus.kError or HighsStatus.kWarning
end

-- bool hasExtremeValues(const double small_matrix_value, const double large_matrix_value,
--                       double& min_abs_value, double& max_abs_value) const:
-- returns the verdict, min_abs_value and max_abs_value
function HighsSparseMatrix:hasExtremeValues(small_matrix_value, large_matrix_value)
    local min_abs_value = kHighsInf
    local max_abs_value = 0
    local value_ = self.value_
    local num_values = value_.n
    for iX = 0, num_values - 1 do
        min_abs_value = stdmin(math_abs(value_[iX]), min_abs_value)
        max_abs_value = stdmax(math_abs(value_[iX]), max_abs_value)
    end
    if min_abs_value > small_matrix_value and max_abs_value < large_matrix_value then
        return false, min_abs_value, max_abs_value
    end
    return true, min_abs_value, max_abs_value
end

function HighsSparseMatrix:considerColScaling(max_scale_factor_exponent, col_scale)
    local log2 = math_log(2.0)
    local max_allow_scale = math_pow(2.0, max_scale_factor_exponent)
    local min_allow_scale = 1 / max_allow_scale

    local min_allow_col_scale = min_allow_scale
    local max_allow_col_scale = max_allow_scale

    local start_, value_ = self.start_, self.value_
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            local col_max_value = 0
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                col_max_value = stdmax(math_abs(value_[iEl]), col_max_value)
            end
            if col_max_value ~= 0 then
                local col_scale_value = 1 / col_max_value
                -- Convert the col scale factor to the nearest power of two, and
                -- ensure that it is not excessively large or small
                col_scale_value = math_pow(2.0, math_floor(math_log(col_scale_value) / log2 + 0.5))
                col_scale_value = stdmin(stdmax(min_allow_col_scale, col_scale_value), max_allow_col_scale)
                col_scale[iCol] = col_scale_value
                -- Scale the column
                for iEl = start_[iCol], start_[iCol + 1] - 1 do value_[iEl] = value_[iEl] * col_scale[iCol] end
            else
                -- Empty column
                col_scale[iCol] = 1
            end
        end
    else
        error("HighsSparseMatrix::considerColScaling: the matrix is not column-wise")
    end
end

function HighsSparseMatrix:considerRowScaling(max_scale_factor_exponent, row_scale)
    local log2 = math_log(2.0)
    local max_allow_scale = math_pow(2.0, max_scale_factor_exponent)
    local min_allow_scale = 1 / max_allow_scale

    local min_allow_row_scale = min_allow_scale
    local max_allow_row_scale = max_allow_scale

    local start_, value_ = self.start_, self.value_
    if self:isRowwise() then
        for iRow = 0, self.num_row_ - 1 do
            local row_max_value = 0
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                row_max_value = stdmax(math_abs(value_[iEl]), row_max_value)
            end
            if row_max_value ~= 0 then
                local row_scale_value = 1 / row_max_value
                -- Convert the row scale factor to the nearest power of two, and
                -- ensure that it is not excessively large or small
                row_scale_value = math_pow(2.0, math_floor(math_log(row_scale_value) / log2 + 0.5))
                row_scale_value = stdmin(stdmax(min_allow_row_scale, row_scale_value), max_allow_row_scale)
                row_scale[iRow] = row_scale_value
                -- Scale the row
                for iEl = start_[iRow], start_[iRow + 1] - 1 do value_[iEl] = value_[iEl] * row_scale[iRow] end
            else
                -- Empty row
                row_scale[iRow] = 1
            end
        end
    else
        error("HighsSparseMatrix::considerRowScaling: the matrix is not row-wise")
    end
end

function HighsSparseMatrix:scaleCol(col, colScale)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    if self:isColwise() then
        for iEl = start_[col], start_[col + 1] - 1 do value_[iEl] = value_[iEl] * colScale end
    else
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                if index_[iEl] == col then value_[iEl] = value_[iEl] * colScale end
            end
        end
    end
end

function HighsSparseMatrix:scaleRow(row, rowScale)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                if index_[iEl] == row then value_[iEl] = value_[iEl] * rowScale end
            end
        end
    else
        for iEl = start_[row], start_[row + 1] - 1 do value_[iEl] = value_[iEl] * rowScale end
    end
end

function HighsSparseMatrix:applyScale(scale)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local scale_col, scale_row = scale.col, scale.row
    -- (Hand-tuned: the scale of the outer loop's vector is read once per vector.)
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            local col_scale = scale_col[iCol]
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                local iRow = index_[iEl]
                value_[iEl] = value_[iEl] * (col_scale * scale_row[iRow])
            end
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            local row_scale = scale_row[iRow]
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                local iCol = index_[iEl]
                value_[iEl] = value_[iEl] * (scale_col[iCol] * row_scale)
            end
        end
    end
end

function HighsSparseMatrix:applyColScale(scale)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local scale_col = scale.col
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do value_[iEl] = value_[iEl] * scale_col[iCol] end
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do value_[iEl] = value_[iEl] * scale_col[index_[iEl]] end
        end
    end
end

function HighsSparseMatrix:applyRowScale(scale)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local scale_row = scale.row
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do value_[iEl] = value_[iEl] * scale_row[index_[iEl]] end
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do value_[iEl] = value_[iEl] * scale_row[iRow] end
        end
    end
end

function HighsSparseMatrix:unapplyScale(scale)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local scale_col, scale_row = scale.col, scale.row
    -- (Hand-tuned: the scale of the outer loop's vector is read once per vector.)
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            local col_scale = scale_col[iCol]
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                local iRow = index_[iEl]
                value_[iEl] = value_[iEl] / (col_scale * scale_row[iRow])
            end
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            local row_scale = scale_row[iRow]
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                local iCol = index_[iEl]
                value_[iEl] = value_[iEl] / (scale_col[iCol] * row_scale)
            end
        end
    end
end

function HighsSparseMatrix:createSlice(matrix, from_col, to_col)
    local num_row = matrix.num_row_
    local a_start = matrix.start_
    local a_index = matrix.index_
    local a_value = matrix.value_
    local slice_start = self.start_
    local slice_index = self.index_
    local slice_value = self.value_
    local slice_num_col = to_col + 1 - from_col
    local slice_num_nz = a_start[to_col + 1] - a_start[from_col]
    vecResize(slice_start, slice_num_col + 1)
    vecResize(slice_index, slice_num_nz)
    vecResize(slice_value, slice_num_nz)
    local from_col_start = a_start[from_col]
    for iCol = from_col, to_col do slice_start[iCol - from_col] = a_start[iCol] - from_col_start end
    slice_start[slice_num_col] = slice_num_nz
    for iEl = a_start[from_col], a_start[to_col + 1] - 1 do
        slice_index[iEl - from_col_start] = a_index[iEl]
        slice_value[iEl - from_col_start] = a_value[iEl]
    end
    self.num_col_ = slice_num_col
    self.num_row_ = num_row
    self.format_ = kColwise
end

function HighsSparseMatrix:createRowwise(matrix)
    local num_col = matrix.num_col_
    local num_row = matrix.num_row_
    local num_nz = matrix:numNz()
    local a_start = matrix.start_
    local a_index = matrix.index_
    local a_value = matrix.value_
    local ar_start = self.start_
    local ar_index = self.index_
    local ar_value = self.value_

    -- Use ar_end to compute lengths, which are then transformed into
    -- the ends of the inserted entries
    vecResize(ar_start, num_row + 1)
    local ar_end = vecNew(num_row, 0)
    -- Count the nonzeros in each row
    for iCol = 0, num_col - 1 do
        for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
            local iRow = a_index[iEl]
            ar_end[iRow] = ar_end[iRow] + 1
        end
    end
    -- Compute the starts and turn the lengths into ends
    ar_start[0] = 0
    for iRow = 0, num_row - 1 do
        ar_start[iRow + 1] = ar_start[iRow] + ar_end[iRow]
        ar_end[iRow] = ar_start[iRow]
    end
    vecResize(ar_index, num_nz)
    vecResize(ar_value, num_nz)
    -- Insert the entries
    for iCol = 0, num_col - 1 do
        if iCol % 128 == 127 then H.tick() end -- (the port's yield point)
        for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
            local iRow = a_index[iEl]
            local iToEl = ar_end[iRow]
            ar_end[iRow] = iToEl + 1
            ar_index[iToEl] = iCol
            ar_value[iToEl] = a_value[iEl]
        end
    end
    self.format_ = kRowwise
    self.num_col_ = num_col
    self.num_row_ = num_row
end

function HighsSparseMatrix:createColwise(matrix)
    local num_col = matrix.num_col_
    local num_row = matrix.num_row_
    local num_nz = matrix:numNz()
    local ar_start = matrix.start_
    local ar_index = matrix.index_
    local ar_value = matrix.value_
    local a_start = self.start_
    local a_index = self.index_
    local a_value = self.value_

    -- Use a_end to compute lengths, which are then transformed into
    -- the ends of the inserted entries
    vecResize(a_start, num_col + 1)
    local a_end = vecNew(num_col, 0)
    -- Count the nonzeros in each col
    for iRow = 0, num_row - 1 do
        for iEl = ar_start[iRow], ar_start[iRow + 1] - 1 do
            local iCol = ar_index[iEl]
            a_end[iCol] = a_end[iCol] + 1
        end
    end
    -- Compute the starts and turn the lengths into ends
    a_start[0] = 0
    for iCol = 0, num_col - 1 do
        a_start[iCol + 1] = a_start[iCol] + a_end[iCol]
        a_end[iCol] = a_start[iCol]
    end
    vecResize(a_index, num_nz)
    vecResize(a_value, num_nz)
    -- Insert the entries
    for iRow = 0, num_row - 1 do
        if iRow % 128 == 127 then H.tick() end -- (the port's yield point)
        for iEl = ar_start[iRow], ar_start[iRow + 1] - 1 do
            local iCol = ar_index[iEl]
            local iToEl = a_end[iCol]
            a_end[iCol] = iToEl + 1
            a_index[iToEl] = iRow
            a_value[iToEl] = ar_value[iEl]
        end
    end
    self.format_ = kColwise
    self.num_col_ = num_col
    self.num_row_ = num_row
end

function HighsSparseMatrix:alphaProductPlusY(alpha, x, y, transpose)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    if self:isColwise() then
        if transpose then
            for iCol = 0, self.num_col_ - 1 do
                for iEl = start_[iCol], start_[iCol + 1] - 1 do
                    y[iCol] = y[iCol] + alpha * value_[iEl] * x[index_[iEl]]
                end
            end
        else
            for iCol = 0, self.num_col_ - 1 do
                for iEl = start_[iCol], start_[iCol + 1] - 1 do
                    y[index_[iEl]] = y[index_[iEl]] + alpha * value_[iEl] * x[iCol]
                end
            end
        end
    else
        if transpose then
            for iRow = 0, self.num_row_ - 1 do
                for iEl = start_[iRow], start_[iRow + 1] - 1 do
                    y[index_[iEl]] = y[index_[iEl]] + alpha * value_[iEl] * x[iRow]
                end
            end
        else
            for iRow = 0, self.num_row_ - 1 do
                for iEl = start_[iRow], start_[iRow + 1] - 1 do
                    y[iRow] = y[iRow] + alpha * value_[iEl] * x[index_[iEl]]
                end
            end
        end
    end
end

function HighsSparseMatrix:product(result, row)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    vecAssign(result, self.num_row_, 0.0)
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                result[index_[iEl]] = result[index_[iEl]] + row[iCol] * value_[iEl]
            end
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                result[iRow] = result[iRow] + row[index_[iEl]] * value_[iEl]
            end
        end
    end
end

function HighsSparseMatrix:productTranspose(result, col)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    vecAssign(result, self.num_col_, 0.0)
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                result[iCol] = result[iCol] + col[index_[iEl]] * value_[iEl]
            end
        end
    else
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                result[index_[iEl]] = result[index_[iEl]] + col[iRow] * value_[iEl]
            end
        end
    end
end

-- In the quad precision products a HighsCDouble `value` is the pair of
-- locals (or of array entries) hi and lo, and `value += v` is written out:
--   x = v + hi; z = x - v; lo = lo + ((v - (x - z)) + (hi - z)); hi = x
function HighsSparseMatrix:productQuad(result, row, debug_report)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    vecAssign(result, self.num_row_, 0.0)
    if self:isColwise() then
        -- std::vector<HighsCDouble> value(this->num_row_, 0);
        local value_hi, value_lo = {}, {}
        for iRow = 0, self.num_row_ - 1 do
            value_hi[iRow] = 0.0
            value_lo[iRow] = 0.0
        end
        for iCol = 0, self.num_col_ - 1 do
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                local iRow = index_[iEl]
                local v = row[iCol] * value_[iEl]
                local hi = value_hi[iRow]
                local x = v + hi
                local z = x - v
                value_lo[iRow] = value_lo[iRow] + ((v - (x - z)) + (hi - z))
                value_hi[iRow] = x
            end
        end
        for iRow = 0, self.num_row_ - 1 do result[iRow] = value_hi[iRow] + value_lo[iRow] end
    else
        for iRow = 0, self.num_row_ - 1 do
            local hi, lo = 0.0, 0.0
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                local v = row[index_[iEl]] * value_[iEl]
                local x = v + hi
                local z = x - v
                lo = lo + ((v - (x - z)) + (hi - z))
                hi = x
            end
            result[iRow] = hi + lo
        end
    end
end

-- void productTransposeQuad(vector<double>& result_value, const vector<double>& x,
--                           const HighsInt debug_report = kDebugReportOff) const;
-- void productTransposeQuad(vector<double>& result_value, vector<HighsInt>& result_index, const HVector& x,
--                           const HighsInt debug_report = kDebugReportOff) const;
function HighsSparseMatrix:productTransposeQuad(result, row, column, debug_report)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    if type(column) == "table" then
        -- the overload for an HVector, with the indices of the nonzeros of the result
        local result_value, result_index = result, row
        local array = column.array
        if self:isColwise() then
            for iCol = 0, self.num_col_ - 1 do
                local hi, lo = 0.0, 0.0
                for iEl = start_[iCol], start_[iCol + 1] - 1 do
                    local v = array[index_[iEl]] * value_[iEl]
                    local x = v + hi
                    local z = x - v
                    lo = lo + ((v - (x - z)) + (hi - z))
                    hi = x
                end

                -- if (abs(value) - kHighsTiny > 0.0)
                local abs_hi, abs_lo = hi, lo
                if hi + lo < 0 then abs_hi, abs_lo = -hi, -lo end
                local x = abs_hi - kHighsTiny
                local z = x - abs_hi
                local diff_lo = (abs_hi - (x - z)) + (-kHighsTiny - z) + abs_lo
                if x + diff_lo > 0.0 then
                    vecPush(result_value, hi + lo)
                    vecPush(result_index, iCol)
                end
            end
        else
            local sum = sumNew(self.num_col_)
            for iRow = 0, self.num_row_ - 1 do
                local multiplier = array[iRow]
                for iEl = start_[iRow], start_[iRow + 1] - 1 do sumAdd(sum, index_[iEl], multiplier * value_[iEl]) end
            end

            sumCleanupTiny(sum)
            -- result_index = std::move(sum.nonzeroinds);
            local nonzeroinds = sum.nonzeroinds
            local result_num_nz = nonzeroinds.n
            for i = 0, result_num_nz - 1 do result_index[i] = nonzeroinds[i] end
            result_index.n = result_num_nz
            for i = 0, result_num_nz - 1 do
                local iCol = result_index[i]
                vecPush(result_value, sum.values_hi[iCol] + sum.values_lo[iCol])
            end
        end
        return
    end
    vecAssign(result, self.num_col_, 0.0)
    if self:isColwise() then
        for iCol = 0, self.num_col_ - 1 do
            local hi, lo = 0.0, 0.0
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                local v = row[index_[iEl]] * value_[iEl]
                local x = v + hi
                local z = x - v
                lo = lo + ((v - (x - z)) + (hi - z))
                hi = x
            end
            result[iCol] = hi + lo
        end
    else
        -- std::vector<HighsCDouble> value(this->num_col_, 0);
        local value_hi, value_lo = {}, {}
        for iCol = 0, self.num_col_ - 1 do
            value_hi[iCol] = 0.0
            value_lo[iCol] = 0.0
        end
        for iRow = 0, self.num_row_ - 1 do
            for iEl = start_[iRow], start_[iRow + 1] - 1 do
                local iCol = index_[iEl]
                local v = row[iRow] * value_[iEl]
                local hi = value_hi[iCol]
                local x = v + hi
                local z = x - v
                value_lo[iCol] = value_lo[iCol] + ((v - (x - z)) + (hi - z))
                value_hi[iCol] = x
            end
        end
        for iCol = 0, self.num_col_ - 1 do result[iCol] = value_hi[iCol] + value_lo[iCol] end
    end
end

-- Methods for PRICE, including the creation and updating of the
-- partitioned row-wise matrix
function HighsSparseMatrix:createRowwisePartitioned(matrix, in_partition)
    local all_in_partition = in_partition == nil

    local num_col = matrix.num_col_
    local num_row = matrix.num_row_
    local num_nz = matrix:numNz()
    local a_start = matrix.start_
    local a_index = matrix.index_
    local a_value = matrix.value_
    local ar_start = self.start_
    local ar_p_end = self.p_end_
    local ar_index = self.index_
    local ar_value = self.value_

    -- Use ar_p_end and ar_end to compute lengths, which are then transformed into
    -- the p_ends and ends of the inserted entries
    vecResize(ar_start, num_row + 1)
    vecAssign(ar_p_end, num_row, 0)
    local ar_end = vecNew(num_row, 0)
    -- Count the nonzeros of nonbasic and basic columns in each row
    for iCol = 0, num_col - 1 do
        if iCol % 128 == 127 then H.tick() end -- (the port's yield point)
        if all_in_partition or isSet(in_partition[iCol]) then
            for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
                local iRow = a_index[iEl]
                ar_p_end[iRow] = ar_p_end[iRow] + 1
            end
        else
            for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
                local iRow = a_index[iEl]
                ar_end[iRow] = ar_end[iRow] + 1
            end
        end
    end
    -- Compute the starts and turn the lengths into ends
    ar_start[0] = 0
    for iRow = 0, num_row - 1 do ar_start[iRow + 1] = ar_start[iRow] + ar_p_end[iRow] + ar_end[iRow] end
    for iRow = 0, num_row - 1 do
        ar_end[iRow] = ar_start[iRow] + ar_p_end[iRow]
        ar_p_end[iRow] = ar_start[iRow]
    end
    -- Insert the entries
    vecResize(ar_index, num_nz)
    vecResize(ar_value, num_nz)
    for iCol = 0, num_col - 1 do
        if iCol % 128 == 127 then H.tick() end -- (the port's yield point)
        if all_in_partition or isSet(in_partition[iCol]) then
            for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
                local iRow = a_index[iEl]
                local iToEl = ar_p_end[iRow]
                ar_p_end[iRow] = iToEl + 1
                ar_index[iToEl] = iCol
                ar_value[iToEl] = a_value[iEl]
            end
        else
            for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
                local iRow = a_index[iEl]
                local iToEl = ar_end[iRow]
                ar_end[iRow] = iToEl + 1
                ar_index[iToEl] = iCol
                ar_value[iToEl] = a_value[iEl]
            end
        end
    end
    self.format_ = kRowwisePartitioned
    self.num_col_ = num_col
    self.num_row_ = num_row
end

function HighsSparseMatrix:debugPartitionOk(in_partition)
    local start_, p_end_, index_ = self.start_, self.p_end_, self.index_
    local ok = true
    for iRow = 0, self.num_row_ - 1 do
        for iEl = start_[iRow], p_end_[iRow] - 1 do
            if not isSet(in_partition[index_[iEl]]) then
                ok = false
                break
            end
        end
        if not ok then break end
        for iEl = p_end_[iRow], start_[iRow + 1] - 1 do
            if isSet(in_partition[index_[iEl]]) then
                ok = false
                break
            end
        end
        if not ok then break end
    end
    return ok
end

function HighsSparseMatrix:priceByColumn(quad_precision, result, column, debug_report)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local column_array = column.array
    local result_array, result_index = result.array, result.index
    -- (Hand-tuned: result.count is held in a local.)
    local result_count = 0
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
    for iCol = 0, self.num_col_ - 1 do
        if iCol % 256 == 255 then H.tick() end -- (the port's yield point)
        local value = 0
        if quad_precision then
            local hi, lo = 0.0, 0.0
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                local v = column_array[index_[iEl]] * value_[iEl]
                local x = v + hi
                local z = x - v
                lo = lo + ((v - (x - z)) + (hi - z))
                hi = x
            end
            value = hi + lo
        else
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                value = value + column_array[index_[iEl]] * value_[iEl]
            end
        end
        if value > kHighsTiny or value < kMinusHighsTiny then
            result_array[iCol] = value
            result_index[result_count] = iCol
            result_count = result_count + 1
        end
    end
    result.count = result_count
end

function HighsSparseMatrix:priceByRow(quad_precision, result, column, debug_report)
    -- Vanilla hyper-sparse row-wise PRICE. Set up parameters so that
    -- priceByRowWithSwitch runs as vanilla hyper-sparse PRICE
    -- Expected density always forces hyper-sparse PRICE
    local expected_density = -kHighsInf
    -- Always start from first index of column
    local from_index = 0
    -- Never switch to standard row-wise PRICE
    local switch_density = kHighsInf
    self:priceByRowWithSwitch(quad_precision, result, column, expected_density, from_index, switch_density)
end

-- void priceByRowDenseResult(std::vector<double>& result, const HVector& column, const HighsInt from_index,
--                            const HighsInt debug_report = kDebugReportOff) const
local function priceByRowDenseResult(self, result, column, from_index)
    -- Assumes that result is zeroed beforehand - in case continuing
    -- priceByRow after switch from sparse
    local start_, p_end_, index_, value_ = self.start_, self.p_end_, self.index_, self.value_
    local column_index, column_array = column.index, column.array
    local partitioned = self.format_ == kRowwisePartitioned
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
    for ix = from_index, column.count - 1 do
        if ix % 32 == 31 then H.tick() end -- (the port's yield point)
        local iRow = column_index[ix]
        local multiplier = column_array[iRow]
        -- Determine whether p_end_ or the next start_ should be used to end the
        -- loop
        local to_iEl
        if partitioned then
            to_iEl = p_end_[iRow]
        else
            to_iEl = start_[iRow + 1]
        end
        for iEl = start_[iRow], to_iEl - 1 do
            local iCol = index_[iEl]
            local value0 = result[iCol]
            local value1 = value0 + multiplier * value_[iEl]
            result[iCol] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
        end
    end
end

-- void priceByRowDenseResult(std::vector<HighsCDouble>& result, const HVector& column,
--                            const HighsInt from_index, const HighsInt debug_report = kDebugReportOff) const:
-- the result is the pair of arrays result_hi, result_lo
local function priceByRowDenseResultQuad(self, result_hi, result_lo, column, from_index)
    -- Assumes that result is zeroed beforehand - in case continuing
    -- priceByRow after switch from sparse
    local start_, p_end_, index_, value_ = self.start_, self.p_end_, self.index_, self.value_
    local column_index, column_array = column.index, column.array
    local partitioned = self.format_ == kRowwisePartitioned
    for ix = from_index, column.count - 1 do
        if ix % 32 == 31 then H.tick() end -- (the port's yield point)
        local iRow = column_index[ix]
        local multiplier = column_array[iRow]
        -- Determine whether p_end_ or the next start_ should be used to end the
        -- loop
        local to_iEl
        if partitioned then
            to_iEl = p_end_[iRow]
        else
            to_iEl = start_[iRow + 1]
        end
        for iEl = start_[iRow], to_iEl - 1 do
            local iCol = index_[iEl]
            -- HighsCDouble value1 = value0 + multiplier * this->value_[iEl];
            local v = multiplier * value_[iEl]
            local hi = result_hi[iCol]
            local x = hi + v
            local z = x - hi
            local lo = ((hi - (x - z)) + (v - z)) + result_lo[iCol]
            if math_abs(x + lo) < kHighsTiny then
                result_hi[iCol], result_lo[iCol] = kHighsZero, 0.0
            else
                result_hi[iCol], result_lo[iCol] = x, lo
            end
        end
    end
end

function HighsSparseMatrix:priceByRowWithSwitch(quad_precision, result, column, expected_density, from_index,
                                                switch_density, debug_report)
    local start_, p_end_, index_, value_ = self.start_, self.p_end_, self.index_, self.value_
    local num_col_ = self.num_col_
    local column_index, column_array = column.index, column.array
    local result_array, result_index = result.array, result.index
    local partitioned = self.format_ == kRowwisePartitioned
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loops)
    -- todo @Julian: Setting up the sparse vector sum is equivalent to calling
    -- HVector::setup() I think there should instead be overloads where the result
    -- vector is of type HVectorQuad for the future and not the boolean parameter
    -- quad_precision. Then the buffer can be maintained similar to row_ap.
    --
    -- (Hand-tuned: the sum is made only when quad_precision, the one case that uses it; the C++
    -- object is empty otherwise. result.count is held in a local while hyper-sparse PRICE runs.)
    local sum = quad_precision and sumNew(num_col_) or nil
    -- (Continue) hyper-sparse row-wise PRICE with possible switches to
    -- standard row-wise PRICE either immediately based on historical
    -- density or during hyper-sparse PRICE if there is too much fill-in
    local next_index = from_index
    -- Possibly don't perform hyper-sparse PRICE based on historical density
    --
    -- Ensure that result was set up for this number of columns, and
    -- that result.index is still of correct size
    if expected_density <= kHyperPriceDensity then
        local inv_num_col = 1.0 / num_col_
        local result_count = result.count
        for ix = next_index, column.count - 1 do
            if ix % 32 == 31 then H.tick() end -- (the port's yield point)
            local iRow = column_index[ix]
            -- Determine whether p_end_ or the next start_ ends the loop
            local to_iEl
            if partitioned then
                to_iEl = p_end_[iRow]
            else
                to_iEl = start_[iRow + 1]
            end
            -- Possibly switch to standard row-wise price
            local row_num_nz = to_iEl - start_[iRow]
            local local_density = (1.0 * result_count) * inv_num_col
            local switch_to_dense = result_count + row_num_nz >= num_col_ or local_density > switch_density
            if switch_to_dense then break end
            local multiplier = column_array[iRow]
            if multiplier ~= 0 then
                if quad_precision then
                    for iEl = start_[iRow], to_iEl - 1 do sumAdd(sum, index_[iEl], multiplier * value_[iEl]) end
                else
                    for iEl = start_[iRow], to_iEl - 1 do
                        local iCol = index_[iEl]
                        local value0 = result_array[iCol]
                        local value1 = value0 + multiplier * value_[iEl]
                        if value0 == 0 then
                            result_index[result_count] = iCol
                            result_count = result_count + 1
                        end
                        result_array[iCol] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or
                            value1
                    end
                end
            end
            next_index = ix + 1
        end
        result.count = result_count
    end
    if quad_precision then sumCleanupTiny(sum) end
    if next_index < column.count then
        -- PRICE is not complete: finish without maintaining nonzeros of result
        if quad_precision then
            -- std::vector<HighsCDouble> result_array = std::move(sum.values);
            local quad_hi, quad_lo = sum.values_hi, sum.values_lo
            priceByRowDenseResultQuad(self, quad_hi, quad_lo, column, next_index)
            -- Determine indices of nonzeros in result
            result.count = 0
            for iCol = 0, num_col_ - 1 do
                if iCol % 512 == 511 then H.tick() end -- (the port's yield point)
                local value1 = quad_hi[iCol] + quad_lo[iCol]
                if math_abs(value1) < kHighsTiny then
                    result_array[iCol] = 0
                else
                    result_array[iCol] = value1
                    result_index[result.count] = iCol
                    result.count = result.count + 1
                end
            end
        else
            priceByRowDenseResult(self, result_array, column, next_index)
            -- Determine indices of nonzeros in result
            local result_count = 0
            for iCol = 0, num_col_ - 1 do
                if iCol % 512 == 511 then H.tick() end -- (the port's yield point)
                local value1 = result_array[iCol]
                if value1 < kHighsTiny and value1 > kMinusHighsTiny then
                    result_array[iCol] = 0
                else
                    result_index[result_count] = iCol
                    result_count = result_count + 1
                end
            end
            result.count = result_count
        end
    else
        if quad_precision then
            -- HVector result should have result.index of size this->num_col_
            -- by virtue of result.setup. However, it will generally lose
            -- this property by virtue of the following move
            result.index = sum.nonzeroinds
            local result_num_nz = result.index.n
            -- Restore the size of result.index
            vecResize(result.index, num_col_)
            result.count = result_num_nz
            for i = 0, result_num_nz - 1 do
                local iRow = result.index[i]
                result_array[iRow] = sum.values_hi[iRow] + sum.values_lo[iRow]
            end
        else
            -- PRICE is complete maintaining nonzeros of result
            -- Remove small values
            result:tight()
        end
    end
end

function HighsSparseMatrix:update(var_in, var_out, matrix)
    local start_, p_end_, index_, value_ = self.start_, self.p_end_, self.index_, self.value_
    if var_in < self.num_col_ then
        for iEl = matrix.start_[var_in], matrix.start_[var_in + 1] - 1 do
            local iRow = matrix.index_[iEl]
            local iFind = start_[iRow]
            p_end_[iRow] = p_end_[iRow] - 1
            local iSwap = p_end_[iRow]
            while index_[iFind] ~= var_in do iFind = iFind + 1 end
            -- todo @ Julian : this assert can fail
            index_[iFind], index_[iSwap] = index_[iSwap], index_[iFind]
            value_[iFind], value_[iSwap] = value_[iSwap], value_[iFind]
        end
    end

    if var_out < self.num_col_ then
        for iEl = matrix.start_[var_out], matrix.start_[var_out + 1] - 1 do
            local iRow = matrix.index_[iEl]
            local iFind = p_end_[iRow]
            local iSwap = p_end_[iRow]
            p_end_[iRow] = p_end_[iRow] + 1
            while index_[iFind] ~= var_out do iFind = iFind + 1 end
            index_[iFind], index_[iSwap] = index_[iSwap], index_[iFind]
            value_[iFind], value_[iSwap] = value_[iSwap], value_[iFind]
        end
    end
end

-- double computeDot(const HVector& column, const HighsInt use_col) const { return computeDot(column.array, use_col); }
-- double computeDot(const std::vector<double>& array, const HighsInt use_col) const;
function HighsSparseMatrix:computeDot(array, use_col)
    if array.array ~= nil then array = array.array end
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local result = 0
    if use_col < self.num_col_ then
        for iEl = start_[use_col], start_[use_col + 1] - 1 do result = result + array[index_[iEl]] * value_[iEl] end
    else
        result = array[use_col - self.num_col_]
    end
    return result
end

function HighsSparseMatrix:collectAj(column, use_col, multiplier)
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local column_array, column_index = column.array, column.index
    if use_col < self.num_col_ then
        -- (Hand-tuned: column.count is held in a local.)
        local column_count = column.count
        for iEl = start_[use_col], start_[use_col + 1] - 1 do
            local iRow = index_[iEl]
            local value0 = column_array[iRow]
            local value1 = value0 + multiplier * value_[iEl]
            if value0 == 0 then
                column_index[column_count] = iRow
                column_count = column_count + 1
            end
            column_array[iRow] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
        end
        column.count = column_count
    else
        local iRow = use_col - self.num_col_
        local value0 = column_array[iRow]
        local value1 = value0 + multiplier
        if value0 == 0 then
            column_index[column.count] = iRow
            column.count = column.count + 1
        end
        column_array[iRow] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
    end
end

function HighsSparseMatrix:oppositeFormat()
    -- Given a matrix A, doing
    --    HighsSparseMatrix B = A.oppositeFormat();
    -- is more efficient than doing
    --    HighsSparseMatrix B = A;
    --    B.ensureRowwise();
    -- because the latter requires a copy (B = A) and an internal copy in
    -- ensureRowWise(). Similarly for ensureColwise.

    local T = HighsSparseMatrix.new()

    local colwise = self:isColwise()
    local num_major = colwise and self.num_col_ or self.num_row_
    local num_minor = colwise and self.num_row_ or self.num_col_

    T.format_ = colwise and kRowwise or kColwise
    T.num_row_ = self.num_row_
    T.num_col_ = self.num_col_
    T.p_end_ = vecCopy(self.p_end_)

    H.highsSparseTranspose(num_minor, num_major, self.start_, self.index_, self.value_, T.start_, T.index_, T.value_)

    return T
end

function HighsSparseMatrix:getRowwise()
    -- To get a row-wise copy B of A, calling
    --    HighsSparseMatrix B = A;
    --    B.ensureRowwise();
    -- makes one copy if A is already rowwise and two otherwise (one is hidden
    -- inside ensureRowwise).
    -- Calling
    --    HighsSparseMatrix B = A.getRowwise();
    -- makes one copy if A is already rowwise; otherwise the rowwise matrix is
    -- built by oppositeFormat() directly into B, with no additional copy (the
    -- return value is elided, or at worst moved).
    if self:isRowwise() then return self:copy() end
    return self:oppositeFormat()
end

function HighsSparseMatrix:getColwise()
    if self:isColwise() then return self:copy() end
    return self:oppositeFormat()
end

function HighsSparseMatrix:legalDimensions(log_options)
    return H.legalMatrixDimensions(log_options, "HighsSparseMatrix", self.name_, self:numVec(),
        self.format_ == kRowwisePartitioned, self.start_, self.p_end_, self.index_, self.value_)
end

function HighsSparseMatrix:trimDimensions(log_options)
    return H.trimMatrixDimensions(log_options, "HighsSparseMatrix", self.name_, self:numVec(),
        self.format_ == kRowwisePartitioned, self.start_, self.p_end_, self.index_, self.value_)
end
