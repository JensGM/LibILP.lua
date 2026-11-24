-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/matrix.hpp, HiGHS 1.16.0. MIT licence.
--
-- MatrixBase: a column-wise sparse matrix (start, index, value, vectors of
-- src/util/HighsVec.lua), or a Hessian given by an oracle (oracle_, a
-- HessianOracle of lp_data/HStruct.lua). Matrix: a MatrixBase (mat) with its
-- transpose, made when first asked for (t()).
--
-- Calling conventions of this file:
--   MatrixBase.new(), m:copy() (the copy constructor and assignment)
--   num_entries = m:getColumn(iCol, index, value)      (HighsInt& num_entries is returned)
--   m:mat_vec(other, target) and m:mat_vec(other) (a new vector), told apart by target
--   m:vec_mat(idx, val, nnz), m:vec_mat(other, target), m:vec_mat(other), told apart by their arguments
--   m:extractcol(col, target) and m:extractcol(col)
--   Matrix.new(nr, nc), Matrix.new(m, needstran) (from a MatrixBase), matrix:copy()
--   matrix:append(vec), matrix:append(idx, val, nnz), matrix:append(num_nz, index, value): the
--   first is told by its QpVector, the last by its leading number
--
-- `assert` is dropped (PORTING.md). Where HiGHS computes an oracle's answer
-- only to assert that it agrees with the explicit matrix (testOracle()), the
-- call is kept and its answer unused, as in a build without asserts.
-- callLog and report print nothing in HiGHS (callLog returns first) or here.
local H = LibILP.highs

local vec, vecNew, vecPush, vecCopy, vecClear = H.vec, H.vecNew, H.vecPush, H.vecCopy, H.vecClear
local abs = math.abs
local type, getmetatable, setmetatable = type, getmetatable, setmetatable

local function newOracle()
    return H.HessianOracle.new()
end

-- The struct copy of a HessianOracle
local function copyOracle(oracle)
    local copy = H.HessianOracle.new()
    copy.dim_ = oracle.dim_
    copy.multiplier_ = oracle.multiplier_
    copy.shift_ = oracle.shift_
    copy.call_ = oracle.call_
    copy.data_ = oracle.data_
    return copy
end

local MatrixBase = {}
MatrixBase.__index = MatrixBase
H.MatrixBase = MatrixBase

function MatrixBase.new()
    return setmetatable({
        num_row = 0, -- (uninitialised in HiGHS)
        num_col = 0,
        start = vec(),
        index = vec(),
        value = vec(),
        oracle_ = newOracle(),
    }, MatrixBase)
end

function MatrixBase:copy()
    return setmetatable({
        num_row = self.num_row,
        num_col = self.num_col,
        start = vecCopy(self.start),
        index = vecCopy(self.index),
        value = vecCopy(self.value),
        oracle_ = copyOracle(self.oracle_),
    }, MatrixBase)
end

function MatrixBase:clear()
    self.num_row = 0
    self.num_col = 0
    vecClear(self.start)
    vecClear(self.index)
    vecClear(self.value)
    self.oracle_:clear()
end

function MatrixBase:isOracle() return self.oracle_.call_ ~= nil end

function MatrixBase:testOracle() return self.num_col > 0 and self:isOracle() end

function MatrixBase:doubleRelEqual(v_check, v_true)
    local rel_v = abs(v_check - v_true) / (1.0 + abs(v_true))
    return rel_v < 1e-5
end

function MatrixBase:doubleVectorRelEqual(v_check, v_true)
    for iRow = 0, self.num_col - 1 do
        if not self:doubleRelEqual(v_check[iRow], v_true[iRow]) then return false end
    end
    return true
end

function MatrixBase:intVectorEqual(v_check, v_true)
    for iRow = 0, self.num_col - 1 do
        if v_check[iRow] ~= v_true[iRow] then return false end
    end
    return true
end

function MatrixBase:packedVectorRelEqual(v_check_num_entries, v_check_index, v_check_value, v_true_num_entries,
                                         v_true_index, v_true_value)
    if v_check_num_entries ~= v_true_num_entries then return false end
    local v_check = vecNew(self.num_col, 0)
    local v_true = vecNew(self.num_col, 0)
    for iX = 0, v_true_num_entries - 1 do
        v_check[v_check_index[iX]] = v_check_value[iX]
        v_true[v_true_index[iX]] = v_true_value[iX]
    end
    return self:scatteredVectorRelEqual(v_check_num_entries, v_check_index, v_check, v_true_num_entries,
        v_true_index, v_true)
end

function MatrixBase:scatteredVectorRelEqual(v_check_num_entries, v_check_index, v_check_value, v_true_num_entries,
                                            v_true_index, v_true_value)
    if v_check_num_entries ~= v_true_num_entries then return false end
    local v_check = vecNew(self.num_col, -1)
    local v_true = vecNew(self.num_col, -1)
    for iX = 0, v_true_num_entries - 1 do
        local check_row = v_check_index[iX]
        if v_check[check_row] ~= -1 then return false end
        v_true[v_true_index[iX]] = v_true_index[iX]
        v_check[check_row] = v_check_index[iX]
    end
    return self:intVectorEqual(v_check, v_true) and self:doubleVectorRelEqual(v_check_value, v_true_value)
end

function MatrixBase:callLog(message, id)
    return
end

function MatrixBase:diagonal(iCol)
    local diagonal_value = 0
    if self.num_col > 0 then
        local start, index, value = self.start, self.index, self.value
        for iEl = start[iCol], start[iCol + 1] - 1 do
            if index[iEl] == iCol then
                diagonal_value = value[iEl]
                break
            end
        end
    end
    if self:isOracle() then
        self:callLog("MatrixBase::diagonal", iCol)
        local oracle_diagonal_value = self.oracle_:diagonal(iCol)
        -- (assert that it agrees with diagonal_value when testOracle())
        return oracle_diagonal_value
    end
    return diagonal_value
end

-- void getColumn(const HighsInt iCol, HighsInt& num_entries, HighsInt* index, double* value):
-- returns num_entries (0 where HiGHS leaves it unset: no explicit matrix and no oracle)
function MatrixBase:getColumn(iCol, index, value)
    local num_entries = 0
    if self.num_col > 0 then
        num_entries = 0
        local start = self.start
        for iEl = start[iCol], start[iCol + 1] - 1 do
            index[num_entries] = self.index[iEl]
            value[num_entries] = self.value[iEl]
            num_entries = num_entries + 1
        end
    end
    if self:isOracle() then
        self:callLog("MatrixBase::getColumn", iCol)
        if self:testOracle() then
            local oracle_index = vecNew(self.oracle_.dim_, 0)
            local oracle_value = vecNew(self.oracle_.dim_, 0)
            local oracle_num_entries = self.oracle_:getPackedColumn(iCol, oracle_index, oracle_value)
            -- (assert that it agrees with the explicit column)
        else
            num_entries = self.oracle_:getPackedColumn(iCol, index, value)
        end
        return num_entries
    end
    return num_entries
end

-- QpVector& mat_vec(const QpVector& other, QpVector& target) const
-- QpVector mat_vec(const QpVector& other)
function MatrixBase:mat_vec(other, target)
    if target then return self:mat_vec_seq(other, target) end
    -- Check to see whether this is needed for a Hessian oracle
    local dim = self:isOracle() and self.oracle_.dim_ or self.num_row
    local result = H.QpVector.new(dim)
    self:mat_vec(other, result)
    return result
end

function MatrixBase:mat_vec_seq(other, target)
    target:reset()
    local target_value = target.value
    if self.num_col > 0 then
        local start, index, value = self.start, self.index, self.value
        local other_index, other_value = other.index, other.value
        for i = 0, other.num_nz - 1 do
            local col = other_index[i]
            for idx = start[col], start[col + 1] - 1 do
                local row = index[idx]
                target_value[row] = target_value[row] + value[idx] * other_value[col]
            end
        end
    end
    if self:isOracle() then
        self:callLog("MatrixBase::mat_vec_seq")
        -- product packs values in other, which yields nullptr
        -- if other.num_nz = 0, and then assert in the oracle, so just
        -- return target - which is correct since it's zero
        if other.num_nz == 0 then return target end
        -- Need local copy of dim_ since mat_vec_seq is const
        local dim = self.oracle_.dim_
        if self:testOracle() then
            local oracle_value = vecNew(dim, 0)
            self.oracle_:product(other.num_nz, other.index, other.value, oracle_value)
            -- (assert that it agrees with target.value)
        else
            self.oracle_:product(other.num_nz, other.index, other.value, target.value)
        end
    end
    target:resparsify()
    return target
end

-- QpVector vec_mat(HighsInt* idx, double* val, HighsInt nnz)
-- QpVector& vec_mat(const QpVector& other, QpVector& target) const
-- QpVector vec_mat(const QpVector& other) const
function MatrixBase:vec_mat(a1, a2, a3)
    if a3 ~= nil then
        local idx, val, nnz = a1, a2, a3
        -- Check to see whether this is needed for a Hessian oracle
        local dim = self:isOracle() and self.oracle_.dim_ or self.num_col
        local result = H.QpVector.new(dim)
        local start, index, value = self.start, self.index, self.value
        for i = 0, self.num_col - 1 do
            local dot = 0.0
            -- (a commented-out merge of the two index lists in HiGHS)
            for j = start[i], start[i + 1] - 1 do
                -- does the vector have an entry for index index[j]?
                local other_value = 0.0
                for k = 0, nnz - 1 do
                    if idx[k] == index[j] then
                        other_value = val[k]
                        break
                    end
                end
                dot = dot + other_value * value[j]
            end
            if dot ~= 0.0 then
                result.value[i] = dot
                result.index[result.num_nz] = i
                result.num_nz = result.num_nz + 1
            end
        end
        return result
    end
    local other, target = a1, a2
    if target then return self:vec_mat_1(other, target) end
    -- Check to see whether this is needed for a Hessian oracle
    local dim = self:isOracle() and self.oracle_.dim_ or self.num_col
    local result = H.QpVector.new(dim)
    return self:vec_mat(other, result)
end

function MatrixBase:vec_mat_1(other, target)
    target:reset()
    if other.num_nz == 0 then return target end
    if self.num_col > 0 then
        local start, index, value = self.start, self.index, self.value
        local other_value, target_value = other.value, target.value
        for col = 0, self.num_col - 1 do
            local dot = 0.0
            for j = start[col], start[col + 1] - 1 do
                dot = dot + other_value[index[j]] * value[j]
            end
            target_value[col] = dot
        end
    end
    if self:isOracle() then
        self:callLog("MatrixBase::vec_mat_1")
        local target_dim = other.dim
        if self:testOracle() then
            local dim = self.oracle_.dim_
            local oracle_value = vecNew(dim, 0)
            self.oracle_:product(other.num_nz, other.index, other.value, oracle_value)
            -- (assert that it agrees with target.value)
        else
            self.oracle_:product(other.num_nz, other.index, other.value, target.value)
        end
    end
    target:resparsify()
    return target
end

-- computes this * mat, where "this" is a transposed matrix
function MatrixBase:tran_mat_(other)
    -- Check to see whether this is needed for a Hessian oracle
    local res = MatrixBase.new()
    res.num_row = self.num_col
    res.num_col = other.num_col

    vecPush(res.start, 0)
    local buffer_col = H.QpVector.new(other.num_row)
    local buffer_col_res = H.QpVector.new(self.num_col)
    for r = 0, other.num_col - 1 do
        other:extractcol(r, buffer_col)

        self:vec_mat(buffer_col, buffer_col_res)
        for i = 0, buffer_col_res.num_nz - 1 do
            vecPush(res.index, buffer_col_res.index[i])
            vecPush(res.value, buffer_col_res.value[buffer_col_res.index[i]])
        end
        vecPush(res.start, res.start[r] + buffer_col_res.num_nz)
    end

    return res
end

-- QpVector& extractcol(HighsInt col, QpVector& target) const
-- QpVector extractcol(HighsInt col) const
function MatrixBase:extractcol(col, target)
    if not target then
        -- Check to see whether this is needed for a Hessian oracle
        local dim = self:isOracle() and self.oracle_.dim_ or self.num_row
        local res = H.QpVector.new(dim)
        return self:extractcol(col, res)
    end
    local row_dim = self:isOracle() and self.oracle_.dim_ or self.num_row
    local col_dim = self:isOracle() and self.oracle_.dim_ or self.num_col
    target:reset()

    if col >= col_dim then
        target.index[0] = col - self.num_col
        target.value[col - self.num_col] = 1.0
        target.num_nz = 1
    else
        if self.num_col > 0 then
            local start, index, value = self.start, self.index, self.value
            local target_index, target_value = target.index, target.value
            for i = 0, start[col + 1] - start[col] - 1 do
                target_index[i] = index[start[col] + i]
                target_value[target_index[i]] = value[start[col] + i]
            end
            target.num_nz = start[col + 1] - start[col]
        end
        if self:isOracle() then
            self:callLog("MatrixBase::extractcol")
            if self:testOracle() then
                local oracle_index = vecNew(self.oracle_.dim_, 0)
                local oracle_value = vecNew(self.oracle_.dim_, 0)
                local oracle_num_entries = self.oracle_:getScatteredColumn(col, oracle_index, oracle_value)
                -- (assert that it agrees with target)
            end
            target.num_nz = self.oracle_:getScatteredColumn(col, target.index, target.value)
        end
    end

    return target
end

function MatrixBase:numNz()
    if self:isOracle() then
        local nnz = 0
        local oracle = self.oracle_
        for iCol = 0, oracle.dim_ - 1 do
            for iRow = 0, iCol - 1 do
                if oracle:entry(iRow, iCol) ~= 0 then nnz = nnz + 2 end
            end
            if oracle:entry(iCol, iCol) ~= 0 then nnz = nnz + 1 end
        end
        return nnz
    else
        return self.start[self.num_col]
    end
end

function MatrixBase:isDiagonal()
    if self:isOracle() then
        local oracle = self.oracle_
        for iCol = 0, oracle.dim_ - 1 do
            for iRow = 0, iCol - 1 do
                if oracle:entry(iRow, iCol) ~= 0 then return false end
            end
        end
        return true
    end
    -- Only relevant if matrix is square
    return self:numNz() == self.num_col
end

local Matrix = {}
Matrix.__index = Matrix
H.Matrix = Matrix

-- Matrix(HighsInt nr, HighsInt nc)
-- Matrix(const MatrixBase& m, bool needstran)
function Matrix.new(nr, nc)
    local self = setmetatable({
        tran = MatrixBase.new(),
        has_transpose = false,
        mat = MatrixBase.new(),
    }, Matrix)
    if type(nr) == "table" then
        local m = nr
        self.mat = m:copy()
        -- if (needstran) {
        --    transpose();
        -- }
        return self
    end
    self.mat.num_row = nr
    self.mat.num_col = nc
    return self
end

function Matrix:copy()
    return setmetatable({
        tran = self.tran:copy(),
        has_transpose = self.has_transpose,
        mat = self.mat:copy(),
    }, Matrix)
end

function Matrix:transpose()
    -- Check to see whether this is needed for a Hessian oracle
    if not self.has_transpose then
        local mat, tran = self.mat, self.tran
        local row_indices = {}
        local row_values = {}
        for row = 0, mat.num_row - 1 do
            row_indices[row] = vec()
            row_values[row] = vec()
        end

        for col = 0, mat.num_col - 1 do
            for entry = mat.start[col], mat.start[col + 1] - 1 do
                local row = mat.index[entry]
                local val = mat.value[entry]
                vecPush(row_indices[row], col)
                vecPush(row_values[row], val)
            end
        end
        vecClear(tran.start)
        vecClear(tran.index)
        vecClear(tran.value)

        vecPush(tran.start, 0)
        for row = 0, mat.num_row - 1 do
            local indices, values = row_indices[row], row_values[row]
            for k = 0, indices.n - 1 do
                vecPush(tran.index, indices[k])
                vecPush(tran.value, values[k])
            end

            vecPush(tran.start, tran.start[row] + indices.n)
        end

        tran.num_col = mat.num_row
        tran.num_row = mat.num_col
    end
end

-- void append(const QpVector& vec)
-- void append(HighsInt* idx, double* val, HighsInt nnz)
-- void append(HighsInt num_nz, HighsInt* index, double* value)
function Matrix:append(a1, a2, a3)
    -- Check to see whether this is needed for a Hessian oracle
    local mat = self.mat
    if mat.num_col == 0 and mat.start.n == 0 then
        vecPush(mat.start, 0)
    end
    local nnz
    if getmetatable(a1) == H.QpVector then
        local v = a1
        for i = 0, v.num_nz - 1 do
            vecPush(mat.index, v.index[i])
            vecPush(mat.value, v.value[v.index[i]])
        end
        nnz = v.num_nz
    else
        local idx, val
        if type(a1) == "number" then
            nnz, idx, val = a1, a2, a3
        else
            idx, val, nnz = a1, a2, a3
        end
        for i = 0, nnz - 1 do
            vecPush(mat.index, idx[i])
            vecPush(mat.value, val[i])
        end
    end
    vecPush(mat.start, mat.start[mat.num_col] + nnz)
    mat.num_col = mat.num_col + 1
    self.has_transpose = false
end

function Matrix:dropcol(col)
    -- Check to see whether this is needed for a Hessian oracle
    local mat = self.mat
    self.has_transpose = false

    -- erase [start[col], start[col + 1]) from index and value
    local from, to = mat.start[col], mat.start[col + 1]
    local removed = to - from
    local index, value = mat.index, mat.value
    for k = to, index.n - 1 do
        index[k - removed] = index[k]
        value[k - removed] = value[k]
    end
    for k = index.n - removed, index.n - 1 do
        index[k] = nil
        value[k] = nil
    end
    index.n = index.n - removed
    value.n = value.n - removed

    local num_elements_in_col = mat.start[col + 1] - mat.start[col]
    while col < mat.num_col do
        mat.start[col] = mat.start[col + 1] - num_elements_in_col
        col = col + 1
    end
    H.vecPop(mat.start)
    mat.num_col = mat.num_col - 1
end

function Matrix:t()
    if not self.has_transpose then
        self:transpose()
        self.has_transpose = true
    end
    return self.tran
end

function Matrix:mat_mat(other)
    local res = Matrix.new(self.mat.num_row, 0)

    local buffer = H.QpVector.new(other.mat.num_row)
    local buffer2 = H.QpVector.new(self.mat.num_col)
    for col = 0, other.mat.num_col - 1 do
        res:append(self:vec_mat(other.mat:extractcol(col, buffer), buffer2))
    end

    return res
end

function Matrix:tran_mat(other)
    -- Check to see whether this is needed for a Hessian oracle
    local res = Matrix.new(self.mat.num_col, 0)

    local buffer = H.QpVector.new(other.mat.num_row)
    local buffer2 = H.QpVector.new(self.mat.num_row)
    for col = 0, other.mat.num_col - 1 do
        res:append(self:mat_vec(other.mat:extractcol(col, buffer), buffer2))
    end
    return res
end

-- QpVector& mat_vec(const QpVector& other, QpVector& target)
-- QpVector mat_vec(const QpVector& other)
function Matrix:mat_vec(other, target) return self.mat:mat_vec(other, target) end

-- QpVector vec_mat(const QpVector& other) const
-- QpVector& vec_mat(const QpVector& other, QpVector& target) const
-- QpVector vec_mat(HighsInt* index, double* value, HighsInt num_nz)
function Matrix:vec_mat(a1, a2, a3) return self.mat:vec_mat(a1, a2, a3) end

-- (prints the matrix in HiGHS; the port has no output)
function Matrix:report(name) end
