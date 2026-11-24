-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/sparse_matrix.cc and sparse_matrix.h, HiGHS 1.16.0. MIT licence.
--
-- Sparse matrix in CSC format.
--
-- Calling conventions of this file:
--   SparseMatrix.new(), .new(nrow, ncol), .new(nrow, ncol, min_capacity)
--   A:end_(j)                 end(j) (end is a word of Lua); begin(j) keeps its name
--   A:index(pos), A:value(pos)      by value; by reference the arrays are written directly:
--   A.rowidx_[pos], A.values_[pos], A.colptr_[j]   (also A:rowidx(), A:values(), A:colptr())
--   A:qindex(pos), A:qvalue(pos)    likewise A.rowidx_queue_, A.values_queue_
--   A:assign(B), A:copy()     the copy assignment and the copy constructor
--   A:LoadFromArrays(nrow, ncol, Abegin, Aend, Ai, Ax, Aend_offset)
--                             Aend_offset: Aend[j] is read at Aend[Aend_offset + j]
--                             (for the pointer Ap+1 of the original)
--   H.Ipx.Transpose(A) returns the transpose; H.Ipx.Transpose(A, AT) fills AT
--   H.Ipx.Onenorm, H.Ipx.Infnorm   of a SparseMatrix or of a vector
--   H.Ipx.TriangularSolve(A, x, trans, uplo, unitdiag)   trans and uplo strings,
--                             unitdiag a number (nonzero) as in C
--   diag (double*) may be nil
-- Needs ipx_internal and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable, getmetatable = setmetatable, getmetatable
local abs = math.abs
local table_sort = table.sort
local vec, vecNew, vecResize, vecPush, vecClear, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecPush, H.vecClear,
    H.vecCopy
local max = Ipx.max

local SparseMatrix = {}
SparseMatrix.__index = SparseMatrix
Ipx.SparseMatrix = SparseMatrix

function SparseMatrix.new(nrow, ncol, min_capacity)
    local self = setmetatable({
        nrow_ = 0,
        colptr_ = vec(),
        rowidx_ = vec(),
        values_ = vec(),
        rowidx_queue_ = vec(),
        values_queue_ = vec(),
    }, SparseMatrix)
    self:resize(nrow or 0, ncol or 0, min_capacity or 0)
    return self
end

function SparseMatrix:assign(other)
    self.nrow_ = other.nrow_
    self.colptr_ = vecCopy(other.colptr_)
    self.rowidx_ = vecCopy(other.rowidx_)
    self.values_ = vecCopy(other.values_)
    self.rowidx_queue_ = vecCopy(other.rowidx_queue_)
    self.values_queue_ = vecCopy(other.values_queue_)
    return self
end

function SparseMatrix:copy() return setmetatable({}, SparseMatrix):assign(self) end

function SparseMatrix:rows() return self.nrow_ end
function SparseMatrix:cols() return self.colptr_.n - 1 end

-- entries(): # entries in the matrix; entries(j): # entries in column j
function SparseMatrix:entries(j)
    local colptr_ = self.colptr_
    if j == nil then return colptr_[colptr_.n - 1] end
    return colptr_[j + 1] - colptr_[j]
end

-- Maximum # entries that can be stored in the matrix.
function SparseMatrix:capacity() return self.rowidx_.n end

-- Increases capacity if necessary such that capacity() >= min_capacity.
-- Matrix remains unchanged, pointers are invalidated.
function SparseMatrix:reserve(min_capacity)
    if min_capacity > self:capacity() then
        vecResize(self.rowidx_, min_capacity, 0)
        vecResize(self.values_, min_capacity, 0.0)
    end
end

-- Changes matrix dimensions. Matrix becomes empty, pointers are
-- invalidated.
function SparseMatrix:resize(nrow, ncol, min_capacity)
    min_capacity = min_capacity or 0
    self.nrow_ = nrow
    local colptr_ = self.colptr_
    colptr_.n = ncol + 1
    for j = 0, ncol do colptr_[j] = 0 end
    vecResize(self.rowidx_, min_capacity, 0)
    self.rowidx_.n = min_capacity
    vecResize(self.values_, min_capacity, 0.0)
    self.values_.n = min_capacity
end

-- Identical to resize(0,0).
function SparseMatrix:clear() self:resize(0, 0) end

-- Builds matrix from data in compressed column format. The matrix data must
-- be valid (no duplicates, no out of range indices, no inf/nan values);
-- this is not checked. The row indices in the input matrix need not be
-- sorted, but those in the output matrix will be.
function SparseMatrix:LoadFromArrays(nrow, ncol, Abegin, Aend, Ai, Ax, Aend_offset)
    local off = Aend_offset or 0
    local nz = 0
    for j = 0, ncol - 1 do nz = nz + Aend[off + j] - Abegin[j] end
    self:resize(nrow, ncol, nz)
    local colptr_, rowidx_, values_ = self.colptr_, self.rowidx_, self.values_
    local put = 0
    for j = 0, ncol - 1 do
        colptr_[j] = put
        for p = Abegin[j], Aend[off + j] - 1 do
            if Ax[p] ~= 0.0 then
                rowidx_[put] = Ai[p]
                values_[put] = Ax[p]
                put = put + 1
            end
        end
    end
    colptr_[ncol] = put
    self:SortIndices()
end

function SparseMatrix:begin(j) return self.colptr_[j] end
function SparseMatrix:end_(j) return self.colptr_[j + 1] end

-- Accesses entry at position @pos by value.
function SparseMatrix:index(pos) return self.rowidx_[pos] end
function SparseMatrix:value(pos) return self.values_[pos] end

-- Accesses underlying arrays.
function SparseMatrix:colptr() return self.colptr_ end
function SparseMatrix:rowidx() return self.rowidx_ end
function SparseMatrix:values() return self.values_ end

-- Stores the entries in each column in increasing order of index.
function SparseMatrix:SortIndices()
    if self:IsSorted() then return end
    local colptr_, rowidx_, values_ = self.colptr_, self.rowidx_, self.values_
    local work_index, work_value = {}, {}
    local order = {}
    for j = 0, self:cols() - 1 do
        local nz = 0 -- # entries in column j
        for k = #order, 1, -1 do order[k] = nil end
        for p = colptr_[j], colptr_[j + 1] - 1 do
            nz = nz + 1
            work_index[nz] = rowidx_[p]
            work_value[nz] = values_[p]
            order[nz] = nz
        end
        -- pdqsort of (index, value) pairs
        table_sort(order, function(a, b)
            local ia, ib = work_index[a], work_index[b]
            if ia ~= ib then return ia < ib end
            return work_value[a] < work_value[b]
        end)
        local k = 1
        for p = colptr_[j], colptr_[j + 1] - 1 do
            rowidx_[p] = work_index[order[k]]
            values_[p] = work_value[order[k]]
            k = k + 1
        end
    end
end

-- The following methods provide a queue for adding new columns to the
-- matrix. Entries in the queue are not part of the matrix (so do not
-- contribute to entries()).

-- Appends an entry to the end of the queue.
function SparseMatrix:push_back(i, x)
    vecPush(self.rowidx_queue_, i)
    vecPush(self.values_queue_, x)
end

-- Returns # entries in the queue.
function SparseMatrix:queue_size() return self.rowidx_queue_.n end

-- Accesses entry at position @pos in the queue by value.
function SparseMatrix:qindex(pos) return self.rowidx_queue_[pos] end
function SparseMatrix:qvalue(pos) return self.values_queue_[pos] end

-- Makes new column from queue. The queue becomes empty and cols()
-- increases by 1.
function SparseMatrix:add_column()
    local nz = self:entries()
    local qsize = self:queue_size()
    local nznew = nz + qsize
    self:reserve(nznew)
    local rowidx_, values_ = self.rowidx_, self.values_
    local rowidx_queue_, values_queue_ = self.rowidx_queue_, self.values_queue_
    for k = 0, qsize - 1 do
        rowidx_[nz + k] = rowidx_queue_[k]
        values_[nz + k] = values_queue_[k]
    end
    vecPush(self.colptr_, nznew)
    self:clear_queue()
end

-- Discards queue.
function SparseMatrix:clear_queue()
    vecClear(self.rowidx_queue_)
    vecClear(self.values_queue_)
end

-- Returns true if row indices are sorted.
function SparseMatrix:IsSorted()
    local colptr_, rowidx_ = self.colptr_, self.rowidx_
    for j = 0, self:cols() - 1 do
        for p = colptr_[j], colptr_[j + 1] - 2 do
            if rowidx_[p] > rowidx_[p + 1] then return false end
        end
    end
    return true
end

-- Resizes @AT as necessary and fills with the tranpose of A. Without AT,
-- builds and returns the transpose of A.
function Ipx.Transpose(A, AT)
    if AT == nil then
        AT = SparseMatrix.new()
        Ipx.Transpose(A, AT)
        return AT
    end
    local m = A:rows()
    local n = A:cols()
    local nz = A:entries()
    AT:resize(n, m, nz)
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_

    -- Compute row counts of A in workspace.
    local work = vecNew(m, 0)
    for p = 0, nz - 1 do
        local i = Ai[p]
        work[i] = work[i] + 1
    end

    -- Set column pointers for AT.
    local ATp = AT.colptr_
    local sum = 0
    for i = 0, m - 1 do
        ATp[i] = sum
        sum = sum + work[i]
        work[i] = ATp[i]
    end
    ATp[m] = sum

    -- Fill AT with one column of A at a time.
    -- work[i] is the next free slot in column i of AT.
    local ATi, ATx = AT.rowidx_, AT.values_
    for j = 0, n - 1 do
        for p = Ap[j], Ap[j + 1] - 1 do
            local i = Ai[p]
            local put = work[i]
            work[i] = put + 1
            ATi[put] = j
            ATx[put] = Ax[p]
        end
    end
end

-- Returns a copy of A[:,cols].
function Ipx.CopyColumns(A, cols)
    local A2 = SparseMatrix.new(A:rows(), 0)
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    for k = 0, cols.n - 1 do
        local j = cols[k]
        for p = Ap[j], Ap[j + 1] - 1 do A2:push_back(Ai[p], Ax[p]) end
        A2:add_column()
    end
    return A2
end

-- Permutes rows in place so that row i becomes row perm[i].
function Ipx.PermuteRows(A, perm)
    local Ai = A.rowidx_
    for p = 0, A:entries() - 1 do Ai[p] = perm[Ai[p]] end
end

-- Multiplies column j by s.
function Ipx.ScaleColumn(A, j, s)
    local Ax = A.values_
    for p = A.colptr_[j], A.colptr_[j + 1] - 1 do Ax[p] = Ax[p] * s end
end

-- Removes diagonal entries from A. If @diag is not NULL, then it must be an
-- array of dimension A.cols() that holds the diagonal of A on return. Diagonal
-- entries that are not present in A are set to zero in @diag. Returns the #
-- entries removed from A.
function Ipx.RemoveDiagonal(A, diag)
    local ncol = A:cols()
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    local get = 0
    local put = 0
    for j = 0, ncol - 1 do
        if diag then diag[j] = 0.0 end -- if no diagonal entry in column j
        Ap[j] = put
        while get < Ap[j + 1] do
            if Ai[get] == j then
                if diag then diag[j] = Ax[get] end
            else
                Ai[put] = Ai[get]
                Ax[put] = Ax[get]
                put = put + 1
            end
            get = get + 1
        end
    end
    Ap[ncol] = put
    return get - put
end

-- Returns dot(A[:,j], rhs).
local function DotColumn(A, j, rhs)
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    local d = 0.0
    for p = Ap[j], Ap[j + 1] - 1 do d = d + rhs[Ai[p]] * Ax[p] end
    return d
end
Ipx.DotColumn = DotColumn

-- Updates lhs := lhs + alpha * A[:,j].
local function ScatterColumn(A, j, alpha, lhs)
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    for p = Ap[j], Ap[j + 1] - 1 do
        local i = Ai[p]
        lhs[i] = lhs[i] + alpha * Ax[p]
    end
end
Ipx.ScatterColumn = ScatterColumn

-- Updates lhs := lhs + alpha*A*rhs or lhs := lhs + alpha*A'*rhs.
-- @trans: 't' or 'T' for transposed product.
function Ipx.MultiplyAdd(A, rhs, alpha, lhs, trans)
    local n = A:cols()
    if trans == "t" or trans == "T" then
        for j = 0, n - 1 do lhs[j] = lhs[j] + alpha * DotColumn(A, j, rhs) end
    else
        for j = 0, n - 1 do ScatterColumn(A, j, alpha * rhs[j], lhs) end
    end
end

-- Updates lhs := lhs + A*A'*rhs or lhs := lhs + A*D*D*A'*rhs,
-- where D is diagonal matrix if @D != NULL.
function Ipx.AddNormalProduct(A, D, rhs, lhs)
    local n = A:cols()
    for j = 0, n - 1 do
        local temp = DotColumn(A, j, rhs)
        if D then temp = temp * (D[j] * D[j]) end
        ScatterColumn(A, j, temp, lhs)
    end
end

-- Triangular solve with sparse matrix.
-- @x: right-hand side on entry, left-hand side on return.
-- @trans: 't' or 'T' for transposed system.
-- @uplo: must have *uplo == 'u' or *uplo == 'U' if A is upper triangular;
--        otherwise A is lower triangular.
-- @unitdiag: nonzero if A has a unit diagonal that is not stored.
-- Returns the # nonzeros in the solution.
local function TriangularSolve(A, x, trans, uplo, unitdiag)
    local unit = unitdiag ~= 0 and unitdiag ~= false
    local ncol = A:cols()
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    local nz = 0
    local upper = uplo:sub(1, 1) == "u" or uplo:sub(1, 1) == "U"
    if trans == "t" or trans == "T" then
        if upper then
            -- transposed solve with upper triangular matrix
            for i = 0, ncol - 1 do
                local begin = Ap[i]
                local end_ = Ap[i + 1] - (unit and 0 or 1)
                local d = 0.0
                for p = begin, end_ - 1 do d = d + x[Ai[p]] * Ax[p] end
                x[i] = x[i] - d
                if not unit then x[i] = x[i] / Ax[end_] end
                if x[i] ~= 0.0 then nz = nz + 1 end
            end
        else
            -- transposed solve with lower triangular matrix
            for i = ncol - 1, 0, -1 do
                local begin = Ap[i] + (unit and 0 or 1)
                local end_ = Ap[i + 1]
                local d = 0.0
                for p = begin, end_ - 1 do d = d + x[Ai[p]] * Ax[p] end
                x[i] = x[i] - d
                if not unit then x[i] = x[i] / Ax[begin - 1] end
                if x[i] ~= 0.0 then nz = nz + 1 end
            end
        end
    else
        if upper then
            -- forward solve with upper triangular matrix
            for j = ncol - 1, 0, -1 do
                local begin = Ap[j]
                local end_ = Ap[j + 1] - (unit and 0 or 1)
                if not unit then x[j] = x[j] / Ax[end_] end
                local temp = x[j]
                if temp ~= 0.0 then
                    for p = begin, end_ - 1 do
                        local i = Ai[p]
                        x[i] = x[i] - Ax[p] * temp
                    end
                    nz = nz + 1
                end
            end
        else
            -- forward solve with lower triangular matrix
            for j = 0, ncol - 1 do
                local begin = Ap[j] + (unit and 0 or 1)
                local end_ = Ap[j + 1]
                if not unit then x[j] = x[j] / Ax[begin - 1] end
                local temp = x[j]
                if temp ~= 0.0 then
                    for p = begin, end_ - 1 do
                        local i = Ai[p]
                        x[i] = x[i] - Ax[p] * temp
                    end
                    nz = nz + 1
                end
            end
        end
    end
    return nz
end
Ipx.TriangularSolve = TriangularSolve

-- Solves (L*U) x = x.
-- L unit lower triangular, stored without diagonal.
-- U upper triangular, diagonal element at end of column.
function Ipx.ForwardSolve(L, U, x)
    TriangularSolve(L, x, "n", "lower", 1)
    TriangularSolve(U, x, "n", "upper", 0)
end

-- Solves (L*U)' x = x.
function Ipx.BackwardSolve(L, U, x)
    TriangularSolve(U, x, "t", "upper", 0)
    TriangularSolve(L, x, "t", "lower", 1)
end

-- Returns the 1-norm and infinity-norm of A.
local function MatrixOnenorm(A)
    local Ap, Ax = A.colptr_, A.values_
    local norm = 0.0
    for j = 0, A:cols() - 1 do
        local colsum = 0.0
        for p = Ap[j], Ap[j + 1] - 1 do colsum = colsum + abs(Ax[p]) end
        norm = max(norm, colsum)
    end
    return norm
end

local VectorOnenorm, VectorInfnorm = Ipx.VectorOnenorm, Ipx.VectorInfnorm

local function MatrixInfnorm(A)
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_
    local rowsum = vecNew(A:rows(), 0.0)
    for j = 0, A:cols() - 1 do
        for p = Ap[j], Ap[j + 1] - 1 do
            local i = Ai[p]
            rowsum[i] = rowsum[i] + abs(Ax[p])
        end
    end
    return VectorInfnorm(rowsum)
end

function Ipx.Onenorm(x)
    if getmetatable(x) == SparseMatrix then return MatrixOnenorm(x) end
    return VectorOnenorm(x)
end

function Ipx.Infnorm(x)
    if getmetatable(x) == SparseMatrix then return MatrixInfnorm(x) end
    return VectorInfnorm(x)
end

-- Estimates the 1-norm of inverse(A).
-- @A must be square and lower or upper triangular.
function Ipx.NormestInverse(A, uplo, unitdiag)
    local unit = unitdiag ~= 0 and unitdiag ~= false
    local m = A:rows()
    local x = vecNew(m, 0.0)
    local Ap, Ai, Ax = A.colptr_, A.rowidx_, A.values_

    -- Solve A'x=b, where the entries of b are +/-1 chosen dynamically to make x
    -- large.
    if uplo:sub(1, 1) == "u" or uplo:sub(1, 1) == "U" then
        for j = 0, m - 1 do
            local begin = Ap[j]
            local end_ = Ap[j + 1]
            if not unit then end_ = end_ - 1 end
            local temp = 0.0
            for p = begin, end_ - 1 do temp = temp - x[Ai[p]] * Ax[p] end
            temp = temp + (temp >= 0.0 and 1.0 or -1.0) -- choose b[j] = 1 or b[j] = -1
            if not unit then temp = temp / Ax[end_] end
            x[j] = temp
        end
    else
        for j = m - 1, 0, -1 do
            local begin = Ap[j]
            local end_ = Ap[j + 1]
            if not unit then begin = begin + 1 end
            local temp = 0.0
            for p = begin, end_ - 1 do temp = temp - x[Ai[p]] * Ax[p] end
            temp = temp + (temp >= 0.0 and 1.0 or -1.0) -- choose b[j] = 1 or b[j] = -1
            if not unit then temp = temp / Ax[begin - 1] end
            x[j] = temp
        end
    end
    local x1norm = VectorOnenorm(x)
    local xinfnorm = VectorInfnorm(x)

    -- Solve Ay=x, solution overwrites x.
    TriangularSolve(A, x, "n", uplo, unitdiag)
    local y1norm = VectorOnenorm(x)

    return max(y1norm / x1norm, xinfnorm)
end
