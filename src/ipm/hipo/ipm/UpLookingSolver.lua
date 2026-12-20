-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/UpLookingSolver.cpp and UpLookingSolver.h, HiGHS 1.16.0. MIT licence.
--
-- Up-looking factorisation
-- Based on Tim Davis "Direct Methods for Sparse Linear Systems", cholmod, qdldl
--
-- Hipo.UpLookingSolver.new(kkt, info, data, regul, model), a LinearSolver
-- (ipm/LinearSolver). ptr_, rows_ and val_ are the KktMatrix's own vectors of
-- the matrix in use (AS or NE), held as in C++ by reference.
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local vec, vecNew, vecAssign, vecResize, vecCopy = H.vec, H.vecNew, H.vecAssign, H.vecResize, H.vecCopy

local UpLookingSolver = setmetatable({}, { __index = Hipo.LinearSolver })
UpLookingSolver.__index = UpLookingSolver
Hipo.UpLookingSolver = UpLookingSolver

function UpLookingSolver.new(kkt, info, data, regul, model)
    local ptr_ = kkt:isNE() and kkt.ptrNE or kkt.ptrAS
    return setmetatable({
        valid_ = false,
        kkt_ = kkt,

        -- reference to matrix that is actually used (AS or NE)
        ptr_ = ptr_,
        rows_ = kkt:isNE() and kkt.rowsNE or kkt.rowsAS,
        val_ = kkt:isNE() and kkt.valNE or kkt.valAS,

        n_ = ptr_.n - 1,

        ptrL_ = vec(),
        rowsL_ = vec(),
        valL_ = vec(),

        regularisation_ = vec(),
        signs_ = vec(),

        reg_threshold_ = 1e-13,
        reg_value_ = 2e-7,

        parent_ = vec(),
        flops_ = 0,

        as_buffer_ = vec(),

        info_ = info,
        data_ = data,
        regul_ = regul,
        model_ = model,
    }, UpLookingSolver)
end

function UpLookingSolver:clear() self.valid_ = false end
function UpLookingSolver:flops() return self.flops_ end
function UpLookingSolver:spops() return 0 end
function UpLookingSolver:nz() return self.valL_.n end
function UpLookingSolver:type() return Hipo.kUpLookingType end

function UpLookingSolver:etreeAndCounts(ptr, rows, colcount)
    -- compute elimination tree and column counts
    local n_ = self.n_
    local parent_ = self.parent_
    vecAssign(parent_, n_, -1)
    vecAssign(colcount, n_, 1)
    local ancestor = vecNew(n_, 0)

    for col = 0, n_ - 1 do
        ancestor[col] = col
        for el = ptr[col], ptr[col + 1] - 1 do
            local row = rows[el]
            while ancestor[row] ~= col do
                if parent_[row] < 0 then parent_[row] = col end
                colcount[row] = colcount[row] + 1
                ancestor[row] = col
                row = parent_[row]
            end
        end
    end
end

function UpLookingSolver:setup()
    -- KktMatrix stores lower triangle, unpermuted.
    -- Transform it into upper triangle and permute it.
    local n_ = self.n_
    local ptrT, rowsT = vecNew(self.ptr_.n, 0), vecNew(self.rows_.n, 0)
    Hipo.transpose(self.ptr_, self.rows_, ptrT, rowsT)
    local empty_val = vec()
    Hipo.permuteSym(self.kkt_:iperm(), ptrT, rowsT, empty_val, false)

    local colcount = vec()
    self:etreeAndCounts(ptrT, rowsT, colcount)

    local nzL = 0
    self.flops_ = 0.0
    for k = 0, colcount.n - 1 do
        local i = colcount[k]
        nzL = nzL + i
        self.flops_ = self.flops_ + (i - 1) * (i - 1)
    end

    vecResize(self.ptrL_, n_ + 1)
    vecResize(self.rowsL_, nzL)
    vecResize(self.valL_, nzL)

    Hipo.counts2Ptr(n_, self.ptrL_, colcount)

    vecAssign(self.regularisation_, n_, 0.0)

    local signs_ = self.signs_
    vecAssign(signs_, n_, 1)
    if self.kkt_:isAS() then
        for i = 0, self.model_:A().num_col_ - 1 do signs_[i] = -1 end
    end
    Hipo.permuteVectorInverse(signs_, self.kkt_:iperm())

    return Hipo.kOk
end

function UpLookingSolver:factor(ptr, rows, val)
    -- Up-looking factorisation.
    -- It computes L one row at a time.
    -- If the first k rows have been computed, then we already have a
    -- factorisation of M(1:k,1:k) = LDL^T (in Matlab notation). The next row of L
    -- is [l^T 1], the next element of D is d, and the next row of M is [b^T a]:
    --
    -- [ L   ] [D  ] [L^T l] = [ M  b]
    -- [l^T 1] [  d] [    1]   [b^T a]
    --
    -- Then
    -- - l is found solving LDl = b
    -- - d is found solving l^TDl + d = a
    --
    -- A must be upper triangular.
    -- L is computed as lower triangular. The diagonal of L is used to store D^-1.
    local n_ = self.n_
    local ptrL_, rowsL_, valL_ = self.ptrL_, self.rowsL_, self.valL_
    local parent_, signs_, regularisation_ = self.parent_, self.signs_, self.regularisation_
    local regul_ = self.regul_
    local reg_threshold_, reg_value_ = self.reg_threshold_, self.reg_value_

    local mark = vecNew(n_, false)
    local stack = vecNew(n_, 0)
    local top = 0
    local revpattern = vecNew(n_, 0)
    local x = vecNew(n_, 0.0)
    local next = vecCopy(ptrL_)

    for row = 0, n_ - 1 do
        -- ===================================================================
        --  Sparsity pattern of row of L
        -- ===================================================================
        -- Compute the sparsity pattern of current row of L by traversing the row
        -- subtree (see ereach in Davis' book)

        local rowcount = 0

        for el = ptr[row], ptr[row + 1] - 1 do
            local i = rows[el]
            top = 0

            while i >= 0 and i < row and not mark[i] do
                mark[i] = true
                stack[top] = i
                top = top + 1
                i = parent_[i]
            end

            while top > 0 do
                top = top - 1
                revpattern[rowcount] = stack[top]
                rowcount = rowcount + 1
            end
        end

        -- ===================================================================
        --  Values of row of L
        -- ===================================================================
        -- Compute l, by computing L^-1 * b in x, and then multiplying by Dinv

        x[row] = 0.0
        for el = ptr[row], ptr[row + 1] - 1 do x[rows[el]] = val[el] end
        local d = x[row]
        x[row] = 0.0

        for i = 0, rowcount - 1 do
            local col = revpattern[rowcount - 1 - i]

            local value = x[col]
            x[col] = 0.0
            for el = ptrL_[col] + 1, next[col] - 1 do
                x[rowsL_[el]] = x[rowsL_[el]] - valL_[el] * value
            end

            local Dinv = valL_[ptrL_[col]]
            rowsL_[next[col]] = row
            valL_[next[col]] = value * Dinv

            d = d - value * valL_[next[col]]
            next[col] = next[col] + 1

            mark[col] = false
        end

        -- diagonal entry
        local old_pivot = d
        if signs_[row] > 0 then
            d = d + regul_.dual
        else
            d = d - regul_.primal
        end

        if d * signs_[row] < reg_threshold_ then d = reg_value_ * signs_[row] end

        regularisation_[row] = d - old_pivot

        valL_[ptrL_[row]] = 1.0 / d
        rowsL_[next[row]] = row
        next[row] = next[row] + 1
    end
end

function UpLookingSolver:solve(x)
    local n_ = self.n_
    local ptrL_, rowsL_, valL_ = self.ptrL_, self.rowsL_, self.valL_

    -- forward solve
    for i = 0, n_ - 1 do
        for el = ptrL_[i] + 1, ptrL_[i + 1] - 1 do
            x[rowsL_[el]] = x[rowsL_[el]] - valL_[el] * x[i]
        end
    end

    -- diag solve
    for i = 0, n_ - 1 do
        x[i] = x[i] * valL_[ptrL_[i]]
    end

    -- backward solve
    for i = n_ - 1, 0, -1 do
        for el = ptrL_[i] + 1, ptrL_[i + 1] - 1 do
            x[i] = x[i] - valL_[el] * x[rowsL_[el]]
        end
    end
end

-- construct permuted upper triangle and factorise it
local function factorPermutedUpper(self)
    local ptrT, rowsT = vecNew(self.ptr_.n, 0), vecNew(self.rows_.n, 0)
    local valT = vecNew(self.val_.n, 0)
    Hipo.transpose(self.ptr_, self.rows_, self.val_, ptrT, rowsT, valT)
    Hipo.permuteSym(self.kkt_:iperm(), ptrT, rowsT, valT, false)

    self:factor(ptrT, rowsT, valT)
    self.info_.factor_number = self.info_.factor_number + 1

    self.valid_ = true
end

function UpLookingSolver:factorAS(scaling)
    self.kkt_:buildASvalues(scaling)

    -- construct permuted upper triangle
    factorPermutedUpper(self)
    return Hipo.kOk
end

function UpLookingSolver:factorNE(scaling)
    self.kkt_:buildNEvalues(scaling)

    -- construct permuted upper triangle
    factorPermutedUpper(self)
    return Hipo.kOk
end

function UpLookingSolver:solveAS(rhs_x, rhs_y, lhs_x, lhs_y)
    local n = rhs_x.n

    local as_buffer_ = self.as_buffer_
    vecResize(as_buffer_, rhs_x.n + rhs_y.n)
    for i = 0, n - 1 do as_buffer_[i] = rhs_x[i] end
    for i = 0, rhs_y.n - 1 do as_buffer_[n + i] = rhs_y[i] end

    Hipo.permuteVectorInverse(as_buffer_, self.kkt_:iperm())
    self:solve(as_buffer_)
    Hipo.permuteVector(as_buffer_, self.kkt_:iperm())
    self.info_.solve_number = self.info_.solve_number + 1
    local back = self.data_:back()
    back.num_solves = back.num_solves + 1

    -- lhs_x.assign(...), lhs_y.assign(...)
    for i = 0, n - 1 do lhs_x[i] = as_buffer_[i] end
    lhs_x.n = n
    local m = as_buffer_.n - n
    for i = 0, m - 1 do lhs_y[i] = as_buffer_[n + i] end
    lhs_y.n = m

    return Hipo.kOk
end

function UpLookingSolver:solveNE(rhs, lhs)
    -- lhs = rhs
    for i = 0, rhs.n - 1 do lhs[i] = rhs[i] end
    lhs.n = rhs.n
    Hipo.permuteVectorInverse(lhs, self.kkt_:iperm())
    self:solve(lhs)
    Hipo.permuteVector(lhs, self.kkt_:iperm())
    self.info_.solve_number = self.info_.solve_number + 1
    local back = self.data_:back()
    back.num_solves = back.num_solves + 1

    return Hipo.kOk
end

function UpLookingSolver:getReg(reg)
    -- reg = regularisation_
    local regularisation_ = self.regularisation_
    for i = 0, regularisation_.n - 1 do reg[i] = regularisation_[i] end
    reg.n = regularisation_.n
    Hipo.permuteVector(reg, self.kkt_:iperm())
end
