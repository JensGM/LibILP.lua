-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/KktMatrix.cpp and KktMatrix.h, HiGHS 1.16.0. MIT licence.
--
-- Hipo.KktMatrix.new(model, regul, info, logger, options): the augmented
-- system (AS) and normal equations (NE) matrices, lower triangle, CSC.
-- S is a Symbolic (factorhighs/Symbolic, Hipo.Symbolic.new()), made with the
-- KktMatrix. NE_nz_limit, a std::atomic in C++, is a plain number: the port
-- runs on one thread, and the loops that highs::parallel::for_each spreads
-- over tasks run in order (the rows come out in the same order either way).
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local vec, vecNew, vecAssign, vecResize, vecPush, vecCopy, vecClear = H.vec, H.vecNew, H.vecAssign, H.vecResize,
    H.vecPush, H.vecCopy, H.vecClear

local KktMatrix = {}
KktMatrix.__index = KktMatrix
Hipo.KktMatrix = KktMatrix

function KktMatrix.new(m, r, i, l, o)
    local Symbolic = Hipo.Symbolic
    if not Symbolic then H.notPorted("hipo::Symbolic") end
    return setmetatable({
        ptrNE = vec(),
        rowsNE = vec(),
        valNE = vec(),
        ptrA_rw = vec(),
        idxA_rw = vec(),
        corr_A = vec(),
        NE_nz_limit = H.kHighsIInf,

        NE_ready = false,
        AS_ready = false,

        ptrAS = vec(),
        rowsAS = vec(),
        valAS = vec(),

        S = Symbolic.new(),

        model = m,
        regul = r,
        info = i,
        logger = l,
        options = o,
    }, KktMatrix)
end

function KktMatrix:buildASstructure()
    -- Build lower triangular structure of the augmented system.
    -- Build values of AS that will not change during the iterations.
    local model = self.model
    local A = model:A()
    local Q = model:Q()
    local n = A.num_col_
    local m = A.num_row_
    local nzA = A:numNz()
    local nzQ = Q:numNz()

    local nzBlock11 = model:qp() and nzQ or n

    -- AS matrix must fit into HighsInt
    if nzBlock11 + m + nzA >= H.kHighsIInf then return Hipo.kErrorOverflow end

    local ptrAS, rowsAS, valAS = self.ptrAS, self.rowsAS, self.valAS
    vecResize(ptrAS, n + m + 1)
    vecResize(rowsAS, nzBlock11 + nzA + m)
    vecResize(valAS, nzBlock11 + nzA + m)

    local next = 0

    for i = 0, n - 1 do
        -- diagonal element
        rowsAS[next] = i
        next = next + 1

        -- column of Q
        if model:qp() then
            for el = Q.start_[i] + 1, Q.start_[i + 1] - 1 do
                rowsAS[next] = Q.index_[el]
                valAS[next] = -Q.value_[el] -- values of AS that will not change
                next = next + 1
            end
        end

        -- column of A
        for el = A.start_[i], A.start_[i + 1] - 1 do
            rowsAS[next] = n + A.index_[el]
            valAS[next] = A.value_[el] -- values of AS that will not change
            next = next + 1
        end

        ptrAS[i + 1] = next
    end

    -- 2,2 block
    for i = 0, m - 1 do
        rowsAS[next] = n + i
        next = next + 1
        ptrAS[n + i + 1] = ptrAS[n + i] + 1
    end

    self.AS_ready = true
    return Hipo.kOk
end

function KktMatrix:buildASvalues(scaling)
    -- build AS values that change during iterations.
    local model = self.model
    local n = model:A().num_col_
    local ptrAS, valAS = self.ptrAS, self.valAS

    for i = 0, n - 1 do
        valAS[ptrAS[i]] = scaling.n == 0 and -1.0 or -scaling[i]
        if model:qp() then valAS[ptrAS[i]] = valAS[ptrAS[i]] - model:sense() * model:Q():diag(i) end
    end

    return Hipo.kOk
end

function KktMatrix:buildNEstructure()
    -- Build lower triangular structure of AAt.
    -- This approach uses a column-wise copy of A, a partial row-wise copy and a
    -- vector of corresponding indices.
    -- NB: A must have sorted columns for this to work
    local model = self.model
    local A = model:A()
    local n = A.num_col_
    local m = A.num_row_
    local nzA = A:numNz()
    local A_start, A_index = A.start_, A.index_

    -- create partial row-wise representation without values, and array or
    -- corresponding indices between cw and rw representation

    local ptrA_rw, idxA_rw, corr_A = self.ptrA_rw, self.idxA_rw, self.corr_A
    vecAssign(ptrA_rw, m + 1, 0)
    vecAssign(idxA_rw, nzA, 0)

    -- pointers of row-start
    for el = 0, nzA - 1 do ptrA_rw[A_index[el] + 1] = ptrA_rw[A_index[el] + 1] + 1 end
    for i = 0, m - 1 do ptrA_rw[i + 1] = ptrA_rw[i + 1] + ptrA_rw[i] end

    local temp = vecCopy(ptrA_rw)
    vecAssign(corr_A, nzA, 0)

    -- rw-indices and corresponding indices created together
    for col = 0, n - 1 do
        for el = A_start[col], A_start[col + 1] - 1 do
            local row = A_index[el]

            corr_A[temp[row]] = el
            idxA_rw[temp[row]] = col
            temp[row] = temp[row] + 1
        end
    end

    local ptrNE, rowsNE = self.ptrNE, self.rowsNE
    vecClear(ptrNE)
    vecClear(rowsNE)

    local work = vecNew(m, 0)
    local current_nz = 0
    local overflow = false

    local function process_row(row, is_nz, temp_index, row_space)
        -- go along the entries of the row, and then down each column.
        -- this builds the lower triangular part of the row-th column of AAt.

        if overflow then return end

        local nz_in_col = 0

        for el = ptrA_rw[row], ptrA_rw[row + 1] - 1 do
            local col = idxA_rw[el]
            local corr = corr_A[el]

            -- for each nonzero in the row, go down corresponding column,
            -- starting from current position
            for colEl = corr, A_start[col + 1] - 1 do
                local row2 = A_index[colEl]

                -- row2 is guaranteed to be larger or equal than row
                -- (provided that the columns of A are sorted)

                -- save information that there is nonzero in position (row2,row).
                if not is_nz[row2] then
                    is_nz[row2] = true
                    temp_index[nz_in_col] = row2
                    nz_in_col = nz_in_col + 1
                end
            end
        end
        -- intersection of row with rows below finished.

        -- if the total number of nonzeros exceeds the maximum, return error.
        if current_nz + nz_in_col >= self.NE_nz_limit then
            overflow = true
            return
        end
        current_nz = current_nz + nz_in_col

        -- keep track of column counts
        work[row] = nz_in_col

        -- now assign indices
        for i = 0, nz_in_col - 1 do
            local index = temp_index[i]
            -- push_back is better then reserve, because the final length is not
            -- known
            vecPush(row_space, index)
            is_nz[index] = false
        end
    end

    if self.options:getParallel(Hipo.ParallelTechnique.kNEStruct) then
        local rowsNE_local = {}
        for row = 0, m - 1 do rowsNE_local[row] = vec() end

        -- highs::parallel::for_each(0, m, ...) with grain size ceil(m / kParallelNEStructTasks): in order
        local is_nz = vecNew(m, false)
        local temp_index = vecNew(m, 0)
        for row = 0, m - 1 do
            process_row(row, is_nz, temp_index, rowsNE_local[row])
        end

        if overflow then return Hipo.kErrorOverflow end

        vecResize(ptrNE, m + 1, 0)
        Hipo.counts2Ptr(m, ptrNE, work)

        for row = 0, m - 1 do
            local v = rowsNE_local[row]
            for k = 0, v.n - 1 do vecPush(rowsNE, v[k]) end
        end
    else
        local is_nz = vecNew(m, false)
        local temp_index = vecNew(m, 0)
        for row = 0, m - 1 do
            process_row(row, is_nz, temp_index, rowsNE)
        end

        if overflow then return Hipo.kErrorOverflow end

        vecResize(ptrNE, m + 1, 0)
        Hipo.counts2Ptr(m, ptrNE, work)
    end

    self.NE_ready = true
    return Hipo.kOk
end

function KktMatrix:buildNEvalues(scaling)
    -- given the NE structure already computed, fill in the NE values
    local model = self.model
    local A = model:A()
    local Q = model:Q()
    local m = A.num_row_
    local A_start, A_index, A_value = A.start_, A.index_, A.value_
    local ptrA_rw, idxA_rw, corr_A = self.ptrA_rw, self.idxA_rw, self.corr_A
    local ptrNE, rowsNE, valNE = self.ptrNE, self.rowsNE, self.valNE
    local regul = self.regul
    local qp = model:qp()
    local sense = model:sense()

    vecResize(valNE, rowsNE.n)

    local function process_row(row, work)
        -- go along the entries of the row, and then down each column.
        -- this builds the lower triangular part of the row-th column of AAt.

        for el = ptrA_rw[row], ptrA_rw[row + 1] - 1 do
            local col = idxA_rw[el]
            local corr = corr_A[el]

            local denom = scaling.n == 0 and 1.0 or scaling[col]
            denom = denom + regul.primal
            if qp then denom = denom + sense * Q:diag(col) end

            local mult = 1.0 / denom
            local row_value = mult * A_value[corr]

            -- for each nonzero in the row, go down corresponding column,
            -- starting from current position
            for colEl = corr, A_start[col + 1] - 1 do
                local row2 = A_index[colEl]

                -- row2 is guaranteed to be larger or equal than row
                -- (provided that the columns of A are sorted)

                -- compute and accumulate value
                local value = row_value * A_value[colEl]
                work[row2] = work[row2] + value
            end
        end
        -- intersection of row with rows below finished.

        -- read from work, using indices of column "row" of AAt
        for el = ptrNE[row], ptrNE[row + 1] - 1 do
            local index = rowsNE[el]
            valNE[el] = work[index]
            work[index] = 0.0
        end
    end

    -- With kNEValues parallel, highs::parallel::for_each runs the rows in
    -- tasks, each with its own work vector; on one thread they run in order.
    local work = vecNew(m, 0.0)
    for row = 0, m - 1 do process_row(row, work) end

    return Hipo.kOk
end

function KktMatrix:freeASmemory()
    -- Give up memory used for AS.
    local freeVector = Hipo.freeVector
    freeVector(self.ptrAS)
    freeVector(self.rowsAS)
    freeVector(self.valAS)
    self.AS_ready = false
end

function KktMatrix:freeNEmemory()
    -- Give up memory used for NE.
    local freeVector = Hipo.freeVector
    freeVector(self.ptrNE)
    freeVector(self.rowsNE)
    freeVector(self.valNE)
    freeVector(self.ptrA_rw)
    freeVector(self.idxA_rw)
    freeVector(self.corr_A)
    self.NE_ready = false
end

function KktMatrix:n()
    if self:isNE() then return self.ptrNE.n - 1 end
    if self:isAS() then return self.ptrAS.n - 1 end
    return -1
end
function KktMatrix:nz()
    if self:isNE() then return self.rowsNE.n end
    if self:isAS() then return self.rowsAS.n end
    return -1
end
function KktMatrix:nla()
    if self:isNE() then return H.kHipoNormalEqString end
    if self:isAS() then return H.kHipoAugmentedString end
    return "empty"
end

function KktMatrix:isAS() return self.AS_ready and not self.NE_ready end
function KktMatrix:isNE() return self.NE_ready and not self.AS_ready end

function KktMatrix:iperm() return self.S:iperm() end
