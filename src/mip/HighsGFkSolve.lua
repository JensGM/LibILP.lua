-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsGFkSolve.cpp and HighsGFkSolve.h, HiGHS 1.16.0. MIT licence.
--
-- Linear system solve in GF(k) for mod-k cut separation.
--
-- The templates fromCSC<k, kNumRhs, T>, setRhs<k, kNumRhs, T> and
-- solve<k, kNumRhs, ReportSolution> take k as their first argument;
-- kNumRhs (1 by default, the only value HiGHS uses) comes last and may be
-- left out:
--
--   GFkSolve:fromCSC(k, Aval, Aindex, Astart, numRow [, kNumRhs])
--   GFkSolve:setRhs(k, row, val [, rhsIndex [, kNumRhs]])
--   GFkSolve:solve(k, reportSolution [, kNumRhs])
--
-- reportSolution(solution, rhsIndex) receives a vector of SolutionEntry
-- tables { index = , weight = }.
--
-- std::priority_queue is a binary heap in a vector, kept with the same
-- push_heap and pop_heap steps as libstdc++, so that entries of equal
-- priority come out in the same order as in HiGHS.
local H = LibILP.highs

local vec, vecPush, vecClear, vecAssign, vecResize = H.vec, H.vecPush, H.vecClear, H.vecAssign, H.vecResize
local highs_splay, highs_splay_link, highs_splay_unlink = H.highs_splay, H.highs_splay_link, H.highs_splay_unlink
local kHighsIInf = H.kHighsIInf
local math_fmod, math_floor, math_abs, math_min = math.fmod, math.floor, math.abs, math.min

--------------------------------------------------------------------------
-- std::push_heap / std::pop_heap of libstdc++ on a vector, with comp(a, b)
-- the "less" of the priority queue (the top is an element x with
-- comp(x, y) false for all y)
--------------------------------------------------------------------------
local function pushHeapHole(h, holeIndex, topIndex, value, comp)
    local parent = math_floor((holeIndex - 1) / 2)
    while holeIndex > topIndex and comp(h[parent], value) do
        h[holeIndex] = h[parent]
        holeIndex = parent
        parent = math_floor((holeIndex - 1) / 2)
    end
    h[holeIndex] = value
end

local function heapPush(h, value, comp)
    vecPush(h, value)
    pushHeapHole(h, h.n - 1, 0, value, comp)
end

local function heapPop(h, comp)
    local len = h.n
    if len > 1 then
        local value = h[len - 1]
        h[len - 1] = h[0]
        -- __adjust_heap(first, 0, len - 1, value)
        local n = len - 1
        local holeIndex = 0
        local topIndex = 0
        local secondChild = holeIndex
        while secondChild < math_floor((n - 1) / 2) do
            secondChild = 2 * (secondChild + 1)
            if comp(h[secondChild], h[secondChild - 1]) then secondChild = secondChild - 1 end
            h[holeIndex] = h[secondChild]
            holeIndex = secondChild
        end
        if n % 2 == 0 and secondChild == math_floor((n - 2) / 2) then
            secondChild = 2 * (secondChild + 1)
            h[holeIndex] = h[secondChild - 1]
            holeIndex = secondChild - 1
        end
        pushHeapHole(h, holeIndex, topIndex, value, comp)
    end
    h.n = len - 1
    h[len - 1] = nil
end

-- std::greater<HighsInt>
local function greaterInt(a, b) return a > b end

--------------------------------------------------------------------------
-- template <HighsInt k> struct HighsGFk: the multiplicative inverse by
-- Fermat's theorem, a^(k-2) mod k
--------------------------------------------------------------------------
local HighsGFk = {}
H.HighsGFk = HighsGFk

-- HighsGFk<k>::powk(a) = a^k
function HighsGFk.powk(k, a)
    local r = 1
    for _ = 1, k do r = r * a end
    return r
end

-- HighsGFk<k>::inverse(a)
function HighsGFk.inverse(k, a)
    if k == 2 then return 1 end
    if k == 3 then return a end
    return HighsGFk.powk(k - 2, a) % k
end

local inverse = HighsGFk.inverse

--------------------------------------------------------------------------
-- class HighsGFkSolve
--------------------------------------------------------------------------
local HighsGFkSolve = {}
HighsGFkSolve.__index = HighsGFkSolve
H.HighsGFkSolve = HighsGFkSolve

function HighsGFkSolve.new()
    return setmetatable({
        numCol = 0,
        numRow = 0,

        -- triplet format
        Arow = vec(),
        Acol = vec(),
        Avalue = vec(),

        -- sizes of rows and columns
        rowsize = vec(),
        colsize = vec(),

        -- linked list links for column based links for each nonzero
        colhead = vec(),
        Anext = vec(),
        Aprev = vec(),

        -- splay tree links for row based iteration and lookup
        rowroot = vec(),
        ARleft = vec(),
        ARright = vec(),

        -- right hand side vector
        rhs = vec(),

        -- column permutation for the factorization required for backwards solve
        factorColPerm = vec(),
        factorRowPerm = vec(),
        colBasisStatus = vec(),
        rowUsed = vec(),

        -- working memory
        iterstack = vec(),
        rowpositions = vec(),
        rowposColsizes = vec(),

        -- priority queue to reuse free slots (std::greater: the smallest on top)
        freeslots = vec(),
    }, HighsGFkSolve)
end

-- struct SolutionEntry { HighsInt index; HighsUInt weight; }
local SolutionEntry = {}
HighsGFkSolve.SolutionEntry = SolutionEntry
function SolutionEntry.new(index, weight) return { index = index, weight = weight } end

function HighsGFkSolve:link(pos)
    local Anext, Acol = self.Anext, self.Acol
    Anext[pos] = self.colhead[Acol[pos]]
    self.Aprev[pos] = -1
    self.colhead[Acol[pos]] = pos
    if Anext[pos] ~= -1 then self.Aprev[Anext[pos]] = pos end

    self.colsize[Acol[pos]] = self.colsize[Acol[pos]] + 1

    local row = self.Arow[pos]
    self.rowroot[row] = highs_splay_link(pos, self.rowroot[row], self.ARleft, self.ARright, Acol)
    self.rowsize[row] = self.rowsize[row] + 1
end

function HighsGFkSolve:unlink(pos)
    local next = self.Anext[pos]
    local prev = self.Aprev[pos]

    if next ~= -1 then self.Aprev[next] = prev end

    if prev ~= -1 then
        self.Anext[prev] = next
    else
        self.colhead[self.Acol[pos]] = next
    end
    self.colsize[self.Acol[pos]] = self.colsize[self.Acol[pos]] - 1

    local row = self.Arow[pos]
    self.rowroot[row] = highs_splay_unlink(pos, self.rowroot[row], self.ARleft, self.ARright, self.Acol)
    self.rowsize[row] = self.rowsize[row] - 1

    self.Avalue[pos] = 0
    heapPush(self.freeslots, pos, greaterInt)
end

function HighsGFkSolve:dropIfZero(pos)
    if self.Avalue[pos] == 0 then self:unlink(pos) end
end

function HighsGFkSolve:storeRowPositions(pos)
    if pos == -1 then return end

    local iterstack = self.iterstack
    vecPush(iterstack, pos)
    repeat
        pos = iterstack[iterstack.n - 1]
        iterstack.n = iterstack.n - 1

        vecPush(self.rowpositions, pos)
        vecPush(self.rowposColsizes, self.colsize[self.Acol[pos]])

        if self.ARleft[pos] ~= -1 then vecPush(iterstack, self.ARleft[pos]) end
        if self.ARright[pos] ~= -1 then vecPush(iterstack, self.ARright[pos]) end
    until iterstack.n == 0
end

-- access to triplets and find nonzero function for unit test
function HighsGFkSolve:getArow() return self.Arow end

function HighsGFkSolve:getAcol() return self.Acol end

function HighsGFkSolve:getAvalue() return self.Avalue end

function HighsGFkSolve:numNonzeros() return self.Avalue.n - self.freeslots.n end

function HighsGFkSolve:findNonzero(row, col)
    local rowroot = self.rowroot
    if rowroot[row] == -1 then return -1 end

    rowroot[row] = highs_splay(col, rowroot[row], self.ARleft, self.ARright, self.Acol)

    if self.Acol[rowroot[row]] == col then return rowroot[row] end

    return -1
end

function HighsGFkSolve:addNonzero(row, col, val)
    local pos
    if self.freeslots.n == 0 then
        pos = self.Avalue.n
        vecPush(self.Avalue, val)
        vecPush(self.Arow, row)
        vecPush(self.Acol, col)
        vecPush(self.Anext, -1)
        vecPush(self.Aprev, -1)
        vecPush(self.ARleft, -1)
        vecPush(self.ARright, -1)
    else
        pos = self.freeslots[0]
        heapPop(self.freeslots, greaterInt)
        self.Avalue[pos] = val
        self.Arow[pos] = row
        self.Acol[pos] = col
        self.Aprev[pos] = -1
    end

    self:link(pos)
end

-- template <unsigned int k, int kNumRhs = 1, typename T>
-- void fromCSC(const std::vector<T>& Aval, const std::vector<HighsInt>& Aindex,
--              const std::vector<HighsInt>& Astart, HighsInt numRow)
function HighsGFkSolve:fromCSC(k, Aval, Aindex, Astart, numRow, kNumRhs)
    kNumRhs = kNumRhs or 1
    vecClear(self.Avalue)
    vecClear(self.Acol)
    vecClear(self.Arow)

    self.freeslots = vec()

    local numCol = Astart.n - 1
    self.numCol = numCol
    self.numRow = numRow

    vecAssign(self.colhead, numCol, -1)
    vecAssign(self.colsize, numCol, 0)

    vecAssign(self.rhs, kNumRhs * numRow, 0)
    vecAssign(self.rowroot, numRow, -1)
    vecAssign(self.rowsize, numRow, 0)

    for i = 0, numCol - 1 do
        for j = Astart[i], Astart[i + 1] - 1 do
            -- int64_t val = ((int64_t)Aval[j]) % k: truncation, and the remainder takes the sign of the dividend
            local a = Aval[j]
            if a >= 0 then a = math_floor(a) else a = -math_floor(-a) end
            local val = math_fmod(a, k)
            if val ~= 0 then
                if val < 0 then val = val + k end

                vecPush(self.Avalue, val)
                vecPush(self.Acol, i)
                vecPush(self.Arow, Aindex[j])
            end
        end
    end

    local nnz = self.Avalue.n
    vecResize(self.Anext, nnz)
    vecResize(self.Aprev, nnz)
    vecResize(self.ARleft, nnz)
    vecResize(self.ARright, nnz)
    for pos = 0, nnz - 1 do
        if pos % 128 == 127 then H.tick() end -- (the port's yield point)
        self:link(pos)
    end
end

-- template <unsigned int k, int kNumRhs = 1, typename T>
-- void setRhs(HighsInt row, T val, int rhsIndex = 0)
function HighsGFkSolve:setRhs(k, row, val, rhsIndex, kNumRhs)
    rhsIndex = rhsIndex or 0
    kNumRhs = kNumRhs or 1
    -- ((unsigned int)std::abs(val)) % k
    self.rhs[kNumRhs * row + rhsIndex] = math_floor(math_abs(val)) % k
end

-- the priority queue of solve: std::pair<HighsInt, HighsInt> with
-- cmpPrio(a, b) = a.first > b.first, the smallest column size on top
local function cmpPrio(a, b) return a.first > b.first end

-- template <unsigned int k, int kNumRhs = 1, typename ReportSolution>
-- void solve(ReportSolution&& reportSolution)
function HighsGFkSolve:solve(k, reportSolution, kNumRhs)
    kNumRhs = kNumRhs or 1
    local numCol, numRow = self.numCol, self.numRow
    local colsize, rowsize, colhead = self.colsize, self.rowsize, self.colhead
    local Anext, Arow, Acol, Avalue = self.Anext, self.Arow, self.Acol, self.Avalue
    local rhs = self.rhs

    local pqueue = vec()

    for i = 0, numCol - 1 do heapPush(pqueue, { first = colsize[i], second = i }, cmpPrio) end

    local maxPivot = math_min(numRow, numCol)
    local factorColPerm, factorRowPerm = self.factorColPerm, self.factorRowPerm
    vecClear(factorColPerm)
    vecClear(factorRowPerm)
    local colBasisStatus = vecAssign(self.colBasisStatus, numCol, 0)
    local rowUsed = vecAssign(self.rowUsed, numRow, false)
    local numPivot = 0

    while pqueue.n ~= 0 do
        H.tick() -- (the port's yield point)
        local top = pqueue[0]
        local oldColSize, pivotCol = top.first, top.second
        heapPop(pqueue, cmpPrio)

        -- (the C++ continues the loop in the first two cases)
        if colsize[pivotCol] == 0 then
            -- continue
        elseif colsize[pivotCol] ~= oldColSize then
            heapPush(pqueue, { first = colsize[pivotCol], second = pivotCol }, cmpPrio)
        else
            local pivot = -1
            local pivotRow = -1
            local pivotRowLen = kHighsIInf
            local coliter = colhead[pivotCol]
            while coliter ~= -1 do
                local row = Arow[coliter]
                if not rowUsed[row] then
                    if rowsize[row] < pivotRowLen then
                        pivotRowLen = rowsize[row]
                        pivotRow = row
                        pivot = coliter
                    end
                end
                coliter = Anext[coliter]
            end

            local pivotInverse = inverse(k, Avalue[pivot])

            local rowpositions, rowposColsizes = self.rowpositions, self.rowposColsizes
            vecClear(rowpositions)
            vecClear(rowposColsizes)
            self:storeRowPositions(self.rowroot[pivotRow])
            local next
            coliter = colhead[pivotCol]
            while coliter ~= -1 do
                next = Anext[coliter]
                if coliter ~= pivot then
                    local row = Arow[coliter]
                    if not rowUsed[row] then
                        local pivotRowScale = pivotInverse * (k - Avalue[coliter])

                        for i = 0, kNumRhs - 1 do
                            rhs[kNumRhs * row + i] = (rhs[kNumRhs * row + i] + pivotRowScale * rhs[kNumRhs * pivotRow + i]) % k
                        end

                        for p = 0, rowpositions.n - 1 do
                            local pivotRowPos = rowpositions[p]
                            local nonzeroPos = self:findNonzero(Arow[coliter], Acol[pivotRowPos])

                            if nonzeroPos == -1 then
                                local val = (pivotRowScale * Avalue[pivotRowPos]) % k
                                if val ~= 0 then self:addNonzero(row, Acol[pivotRowPos], val) end
                            else
                                Avalue[nonzeroPos] = (Avalue[nonzeroPos] + pivotRowScale * Avalue[pivotRowPos]) % k
                                self:dropIfZero(nonzeroPos)
                            end
                        end
                    end
                end
                coliter = next
            end

            numPivot = numPivot + 1
            vecPush(factorColPerm, pivotCol)
            vecPush(factorRowPerm, pivotRow)
            colBasisStatus[pivotCol] = 1
            rowUsed[pivotRow] = true
            if numPivot == maxPivot then break end

            for i = 0, pivotRowLen - 1 do
                local col = Acol[rowpositions[i]]
                local oldsize = rowposColsizes[i]

                -- we only want to count rows that are not used so far, so we need to
                -- decrease the counter for all columns in the pivot row by one
                colsize[col] = colsize[col] - 1

                -- only reinsert the column if the size is smaller, as it otherwise
                -- either is already at the correct position in the queue, or is at a
                -- too good position and will be lazily reinserted when it is extracted
                -- from the queue and the size does not match
                if colsize[col] ~= 0 then
                    if colsize[col] < oldsize then heapPush(pqueue, { first = colsize[col], second = col }, cmpPrio) end
                end
            end
        end
    end

    -- check if a solution exists by scanning the linearly dependent rows for
    -- nonzero right hand sides
    local hasSolution = {}
    local numRhsWithSolution = 0
    for rhsIndex = 0, kNumRhs - 1 do
        hasSolution[rhsIndex] = true
        for i = 0, numRow - 1 do
            -- if the row was used it is linearly independent
            -- if the row is linearly dependent, the right hand side must be zero,
            -- otherwise no solution exists
            if not rowUsed[i] and rhs[kNumRhs * i + rhsIndex] ~= 0 then
                hasSolution[rhsIndex] = false
                break
            end
        end

        if hasSolution[rhsIndex] then numRhsWithSolution = numRhsWithSolution + 1 end
    end

    if numRhsWithSolution == 0 then return end

    -- now iterate a subset of the basic solutions.
    -- When a column leaves the basis we do not allow it to enter again so that
    -- we iterate at most one solution for each nonbasic column
    local solution = {}
    for rhsIndex = 0, kNumRhs - 1 do solution[rhsIndex] = vec() end

    local numFactorRows = factorRowPerm.n

    -- create vector for swapping different columns into the basis
    -- For each column we want to iterate one basic solution where the
    -- column is basic
    local basisSwaps = vec()
    local iterstack = self.iterstack
    local ARleft, ARright = self.ARleft, self.ARright
    for i = numFactorRows - 1, 0, -1 do
        local row = factorRowPerm[i]
        vecPush(iterstack, self.rowroot[row])

        while iterstack.n ~= 0 do
            local rowpos = iterstack[iterstack.n - 1]
            iterstack.n = iterstack.n - 1

            if ARleft[rowpos] ~= -1 then vecPush(iterstack, ARleft[rowpos]) end
            if ARright[rowpos] ~= -1 then vecPush(iterstack, ARright[rowpos]) end

            local col = Acol[rowpos]
            if colBasisStatus[col] == 0 then
                colBasisStatus[col] = -1
                vecPush(basisSwaps, { first = i, second = col })
            end
        end
    end

    local basisSwapPos = 0

    local performedBasisSwap
    repeat
        performedBasisSwap = false
        H.tick() -- (the port's yield point)

        for rhsIndex = 0, kNumRhs - 1 do vecClear(solution[rhsIndex]) end

        for i = numFactorRows - 1, 0, -1 do
            local row = factorRowPerm[i]

            local solval = {}

            for rhsIndex = 0, kNumRhs - 1 do
                if hasSolution[rhsIndex] then
                    solval[rhsIndex] = 0

                    local sol = solution[rhsIndex]
                    for s = 0, sol.n - 1 do
                        local solentry = sol[s]
                        local pos = self:findNonzero(row, solentry.index)
                        if pos ~= -1 then solval[rhsIndex] = solval[rhsIndex] + Avalue[pos] * solentry.weight end
                    end

                    solval[rhsIndex] = rhs[kNumRhs * row + rhsIndex] + k - (solval[rhsIndex] % k)
                end
            end

            local col = factorColPerm[i]
            local pos = self:findNonzero(row, col)
            local colValInverse = inverse(k, Avalue[pos])

            for rhsIndex = 0, kNumRhs - 1 do
                if hasSolution[rhsIndex] then
                    solval[rhsIndex] = (solval[rhsIndex] * colValInverse) % k

                    -- only record nonzero solution values
                    if solval[rhsIndex] ~= 0 then
                        vecPush(solution[rhsIndex], { index = col, weight = solval[rhsIndex] })
                    end
                end
            end
        end

        for rhsIndex = 0, kNumRhs - 1 do
            if hasSolution[rhsIndex] then reportSolution(solution[rhsIndex], rhsIndex) end
        end

        if basisSwapPos < basisSwaps.n then
            local basisIndex = basisSwaps[basisSwapPos].first
            local enteringCol = basisSwaps[basisSwapPos].second
            local leavingCol = factorColPerm[basisIndex]
            factorColPerm[basisIndex] = enteringCol
            colBasisStatus[enteringCol] = 1
            colBasisStatus[leavingCol] = 0
            performedBasisSwap = true
            basisSwapPos = basisSwapPos + 1
        end
    until not performedBasisSwap
end
