-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveFourierMotzkin.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- fourierMotzkin(postsolve_stack, numColsEliminated) returns the result and
-- numColsEliminated.
--
-- The structs of HighsPostsolveStack are tables with their HiGHS fields:
--   FmeRowData       { header = { row = , rowLower = , rowUpper = }, rowVec = <row slice> }
--   FmeAncestryEntry { step = , parentRowIndex = , scale = , isMinus = }
--   FmeBlockStep     { header = { colLower = , colUpper = , col = , numPlus = , numMinus = },
--                      newRows = <vector of { row = , plusParentIdx = , minusParentIdx = }> }
-- The std::unordered_map rowAncestry (row to a vector of FmeAncestryEntry) is a
-- Lua table, as is rowOriginals (row to a std::set<HighsInt>, here a set of
-- this file). The candidates are sorted stably where HiGHS uses pdqsort.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveFourierMotzkin.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs, math_floor = math.abs, math.floor
local vec, vecPush, vecClear = H.vec, H.vecPush, H.vecClear


--------------------------------------------------------------------------
-- struct Heap: an indexed max-heap
--------------------------------------------------------------------------
local Heap = {}
Heap.__index = Heap

function Heap.new() return setmetatable({ entries = vec(), pos = vec() }, Heap) end

function Heap:empty() return self.entries.n == 0 end

function Heap:size() return self.entries.n end

function Heap:top() return self.entries[0].col end

function Heap:contains(col) return self.pos[col] ~= -1 end

function Heap:reset(numCol, reserveSize)
    vecClear(self.entries)
    H.vecAssign(self.pos, numCol, -1)
end

function Heap:push(col, neRed, mrRed)
    self.pos[col] = self:size()
    vecPush(self.entries, { col = col, neRed = neRed, mrRed = mrRed })
end

function Heap:insert(col, neRed, mrRed)
    self:push(col, neRed, mrRed)
    self:siftUp(self.pos[col])
end

function Heap:remove(col)
    local p = self.pos[col]
    if p == -1 then return end
    self:swap(p, self:size() - 1)
    self.pos[col] = -1
    H.vecPop(self.entries)
    self:siftUp(p)
    self:siftDown(p)
end

function Heap:update(col, neRed, mrRed)
    local p = self.pos[col]
    if p == -1 then return end
    self.entries[p].neRed = neRed
    self.entries[p].mrRed = mrRed
    self:siftUp(p)
    self:siftDown(p)
end

function Heap:heapify()
    for i = math_floor(self:size() / 2) - 1, 0, -1 do self:siftDown(i) end
end

function Heap:better(i, j)
    local entries = self.entries
    if entries[i].neRed ~= entries[j].neRed then return entries[i].neRed > entries[j].neRed end
    return entries[i].mrRed > entries[j].mrRed
end

function Heap:swap(i, j)
    if i == j then return end
    local entries = self.entries
    entries[i], entries[j] = entries[j], entries[i]
    self.pos[entries[i].col] = i
    self.pos[entries[j].col] = j
end

function Heap:siftUp(i)
    if i >= self:size() then return end
    while i > 0 do
        local parent = math_floor((i - 1) / 2)
        if not self:better(i, parent) then break end
        self:swap(i, parent)
        i = parent
    end
end

function Heap:siftDown(i)
    local n = self:size()
    if i >= n then return end
    while true do
        local best = i
        local left = 2 * i + 1
        local right = 2 * i + 2
        if left < n and self:better(left, best) then best = left end
        if right < n and self:better(right, best) then best = right end
        if best == i then break end
        self:swap(i, best)
        i = best
    end
end

--------------------------------------------------------------------------
-- std::set<HighsInt>, for the Cernikov check (only its size and members are used)
--------------------------------------------------------------------------
local function newSet() return { has = {}, count = 0 } end

local function setInsert(s, x)
    if not s.has[x] then
        s.has[x] = true
        s.count = s.count + 1
    end
end

local function setClear(s)
    s.has = {}
    s.count = 0
end

local function setCopy(s)
    local c = newSet()
    for x in pairs(s.has) do c.has[x] = true end
    c.count = s.count
    return c
end

function HPresolve:fourierMotzkin(postsolve_stack, numColsEliminated)
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local Avalue, Arow, Acol = self.Avalue, self.Arow, self.Acol
    local rowDeleted, colDeleted = self.rowDeleted, self.colDeleted
    local rowsize, colsize = self.rowsize, self.colsize
    local analysis_ = self.analysis_
    local result

    local logging_on = analysis_.logging_on_
    if logging_on then analysis_:startPresolveRuleLog(H.kPresolveRuleFourierMotzkin) end

    -- max. absolute coefficient
    local maxCoef = 1e3

    -- max. number of consecutive failures (while trying to build the heap)
    local maxNumFails = 100
    -- max. size of the heap
    local maxHeapSize = 10000

    -- sentinel row indices for variable bounds and objective row
    local kUpperBoundRow = -2
    local kLowerBoundRow = -3
    local kObjectiveRow = -4

    -- struct newRowEntry: { col = , val = <HighsCDouble> }
    -- struct newRow: { entries = , upper = , plusIndex = , minusIndex = , plusScale = , minusScale = }
    -- struct NewRowOrigin: { plusRow = , minusRow = , plusScale = , minusScale = }

    local function finalise()
        analysis_.logging_on_ = logging_on
        if logging_on then analysis_:stopPresolveRuleLog(H.kPresolveRuleFourierMotzkin) end
        return self:checkLimits(postsolve_stack)
    end

    local function acceptCoef(val)
        local absval = math_abs(val)
        return absval == 0.0 or (absval >= 1.0 / maxCoef and absval <= maxCoef)
    end

    local function isCandidate(col)
        if colDeleted[col] then return false end
        if colsize[col] == 0 then return false end
        if col == model.fme_obj_col_ then return false end
        if model.integrality_[col] ~= HighsVarType.kContinuous then return false end
        if not acceptCoef(model.col_cost_[col]) then return false end
        if not options.presolve_fm_obj_reformulation and model.col_cost_[col] ~= 0.0 then return false end
        for index, value in self:getColumnVector(col):iter() do
            if self:isEquation(index) or not acceptCoef(value) then return false end
        end
        return true
    end

    local function computeCandidates(candidates)
        vecClear(candidates)
        for col = 0, model.num_col_ - 1 do
            if isCandidate(col) then vecPush(candidates, col) end
        end
        H.HPresolveSort(candidates, 0, candidates.n, function(a, b) return colsize[a] < colsize[b] end)
        return candidates.n ~= 0
    end

    -- returns nePlus, neMinus
    local function checkRows(col, objRowCols, iPlus, iMinus)
        local nePlus = 0
        local neMinus = 0
        vecClear(iPlus)
        vecClear(iMinus)
        for index, value in self:getColumnVector(col):iter() do
            local row = index
            if not rowDeleted[row] then
                if self:isRanged(row) then
                    vecPush(iPlus, row)
                    nePlus = nePlus + rowsize[row]
                    vecPush(iMinus, row)
                    neMinus = neMinus + rowsize[row]
                else
                    local direction = model.row_upper_[row] ~= kHighsInf and 1 or -1

                    if direction * value > 0 then
                        vecPush(iPlus, row)
                        nePlus = nePlus + rowsize[row]
                    else
                        vecPush(iMinus, row)
                        neMinus = neMinus + rowsize[row]
                    end
                end
            end
        end

        -- include finite variable bounds as singleton rows
        if model.col_upper_[col] ~= kHighsInf then
            vecPush(iPlus, kUpperBoundRow)
            nePlus = nePlus + 1
        end
        if model.col_lower_[col] ~= -kHighsInf then
            vecPush(iMinus, kLowerBoundRow)
            neMinus = neMinus + 1
        end

        -- simulate the objective constraint row for candidates with nonzero
        -- cost when the reformulation has not yet been performed
        if objRowCols.n ~= 0 and model.col_cost_[col] ~= 0.0 then
            local objRowSize = objRowCols.n
            if model.col_cost_[col] > 0.0 then
                vecPush(iPlus, kObjectiveRow)
                nePlus = nePlus + objRowSize
            else
                vecPush(iMinus, kObjectiveRow)
                neMinus = neMinus + objRowSize
            end
        end
        return nePlus, neMinus
    end

    local function collectAffectedCols(col, set, objRowCols, mark, otherMark, affectedCols)
        for s = 0, set.n - 1 do
            local row = set[s]
            if row == kObjectiveRow then
                for t = 0, objRowCols.n - 1 do
                    local k = objRowCols[t]
                    if k ~= col then
                        if mark[k] == 0 and otherMark[k] == 0 then vecPush(affectedCols, k) end
                        mark[k] = mark[k] + 1
                    end
                end
            elseif row >= 0 then
                for index in self:getRowVector(row):iter() do
                    local k = index
                    if k ~= col then
                        if mark[k] == 0 and otherMark[k] == 0 then vecPush(affectedCols, k) end
                        mark[k] = mark[k] + 1
                    end
                end
            end
        end
    end

    -- returns the bool, neRed, mrRed
    local function checkNonZeros(col, objRowCols, iPlus, iMinus, pPlus, pMinus, affectedCols)
        -- initialise
        local neRed = 0
        local mrRed = 0

        -- check rows
        local nePlus, neMinus = checkRows(col, objRowCols, iPlus, iMinus)

        if iPlus.n == 0 or iMinus.n == 0 then
            -- other presolve reductions may handle this case (e.g., implied free
            -- column substitution)
            vecClear(iPlus)
            vecClear(iMinus)
            return false, neRed, mrRed
        end

        -- take into account other variables present in the rows
        collectAffectedCols(col, iPlus, objRowCols, pPlus, pMinus, affectedCols)
        collectAffectedCols(col, iMinus, objRowCols, pMinus, pPlus, affectedCols)

        -- compute correction term
        local correction = 0
        for t = 0, affectedCols.n - 1 do
            local k = affectedCols[t]
            correction = correction + pPlus[k] * pMinus[k]
            pPlus[k] = 0
            pMinus[k] = 0
        end

        local mPlus = iPlus.n
        local mMinus = iMinus.n
        local neOld = nePlus + neMinus
        -- note that we subtract the entries for column 'col' since these are
        -- eliminated
        local neNew = mPlus * (neMinus - mMinus) + mMinus * (nePlus - mPlus) - correction
        neRed = neOld - neNew
        mrRed = mPlus + mMinus - mPlus * mMinus
        return true, neRed, mrRed
    end

    -- returns the result and isRedundant
    local function checkNewRow(nr)
        local impliedLower = HighsCDouble.new(0)
        local impliedUpper = HighsCDouble.new(0)
        local lowerFinite = true
        local upperFinite = true
        local isRedundant = false
        local entries = nr.entries
        for t = 0, entries.n - 1 do
            local e = entries[t]
            local lb = model.col_lower_[e.col]
            local ub = model.col_upper_[e.col]
            if e.val:gt(0) then
                lowerFinite = lowerFinite and lb ~= -kHighsInf
                if lowerFinite then impliedLower:add(e.val * lb) end
                upperFinite = upperFinite and ub ~= kHighsInf
                if upperFinite then impliedUpper:add(e.val * ub) end
            else
                lowerFinite = lowerFinite and ub ~= kHighsInf
                if lowerFinite then impliedLower:add(e.val * ub) end
                upperFinite = upperFinite and lb ~= -kHighsInf
                if upperFinite then impliedUpper:add(e.val * lb) end
            end
            if not lowerFinite and not upperFinite then return Result.kOk, isRedundant end
        end

        local lower = lowerFinite and impliedLower:double() or -kHighsInf
        local upper = upperFinite and impliedUpper:double() or kHighsInf

        -- check for infeasibility
        if lower > nr.upper + primal_feastol then return Result.kPrimalInfeasible, isRedundant end

        -- check for redundancy
        isRedundant = upper <= nr.upper + primal_feastol

        return Result.kOk, isRedundant
    end

    -- returns absCoef, direction, bound
    local function getRowData(row, col, multiplier)
        local absCoef, direction, bound
        if row < 0 then
            -- artificial lower / upper bound row
            direction = 1
            absCoef = 1.0
            bound = multiplier > 0 and model.col_upper_[col] or -model.col_lower_[col]
        else
            local pPos = self:findNonzero(row, col)
            direction = multiplier * Avalue[pPos] > 0 and 1 or -1
            absCoef = math_abs(Avalue[pPos])
            bound = direction > 0 and model.row_upper_[row] or -model.row_lower_[row]
        end
        return absCoef, direction, bound
    end

    local function collectRowEntries(row, col, scale, newRowEntries, newRowMark)
        if row < 0 then return end
        for index, value in self:getRowVector(row):iter() do
            if index ~= col then
                local val = scale * value
                if newRowMark[index] == -1 then
                    newRowMark[index] = newRowEntries.n
                    vecPush(newRowEntries, { col = index, val = HighsCDouble.new(val) })
                else
                    newRowEntries[newRowMark[index]].val:add(val)
                end
            end
        end
    end

    local function isReduction(neRed, mrRed) return neRed > 0 or (neRed == 0 and mrRed > 0) end

    local function insertOriginals(rows, originals, row, col)
        if row == kUpperBoundRow then
            setInsert(rows, -(2 * col + 1))
        elseif row == kLowerBoundRow then
            setInsert(rows, -(2 * col + 2))
        else
            local it = originals[row]
            if it ~= nil then
                for x in pairs(it.has) do setInsert(rows, x) end
            else
                setInsert(rows, row)
            end
        end
    end

    local function mergeOriginals(rows, originals, plusRow, minusRow, col)
        setClear(rows)
        insertOriginals(rows, originals, plusRow, col)
        insertOriginals(rows, originals, minusRow, col)
    end

    local function cernikovRedundant(rows, originals, plusRow, minusRow, col, numColsElim)
        mergeOriginals(rows, originals, plusRow, minusRow, col)
        return rows.count > numColsElim + 2
    end

    -- reformulate objective as a constraint: min c^T x + offset becomes
    -- min z with c^T x - z <= -offset. this allows FME to eliminate
    -- continuous columns with nonzero cost.
    local function reformulateObjective()
        if model.fme_obj_col_ ~= -1 then return end

        local zCol = model.num_col_
        model.num_col_ = model.num_col_ + 1
        model.a_matrix_.num_col_ = model.a_matrix_.num_col_ + 1

        -- extend model vectors
        vecPush(model.col_cost_, 1.0)
        vecPush(model.col_lower_, -kHighsInf)
        vecPush(model.col_upper_, kHighsInf)
        vecPush(model.integrality_, HighsVarType.kContinuous)
        vecPush(model.a_matrix_.start_, model.a_matrix_.start_[model.a_matrix_.start_.n - 1])
        if model.col_names_.n > 0 then vecPush(model.col_names_, "fme_obj_z") end

        -- extend presolve vectors
        vecPush(self.colhead, -1)
        vecPush(colsize, 0)
        vecPush(colDeleted, false)
        vecPush(self.implColLower, -kHighsInf)
        vecPush(self.implColUpper, kHighsInf)
        vecPush(self.colLowerSource, -1)
        vecPush(self.colUpperSource, -1)
        vecPush(self.implRowDualSourceByCol, HPresolve.IntSet.new())
        vecPush(self.changedColFlag, true)
        vecPush(self.numProbes, 0)

        -- update implied bound structures (pointers may be invalidated by
        -- reallocation of column vectors above)
        self.impliedRowBounds:setBoundArrays(model.col_lower_, model.col_upper_, self.implColLower,
            self.implColUpper, self.colLowerSource, self.colUpperSource)
        self.impliedDualRowBounds:setNumSums(model.num_col_)

        -- register in postsolve stack
        postsolve_stack:appendColToModel()

        -- build the objective constraint row: c^T x - z <= -offset
        local offset = model.offset_
        local objIndices = vec()
        local objValues = vec()
        for j = 0, zCol - 1 do
            if not colDeleted[j] and model.col_cost_[j] ~= 0.0 then
                vecPush(objIndices, j)
                vecPush(objValues, model.col_cost_[j])
            end
        end
        vecPush(objIndices, zCol)
        vecPush(objValues, -1.0)

        -- zero out original costs and offset
        for j = 0, zCol - 1 do model.col_cost_[j] = 0.0 end
        model.offset_ = 0.0

        -- add the constraint row to the matrix
        self:addToMatrix(postsolve_stack, -kHighsInf, -offset, objIndices, objValues)

        -- register reduction so getReducedPrimalSolution can compute z
        local costEntries = vec()
        for k = 0, objIndices.n - 1 do vecPush(costEntries, { index = objIndices[k], value = objValues[k] }) end
        postsolve_stack:fourierMotzkinObjCol(zCol, offset, costEntries)

        model.fme_obj_col_ = zCol

        self:shrinkProblem(postsolve_stack)
    end

    local function collectCandidatesAndBuildHeap(candidates, heap, iPlus, iMinus, pPlus, pMinus, affectedCols,
                                                 objRowCols)
        -- compute candidates
        if not computeCandidates(candidates) then return false end
        -- set up data structures for heap
        heap:reset(model.num_col_, candidates.n)
        H.vecAssign(pPlus, model.num_col_, 0)
        H.vecAssign(pMinus, model.num_col_, 0)
        -- inspect candidates (with limits)
        local numFails = 0
        for t = 0, candidates.n - 1 do
            local col = candidates[t]
            local elimCandidate, neRed, mrRed = checkNonZeros(col, objRowCols, iPlus, iMinus, pPlus, pMinus,
                affectedCols)
            vecClear(affectedCols)
            if not elimCandidate or not isReduction(neRed, mrRed) then
                -- count number of failures
                numFails = numFails + 1
                if numFails > maxNumFails then break end
            else
                -- add to heap
                numFails = 0
                heap:push(col, neRed, mrRed)
                if heap:size() >= maxHeapSize then break end
            end
        end
        if heap:empty() then return false end
        -- heapify
        heap:heapify()
        return true
    end

    -- find index of a row within a list
    local function findRowIndex(row, rows)
        for i = 0, rows.n - 1 do
            if rows[i].header.row == row then return i end
        end
        return -1
    end

    local function collectRows(rows)
        local res = vec()
        for t = 0, rows.n - 1 do
            local r = rows[t]
            if r >= 0 then
                vecPush(res, {
                    header = { row = r, rowLower = model.row_lower_[r], rowUpper = model.row_upper_[r] },
                    rowVec = self:getRowVector(r),
                })
            end
        end
        return res
    end

    local function inheritAncestry(rowAncestry, newModelRow, parentRow, parentRowIndex, stepIndex, scale, isMinus)
        if parentRow < 0 then return end
        local it = rowAncestry[parentRow]
        if it ~= nil then
            -- rowAncestry[newModelRow] (made if it is not there)
            local list = rowAncestry[newModelRow]
            if list == nil then
                list = vec()
                rowAncestry[newModelRow] = list
            end
            for t = 0, it.n - 1 do
                local a = it[t]
                vecPush(list, { step = a.step, parentRowIndex = a.parentRowIndex, scale = a.scale * scale,
                    isMinus = a.isMinus })
            end
        end
        if parentRowIndex >= 0 then
            local list = rowAncestry[newModelRow]
            if list == nil then
                list = vec()
                rowAncestry[newModelRow] = list
            end
            vecPush(list, { step = stepIndex, parentRowIndex = parentRowIndex, scale = scale, isMinus = isMinus })
        end
    end

    -- (printLog: the "Fourier-Motzkin ..." dev log line is dropped)
    local function printLog(colsRemoved, rowsRemoved, rowsAdded) end

    -- workspace vectors
    local candidates = vec()
    local iPlus = vec()
    local iMinus = vec()
    local pPlus = vec()
    local pMinus = vec()
    local affectedCols = vec()

    -- indexed max-heap
    local heap = Heap.new()

    -- precompute the objective row: columns with nonzero cost
    -- used to simulate the objective constraint in checkRows before
    -- reformulation actually happens
    local objRowCols = vec()
    if options.presolve_fm_obj_reformulation and model.fme_obj_col_ == -1 then
        for j = 0, model.num_col_ - 1 do
            if not colDeleted[j] and model.col_cost_[j] ~= 0.0 then vecPush(objRowCols, j) end
        end
    end

    -- compute candidates and build initial heap
    if not collectCandidatesAndBuildHeap(candidates, heap, iPlus, iMinus, pPlus, pMinus, affectedCols, objRowCols) then
        return finalise(), numColsEliminated
    end

    -- vectors for computing new row entries
    local newRowEntries = vec()
    local newRowMark = H.vecNew(model.num_col_, -1)

    -- vector for storing new rows
    local newRows = vec()

    -- workspace for filtering new rows
    local rowLower = vec()
    local rowUpper = vec()
    local rowIndices = vec()
    local rowValues = vec()
    local newRowOrigins = vec()

    -- vector for saving affected candidates
    local saveAffectedCols = vec()

    -- counters for numbers of eliminations
    numColsEliminated = 0
    local numColsEliminatedBlock = 0
    local numRowsEliminated = 0
    local numRowsAdded = 0

    -- FM block data for postsolve
    local blockSteps = vec()

    -- surviving row to its ancestry (which parent rows it descends from)
    local rowAncestry = {}

    -- distinct original parent rows for each derived row (Cernikov check)
    local rowOriginals = {}
    local mergedOriginals = newSet()

    -- main loop: eliminate variables from heap
    while not heap:empty() do
        local col = heap:top()
        heap:remove(col)

        -- (`continue` in the C++ is a break out of this repeat ... until true block)
        local stop = false
        repeat
            -- if this candidate has nonzero cost and objective has not yet been
            -- reformulated, perform the reformulation now and rebuild the heap
            if model.fme_obj_col_ == -1 and model.col_cost_[col] ~= 0.0 then
                -- finalise any in-progress FM block before reformulating, since
                -- reformulateObjective pushes other reductions onto the data stack
                if blockSteps.n ~= 0 then
                    postsolve_stack:fourierMotzkinBlockFinalise(blockSteps, rowAncestry)
                    printLog(numColsEliminatedBlock, numRowsEliminated, numRowsAdded)
                    blockSteps = vec()
                    rowAncestry = {}
                    rowOriginals = {}
                    numColsEliminatedBlock = 0
                    numRowsEliminated = 0
                    numRowsAdded = 0
                end
                -- reformulate objective
                reformulateObjective()
                -- clear vector for objective and resize marker
                vecClear(objRowCols)
                H.vecResize(newRowMark, model.num_col_, -1)
                -- re-compute candidates and re-build heap
                if not collectCandidatesAndBuildHeap(candidates, heap, iPlus, iMinus, pPlus, pMinus, affectedCols,
                        objRowCols) then
                    return finalise(), numColsEliminated
                end
                break
            end

            -- compute affected columns
            local _, _, _ = checkNonZeros(col, objRowCols, iPlus, iMinus, pPlus, pMinus, affectedCols)

            -- heap data should be up-to-date

            local stepIdx = blockSteps.n

            -- perform elimination: generate new rows
            vecClear(newRows)
            for p = 0, iPlus.n - 1 do
                local pRow = iPlus[p]
                local pCoefAbs, pDirection, pBound = getRowData(pRow, col, 1)

                for m = 0, iMinus.n - 1 do
                    local mRow = iMinus[m]
                    local mCoefAbs, mDirection, mBound = getRowData(mRow, col, -1)

                    -- scale factor to preserve violation tolerances (see section 4.3):
                    local s = (pCoefAbs * mCoefAbs) / (pCoefAbs + mCoefAbs)
                    local pScale = s / pCoefAbs
                    local mScale = s / mCoefAbs

                    -- collect row entries
                    collectRowEntries(pRow, col, pDirection * pScale, newRowEntries, newRowMark)
                    collectRowEntries(mRow, col, mDirection * mScale, newRowEntries, newRowMark)

                    -- reset marker before removing near-zeros
                    for t = 0, newRowEntries.n - 1 do newRowMark[newRowEntries[t].col] = -1 end

                    -- remove near-zero entries
                    local k = 0
                    for t = 0, newRowEntries.n - 1 do
                        local e = newRowEntries[t]
                        if not HighsCDouble.abs(e.val):le(options.small_matrix_value) then
                            newRowEntries[k] = e
                            k = k + 1
                        end
                    end
                    for t = k, newRowEntries.n - 1 do newRowEntries[t] = nil end
                    newRowEntries.n = k

                    -- store new row
                    local new_upper = (HighsCDouble.new(pScale) * pBound + HighsCDouble.new(mScale) * mBound):double()
                    vecPush(newRows, {
                        entries = newRowEntries,
                        upper = new_upper,
                        plusIndex = pRow,
                        minusIndex = mRow,
                        plusScale = pDirection * pScale,
                        minusScale = mDirection * mScale,
                    })

                    -- clear vector (the stored row keeps the entries)
                    newRowEntries = vec()
                end
            end

            -- add new rows, filtering out redundant ones
            vecClear(rowLower)
            vecClear(rowUpper)
            vecClear(rowIndices)
            vecClear(rowValues)
            vecClear(newRowOrigins)

            for t = 0, newRows.n - 1 do
                local nr = newRows[t]
                local redundant
                result, redundant = checkNewRow(nr)
                if result ~= Result.kOk then return result, numColsEliminated end
                -- Cernikov redundancy check
                if not redundant and
                    not cernikovRedundant(mergedOriginals, rowOriginals, nr.plusIndex, nr.minusIndex, col,
                        numColsEliminated) then
                    local indices = vec()
                    local values = vec()
                    for u = 0, nr.entries.n - 1 do
                        local e = nr.entries[u]
                        vecPush(indices, e.col)
                        vecPush(values, e.val:double())
                    end
                    vecPush(rowLower, -kHighsInf)
                    vecPush(rowUpper, nr.upper)
                    vecPush(rowIndices, indices)
                    vecPush(rowValues, values)
                    vecPush(newRowOrigins, {
                        plusRow = nr.plusIndex,
                        minusRow = nr.minusIndex,
                        plusScale = nr.plusScale,
                        minusScale = nr.minusScale,
                    })
                end
            end

            -- serialize row data for postsolve before addToMatrix invalidates slices
            local plusRows = collectRows(iPlus)
            local minusRows = collectRows(iMinus)

            -- push row data for this elimination step onto the postsolve stack
            postsolve_stack:fourierMotzkinBlockPushStep(col, plusRows, minusRows)

            -- save block metadata
            vecPush(blockSteps, {
                header = {
                    colLower = model.col_lower_[col],
                    colUpper = model.col_upper_[col],
                    col = col,
                    numPlus = plusRows.n,
                    numMinus = minusRows.n,
                },
                newRows = vec(),
            })

            -- add new rows to matrix
            local firstNewRow = model.num_row_
            if not self:addToMatrix(postsolve_stack, rowLower, rowUpper, rowIndices, rowValues) then
                return finalise(), numColsEliminated
            end
            numRowsAdded = numRowsAdded + rowIndices.n

            -- build FmeNewRow data and ancestry for this step
            local stepNewRows = blockSteps[blockSteps.n - 1].newRows
            for k = 0, newRowOrigins.n - 1 do
                local newModelRow = firstNewRow + k
                local origin = newRowOrigins[k]
                local pIdx = findRowIndex(origin.plusRow, plusRows)
                local mIdx = findRowIndex(origin.minusRow, minusRows)
                inheritAncestry(rowAncestry, newModelRow, origin.plusRow, pIdx, stepIdx, origin.plusScale, false)
                inheritAncestry(rowAncestry, newModelRow, origin.minusRow, mIdx, stepIdx, origin.minusScale, true)
                mergeOriginals(mergedOriginals, rowOriginals, origin.plusRow, origin.minusRow, col)
                rowOriginals[newModelRow] = setCopy(mergedOriginals)
                vecPush(stepNewRows, { row = newModelRow, plusParentIdx = pIdx, minusParentIdx = mIdx })
            end

            -- mark column as deleted
            self:markColDeleted(col)
            numColsEliminatedBlock = numColsEliminatedBlock + 1
            numColsEliminated = numColsEliminated + 1

            -- remove old rows containing col (skip bound rows)
            for t = 0, iPlus.n - 1 do
                local rp = iPlus[t]
                if rp >= 0 then
                    rowAncestry[rp] = nil
                    rowOriginals[rp] = nil
                    self:removeRow(rp)
                    numRowsEliminated = numRowsEliminated + 1
                end
            end
            for t = 0, iMinus.n - 1 do
                local rm = iMinus[t]
                if rm >= 0 then
                    rowAncestry[rm] = nil
                    rowOriginals[rm] = nil
                    if not rowDeleted[rm] then
                        self:removeRow(rm)
                        numRowsEliminated = numRowsEliminated + 1
                    end
                end
            end

            -- update affected candidates in the heap
            saveAffectedCols, affectedCols = affectedCols, saveAffectedCols
            for t = 0, saveAffectedCols.n - 1 do
                local k = saveAffectedCols[t]
                -- check if variable is a candidate
                local isCandidateCol = isCandidate(k)
                -- skip variable if it is not on the heap and no candidate
                if heap:contains(k) or isCandidateCol then
                    -- check column non-zeros
                    local ne = 0
                    local mr = 0
                    local elimCandidate = false
                    if isCandidateCol then
                        elimCandidate, ne, mr = checkNonZeros(k, objRowCols, iPlus, iMinus, pPlus, pMinus,
                            affectedCols)
                    end
                    vecClear(affectedCols)
                    if not elimCandidate or not isReduction(ne, mr) then
                        -- no candidate or not beneficial -> remove from heap
                        heap:remove(k)
                    elseif not heap:contains(k) then
                        -- new candidate -> insert into heap
                        heap:insert(k, ne, mr)
                    else
                        -- update heap
                        heap:update(k, ne, mr)
                    end
                end
            end
            vecClear(saveAffectedCols)

            if self:checkLimits(postsolve_stack) ~= Result.kOk then stop = true end
        until true
        if stop then break end
    end

    if numColsEliminatedBlock > 0 then
        -- finalize the FM block
        postsolve_stack:fourierMotzkinBlockFinalise(blockSteps, rowAncestry)

        -- log message
        printLog(numColsEliminatedBlock, numRowsEliminated, numRowsAdded)
    end

    return finalise(), numColsEliminated
end
