-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HighsPostsolveStack.cpp and HighsPostsolveStack.h, HiGHS 1.16.0. MIT licence.
--
-- presolve::HighsPostsolveStack is H.HighsPostsolveStack (PORTING.md: the
-- presolve:: namespace is flattened). Its nested types are fields of the
-- class: H.HighsPostsolveStack.OrigRowType.kCut, .RowType.kEq, .Nonzero,
-- .FmeRowHeader, .FixedCol, ... and the enum class ReductionType.
--
-- Calling conventions of this file:
--   * The push functions keep their C++ parameter lists. Where C++ takes a
--     HighsMatrixSlice<...> (a template), the argument is a slice of
--     util/HighsMatrixSlice.lua, walked as every slice is:
--     `for index, value in slice:iter() do`.
--   * getOrigColIndex() / getOrigRowIndex() return the vector,
--     getOrigColIndex(col) / getOrigRowIndex(row) one entry (the overloads).
--   * appendToModel(numRows, numRowsToAppend, rowType) returns the new
--     numRows (HighsInt& numRows is an in-out scalar).
--   * undo(options, solution, basis [, numReductions [, report_col [, thread_safe]]])
--     and undoPrimal(options, solution [, report_col [, thread_safe]]) change
--     solution and basis in place, as in C++.
--   * A std::pair stored in `reductions` is { first = type, second = position }.
--   * fourierMotzkinBlockPushStep(col, plusRows, minusRows): plusRows and
--     minusRows are vectors of FmeRowData { header = FmeRowHeader, rowVec = slice }.
--     fourierMotzkinBlockFinalise(blockSteps, rowAncestry): blockSteps a
--     vector of FmeBlockStep { header = FmeStepHeader, newRows = vector of
--     FmeNewRow }, rowAncestry a Lua table from row to a vector of
--     FmeAncestryEntry (the std::unordered_map).
--
-- The reductions are stored on util/HighsDataStack (H.HighsDataStack) as
-- Lua values, which the stack copies as the C++ copies bytes:
-- `stack:push(record)` and `stack:push(vector)`, and `stack:pop(r)` fills the
-- record or vector r and returns it (`reductionValues.pop(reduction)` is
-- `local reduction = stack:pop(FixedCol.new())`); a scalar is `x = stack:pop()`.
-- The record types are structs with the C++ field names and their methods
-- (`reduction:undo(...)`).
local H = LibILP.highs

local vec, vecNew, vecPush, vecResize, vecCopy, vecClear = H.vec, H.vecNew, H.vecPush, H.vecResize, H.vecCopy, H.vecClear
local HighsCDouble = H.HighsCDouble
local HighsBasisStatus = H.HighsBasisStatus
local kHighsInf = H.kHighsInf
local math_abs, math_floor, math_ceil = math.abs, math.floor, math.ceil
local stdmin, stdmax = H.stdmin, H.stdmax
local setmetatable, type, pairs, rawget = setmetatable, type, pairs, rawget
local table_sort = table.sort

local HighsPostsolveStack = {}
HighsPostsolveStack.__index = HighsPostsolveStack
H.HighsPostsolveStack = HighsPostsolveStack

-- std::signbit
local function signbit(x)
    return x < 0 or (x == 0 and 1 / x < 0)
end

local function fractionality(x)
    return (H.fractionality(x))
end

local isfinite = H.isfinite -- (NaN-safe in the game: util/HighsVec)

local isnan = H.isnan


--------------------------------------------------------------------------
-- Enums and small structs of the header
--------------------------------------------------------------------------

HighsPostsolveStack.OrigRowType = { kOriginal = 0, kCut = 1, kAppended = 2 }
local OrigRowType = HighsPostsolveStack.OrigRowType

HighsPostsolveStack.RowType = { kGeq = 0, kLeq = 1, kEq = 2 }
local RowType = HighsPostsolveStack.RowType

-- tags for reduction
HighsPostsolveStack.ReductionType = {
    kLinearTransform = 0,
    kFreeColSubstitution = 1,
    kDoubletonEquation = 2,
    kEqualityRowAddition = 3,
    kEqualityRowAdditions = 4,
    kSingletonRow = 5,
    kFixedCol = 6,
    kRedundantRow = 7,
    kImpliedEquation = 8,
    kForcingRow = 9,
    kForcingColumn = 10,
    kForcingColumnRemovedRow = 11,
    kDuplicateRow = 12,
    kDuplicateColumn = 13,
    kZeroObjSingletonContinuousCol = 14,
    kFourierMotzkinBlock = 15,
    kFourierMotzkinObjCol = 16,
}
local ReductionType = HighsPostsolveStack.ReductionType

-- A struct type: Class.new(...) takes the fields in the order of the C++
-- aggregate initialisation; with no arguments the fields are zero.
local function struct(name, fields)
    local class = {}
    class.__index = class
    HighsPostsolveStack[name] = class
    function class.new(...)
        local self = setmetatable({}, class)
        local count = select("#", ...)
        for k = 1, #fields do
            local field = fields[k]
            local value
            if k <= count then value = (select(k, ...)) end
            if value == nil then value = field[2] end
            self[field[1]] = value
        end
        return self
    end
    return class
end

local Nonzero = struct("Nonzero", { { "index", 0 }, { "value", 0 } })
local FmeRowHeader = struct("FmeRowHeader", { { "row", 0 }, { "rowLower", 0 }, { "rowUpper", 0 } })
struct("FmeRowData", { { "header", nil }, { "rowVec", nil } })
local FmeStepHeader = struct("FmeStepHeader", {
    { "colLower", 0 }, { "colUpper", 0 }, { "col", 0 }, { "numPlus", 0 }, { "numMinus", 0 } })
local FmeDescendant = struct("FmeDescendant", { { "row", 0 }, { "scaleFactor", 0 } })
local FmeNewRow = struct("FmeNewRow", { { "row", 0 }, { "plusParentIdx", 0 }, { "minusParentIdx", 0 } })
struct("FmeAncestryEntry", { { "step", 0 }, { "parentRowIndex", 0 }, { "scale", 0 }, { "isMinus", false } })
struct("FmeBlockStep", { { "header", nil }, { "newRows", nil } })

local function newNonzero(index, value) return setmetatable({ index = index, value = value }, Nonzero) end

--------------------------------------------------------------------------
-- The reduction records
--------------------------------------------------------------------------

-- transform a column x by a linear mapping with a new column x'.
-- I.e. substitute x = a * x' + b
local LinearTransform = struct("LinearTransform", { { "scale", 0 }, { "constant", 0 }, { "col", 0 } })

local FourierMotzkinObjCol = struct("FourierMotzkinObjCol", { { "offset", 0 }, { "col", 0 } })

local FreeColSubstitution = struct("FreeColSubstitution", {
    { "rhs", 0 }, { "colCost", 0 }, { "row", 0 }, { "col", 0 }, { "rowType", 0 } })

local DoubletonEquation = struct("DoubletonEquation", {
    { "coef", 0 }, { "coefSubst", 0 }, { "rhs", 0 }, { "substLower", 0 }, { "substUpper", 0 },
    { "substCost", 0 }, { "row", 0 }, { "colSubst", 0 }, { "col", 0 }, { "lowerTightened", false },
    { "upperTightened", false }, { "rowType", 0 } })

local EqualityRowAddition = struct("EqualityRowAddition", { { "row", 0 }, { "addedEqRow", 0 }, { "eqRowScale", 0 } })

local EqualityRowAdditions = struct("EqualityRowAdditions", { { "addedEqRow", 0 } })

local SingletonRow = struct("SingletonRow", {
    { "coef", 0 }, { "row", 0 }, { "col", 0 }, { "colLowerTightened", false }, { "colUpperTightened", false } })

-- column fixed to lower or upper bound
local FixedCol = struct("FixedCol", { { "fixValue", 0 }, { "colCost", 0 }, { "col", 0 }, { "fixType", 0 } })

local RedundantRow = struct("RedundantRow", { { "row", 0 } })

local ImpliedEquation = struct("ImpliedEquation", { { "row", 0 }, { "atLower", false } })

local ForcingRow = struct("ForcingRow", { { "side", 0 }, { "row", 0 }, { "rowType", 0 } })

local ForcingColumn = struct("ForcingColumn", {
    { "colCost", 0 }, { "colBound", 0 }, { "col", 0 }, { "atInfiniteUpper", false }, { "colIntegral", false } })

local ForcingColumnRemovedRow = struct("ForcingColumnRemovedRow", { { "rhs", 0 }, { "row", 0 } })

local DuplicateRow = struct("DuplicateRow", {
    { "duplicateRowScale", 0 }, { "duplicateRow", 0 }, { "row", 0 }, { "rowLowerTightened", false },
    { "rowUpperTightened", false } })

local DuplicateColumn = struct("DuplicateColumn", {
    { "colScale", 0 }, { "colLower", 0 }, { "colUpper", 0 }, { "duplicateColLower", 0 },
    { "duplicateColUpper", 0 }, { "col", 0 }, { "duplicateCol", 0 }, { "colIntegral", false },
    { "duplicateColIntegral", false } })

local ZeroObjSingletonContinuousCol = struct("ZeroObjSingletonContinuousCol", {
    { "origRowLower", 0 }, { "origRowUpper", 0 }, { "new_row_lb", 0 }, { "new_row_ub", 0 }, { "lb", 0 },
    { "ub", 0 }, { "coef", 0 }, { "col", 0 }, { "row", 0 } })

local FmeParentRow = struct("FmeParentRow", { { "header", nil }, { "coef", 0 }, { "entries", nil }, { "descendants", nil } })
local FmeStepData = struct("FmeStepData", { { "header", nil }, { "plusRows", nil }, { "minusRows", nil }, { "newRows", nil } })

--------------------------------------------------------------------------
-- The class
--------------------------------------------------------------------------

function HighsPostsolveStack.new()
    return setmetatable({
        debug_prev_numreductions = 0,
        debug_prev_col_lower = 0,
        debug_prev_col_upper = 0,
        debug_prev_row_lower = 0,
        debug_prev_row_upper = 0,

        reductionValues = H.HighsDataStack.new(),
        reductions = vec(),
        origColIndex = vec(),
        origRowIndex = vec(),
        origRowType = vec(),
        linearlyTransformable = vec(),

        rowValues = vec(),
        colValues = vec(),
        origNumCol = -1,
        origNumRow = -1,
        numAppendedRows = 0,
        nextRowIndex = -1,
        nextColIndex = -1,
    }, HighsPostsolveStack)
end

-- the HighsDataStack member reductionValues
local function values(self) return self.reductionValues end

function HighsPostsolveStack:reductionAdded(type_)
    local position = values(self):getCurrentDataSize()
    vecPush(self.reductions, { first = type_, second = position })
end

local reductionTypeStrings = {
    [ReductionType.kLinearTransform] = "Linear transform",
    [ReductionType.kFreeColSubstitution] = "Free col substitution",
    [ReductionType.kDoubletonEquation] = "Doubleton equation",
    [ReductionType.kEqualityRowAddition] = "Equality row addition",
    [ReductionType.kEqualityRowAdditions] = "Equality row additions",
    [ReductionType.kSingletonRow] = "Singleton row",
    [ReductionType.kFixedCol] = "Fixed col",
    [ReductionType.kRedundantRow] = "Redundant Row",
    [ReductionType.kForcingRow] = "Forcing row",
    [ReductionType.kForcingColumn] = "Forcing column",
    [ReductionType.kForcingColumnRemovedRow] = "Forcing column removed row",
    [ReductionType.kDuplicateRow] = "Duplicate row",
    [ReductionType.kDuplicateColumn] = "Duplicate column",
    [ReductionType.kImpliedEquation] = "Implied equation",
    [ReductionType.kZeroObjSingletonContinuousCol] = "Zero obj singleton continuous col",
    [ReductionType.kFourierMotzkinBlock] = "Fourier-Motzkin block",
    [ReductionType.kFourierMotzkinObjCol] = "Fourier-Motzkin obj col",
}

function HighsPostsolveStack:presolveTypeToString(type_)
    return reductionTypeStrings[type_] or "Unknown"
end

-- const std::vector<HighsInt>& getOrigColIndex() const, and
-- HighsInt getOrigColIndex(HighsInt col) const
function HighsPostsolveStack:getOrigColIndex(col)
    if col == nil then return self.origColIndex end
    return self.origColIndex[col]
end

function HighsPostsolveStack:getOrigRowIndex(row)
    if row == nil then return self.origRowIndex end
    return self.origRowIndex[row]
end

function HighsPostsolveStack:isOrigCol(col) return self.origColIndex[col] < self.origNumCol end

-- Returns presolved-space indices of columns from the original model
function HighsPostsolveStack:getOrigCols()
    local cols = vec()
    for i = 0, self.origColIndex.n - 1 do
        if self:isOrigCol(i) then vecPush(cols, i) end
    end
    return cols
end

function HighsPostsolveStack:isOrigRow(row) return self.origRowType[row] == OrigRowType.kOriginal end

function HighsPostsolveStack:isAppendedRow(row) return self.origRowType[row] == OrigRowType.kAppended end

function HighsPostsolveStack:isCutRow(row) return self.origRowType[row] == OrigRowType.kCut end

function HighsPostsolveStack:setRowType(row, type_) self.origRowType[row] = type_ end

-- Returns presolved-space indices of rows from the original model
function HighsPostsolveStack:getOrigRows()
    local rows = vec()
    for i = 0, self.origRowType.n - 1 do
        if self:isOrigRow(i) then vecPush(rows, i) end
    end
    return rows
end

-- Returns presolved-space indices of rows that are cuts
function HighsPostsolveStack:getCutRows()
    local rows = vec()
    -- keep reverse loop to avoid behavior changes
    for i = self.origRowType.n - 1, 0, -1 do
        if self:isCutRow(i) then vecPush(rows, i) end
    end
    return rows
end

-- Returns presolved-space indices of rows that are not cuts (original +
-- appended)
function HighsPostsolveStack:getNonCutRows()
    local rows = vec()
    for i = 0, self.origRowType.n - 1 do
        if not self:isCutRow(i) then vecPush(rows, i) end
    end
    return rows
end

-- HighsInt& numRows is returned
function HighsPostsolveStack:appendToModel(numRows, numRowsToAppend, rowType)
    if numRowsToAppend <= 0 then return numRows end
    local currNumRow = self.origRowIndex.n
    local newNumRow = currNumRow + numRowsToAppend
    vecResize(self.origRowIndex, newNumRow)
    vecResize(self.origRowType, newNumRow, rowType)
    for i = currNumRow, newNumRow - 1 do
        self.origRowIndex[i] = self.nextRowIndex
        self.nextRowIndex = self.nextRowIndex + 1
    end
    numRows = numRows + numRowsToAppend
    return numRows
end

function HighsPostsolveStack:getPresolvedIndex(original_index, original_indices)
    for i = 0, original_indices.n - 1 do
        -- If found, return the index after subtracting the base iterator
        if original_indices[i] == original_index then return i end
    end
    return -1
end

function HighsPostsolveStack:getPresolvedColumnIndex(original_col_index)
    return self:getPresolvedIndex(original_col_index, self.origColIndex)
end

function HighsPostsolveStack:getPresolvedRowIndex(original_row_index)
    return self:getPresolvedIndex(original_row_index, self.origRowIndex)
end

function HighsPostsolveStack:appendCutsToModel(numCuts)
    self.origNumRow = self:appendToModel(self.origNumRow, numCuts, OrigRowType.kCut)
end

function HighsPostsolveStack:appendRowsToModel(numRows)
    self.numAppendedRows = self:appendToModel(self.numAppendedRows, numRows, OrigRowType.kAppended)
end

function HighsPostsolveStack:removeCutsFromModel(numCuts)
    if numCuts <= 0 then return end
    self.origNumRow = self.origNumRow - numCuts
    local newSize = 0
    local origRowIndex, origRowType = self.origRowIndex, self.origRowType
    for i = 0, origRowIndex.n - 1 do
        if origRowType[i] ~= OrigRowType.kCut then
            if i ~= newSize then
                origRowIndex[newSize] = origRowIndex[i]
                origRowType[newSize] = origRowType[i]
            end
            newSize = newSize + 1
        end
    end
    vecResize(origRowIndex, newSize)
    vecResize(origRowType, newSize)
end

function HighsPostsolveStack:getOrigNumRow() return self.origNumRow end

function HighsPostsolveStack:getOrigNumCol() return self.origNumCol end

function HighsPostsolveStack:getNextRowIndex() return self.nextRowIndex end

function HighsPostsolveStack:getNextColIndex() return self.nextColIndex end

function HighsPostsolveStack:appendColToModel()
    vecPush(self.origColIndex, self.nextColIndex)
    self.nextColIndex = self.nextColIndex + 1
    vecPush(self.linearlyTransformable, false)
end

function HighsPostsolveStack:initializeIndexMaps(numRow, numCol)
    self.origNumRow = numRow
    self.origNumCol = numCol
    self.nextRowIndex = numRow
    self.nextColIndex = numCol

    vecResize(self.origRowIndex, numRow)
    for i = 0, numRow - 1 do self.origRowIndex[i] = i end -- std::iota

    vecResize(self.origRowType, numRow, OrigRowType.kOriginal)

    vecResize(self.origColIndex, numCol)
    for i = 0, numCol - 1 do self.origColIndex[i] = i end -- std::iota

    vecResize(self.linearlyTransformable, numCol, true)
end

function HighsPostsolveStack:compressIndexMaps(newRowIndex, newColIndex)
    self:compressColIndexMap(newColIndex)
    self:compressRowIndexMap(newRowIndex)
end

function HighsPostsolveStack:compressRowIndexMap(newRowIndex)
    self:compressIndexMap(newRowIndex, self.origRowIndex)
    self:compressIndexMap(newRowIndex, self.origRowType)
end

function HighsPostsolveStack:compressColIndexMap(newColIndex)
    self:compressIndexMap(newColIndex, self.origColIndex)
end

function HighsPostsolveStack:compressIndexMap(newIndex, origIndex)
    local numEn = origIndex.n
    for i = 0, newIndex.n - 1 do
        if newIndex[i] == -1 then
            numEn = numEn - 1
        else
            origIndex[newIndex[i]] = origIndex[i]
        end
    end
    vecResize(origIndex, numEn)
end

--------------------------------------------------------------------------
-- The push functions that HPresolve calls
--------------------------------------------------------------------------

-- values.clear(); for (const HighsSliceNonzero& nz : slice)
-- values.emplace_back(origIndex[nz.index()], nz.value()); (skipping the
-- entry of index skipIndex, as forcingColumnRemovedRow does)
local function translateSlice(values_, slice, origIndex, skipIndex)
    vecClear(values_)
    for index, value in slice:iter() do
        if index ~= skipIndex then vecPush(values_, newNonzero(origIndex[index], value)) end
    end
end

-- transform a column x by a linear mapping with a new column x'.
-- I.e. substitute x = scale * x' + constant
function HighsPostsolveStack:linearTransform(col, scale, constant)
    values(self):push(LinearTransform.new(scale, constant, self.origColIndex[col]))
    self:reductionAdded(ReductionType.kLinearTransform)
end

function HighsPostsolveStack:freeColSubstitution(row, col, rhs, colCost, rowType, rowVec, colVec)
    translateSlice(self.rowValues, rowVec, self.origColIndex)
    translateSlice(self.colValues, colVec, self.origRowIndex)

    local stack = values(self)
    stack:push(FreeColSubstitution.new(rhs, colCost, self.origRowIndex[row], self.origColIndex[col], rowType))
    stack:push(self.rowValues)
    stack:push(self.colValues)
    self:reductionAdded(ReductionType.kFreeColSubstitution)
end

function HighsPostsolveStack:zeroCostSingleton(row, col, origRowLower, origRowUpper, new_row_lb, new_row_ub, lb, ub,
                                               coef, rowVec)
    translateSlice(self.rowValues, rowVec, self.origColIndex)

    local stack = values(self)
    stack:push(ZeroObjSingletonContinuousCol.new(origRowLower, origRowUpper, new_row_lb, new_row_ub, lb, ub, coef,
        self.origColIndex[col], self.origRowIndex[row]))
    stack:push(self.rowValues)
    self:reductionAdded(ReductionType.kZeroObjSingletonContinuousCol)
end

function HighsPostsolveStack:fourierMotzkinBlockPushStep(col, plusRows, minusRows)
    local stack = values(self)
    local origColIndex, origRowIndex = self.origColIndex, self.origRowIndex
    -- the C++ has the same loop twice, for plusRows and for minusRows
    local function pushRows(rows)
        local headers = vec()
        local coefs = vec()
        for r = 0, rows.n - 1 do
            local rd = rows[r]
            local translated = vec()
            local coef = 0.0
            for index, value in rd.rowVec:iter() do
                if index == col then
                    coef = value
                else
                    vecPush(translated, newNonzero(origColIndex[index], value))
                end
            end
            stack:push(translated)
            vecPush(coefs, coef)
            vecPush(headers, FmeRowHeader.new(origRowIndex[rd.header.row], rd.header.rowLower, rd.header.rowUpper))
        end
        stack:push(coefs)
        stack:push(headers)
    end
    pushRows(plusRows)
    pushRows(minusRows)
end

function HighsPostsolveStack:fourierMotzkinBlockFinalise(blockSteps, rowAncestry)
    local stack = values(self)
    local numSteps = blockSteps.n

    local plusDescendantsAll = vecNew(numSteps, false)
    local minusDescendantsAll = vecNew(numSteps, false)
    for s = 0, numSteps - 1 do
        plusDescendantsAll[s] = vec()
        for p = 0, blockSteps[s].header.numPlus - 1 do vecPush(plusDescendantsAll[s], vec()) end
        minusDescendantsAll[s] = vec()
        for m = 0, blockSteps[s].header.numMinus - 1 do vecPush(minusDescendantsAll[s], vec()) end
    end
    -- std::unordered_map: the rows are visited in increasing order here
    local rows = {}
    for row in pairs(rowAncestry) do rows[#rows + 1] = row end
    table_sort(rows)
    for k = 1, #rows do
        local row = rows[k]
        local origRow = self.origRowIndex[row]
        local entries = rowAncestry[row]
        for e = 0, entries.n - 1 do
            local a = entries[e]
            if a.isMinus then
                vecPush(minusDescendantsAll[a.step][a.parentRowIndex], FmeDescendant.new(origRow, a.scale))
            else
                vecPush(plusDescendantsAll[a.step][a.parentRowIndex], FmeDescendant.new(origRow, a.scale))
            end
        end
    end

    for s = 0, numSteps - 1 do
        for p = 0, blockSteps[s].header.numPlus - 1 do stack:push(plusDescendantsAll[s][p]) end
        for m = 0, blockSteps[s].header.numMinus - 1 do stack:push(minusDescendantsAll[s][m]) end
    end

    for s = 0, numSteps - 1 do
        local list = vec()
        local newRows = blockSteps[s].newRows
        for k = 0, newRows.n - 1 do
            local nr = newRows[k]
            vecPush(list, FmeNewRow.new(self.origRowIndex[nr.row], nr.plusParentIdx, nr.minusParentIdx))
        end
        stack:push(list)
    end

    for s = 0, numSteps - 1 do
        local h = blockSteps[s].header
        stack:push(FmeStepHeader.new(h.colLower, h.colUpper, self.origColIndex[h.col], h.numPlus, h.numMinus))
    end

    stack:push(numSteps)
    self:reductionAdded(ReductionType.kFourierMotzkinBlock)
end

function HighsPostsolveStack:fourierMotzkinObjCol(col, offset, costEntries)
    local stack = values(self)
    stack:push(FourierMotzkinObjCol.new(offset, self.origColIndex[col]))
    local translatedEntries = vec()
    for k = 0, costEntries.n - 1 do
        local entry = costEntries[k]
        if entry.index ~= col then
            vecPush(translatedEntries, newNonzero(self.origColIndex[entry.index], entry.value))
        end
    end
    stack:push(translatedEntries)
    self:reductionAdded(ReductionType.kFourierMotzkinObjCol)
end

function HighsPostsolveStack:doubletonEquation(row, colSubst, col, coefSubst, coef, rhs, substLower, substUpper,
                                               substCost, lowerTightened, upperTightened, rowType, colVec)
    translateSlice(self.colValues, colVec, self.origRowIndex)

    local stack = values(self)
    stack:push(DoubletonEquation.new(coef, coefSubst, rhs, substLower, substUpper, substCost,
        row == -1 and -1 or self.origRowIndex[row], self.origColIndex[colSubst], self.origColIndex[col],
        lowerTightened, upperTightened, rowType))
    stack:push(self.colValues)
    self:reductionAdded(ReductionType.kDoubletonEquation)
end

function HighsPostsolveStack:equalityRowAddition(row, addedEqRow, eqRowScale, eqRowVec)
    translateSlice(self.rowValues, eqRowVec, self.origColIndex)

    local stack = values(self)
    stack:push(EqualityRowAddition.new(self.origRowIndex[row], self.origRowIndex[addedEqRow], eqRowScale))
    stack:push(self.rowValues)
    self:reductionAdded(ReductionType.kEqualityRowAddition)
end

-- targetRows: a vector of Nonzero (std::vector<Nonzero>)
function HighsPostsolveStack:equalityRowAdditions(addedEqRow, eqRowVec, targetRows)
    translateSlice(self.rowValues, eqRowVec, self.origColIndex)

    local stack = values(self)
    stack:push(EqualityRowAdditions.new(self.origRowIndex[addedEqRow]))
    stack:push(self.rowValues)
    -- On entry, targetRows are in the presolved space, but in
    -- postsolve they need to be in the original space. For
    -- equalityRowAddition the transformation is simply
    -- origRowIndex[row], but for equalityRowAdditions all indices
    -- must be transformed in the std::vector<Nonzero> targetRows
    -- (std::vector<Nonzero> orig_targetRows = targetRows; then the indices)
    local orig_targetRows = vec()
    for k = 0, targetRows.n - 1 do
        vecPush(orig_targetRows, newNonzero(self.origRowIndex[targetRows[k].index], targetRows[k].value))
    end
    stack:push(orig_targetRows)
    self:reductionAdded(ReductionType.kEqualityRowAdditions)
end

function HighsPostsolveStack:singletonRow(row, col, coef, tightenedColLower, tightenedColUpper)
    values(self):push(SingletonRow.new(coef, self.origRowIndex[row], self.origColIndex[col], tightenedColLower,
        tightenedColUpper))
    self:reductionAdded(ReductionType.kSingletonRow)
end

-- the body that fixedColAtLower, fixedColAtUpper, fixedColAtZero and
-- removedFixedCol have in common
local function pushFixedCol(self, col, fixValue, colCost, colVec, fixType)
    translateSlice(self.colValues, colVec, self.origRowIndex)

    local stack = values(self)
    stack:push(FixedCol.new(fixValue, colCost, self.origColIndex[col], fixType))
    stack:push(self.colValues)
    self:reductionAdded(ReductionType.kFixedCol)
end

function HighsPostsolveStack:fixedColAtLower(col, fixValue, colCost, colVec)
    pushFixedCol(self, col, fixValue, colCost, colVec, HighsBasisStatus.kLower)
end

function HighsPostsolveStack:fixedColAtUpper(col, fixValue, colCost, colVec)
    pushFixedCol(self, col, fixValue, colCost, colVec, HighsBasisStatus.kUpper)
end

function HighsPostsolveStack:fixedColAtZero(col, colCost, colVec)
    pushFixedCol(self, col, 0.0, colCost, colVec, HighsBasisStatus.kZero)
end

function HighsPostsolveStack:removedFixedCol(col, fixValue, colCost, colVec)
    pushFixedCol(self, col, fixValue, colCost, colVec, HighsBasisStatus.kNonbasic)
end

-- HighsInt* index, double* value: the two vectors and one optional offset at
-- the end, the position both pointers point at (index + offset and value +
-- offset; nil is 0), as HighsCompressedSlice.new takes them; nil for the
-- vectors where the C++ passes nullptr (col_nnz is then 0).
function HighsPostsolveStack:removedModelFixedCol(col, fixValue, colCost, col_nnz, index, value, offset)
    offset = offset or 0
    local colValues = self.colValues
    vecClear(colValues)
    for iEl = 0, col_nnz - 1 do
        vecPush(colValues, newNonzero(self.origRowIndex[index[offset + iEl]], value[offset + iEl]))
    end

    local stack = values(self)
    stack:push(FixedCol.new(fixValue, colCost, self.origColIndex[col], HighsBasisStatus.kNonbasic))
    stack:push(colValues)
    self:reductionAdded(ReductionType.kFixedCol)
end

function HighsPostsolveStack:redundantRow(row)
    values(self):push(RedundantRow.new(self.origRowIndex[row]))
    self:reductionAdded(ReductionType.kRedundantRow)
end

function HighsPostsolveStack:impliedEquation(row, atLower, rowVec)
    translateSlice(self.rowValues, rowVec, self.origColIndex)
    local stack = values(self)
    stack:push(ImpliedEquation.new(self.origRowIndex[row], atLower))
    stack:push(self.rowValues)
    self:reductionAdded(ReductionType.kImpliedEquation)
end

function HighsPostsolveStack:forcingRow(row, rowVec, side, rowType)
    translateSlice(self.rowValues, rowVec, self.origColIndex)

    local stack = values(self)
    stack:push(ForcingRow.new(side, self.origRowIndex[row], rowType))
    stack:push(self.rowValues)
    self:reductionAdded(ReductionType.kForcingRow)
end

function HighsPostsolveStack:forcingColumn(col, colVec, cost, boundVal, atInfiniteUpper, colIntegral)
    translateSlice(self.colValues, colVec, self.origRowIndex)

    local stack = values(self)
    stack:push(ForcingColumn.new(cost, boundVal, self.origColIndex[col], atInfiniteUpper, colIntegral))
    stack:push(self.colValues)
    self:reductionAdded(ReductionType.kForcingColumn)
end

function HighsPostsolveStack:forcingColumnRemovedRow(forcingCol, row, rhs, rowVec)
    translateSlice(self.rowValues, rowVec, self.origColIndex, forcingCol)

    local stack = values(self)
    stack:push(ForcingColumnRemovedRow.new(rhs, self.origRowIndex[row]))
    stack:push(self.rowValues)
    self:reductionAdded(ReductionType.kForcingColumnRemovedRow)
end

function HighsPostsolveStack:duplicateRow(row, rowUpperTightened, rowLowerTightened, duplicateRow, duplicateRowScale)
    -- The surviving row must not be a cut absorbing a non-cut
    -- constraint. detectParallelRowsAndCols ensures this by
    -- iterating non-cut rows before cut rows.
    values(self):push(DuplicateRow.new(duplicateRowScale, self.origRowIndex[duplicateRow], self.origRowIndex[row],
        rowLowerTightened, rowUpperTightened))
    self:reductionAdded(ReductionType.kDuplicateRow)
end

function HighsPostsolveStack:duplicateColumn(colScale, colLower, colUpper, duplicateColLower, duplicateColUpper, col,
                                             duplicateCol, colIntegral, duplicateColIntegral, ok_merge_tolerance)
    local origCol = self.origColIndex[col]
    local origDuplicateCol = self.origColIndex[duplicateCol]
    local debug_values = DuplicateColumn.new(colScale, colLower, colUpper, duplicateColLower, duplicateColUpper,
        origCol, origDuplicateCol, colIntegral, duplicateColIntegral)
    local ok_merge = DuplicateColumn.okMerge(debug_values, ok_merge_tolerance)
    local prevent_illegal_merge = true
    if not ok_merge and prevent_illegal_merge then return false end
    values(self):push(debug_values)

    self:reductionAdded(ReductionType.kDuplicateColumn)

    -- mark columns as not linearly transformable
    self.linearlyTransformable[origCol] = false
    self.linearlyTransformable[origDuplicateCol] = false
    return true
end

function HighsPostsolveStack:getReducedPrimalSolution(origPrimalSolution)
    local reducedSolution = vecCopy(origPrimalSolution)
    vecResize(reducedSolution, self.nextColIndex, 0.0)

    local stack = values(self)
    for k = 0, self.reductions.n - 1 do
        local primalColTransformation = self.reductions[k]
        local first = primalColTransformation.first
        if first == ReductionType.kDuplicateColumn then
            stack:setPosition(primalColTransformation.second)
            local duplicateColReduction = stack:pop(DuplicateColumn.new())
            duplicateColReduction:transformToPresolvedSpace(reducedSolution)
        elseif first == ReductionType.kLinearTransform then
            stack:setPosition(primalColTransformation.second)
            local linearTransform = stack:pop(LinearTransform.new())
            linearTransform:transformToPresolvedSpace(reducedSolution)
        end
    end

    local reducedNumCol = self.origColIndex.n
    for i = 0, reducedNumCol - 1 do reducedSolution[i] = reducedSolution[self.origColIndex[i]] end

    vecResize(reducedSolution, reducedNumCol)
    return reducedSolution
end

function HighsPostsolveStack:isColLinearlyTransformable(col)
    return self.linearlyTransformable[self.origColIndex[col]]
end

function HighsPostsolveStack:undoIterateBackwards(values_, index, origSize, zero)
    vecResize(values_, origSize, zero)
    for i = index.n, origSize - 1 do values_[i] = zero end
    for i = index.n, 1, -1 do
        local to_i = index[i - 1]
        values_[to_i] = values_[i - 1]
        if to_i > i - 1 then values_[i - 1] = zero end
    end
end

-- check if vector contains NaN or Inf
function HighsPostsolveStack:containsNanOrInf(v)
    for i = 0, v.n - 1 do
        local d = v[i]
        if isnan(d) or d == kHighsInf or d == -kHighsInf then return true end
    end
    return false
end

--------------------------------------------------------------------------
-- undo
--------------------------------------------------------------------------

-- undo presolve steps for primal dual solution and basis
function HighsPostsolveStack:undo(options, solution, basis, numReductions, report_col, thread_safe)
    numReductions = numReductions or 0
    report_col = report_col or -1
    thread_safe = thread_safe or false
    local reductionValues_
    local colValues_, rowValues_
    if not thread_safe then
        reductionValues_ = values(self)
        reductionValues_:resetPosition()
    else
        reductionValues_ = values(self):copy()
        reductionValues_:resetPosition()
    end

    -- Verify that undo can be performed
    local perform_dual_postsolve = solution.dual_valid
    local perform_basis_postsolve = basis.valid

    -- expand solution to original index space
    self:undoIterateBackwards(solution.col_value, self.origColIndex, self.nextColIndex, 0.0)

    self:undoIterateBackwards(solution.row_value, self.origRowIndex, self.nextRowIndex, 0.0)

    if perform_dual_postsolve then
        -- if dual solution is given, expand dual solution and basis to original
        -- index space
        self:undoIterateBackwards(solution.col_dual, self.origColIndex, self.nextColIndex, 0.0)

        self:undoIterateBackwards(solution.row_dual, self.origRowIndex, self.nextRowIndex, 0.0)
    end

    if perform_basis_postsolve then
        -- if basis is given, expand basis status values to original index space
        self:undoIterateBackwards(basis.col_status, self.origColIndex, self.nextColIndex, HighsBasisStatus.kNonbasic)

        self:undoIterateBackwards(basis.row_status, self.origRowIndex, self.nextRowIndex, HighsBasisStatus.kNonbasic)
    end

    -- (the code for logging when debugging is not ported)

    -- now undo the changes
    local reductions = self.reductions
    for i = reductions.n, numReductions + 1, -1 do
        if i % 32 == 0 then H.tick() end -- (the port's yield point)
        -- (the report of report_col is dropped: no output)
        local kind = reductions[i - 1].first
        if kind == ReductionType.kLinearTransform then
            local reduction = reductionValues_:pop(LinearTransform.new())
            reduction:undo(options, solution)
        elseif kind == ReductionType.kFreeColSubstitution then
            colValues_ = reductionValues_:pop(vec())
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(FreeColSubstitution.new())
            reduction:undo(options, rowValues_, colValues_, solution, basis)
        elseif kind == ReductionType.kDoubletonEquation then
            colValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(DoubletonEquation.new())
            reduction:undo(options, colValues_, solution, basis)
        elseif kind == ReductionType.kEqualityRowAddition then
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(EqualityRowAddition.new())
            reduction:undo(options, rowValues_, solution, basis)
        elseif kind == ReductionType.kEqualityRowAdditions then
            colValues_ = reductionValues_:pop(vec())
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(EqualityRowAdditions.new())
            reduction:undo(options, rowValues_, colValues_, solution, basis)
        elseif kind == ReductionType.kSingletonRow then
            local reduction = reductionValues_:pop(SingletonRow.new())
            reduction:undo(options, solution, basis)
        elseif kind == ReductionType.kFixedCol then
            colValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(FixedCol.new())
            reduction:undo(options, colValues_, solution, basis)
        elseif kind == ReductionType.kRedundantRow then
            local reduction = reductionValues_:pop(RedundantRow.new())
            reduction:undo(options, solution, basis)
        elseif kind == ReductionType.kImpliedEquation then
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(ImpliedEquation.new())
            reduction:undo(rowValues_, solution)
        elseif kind == ReductionType.kForcingRow then
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(ForcingRow.new())
            reduction:undo(options, rowValues_, solution, basis)
        elseif kind == ReductionType.kForcingColumn then
            colValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(ForcingColumn.new())
            reduction:undo(options, colValues_, solution, basis)
        elseif kind == ReductionType.kForcingColumnRemovedRow then
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(ForcingColumnRemovedRow.new())
            reduction:undo(options, rowValues_, solution, basis)
        elseif kind == ReductionType.kDuplicateRow then
            local reduction = reductionValues_:pop(DuplicateRow.new())
            reduction:undo(options, solution, basis)
        elseif kind == ReductionType.kDuplicateColumn then
            local reduction = reductionValues_:pop(DuplicateColumn.new())
            reduction:undo(options, solution, basis)
        elseif kind == ReductionType.kZeroObjSingletonContinuousCol then
            rowValues_ = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(ZeroObjSingletonContinuousCol.new())
            reduction:undo(options, rowValues_, solution, basis)
        elseif kind == ReductionType.kFourierMotzkinBlock then
            local steps = HighsPostsolveStack.popFourierMotzkinBlock(reductionValues_)
            HighsPostsolveStack.undoFourierMotzkinBlock(steps, options, solution, basis)
        elseif kind == ReductionType.kFourierMotzkinObjCol then
            local costEntries = reductionValues_:pop(vec())
            local reduction = reductionValues_:pop(FourierMotzkinObjCol.new())
            reduction:undo(costEntries, solution)
        end
        -- (default: printf("Reduction case %d not handled\n") is dropped)
    end

    if not thread_safe then
        -- the members hold the last values popped, as in C++
        if colValues_ then self.colValues = colValues_ end
        if rowValues_ then self.rowValues = rowValues_ end
    end

    vecResize(solution.col_value, self.origNumCol)
    if perform_dual_postsolve then vecResize(solution.col_dual, self.origNumCol) end
    if perform_basis_postsolve then vecResize(basis.col_status, self.origNumCol) end

    vecResize(solution.row_value, self.origNumRow)
    if perform_dual_postsolve then vecResize(solution.row_dual, self.origNumRow) end
    if perform_basis_postsolve then vecResize(basis.row_status, self.origNumRow) end
end

-- undo presolve steps for primal solution
function HighsPostsolveStack:undoPrimal(options, solution, report_col, thread_safe)
    report_col = report_col or -1
    thread_safe = thread_safe or false
    -- Call to reductionValues.resetPosition(); seems unnecessary as
    -- it's the first thing done in undo
    if not thread_safe then values(self):resetPosition() end
    local basis = H.HighsBasis.new()
    basis.valid = false
    solution.dual_valid = false
    self:undo(options, solution, basis, 0, report_col, thread_safe)
end

function HighsPostsolveStack:numReductions() return self.reductions.n end

--------------------------------------------------------------------------
-- HighsPostsolveStack.cpp: the undo methods of the records
--------------------------------------------------------------------------

function LinearTransform.undo(self, options, solution)
    solution.col_value[self.col] = solution.col_value[self.col] * self.scale
    solution.col_value[self.col] = solution.col_value[self.col] + self.constant

    if solution.dual_valid then solution.col_dual[self.col] = solution.col_dual[self.col] / self.scale end
end

function LinearTransform.transformToPresolvedSpace(self, primalSol)
    primalSol[self.col] = primalSol[self.col] - self.constant
    primalSol[self.col] = primalSol[self.col] / self.scale
end

local function computeRowStatus(dual, rowType)
    if rowType == RowType.kEq then
        return dual < 0 and HighsBasisStatus.kUpper or HighsBasisStatus.kLower
    elseif rowType == RowType.kGeq then
        return HighsBasisStatus.kLower
    else
        return HighsBasisStatus.kUpper
    end
end

function FreeColSubstitution.undo(self, options, rowValues, colValues, solution, basis)
    local row, col = self.row, self.col
    -- compute primal values
    local colCoef = 0
    local rowValue = HighsCDouble.new(0)
    for k = 0, rowValues.n - 1 do
        local rowVal = rowValues[k]
        if rowVal.index == col then
            colCoef = rowVal.value
        else
            rowValue:add(rowVal.value * solution.col_value[rowVal.index])
        end
    end

    -- Row values aren't fully postsolved, so why do this?
    solution.row_value[row] = (rowValue + colCoef * solution.col_value[col]):double()
    solution.col_value[col] = ((self.rhs - rowValue) / colCoef):double()

    -- if no dual values requested, return here
    if not solution.dual_valid then return end

    -- compute the row dual value such that reduced cost of basic column is 0
    solution.row_dual[row] = 0
    local dualval = HighsCDouble.new(self.colCost)
    for k = 0, colValues.n - 1 do
        local colVal = colValues[k]
        dualval:sub(colVal.value * solution.row_dual[colVal.index])
    end
    solution.row_dual[row] = (dualval / colCoef):double()

    solution.col_dual[col] = 0

    -- set basis status if necessary
    if not basis.valid then return end

    basis.col_status[col] = HighsBasisStatus.kBasic
    basis.row_status[row] = computeRowStatus(solution.row_dual[row], self.rowType)
end

-- static HighsBasisStatus computeStatus(double dual, HighsBasisStatus& status,
--                                       double dual_feasibility_tolerance):
-- returns the status, which the caller also stores where C++ passes the reference
local function computeStatusRef(dual, status, dual_feasibility_tolerance)
    if dual > dual_feasibility_tolerance then
        status = HighsBasisStatus.kLower
    elseif dual < -dual_feasibility_tolerance then
        status = HighsBasisStatus.kUpper
    end

    return status
end

local function computeStatus(dual, dual_feasibility_tolerance)
    if dual > dual_feasibility_tolerance then
        return HighsBasisStatus.kLower
    elseif dual < -dual_feasibility_tolerance then
        return HighsBasisStatus.kUpper
    else
        return HighsBasisStatus.kBasic
    end
end

function DoubletonEquation.undo(self, options, colValues, solution, basis)
    local row, col, colSubst = self.row, self.col, self.colSubst
    local coef, coefSubst, substCost = self.coef, self.coefSubst, self.substCost
    -- retrieve the row and column index, the row side and the two
    -- coefficients then compute the primal values
    solution.col_value[colSubst] =
        ((self.rhs - HighsCDouble.new(coef) * solution.col_value[col]) / coefSubst):double()

    -- can only do primal postsolve, stop here
    if row == -1 or not solution.dual_valid then return end

    local colStatus
    if not basis.valid then
        colStatus = computeStatus(solution.col_dual[col], options.dual_feasibility_tolerance)
    else
        colStatus = computeStatusRef(solution.col_dual[col], basis.col_status[col], options.dual_feasibility_tolerance)
        basis.col_status[col] = colStatus
    end

    -- compute the current dual values of the row and the substituted column
    -- before deciding on which column becomes basic
    -- for each entry in a row i of the substituted column we added the
    -- doubleton equation row with scale -a_i/substCoef. Therefore the dual
    -- multiplier of this row i implicitly increases the dual multiplier of this
    -- doubleton equation row with that scale.
    local rowDual = HighsCDouble.new(0.0)
    solution.row_dual[row] = 0
    for k = 0, colValues.n - 1 do
        local colVal = colValues[k]
        rowDual:sub(colVal.value * solution.row_dual[colVal.index])
    end
    rowDual:div(coefSubst)
    solution.row_dual[row] = rowDual:double()
    -- the equation was also added to the objective, so the current values need
    -- to be changed
    solution.col_dual[colSubst] = substCost
    solution.col_dual[col] = solution.col_dual[col] + substCost * coef / coefSubst

    if (self.upperTightened and colStatus == HighsBasisStatus.kUpper) or
        (self.lowerTightened and colStatus == HighsBasisStatus.kLower) then
        -- column must get zero reduced cost as the current bound cannot be used
        -- so alter the dual multiplier of the row to make the dual multiplier of
        -- column zero
        local rowDualDelta = solution.col_dual[col] / coef
        solution.row_dual[row] = (rowDual + rowDualDelta):double()
        solution.col_dual[col] = 0.0
        solution.col_dual[colSubst] =
            (HighsCDouble.new(solution.col_dual[colSubst]) - rowDualDelta * coefSubst):double()

        if basis.valid then
            if (signbit(coef) == signbit(coefSubst) and basis.col_status[col] == HighsBasisStatus.kUpper) or
                (signbit(coef) ~= signbit(coefSubst) and basis.col_status[col] == HighsBasisStatus.kLower) then
                basis.col_status[colSubst] = HighsBasisStatus.kLower
            else
                basis.col_status[colSubst] = HighsBasisStatus.kUpper
            end
            basis.col_status[col] = HighsBasisStatus.kBasic
        end
    else
        -- otherwise make the reduced cost of the substituted column zero and make
        -- that column basic
        local rowDualDelta = solution.col_dual[colSubst] / coefSubst
        solution.row_dual[row] = (rowDual + rowDualDelta):double()
        solution.col_dual[colSubst] = 0.0
        solution.col_dual[col] = (HighsCDouble.new(solution.col_dual[col]) - rowDualDelta * coef):double()
        if basis.valid then basis.col_status[colSubst] = HighsBasisStatus.kBasic end
    end

    if not basis.valid then return end

    basis.row_status[row] = computeRowStatus(solution.row_dual[row], self.rowType)
end

function EqualityRowAddition.undo(self, options, eqRowValues, solution, basis)
    -- nothing more to do if the row is zero in the dual solution or there is
    -- no dual solution
    if not solution.dual_valid or solution.row_dual[self.row] == 0.0 then return end

    -- the dual multiplier of the row implicitly increases the dual multiplier
    -- of the equation with the scale the equation was added with
    solution.row_dual[self.addedEqRow] =
        (HighsCDouble.new(self.eqRowScale) * solution.row_dual[self.row] + solution.row_dual[self.addedEqRow]):double()
end

function EqualityRowAdditions.undo(self, options, eqRowValues, targetRows, solution, basis)
    -- nothing more to do if the row is zero in the dual solution or there is
    -- no dual solution
    if not solution.dual_valid then return end

    -- the dual multiplier of the rows where the eq row was added implicitly
    -- increases the dual multiplier of the equation with the scale that was
    -- used for adding the equation
    local eqRowDual = HighsCDouble.new(solution.row_dual[self.addedEqRow])
    for k = 0, targetRows.n - 1 do
        local targetRow = targetRows[k]
        eqRowDual:add(HighsCDouble.new(targetRow.value) * solution.row_dual[targetRow.index])
    end
    solution.row_dual[self.addedEqRow] = eqRowDual:double()
end

function ForcingColumn.undo(self, options, colValues, solution, basis)
    local col, colIntegral = self.col, self.colIntegral
    local nonbasicRow = -1
    local nonbasicRowStatus = HighsBasisStatus.kNonbasic
    local colValFromNonbasicRow = self.colBound

    local function computeColVal(direction)
        -- choose solution value that makes all rows feasible
        for k = 0, colValues.n - 1 do
            local colVal = colValues[k]
            -- Row values aren't fully postsolved, so how can this work?
            local colValFromRow = solution.row_value[colVal.index] / colVal.value
            if direction * colValFromRow > direction * colValFromNonbasicRow then
                nonbasicRow = colVal.index
                colValFromNonbasicRow = colValFromRow
                nonbasicRowStatus = direction * colVal.value > 0 and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
            end
        end
        -- round solution value if column is integer-constrained
        if nonbasicRow ~= -1 and colIntegral then
            colValFromNonbasicRow =
                direction * math_ceil(direction * colValFromNonbasicRow - options.mip_feasibility_tolerance)
        end
    end

    if self.atInfiniteUpper then
        -- choose largest value as then all rows are feasible
        computeColVal(1)
    else
        -- choose smallest value, as then all rows are feasible
        computeColVal(-1)
    end

    solution.col_value[col] = colValFromNonbasicRow

    if not solution.dual_valid then return end

    solution.col_dual[col] = 0.0

    if not basis.valid then return end
    if nonbasicRow == -1 then
        basis.col_status[col] = self.atInfiniteUpper and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
    else
        basis.col_status[col] = HighsBasisStatus.kBasic
        basis.row_status[nonbasicRow] = nonbasicRowStatus
    end
end

function ForcingColumnRemovedRow.undo(self, options, rowValues, solution, basis)
    -- we use the row value as storage for the scaled value implied on the
    -- column dual
    local val = HighsCDouble.new(self.rhs)
    for k = 0, rowValues.n - 1 do
        local rowVal = rowValues[k]
        val:sub(rowVal.value * solution.col_value[rowVal.index])
    end

    -- Row values aren't fully postsolved, so why do this?
    solution.row_value[self.row] = val:double()

    if solution.dual_valid then solution.row_dual[self.row] = 0.0 end
    if basis.valid then basis.row_status[self.row] = HighsBasisStatus.kBasic end
end

function SingletonRow.undo(self, options, solution, basis)
    local row, col, coef = self.row, self.col, self.coef
    -- nothing to do if the row's dual value is zero in the dual
    -- solution or there is no dual solution
    if not solution.dual_valid then return end

    local colStatus
    if not basis.valid then
        colStatus = computeStatus(solution.col_dual[col], options.dual_feasibility_tolerance)
    else
        colStatus = computeStatusRef(solution.col_dual[col], basis.col_status[col], options.dual_feasibility_tolerance)
        basis.col_status[col] = colStatus
    end

    if (not self.colLowerTightened or colStatus ~= HighsBasisStatus.kLower) and
        (not self.colUpperTightened or colStatus ~= HighsBasisStatus.kUpper) then
        -- the tightened bound is not used in the basic solution
        -- hence we simply make the row basic and give it a dual multiplier of 0
        if basis.valid then basis.row_status[row] = HighsBasisStatus.kBasic end
        solution.row_dual[row] = 0
        return
    end

    -- choose the row dual value such that the columns reduced cost becomes
    -- zero
    solution.row_dual[row] = solution.col_dual[col] / coef
    solution.col_dual[col] = 0

    if not basis.valid then return end

    if colStatus == HighsBasisStatus.kLower then
        if coef > 0 then
            -- tightened lower bound comes from row lower bound
            basis.row_status[row] = HighsBasisStatus.kLower
        else
            -- tightened lower bound comes from row upper bound
            basis.row_status[row] = HighsBasisStatus.kUpper
        end
    elseif colStatus == HighsBasisStatus.kUpper then
        if coef > 0 then
            -- tightened upper bound comes from row upper bound
            basis.row_status[row] = HighsBasisStatus.kUpper
        else
            -- tightened upper bound comes from row lower bound
            basis.row_status[row] = HighsBasisStatus.kLower
        end
    end

    -- column becomes basic
    basis.col_status[col] = HighsBasisStatus.kBasic
end

-- column fixed to lower or upper bound
function FixedCol.undo(self, options, colValues, solution, basis)
    local col = self.col
    -- set solution value
    solution.col_value[col] = self.fixValue

    if not solution.dual_valid then return end

    -- compute reduced cost

    local reducedCost = HighsCDouble.new(self.colCost)
    for k = 0, colValues.n - 1 do
        local colVal = colValues[k]
        reducedCost:sub(colVal.value * solution.row_dual[colVal.index])
    end

    solution.col_dual[col] = reducedCost:double()

    -- set basis status
    if basis.valid then
        basis.col_status[col] = self.fixType
        if basis.col_status[col] == HighsBasisStatus.kNonbasic then
            basis.col_status[col] = solution.col_dual[col] >= 0 and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
        end
    end
end

function RedundantRow.undo(self, options, solution, basis)
    -- set row dual to zero if dual solution requested
    if not solution.dual_valid then return end

    solution.row_dual[self.row] = 0.0

    if basis.valid then basis.row_status[self.row] = HighsBasisStatus.kBasic end
end

function ImpliedEquation.undo(self, rowValues, solution)
    if not solution.dual_valid then return end
    local oldDual = solution.row_dual[self.row]
    local flip
    if self.atLower then flip = oldDual < 0 else flip = oldDual > 0 end
    if flip then
        solution.row_dual[self.row] = 0
        for k = 0, rowValues.n - 1 do
            local nz = rowValues[k]
            solution.col_dual[nz.index] = solution.col_dual[nz.index] + nz.value * oldDual
        end
    end
end

function ForcingRow.undo(self, options, rowValues, solution, basis)
    if not solution.dual_valid then return end
    local row, rowType = self.row, self.rowType

    -- compute the row dual multiplier and determine the new basic column
    local basicCol = -1
    local dualDelta = 0
    local direction = rowType == RowType.kLeq and 1 or -1
    for k = 0, rowValues.n - 1 do
        local rowVal = rowValues[k]
        local colDual = solution.col_dual[rowVal.index] - rowVal.value * dualDelta
        if direction * colDual * rowVal.value < 0 then
            -- column is dual infeasible, decrease the row dual such that its
            -- reduced cost become zero and remember this column as the new basic
            -- column for this row
            dualDelta = solution.col_dual[rowVal.index] / rowVal.value
            basicCol = rowVal.index
        end
    end

    if basicCol ~= -1 then
        solution.row_dual[row] = solution.row_dual[row] + dualDelta
        for k = 0, rowValues.n - 1 do
            local rowVal = rowValues[k]
            solution.col_dual[rowVal.index] =
                (solution.col_dual[rowVal.index] - HighsCDouble.new(dualDelta) * rowVal.value):double()
        end
        solution.col_dual[basicCol] = 0

        if basis.valid then
            basis.row_status[row] = rowType == RowType.kGeq and HighsBasisStatus.kLower or HighsBasisStatus.kUpper

            basis.col_status[basicCol] = HighsBasisStatus.kBasic
        end
    end
end

function DuplicateRow.undo(self, options, solution, basis)
    if not solution.dual_valid then return end
    local row, duplicateRow, duplicateRowScale = self.row, self.duplicateRow, self.duplicateRowScale
    if not self.rowUpperTightened and not self.rowLowerTightened then
        -- simple case of row2 being redundant, in which case it just gets a
        -- dual multiplier of 0 and is made basic
        solution.row_dual[duplicateRow] = 0.0
        if basis.valid then basis.row_status[duplicateRow] = HighsBasisStatus.kBasic end
        return
    end

    local rowStatus
    if not basis.valid then
        rowStatus = computeStatus(solution.row_dual[row], options.dual_feasibility_tolerance)
    else
        rowStatus = computeStatusRef(solution.row_dual[row], basis.row_status[row], options.dual_feasibility_tolerance)
        basis.row_status[row] = rowStatus
    end

    local function computeRowDualAndStatus(tightened, dir)
        if tightened then
            solution.row_dual[duplicateRow] = solution.row_dual[row] * duplicateRowScale
            if basis.valid then
                if dir * duplicateRowScale > 0 then
                    basis.row_status[duplicateRow] = HighsBasisStatus.kUpper
                else
                    basis.row_status[duplicateRow] = HighsBasisStatus.kLower
                end
            end
            solution.row_dual[row] = 0.0
            if basis.valid then basis.row_status[row] = HighsBasisStatus.kBasic end
        else
            solution.row_dual[duplicateRow] = 0.0
            if basis.valid then basis.row_status[duplicateRow] = HighsBasisStatus.kBasic end
        end
    end

    -- at least one bound of the row was tightened by using the bound of the
    -- scaled parallel row, hence we might need to make the parallel row
    -- nonbasic and the row basic

    if rowStatus == HighsBasisStatus.kBasic then
        -- if row is basic the parallel row is also basic
        solution.row_dual[duplicateRow] = 0.0
        if basis.valid then basis.row_status[duplicateRow] = HighsBasisStatus.kBasic end
    elseif rowStatus == HighsBasisStatus.kUpper then
        -- if row sits on its upper bound, and the row upper bound was
        -- tightened using the parallel row we make the row basic and
        -- transfer its dual value to the parallel row with the proper scale
        computeRowDualAndStatus(self.rowUpperTightened, 1)
    elseif rowStatus == HighsBasisStatus.kLower then
        computeRowDualAndStatus(self.rowLowerTightened, -1)
    end
end

function DuplicateColumn.undo(self, options, solution, basis)
    local col, duplicateCol, colScale = self.col, self.duplicateCol, self.colScale
    local colLower, colUpper = self.colLower, self.colUpper
    local duplicateColLower, duplicateColUpper = self.duplicateColLower, self.duplicateColUpper
    local colIntegral, duplicateColIntegral = self.colIntegral, self.duplicateColIntegral
    local mergeVal = solution.col_value[col]

    local function okResidual(x, y)
        local check_mergeVal = x + colScale * y
        local residual = math_abs(check_mergeVal - mergeVal)
        local ok_residual = residual <= options.primal_feasibility_tolerance
        return ok_residual
    end

    local function isAtBound(value, bound)
        if value < bound - options.primal_feasibility_tolerance then return false end
        if value <= bound + options.primal_feasibility_tolerance then return true end
        return false
    end

    -- the column dual of the duplicate column is easily computed by scaling
    -- since col * colScale yields the coefficient values and cost of the
    -- duplicate column.
    if solution.dual_valid then solution.col_dual[duplicateCol] = solution.col_dual[col] * colScale end

    if basis.valid then
        -- do postsolve using basis status if a basis is available: if the
        -- merged column is nonbasic, we can just set both columns to
        -- appropriate nonbasic status and value
        --
        -- Undoing z = x + a.y
        --
        -- Since x became z, its basis status is unchanged
        --
        -- For a > 0, z\in [x_l + a.y_l, x_u + a.y_u]
        --
        -- If z is nonbasic at its lower (upper) bound, set y to be
        -- nonbasic at its lower (upper) bound
        --
        -- For a < 0, z\in [x_l + a.y_u, x_u + a.y_l]
        --
        -- If z is nonbasic at lower (upper) bound, set y to be nonbasic
        -- at its upper (lower) bounds
        --
        -- Check for perturbations
        local status = basis.col_status[col]
        if status == HighsBasisStatus.kLower then
            solution.col_value[col] = colLower
            if colScale > 0 then
                basis.col_status[duplicateCol] = HighsBasisStatus.kLower
                solution.col_value[duplicateCol] = duplicateColLower
            else
                basis.col_status[duplicateCol] = HighsBasisStatus.kUpper
                solution.col_value[duplicateCol] = duplicateColUpper
            end
            -- nothing else to do
            return
        elseif status == HighsBasisStatus.kUpper then
            solution.col_value[col] = colUpper
            if colScale > 0 then
                basis.col_status[duplicateCol] = HighsBasisStatus.kUpper
                solution.col_value[duplicateCol] = duplicateColUpper
            else
                basis.col_status[duplicateCol] = HighsBasisStatus.kLower
                solution.col_value[duplicateCol] = duplicateColLower
            end
            -- nothing else to do
            return
        elseif status == HighsBasisStatus.kZero then
            solution.col_value[col] = 0.0
            basis.col_status[duplicateCol] = HighsBasisStatus.kZero
            solution.col_value[duplicateCol] = 0.0
            -- nothing else to do
            return
        end
        -- Nonbasic cases should have been considered; basic case
        -- considered later
    end

    -- There is either no basis for postsolve, or column status is
    -- basic. One of the two columns must become nonbasic. In case of
    -- integrality it is simpler to choose col, since it has a
    -- coefficient of +1 in the equation z = col + colScale *
    -- duplicateCol where the merged column is z and is currently using
    -- the index of col. The duplicateCol can have a positive or
    -- negative coefficient. So for postsolve, we first start out with
    -- col sitting at the lower bound and compute the corresponding
    -- value for the duplicate column as (z - colLower)/colScale. Then
    -- the following things might happen:
    --
    -- - case 1: the value computed for duplicateCol is within the bounds
    -- - case 1.1: duplicateCol is continuous -> accept value, make col nonbasic
    -- at lower and duplicateCol basic
    -- - case 1.2: duplicateCol is integer -> accept value if integer feasible,
    -- otherwise round down and compute value of col as
    -- col = z - colScale * duplicateCol
    -- - case 2: the value for duplicateCol violates the column bounds: make it
    -- sit at the bound that is violated
    --           and compute the value of col as col = z - colScale *
    --           duplicateCol for basis postsolve col is basic and duplicateCol
    --           nonbasic at lower/upper depending on which bound is violated.

    if colLower ~= -kHighsInf then
        solution.col_value[col] = colLower
    else
        solution.col_value[col] = stdmin(0.0, colUpper)
    end
    -- Determine a prospective value for col_value[duplicateCol]
    solution.col_value[duplicateCol] =
        ((HighsCDouble.new(mergeVal) - solution.col_value[col]) / colScale):double()

    local recomputeCol = false
    local duplicateColAtUpper = false

    -- Set any basis status for duplicateCol to kNonbasic to check that
    -- it is set
    if basis.valid then basis.col_status[duplicateCol] = HighsBasisStatus.kNonbasic end

    if solution.col_value[duplicateCol] > duplicateColUpper then
        -- Prospective value exceeds the upper bound, so trim it to the
        -- upper bound and force recalculation of col_value[col]
        solution.col_value[duplicateCol] = duplicateColUpper
        recomputeCol = true
        duplicateColAtUpper = true
        if basis.valid then basis.col_status[duplicateCol] = HighsBasisStatus.kUpper end
    elseif solution.col_value[duplicateCol] < duplicateColLower then
        -- Prospective value exceeds the lower bound, so trim it to the
        -- lower bound and force recalculation of col_value[col]
        solution.col_value[duplicateCol] = duplicateColLower
        recomputeCol = true
        if basis.valid then basis.col_status[duplicateCol] = HighsBasisStatus.kLower end
    elseif duplicateColIntegral then
        if fractionality(solution.col_value[duplicateCol]) > options.mip_feasibility_tolerance then
            -- Prospective value is not integer, so trim it to the integer
            -- value and force recalculation of col_value[col]
            solution.col_value[duplicateCol] = math_floor(solution.col_value[duplicateCol])
            recomputeCol = true
        end
    end

    if recomputeCol then
        -- Determine the value of col_value[col] corresponding to
        -- col_value[duplicateCol]
        solution.col_value[col] = mergeVal - colScale * solution.col_value[duplicateCol]
        if not duplicateColIntegral and colIntegral then
            -- If column is integral and duplicateCol is not we need to make sure
            -- we split the values into an integral one for col
            if duplicateColAtUpper == (colScale > 0) then
                solution.col_value[col] = math_ceil(solution.col_value[col] - options.mip_feasibility_tolerance)
            else
                solution.col_value[col] = math_floor(solution.col_value[col] + options.mip_feasibility_tolerance)
            end
            solution.col_value[duplicateCol] =
                ((HighsCDouble.new(mergeVal) - solution.col_value[col]) / colScale):double()
        end
    else
        -- Have set col_value[col] to its lower bound (if finite),
        -- otherwise min(0, upper), and if there is a basis, then
        -- col_status[col] is kBasic.
        if basis.valid then
            -- Now set the basis status of col and duplicateCol.
            --
            -- Set col_status[col] to be nonbasic corresponding to its
            -- value. This is fine if it's at its lower or upper bound, or
            -- at zero and free, but what if it's at zero with a finite
            -- upper bound?
            --
            -- The basis is maintained by setting duplicateCol to be basic
            basis.col_status[duplicateCol] = basis.col_status[col]
            if colLower ~= -kHighsInf then
                basis.col_status[col] = HighsBasisStatus.kLower
            elseif colUpper <= 0.0 then
                basis.col_status[col] = HighsBasisStatus.kUpper
            else
                basis.col_status[col] = HighsBasisStatus.kZero
                if colUpper < kHighsInf then
                    -- Nonbasic at zero with bounds (-inf, colUpper)
                    H.highsLogUser(options.log_options, H.HighsLogType.kWarning,
                        "HighsPostsolveStack::DuplicateColumn::undo Col is nonbasic at " ..
                        "zero with upper bound of %g\n", colUpper)
                end
            end
        end
    end

    local function hasError()
        local illegal_duplicateCol_lower =
            solution.col_value[duplicateCol] < duplicateColLower - options.mip_feasibility_tolerance
        local illegal_duplicateCol_upper =
            solution.col_value[duplicateCol] > duplicateColUpper + options.mip_feasibility_tolerance
        local illegal_col_lower = solution.col_value[col] < colLower - options.mip_feasibility_tolerance
        local illegal_col_upper = solution.col_value[col] > colUpper + options.mip_feasibility_tolerance
        local illegal_residual = not okResidual(solution.col_value[col], solution.col_value[duplicateCol])
        return illegal_duplicateCol_lower or illegal_duplicateCol_upper or illegal_col_lower or illegal_col_upper or
            illegal_residual
    end

    if hasError() then
        -- Fix error due to undo
        DuplicateColumn.undoFix(self, options, solution, mergeVal)
    else
        return
    end
    -- Following undoFix, set any basis status, ideally keeping col basic
    if basis.valid then
        local duplicateCol_basic = false
        if duplicateColLower <= -kHighsInf and duplicateColUpper >= kHighsInf then
            -- duplicateCol is free, so may be zero
            if solution.col_value[duplicateCol] == 0 then
                basis.col_status[col] = HighsBasisStatus.kBasic
                basis.col_status[duplicateCol] = HighsBasisStatus.kZero
            else
                duplicateCol_basic = true
            end
        elseif isAtBound(solution.col_value[duplicateCol], duplicateColLower) then
            basis.col_status[col] = HighsBasisStatus.kBasic
            basis.col_status[duplicateCol] = HighsBasisStatus.kLower
        elseif isAtBound(solution.col_value[duplicateCol], duplicateColUpper) then
            basis.col_status[col] = HighsBasisStatus.kBasic
            basis.col_status[duplicateCol] = HighsBasisStatus.kUpper
        else
            -- duplicateCol is not free or at a bound, so must be basic
            duplicateCol_basic = true
        end
        if duplicateCol_basic then
            -- duplicateCol must be basic
            basis.col_status[duplicateCol] = HighsBasisStatus.kBasic
            -- Hopefully col can be nonbasic
            if isAtBound(solution.col_value[col], colLower) then
                basis.col_status[col] = HighsBasisStatus.kLower
            elseif isAtBound(solution.col_value[col], colUpper) then
                basis.col_status[col] = HighsBasisStatus.kUpper
            else
                basis.col_status[col] = HighsBasisStatus.kNonbasic
            end
        end
    end
end

function DuplicateColumn.okMerge(self, tolerance)
    -- When merging x and y to x+a.y, not all values of a are permitted,
    -- since it must be possible to map back onto feasible values of x
    -- and y.
    --
    -- Assume WLOG that a > 0, x\in[x_l, x_u], y\in[y_l, y_u]
    --
    -- Let z = x + a.y
    --
    -- Range for z is [x_l+a.y_l, x_u+a.y_u]
    --
    -- * If x and y are both integer:
    --
    -- z will be integer and x+a.y must generate all integer values in
    -- [x_l+a.y_l, x_u+a.y_u]. Hence a must be an integer. If a >=
    -- (x_u-x_l)+2 then, since [a.y_l, a.y_u] contains integer multiples
    -- of a, some of the intervening integers don't correspond to a
    -- value of x. Hence a must be an integer and a <= (x_u-x_l)+1
    --
    -- For example, if x and y are binary, then x+a.y is [0, 1, a,
    -- 1+a]. For this to be a continuous sequence of integers, we must
    -- have a <= 2.
    --
    -- * If x is integer and y is continuous:
    --
    -- z will be continuous and x+a.y must generate all values in
    -- [x_l+a.y_l, x_u+a.y_u]. Since [x_l, x_u] are integers, [a.y_l,
    -- a.y_u] = a[y_l, y_u] must be of length at least 1. Hence a must
    -- be at least 1/(y_u-y_l) in magnitude.
    --
    -- * If x is continuous and y is integer:
    --
    -- z will be continuous and x+a.y must generate all values in
    -- [x_l+a.y_l, x_u+a.y_u]. Since [a.y_l, a.y_u] contains integer
    -- multiples of a, the gaps between them must not exceed the length
    -- of [x_l, x_u]. Hence a must be at most x_u-x_l in
    -- magnitude.
    --
    -- Observe that this is equivalent to requiring 1/a to be at least
    -- 1/(x_u-x_l) in magnitude, the symmetric result corresponding to
    -- the merge (1/a)x+y.
    --
    --  * If x and y are both continuous
    --
    -- z will be continuous and x+a.y naturally generates all values in
    -- [x_l+a.y_l, x_u+a.y_u].

    local scale = self.colScale
    local x_int = self.colIntegral
    local y_int = self.duplicateColIntegral
    local x_lo = x_int and math_ceil(self.colLower - tolerance) or self.colLower
    local x_up = x_int and math_floor(self.colUpper + tolerance) or self.colUpper
    local y_lo = y_int and math_ceil(self.duplicateColLower - tolerance) or self.duplicateColLower
    local y_up = y_int and math_floor(self.duplicateColUpper + tolerance) or self.duplicateColUpper
    local x_len = x_up - x_lo
    local y_len = y_up - y_lo
    local ok_merge = true
    if scale == 0 then ok_merge = false end
    local abs_scale = math_abs(scale)
    if x_int then
        if y_int then
            -- Scale must be integer and not exceed (x_u-x_l)+1 in magnitude
            if fractionality(scale) > tolerance then ok_merge = false end
            local scale_limit = x_len + 1 + tolerance
            if abs_scale > scale_limit then ok_merge = false end
        else -- y is continuous
            -- Scale must be at least 1/(y_u-y_l) in magnitude
            if y_len == 0 then
                ok_merge = false
            else
                local scale_limit = 1 / y_len
                if abs_scale < scale_limit then ok_merge = false end
            end
        end
    else
        if y_int then
            -- Scale must be at most (x_u-x_l) in magnitude
            local scale_limit = x_len
            if abs_scale > scale_limit then ok_merge = false end
        else
            -- x and y are continuous
        end
    end
    return ok_merge
end

function DuplicateColumn.undoFix(self, options, solution, mergeValue)
    local mip_feasibility_tolerance = options.mip_feasibility_tolerance
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local col_value = solution.col_value
    --=============================================================================================

    local function isInteger(v) return fractionality(v) <= mip_feasibility_tolerance end

    local function isFeasible(l, v, u)
        return v >= l - primal_feasibility_tolerance and v <= u + primal_feasibility_tolerance
    end
    local scale = self.colScale
    local x_int = self.colIntegral
    local y_int = self.duplicateColIntegral
    local x_ix = self.col
    local y_ix = self.duplicateCol
    local x_lo = x_int and math_ceil(self.colLower - mip_feasibility_tolerance) or self.colLower
    local x_up = x_int and math_floor(self.colUpper + mip_feasibility_tolerance) or self.colUpper
    local y_lo = y_int and math_ceil(self.duplicateColLower - mip_feasibility_tolerance) or self.duplicateColLower
    local y_up = y_int and math_floor(self.duplicateColUpper + mip_feasibility_tolerance) or self.duplicateColUpper
    local x_v = mergeValue
    local y_v = -kHighsInf

    -- returns z_0, z_d, z_1, z_free (references in C++)
    local function checkIntVar(z_lo, z_up)
        local value_max = 1000
        local z_0, z_d, z_1, z_free = 0, 0, 0, false
        if z_lo <= -kHighsInf then
            if z_up >= kHighsInf then
                -- z is free
                z_free = true
                z_0 = 0
                z_d = 1.0
                z_1 = value_max
            else
                -- z is (-int, u]
                z_0 = z_up
                z_d = -1.0
                z_1 = -value_max
            end
        else
            -- z is [l, u] or [l, inf) respectively
            z_0 = z_lo
            z_d = 1.0
            z_1 = z_up >= kHighsInf and value_max or z_up
        end
        return z_0, z_d, z_1, z_free
    end

    local function computeValue(value)
        return ((HighsCDouble.new(mergeValue) - value) / scale):double()
    end

    local function computeInvValue(value)
        return (HighsCDouble.new(mergeValue) - HighsCDouble.new(value) * scale):double()
    end

    -- returns found, z_value, other_value (z_value and other_value are
    -- references in C++)
    local function findValue(z_0, z_1, z_delta, other_lower, other_upper, other_int)
        local eps = 1e-8
        local z_value = z_0
        while true do
            local other_value = computeValue(z_value)
            if isFeasible(other_lower, other_value, other_upper) and (not other_int or isInteger(other_value)) then
                return true, z_value, other_value
            end
            if z_delta > 0 and z_value + z_delta >= z_1 + eps then return false, z_value, other_value end
            if z_delta < 0 and z_value + z_delta <= z_1 - eps then return false, z_value, other_value end
            z_value = z_value + z_delta
        end
    end

    local function setXValue(value)
        x_v = value
        y_v = computeValue(value)
    end

    local function setYValue(value)
        y_v = value
        x_v = computeInvValue(value)
    end

    if x_int then
        -- x is integer, so look through its possible values to find a
        -- suitable y
        local x_0, x_d, x_1 = checkIntVar(x_lo, x_up)
        local _
        _, x_v, y_v = findValue(x_0, x_1, x_d, y_lo, y_up, y_int)
    elseif y_int then
        -- y is integer, so look through its possible values to find a
        -- suitable x
        local y_0, y_d, y_1 = checkIntVar(y_lo, y_up)
        local _
        _, y_v, x_v = findValue(y_0, y_1, y_d, x_lo, x_up, x_int)
    else
        -- x and y are both continuous
        -- (v_m_a_ylo and v_m_a_yup are only used in the debug reports and
        -- asserts of the original)
        -- Need to ensure that y puts x in [x_l, x_u]
        if scale > 0 then
            -- V-ay is in [V-a(y_u), V-a(y_l)] == [v_m_a_yup, v_m_a_ylo]
            if y_up < kHighsInf then
                -- This assignment is OK unless x_v < x_lo-eps
                setYValue(y_up)
                if x_v < x_lo - primal_feasibility_tolerance then
                    -- Try y_v corresponding to x_lo
                    setXValue(x_lo)
                    if y_v < y_lo - primal_feasibility_tolerance then
                        -- Very tight: use x_v on its margin and hope!
                        setXValue(x_lo - primal_feasibility_tolerance)
                    end
                end
            elseif y_lo > -kHighsInf then
                -- This assignment is OK unless x_v > x_up-eps
                setYValue(y_lo)
                if x_v > x_up + primal_feasibility_tolerance then
                    -- Try y_v corresponding to x_up
                    setXValue(x_up)
                    if y_v > y_up + primal_feasibility_tolerance then
                        -- Very tight: use x_v on its margin and hope!
                        setXValue(x_up + primal_feasibility_tolerance)
                    end
                end
            else
                -- y is free, so use x_v = max(0, x_lo)
                setXValue(stdmax(0.0, x_lo))
            end
        else -- scale < 0
            -- V-ay is in [V-a(y_l), V-a(y_u)] == [v_m_a_ylo, v_m_a_yup]
            if y_lo > -kHighsInf then
                -- This assignment is OK unless x_v < x_lo-eps
                setYValue(y_lo)
                if x_v < x_lo - primal_feasibility_tolerance then
                    -- Try y_v corresponding to x_lo
                    setXValue(x_lo)
                    if y_v > y_up + primal_feasibility_tolerance then
                        -- Very tight: use x_v on its margin and hope!
                        setXValue(x_lo - primal_feasibility_tolerance)
                    end
                end
            elseif y_up < kHighsInf then
                -- This assignment is OK unless x_v < x_lo-eps
                setYValue(y_up)
                if x_v > x_up + primal_feasibility_tolerance then
                    -- Try y_v corresponding to x_up
                    setXValue(x_up)
                    if y_v < y_lo - primal_feasibility_tolerance then
                        -- Very tight: use x_v on its margin and hope!
                        setXValue(x_up + primal_feasibility_tolerance)
                    end
                end
            else
                -- y is free, so use x_v = max(0, x_lo)
                setXValue(stdmax(0.0, x_lo))
            end
        end
    end
    local residual_tolerance = 1e-12
    local residual = math_abs((HighsCDouble.new(x_v) - computeInvValue(y_v)):double())
    local x_y_ok = isFeasible(x_lo, x_v, x_up) and isFeasible(y_lo, y_v, y_up) and (not x_int or isInteger(x_v)) and
        (not y_int or isInteger(y_v)) and (math_abs(x_v) < kHighsInf) and (math_abs(y_v) < kHighsInf) and
        (residual <= residual_tolerance)

    -- (the checks that follow in the original only report)
    --=============================================================================================
    if x_y_ok then
        col_value[x_ix] = x_v
        col_value[y_ix] = y_v
    end
end

function DuplicateColumn.transformToPresolvedSpace(self, primalSol)
    primalSol[self.col] = primalSol[self.col] + self.colScale * primalSol[self.duplicateCol]
end

function FourierMotzkinObjCol.transformToPresolvedSpace(self, costEntries, primalSol)
    local val = self.offset
    for k = 0, costEntries.n - 1 do
        local entry = costEntries[k]
        val = val + entry.value * primalSol[entry.index]
    end
    primalSol[self.col] = val
end

function FourierMotzkinObjCol.undo(self, costEntries, solution)
    if not solution.dual_valid then return end
    local zDual = solution.col_dual[self.col]
    for k = 0, costEntries.n - 1 do
        local entry = costEntries[k]
        solution.col_dual[entry.index] = solution.col_dual[entry.index] + entry.value * zDual
    end
    solution.col_dual[self.col] = 0.0
end

-- static std::vector<FmeStepData> popFourierMotzkinBlock(HighsDataStack& stack)
function HighsPostsolveStack.popFourierMotzkinBlock(stack)
    local numSteps = stack:pop()

    local steps = vec()
    for s = 0, numSteps - 1 do
        vecPush(steps, FmeStepData.new(FmeStepHeader.new(), vec(), vec(), vec()))
    end

    -- step headers
    for s = numSteps - 1, 0, -1 do stack:pop(steps[s].header) end

    -- new row origins
    for s = numSteps - 1, 0, -1 do stack:pop(steps[s].newRows) end

    local function newParentRows(count)
        local rows = vec()
        for r = 0, count - 1 do
            vecPush(rows, FmeParentRow.new(FmeRowHeader.new(), 0, vec(), vec()))
        end
        return rows
    end

    -- descendants
    for s = numSteps - 1, 0, -1 do
        local numMinus = steps[s].header.numMinus
        steps[s].minusRows = newParentRows(numMinus)
        for m = numMinus - 1, 0, -1 do stack:pop(steps[s].minusRows[m].descendants) end
        local numPlus = steps[s].header.numPlus
        steps[s].plusRows = newParentRows(numPlus)
        for p = numPlus - 1, 0, -1 do stack:pop(steps[s].plusRows[p].descendants) end
    end

    -- row data
    for s = numSteps - 1, 0, -1 do
        -- minus row data
        local minusHeaders = stack:pop(vec())
        local minusCoefs = stack:pop(vec())
        local numMinus = minusCoefs.n
        for r = 0, numMinus - 1 do
            steps[s].minusRows[r].header = minusHeaders[r]
            steps[s].minusRows[r].coef = minusCoefs[r]
        end
        for r = numMinus - 1, 0, -1 do stack:pop(steps[s].minusRows[r].entries) end

        -- plus row data
        local plusHeaders = stack:pop(vec())
        local plusCoefs = stack:pop(vec())
        local numPlus = plusCoefs.n
        for r = 0, numPlus - 1 do
            steps[s].plusRows[r].header = plusHeaders[r]
            steps[s].plusRows[r].coef = plusCoefs[r]
        end
        for r = numPlus - 1, 0, -1 do stack:pop(steps[s].plusRows[r].entries) end
    end

    return steps
end

-- static void undoFourierMotzkinBlock(steps, options, solution, basis)
function HighsPostsolveStack.undoFourierMotzkinBlock(steps, options, solution, basis)
    local tol = options.primal_feasibility_tolerance
    local dual_tol = options.dual_feasibility_tolerance

    local numSteps = steps.n

    -- primal postsolve (Algorithm 3): process in reverse elimination order
    for s = numSteps - 1, 0, -1 do
        local step = steps[s]
        local col = step.header.col
        local lower = step.header.colLower
        local upper = step.header.colUpper

        -- (double& lowerBound, double& upperBound are returned)
        local function tightenBounds(rows, lowerBound, upperBound)
            for r = 0, rows.n - 1 do
                local row = rows[r]
                local aij = row.coef
                local sum = HighsCDouble.new(0.0)
                for k = 0, row.entries.n - 1 do
                    local nz = row.entries[k]
                    sum:add(HighsCDouble.new(nz.value) * solution.col_value[nz.index])
                end
                local direction = aij > 0 and 1 or -1
                local rhs_upper = direction > 0 and row.header.rowUpper or row.header.rowLower
                local rhs_lower = direction > 0 and row.header.rowLower or row.header.rowUpper
                if direction * rhs_upper ~= kHighsInf then
                    local bound = ((rhs_upper - sum) / aij):double()
                    upperBound = stdmin(upperBound, bound)
                end
                if direction * rhs_lower ~= -kHighsInf then
                    local bound = ((rhs_lower - sum) / aij):double()
                    lowerBound = stdmax(lowerBound, bound)
                end
            end
            return lowerBound, upperBound
        end

        lower, upper = tightenBounds(step.plusRows, lower, upper)
        lower, upper = tightenBounds(step.minusRows, lower, upper)

        if lower <= tol and upper >= -tol then
            solution.col_value[col] = 0.0
        elseif lower > 0.0 then
            solution.col_value[col] = lower
        else
            solution.col_value[col] = upper
        end
    end

    if not solution.dual_valid then return end

    -- dual postsolve (Algorithm 4): process in reverse elimination order
    for s = numSteps - 1, 0, -1 do
        local step = steps[s]
        local col = step.header.col

        -- u_i = sum_{k in K^j_i} lambda_k * scaleFactor
        local function recoverDual(rows)
            for r = 0, rows.n - 1 do
                local row = rows[r]
                local dual = HighsCDouble.new(0.0)
                for k = 0, row.descendants.n - 1 do
                    local desc = row.descendants[k]
                    dual:add(HighsCDouble.new(solution.row_dual[desc.row]) * desc.scaleFactor)
                end
                solution.row_dual[row.header.row] = solution.row_dual[row.header.row] + dual:double()
            end
        end
        recoverDual(step.plusRows)
        recoverDual(step.minusRows)

        -- col_dual = -sum a_{ij} * row_dual[i] (cost is zero after reformulation)
        local colDual = HighsCDouble.new(0.0)
        local visited = {}
        for r = 0, step.plusRows.n - 1 do
            local row = step.plusRows[r]
            colDual:sub(HighsCDouble.new(row.coef) * solution.row_dual[row.header.row])
            visited[row.header.row] = true
        end
        for r = 0, step.minusRows.n - 1 do
            local row = step.minusRows[r]
            if not visited[row.header.row] then
                colDual:sub(HighsCDouble.new(row.coef) * solution.row_dual[row.header.row])
            end
        end
        solution.col_dual[col] = colDual:double()
    end

    -- basis postsolve: use dual solution to determine basis status
    if not basis.valid then return end

    -- pre-compute lower and upper slacks for each row
    local function computeSlacks(col, rows, lowerSlacks, upperSlacks)
        local n = rows.n
        vecResize(lowerSlacks, n)
        vecResize(upperSlacks, n)
        for r = 0, n - 1 do
            local activity = HighsCDouble.new(rows[r].coef) * solution.col_value[col]
            for k = 0, rows[r].entries.n - 1 do
                local nz = rows[r].entries[k]
                activity:add(HighsCDouble.new(nz.value) * solution.col_value[nz.index])
            end
            local act = activity:double()
            lowerSlacks[r] = rows[r].header.rowLower ~= -kHighsInf and act - rows[r].header.rowLower or kHighsInf
            upperSlacks[r] = rows[r].header.rowUpper ~= kHighsInf and rows[r].header.rowUpper - act or kHighsInf
        end
    end

    -- row must be basic if it has zero dual and activity strictly
    -- between bounds (complementary slackness)
    local function rowMustBeBasic(row, lowerSlack, upperSlack)
        return math_abs(solution.row_dual[row]) <= dual_tol and lowerSlack > tol and upperSlack > tol
    end

    -- assign row as basic (HighsInt& basicAssigned is returned after the bool)
    local function assignBasicRowStatus(row, basicAssigned)
        if basis.row_status[row] == HighsBasisStatus.kBasic or math_abs(solution.row_dual[row]) > dual_tol then
            return false, basicAssigned
        end
        basis.row_status[row] = HighsBasisStatus.kBasic
        basicAssigned = basicAssigned + 1
        return true, basicAssigned
    end

    -- assign row as non-basic
    local function assignNonBasicRowStatus(row, lowerSlack, upperSlack)
        if solution.row_dual[row] > dual_tol then
            basis.row_status[row] = HighsBasisStatus.kLower
        elseif solution.row_dual[row] < -dual_tol then
            basis.row_status[row] = HighsBasisStatus.kUpper
        else
            basis.row_status[row] = upperSlack < lowerSlack and HighsBasisStatus.kUpper or HighsBasisStatus.kLower
        end
    end

    -- assign row status (HighsInt& basicAssigned is returned)
    local function assignRowStatus(row, lowerSlack, upperSlack, basicAssigned, forceNonBasic)
        local assigned = false
        if not forceNonBasic then assigned, basicAssigned = assignBasicRowStatus(row, basicAssigned) end
        if forceNonBasic or not assigned then assignNonBasicRowStatus(row, lowerSlack, upperSlack) end
        return basicAssigned
    end

    -- collect a single candidate for basic assignment
    local function collectCandidate(row, forcedNonBasic, lowerSlack, upperSlack, entries, parentIndex, isMinus,
                                    candidates)
        if basis.row_status[row] == HighsBasisStatus.kBasic then return end
        if forcedNonBasic or math_abs(solution.row_dual[row]) > dual_tol then
            assignNonBasicRowStatus(row, lowerSlack, upperSlack)
            return
        end
        local nonBasicCount = 0
        for k = 0, entries.n - 1 do
            if basis.col_status[entries[k].index] ~= HighsBasisStatus.kBasic then
                nonBasicCount = nonBasicCount + 1
            end
        end
        candidates[#candidates + 1] = { nonBasicCount, parentIndex, isMinus, #candidates }
    end

    for s = numSteps - 1, 0, -1 do
        local step = steps[s]
        local col = step.header.col
        local numPlus = step.header.numPlus
        local numMinus = step.header.numMinus

        -- compute slacks
        local plusLowerSlack = vec()
        local plusUpperSlack = vec()
        local minusLowerSlack = vec()
        local minusUpperSlack = vec()
        computeSlacks(col, step.plusRows, plusLowerSlack, plusUpperSlack)
        computeSlacks(col, step.minusRows, minusLowerSlack, minusUpperSlack)

        -- non-basic propagation: if a generated row is non-basic (with nonzero
        -- dual), both its parents are forced non-basic. mark them so the greedy
        -- passes skip them. only force if the parent doesn't must-be-basic.
        local forcedNonBasicPlus = vecNew(numPlus, false)
        local forcedNonBasicMinus = vecNew(numMinus, false)
        for k = 0, step.newRows.n - 1 do
            local nr = step.newRows[k]
            -- get indices of parent rows
            local p = nr.plusParentIdx
            local m = nr.minusParentIdx
            -- skip basic rows (zero dual) and degenerate non-basic rows (with zero
            -- dual)
            if not (p < 0 or m < 0 or math_abs(solution.row_dual[nr.row]) <= dual_tol) then
                -- mark rows that do not have to be basic
                if not rowMustBeBasic(step.plusRows[p].header.row, plusLowerSlack[p], plusUpperSlack[p]) then
                    forcedNonBasicPlus[p] = true
                end
                if not rowMustBeBasic(step.minusRows[m].header.row, minusLowerSlack[m], minusUpperSlack[m]) then
                    forcedNonBasicMinus[m] = true
                end
            end
        end

        -- mark ranged rows (appearing in both plus and minus sets)
        local isMinusRowRanged = vecNew(numMinus, false)
        local numRanged = 0
        for m = 0, numMinus - 1 do
            for p = 0, numPlus - 1 do
                if step.minusRows[m].header.row == step.plusRows[p].header.row then
                    isMinusRowRanged[m] = true
                    numRanged = numRanged + 1
                    break
                end
            end
        end

        -- count number of basic new rows
        local numNewRows = step.newRows.n
        local numBasicNewRows = 0
        for k = 0, numNewRows - 1 do
            if basis.row_status[step.newRows[k].row] == HighsBasisStatus.kBasic then
                numBasicNewRows = numBasicNewRows + 1
            end
        end

        -- how many basic variables are needed?
        local basicNeeded = (numPlus + numMinus - numRanged - numNewRows) + numBasicNewRows
        local basicAssigned = 0

        -- determine col status
        local colMustBeBasic = solution.col_value[col] > step.header.colLower + tol and
            solution.col_value[col] < step.header.colUpper - tol
        local colCanBeBasic = colMustBeBasic or math_abs(solution.col_dual[col]) <= dual_tol

        -- pass 1: assign all must-be-basic (col and rows)
        if colMustBeBasic then
            basis.col_status[col] = HighsBasisStatus.kBasic
            basicAssigned = basicAssigned + 1
        end
        local _
        for p = 0, numPlus - 1 do
            if not forcedNonBasicPlus[p] then
                if rowMustBeBasic(step.plusRows[p].header.row, plusLowerSlack[p], plusUpperSlack[p]) then
                    _, basicAssigned = assignBasicRowStatus(step.plusRows[p].header.row, basicAssigned)
                end
            end
        end
        for m = 0, numMinus - 1 do
            if not (isMinusRowRanged[m] or forcedNonBasicMinus[m]) then
                if rowMustBeBasic(step.minusRows[m].header.row, minusLowerSlack[m], minusUpperSlack[m]) then
                    _, basicAssigned = assignBasicRowStatus(step.minusRows[m].header.row, basicAssigned)
                end
            end
        end

        -- pass 2: assign can-be-basic col (if not already assigned)
        if not colMustBeBasic then
            if colCanBeBasic and basicAssigned < basicNeeded then
                basis.col_status[col] = HighsBasisStatus.kBasic
                basicAssigned = basicAssigned + 1
            elseif solution.col_value[col] <= step.header.colLower + tol then
                basis.col_status[col] = HighsBasisStatus.kLower
            else
                basis.col_status[col] = HighsBasisStatus.kUpper
            end
        end

        -- pass 3: assign can-be-basic rows, sorted by non-basic support count
        -- to reduce risk of rank deficiency in degenerate cases
        local candidates = {}
        for p = 0, numPlus - 1 do
            collectCandidate(step.plusRows[p].header.row, forcedNonBasicPlus[p], plusLowerSlack[p],
                plusUpperSlack[p], step.plusRows[p].entries, p, false, candidates)
        end
        for m = 0, numMinus - 1 do
            if not isMinusRowRanged[m] then
                collectCandidate(step.minusRows[m].header.row, forcedNonBasicMinus[m], minusLowerSlack[m],
                    minusUpperSlack[m], step.minusRows[m].entries, m, true, candidates)
            end
        end
        -- sort descending by non-basic support count: HiGHS's own pdqsort
        -- (H.pdqsort, on the one-based list from 1), so equal counts end in
        -- HiGHS's order, and a long sort can give the frame back
        H.pdqsort(candidates, 1, #candidates + 1, function(a, b) return a[1] > b[1] end)
        for k = 1, #candidates do
            local cand = candidates[k]
            local parentIndex = cand[2]
            if cand[3] then
                basicAssigned = assignRowStatus(step.minusRows[parentIndex].header.row,
                    minusLowerSlack[parentIndex], minusUpperSlack[parentIndex], basicAssigned,
                    basicAssigned >= basicNeeded)
            else
                basicAssigned = assignRowStatus(step.plusRows[parentIndex].header.row,
                    plusLowerSlack[parentIndex], plusUpperSlack[parentIndex], basicAssigned,
                    basicAssigned >= basicNeeded)
            end
        end
    end
end

function ZeroObjSingletonContinuousCol.undo(self, options, rowValues, solution, basis)
    local col, row, coef, lb, ub = self.col, self.row, self.coef, self.lb, self.ub
    local origRowLower, origRowUpper = self.origRowLower, self.origRowUpper

    local primal_tol = options.primal_feasibility_tolerance
    -- Get activity of row without removed singleton
    local act = HighsCDouble.new(0)
    solution.col_value[col] = 0.0
    for k = 0, rowValues.n - 1 do
        local rowVal = rowValues[k]
        act:add(rowVal.value * solution.col_value[rowVal.index])
    end

    -- Find a suitable bound within the domain
    local col_value = kHighsInf
    -- Detemine whether the row was at its lower or upper bound by
    -- virtue of basis status or value
    local row_at_lower = (basis.valid and basis.row_status[row] == HighsBasisStatus.kLower) or
        (act - primal_tol):double() <= self.new_row_lb
    local row_at_upper = (basis.valid and basis.row_status[row] == HighsBasisStatus.kUpper) or
        (act + primal_tol):double() >= self.new_row_ub
    local col_at_lower = false
    local col_at_upper = false
    if row_at_lower then
        if coef > 0 then
            col_at_upper = true
        else
            col_at_lower = true
        end
    elseif row_at_upper then
        if coef > 0 then
            col_at_lower = true
        else
            col_at_upper = true
        end
    else
        -- Determine whether the column can be at its lower or upper bound
        -- with the row between its bound basic
        -- HighsCDouble arithmetic with an infinite bound gives C++ a NaN here
        -- (two_sum of an infinity), and every comparison with it is false.
        -- The game's Lua compares a NaN as true, so nil stands for that NaN
        -- and is tested first.
        local act_with_col_at_lower = H.isfinite(lb) and (act + coef * lb):double() or nil
        local act_with_col_at_upper = H.isfinite(ub) and (act + coef * ub):double() or nil
        if act_with_col_at_lower and act_with_col_at_lower >= origRowLower - primal_tol and
            act_with_col_at_lower <= origRowUpper + primal_tol then
            col_at_lower = true
        elseif act_with_col_at_upper and act_with_col_at_upper >= origRowLower - primal_tol and
            act_with_col_at_upper <= origRowUpper + primal_tol then
            col_at_upper = true
        else
            -- Otherwise, there will be a column value for which the row is at a bound
            local col_value_for_lower = H.isfinite(origRowLower) and ((origRowLower - act) / coef):double() or nil
            local col_value_for_upper = H.isfinite(origRowUpper) and ((origRowUpper - act) / coef):double() or nil
            if col_value_for_lower and col_value_for_lower >= lb - primal_tol and col_value_for_lower <= ub + primal_tol then
                -- Can set column basic at this value
                col_value = col_value_for_lower
                row_at_lower = true
            elseif col_value_for_upper and col_value_for_upper >= lb - primal_tol and
                col_value_for_upper <= ub + primal_tol then
                col_value = col_value_for_upper
                row_at_upper = true
            end
        end
    end
    if col_at_lower or col_at_upper then
        col_value = col_at_lower and lb or ub
        if solution.dual_valid then solution.col_dual[col] = -coef * solution.row_dual[row] end
        if basis.valid then
            basis.col_status[col] = col_at_lower and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
        end
    else
        -- Column takes value between its bounds and inherits any basic status from
        -- the row
        if solution.dual_valid then
            solution.col_dual[col] = 0
            solution.row_dual[row] = 0
        end
        if basis.valid then
            basis.row_status[row] = row_at_lower and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
            basis.col_status[col] = HighsBasisStatus.kBasic
        end
    end
    solution.col_value[col] = col_value
end
