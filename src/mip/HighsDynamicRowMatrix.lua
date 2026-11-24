-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsDynamicRowMatrix.cpp and HighsDynamicRowMatrix.h, HiGHS 1.16.0. MIT licence.
--
-- A row-wise matrix to which rows are added and from which they are removed;
-- the cut pool keeps its cuts in one.
--
-- getARindex() and getARvalue() return the vectors themselves (the C++
-- returns pointers to their data). std::pair ranges are { first = , second = }.
--
-- This file also holds H.StdPairSet, the port's stand-in for
-- std::set<std::pair<HighsInt, HighsInt>> (used here, in HighsCutPool and in
-- HighsConflictPool): a sorted vector of pairs with the same order, so that
-- lower_bound, begin and rbegin find the same entries as in the C++.
local H = LibILP.highs

local vec, vecPush, vecPop, vecResize = H.vec, H.vecPush, H.vecPop, H.vecResize
local setmetatable = setmetatable
local math_floor = math.floor

--------------------------------------------------------------------------
-- H.StdPairSet: std::set<std::pair<HighsInt, HighsInt>>
--
--   set.emplace(a, b)            s:emplace(a, b)          (nothing if present)
--   set.erase(std::make_pair())  s:erase(a, b)            (returns the number erased)
--   set.lower_bound(pair)        s:lower_bound(a, b)      (a position; s:size() for end())
--   *it                          s:get(pos)               (returns first, second)
--   set.erase(it)                s:eraseAt(pos)
--   set.erase(it, end())         s:eraseFrom(pos)
--   size(), empty(), clear()     s:size(), s:empty(), s:clear()
--
-- Positions run 0 .. size() - 1 in increasing order: begin() is 0, rbegin()
-- is size() - 1.
--------------------------------------------------------------------------
local StdPairSet = {}
StdPairSet.__index = StdPairSet
H.StdPairSet = StdPairSet

function StdPairSet.new() return setmetatable({ f = {}, s = {}, n = 0 }, StdPairSet) end

-- the first position whose pair is not less than (a, b)
function StdPairSet:lower_bound(a, b)
    local f, s = self.f, self.s
    local lo, hi = 0, self.n
    while lo < hi do
        local mid = math_floor((lo + hi) / 2)
        local fm = f[mid]
        if fm < a or (fm == a and s[mid] < b) then
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo
end

function StdPairSet:emplace(a, b)
    local pos = self:lower_bound(a, b)
    local f, s, n = self.f, self.s, self.n
    if pos < n and f[pos] == a and s[pos] == b then return pos, false end
    for i = n, pos + 1, -1 do
        f[i] = f[i - 1]
        s[i] = s[i - 1]
    end
    f[pos] = a
    s[pos] = b
    self.n = n + 1
    return pos, true
end

function StdPairSet:eraseAt(pos)
    local f, s, n = self.f, self.s, self.n
    for i = pos, n - 2 do
        f[i] = f[i + 1]
        s[i] = s[i + 1]
    end
    f[n - 1] = nil
    s[n - 1] = nil
    self.n = n - 1
end

function StdPairSet:erase(a, b)
    local pos = self:lower_bound(a, b)
    if pos < self.n and self.f[pos] == a and self.s[pos] == b then
        self:eraseAt(pos)
        return 1
    end
    return 0
end

-- erase(it, end())
function StdPairSet:eraseFrom(pos)
    local f, s = self.f, self.s
    for i = pos, self.n - 1 do
        f[i] = nil
        s[i] = nil
    end
    if pos < self.n then self.n = pos end
end

function StdPairSet:get(pos) return self.f[pos], self.s[pos] end

function StdPairSet:size() return self.n end

function StdPairSet:empty() return self.n == 0 end

function StdPairSet:clear()
    self.f, self.s, self.n = {}, {}, 0
end

function StdPairSet:copy()
    local c = StdPairSet.new()
    for i = 0, self.n - 1 do
        c.f[i] = self.f[i]
        c.s[i] = self.s[i]
    end
    c.n = self.n
    return c
end

--------------------------------------------------------------------------
-- class HighsDynamicRowMatrix
--------------------------------------------------------------------------
local HighsDynamicRowMatrix = {}
HighsDynamicRowMatrix.__index = HighsDynamicRowMatrix
H.HighsDynamicRowMatrix = HighsDynamicRowMatrix

function HighsDynamicRowMatrix.new(ncols)
    local self = setmetatable({
        -- vector of index ranges in the index and value arrays of AR for each row
        ARrange_ = vec(),
        -- column indices for each nonzero in AR
        ARindex_ = vec(),
        -- values for each nonzero in AR
        ARvalue_ = vec(),

        ARrowindex_ = vec(),
        AnextPos_ = vec(),
        AprevPos_ = vec(),
        AnextNeg_ = vec(),
        AprevNeg_ = vec(),

        -- vector of pointers to the head/tail of the nonzero block list for each
        -- column
        AheadPos_ = vec(),
        AheadNeg_ = vec(),

        colsLinked = vec(),

        -- keep an ordered set of free spaces in the row arrays so that they can be
        -- reused efficiently
        freespaces_ = StdPairSet.new(),

        -- vector of deleted rows so that their indices can be reused
        deletedrows_ = vec(),
    }, HighsDynamicRowMatrix)
    vecResize(self.AheadPos_, ncols, -1)
    vecResize(self.AheadNeg_, ncols, -1)
    return self
end

-- the copy constructor (HighsCutPool is copied with its matrix)
function HighsDynamicRowMatrix:copy()
    local c = setmetatable({}, HighsDynamicRowMatrix)
    c.ARrange_ = vec()
    for i = 0, self.ARrange_.n - 1 do
        local r = self.ARrange_[i]
        vecPush(c.ARrange_, { first = r.first, second = r.second })
    end
    for _, name in ipairs({ "ARindex_", "ARvalue_", "ARrowindex_", "AnextPos_", "AprevPos_", "AnextNeg_", "AprevNeg_",
        "AheadPos_", "AheadNeg_", "colsLinked", "deletedrows_" }) do
        c[name] = H.vecCopy(self[name])
    end
    c.freespaces_ = self.freespaces_:copy()
    return c
end

function HighsDynamicRowMatrix:columnsLinked(rowindex) return self.colsLinked[rowindex] end

-- adds a row to the matrix with the given values and returns its index
-- (Rindex and Rvalue: the first Rlen entries of the two vectors)
function HighsDynamicRowMatrix:addRow(Rindex, Rvalue, Rlen, linkCols)
    if linkCols == nil then linkCols = true end
    local rowindex
    local start
    local end_

    local ARindex_, ARvalue_, ARrowindex_ = self.ARindex_, self.ARvalue_, self.ARrowindex_
    local AprevPos_, AnextPos_, AprevNeg_, AnextNeg_ = self.AprevPos_, self.AnextPos_, self.AprevNeg_, self.AnextNeg_

    -- insert the row in an existing empty space or append the values to the end
    -- if no space that is large enough exists
    local freespaces_ = self.freespaces_
    local it
    if freespaces_:empty() then
        it = freespaces_:size()
    else
        it = freespaces_:lower_bound(Rlen, -1)
    end
    if it == freespaces_:size() then
        start = ARindex_.n
        end_ = start + Rlen

        vecResize(ARindex_, end_)
        vecResize(ARvalue_, end_)
        vecResize(ARrowindex_, end_)
        vecResize(AprevPos_, end_, -1)
        vecResize(AnextPos_, end_, -1)
        vecResize(AprevNeg_, end_, -1)
        vecResize(AnextNeg_, end_, -1)
    else
        local freeslotFirst, freeslotSecond = freespaces_:get(it)
        freespaces_:eraseAt(it)

        start = freeslotSecond
        end_ = start + Rlen
        -- if the space was not completely occupied, we register the remainder of
        -- it again in the priority queue
        if freeslotFirst > Rlen then freespaces_:emplace(freeslotFirst - Rlen, end_) end
    end

    -- register the range of values for this row with a reused or a new index
    if self.deletedrows_.n == 0 then
        rowindex = self.ARrange_.n
        vecPush(self.ARrange_, { first = start, second = end_ })
        vecPush(self.colsLinked, linkCols)
    else
        rowindex = vecPop(self.deletedrows_)
        self.ARrange_[rowindex].first = start
        self.ARrange_[rowindex].second = end_
        self.colsLinked[rowindex] = linkCols
    end

    -- now add the nonzeros in the order sorted by the index value
    for i = start, end_ - 1 do
        ARindex_[i] = Rindex[i - start]
        ARvalue_[i] = Rvalue[i - start]
        ARrowindex_[i] = rowindex
    end

    -- link the row values to the columns
    if not linkCols then return rowindex end

    local AheadPos_, AheadNeg_ = self.AheadPos_, self.AheadNeg_
    for i = start, end_ - 1 do
        local col = ARindex_[i]

        if ARvalue_[i] > 0 then
            AprevPos_[i] = -1
            local head = AheadPos_[col]
            AheadPos_[col] = i
            AnextPos_[i] = head

            if head ~= -1 then AprevPos_[head] = i end
        else
            AprevNeg_[i] = -1
            local head = AheadNeg_[col]
            AheadNeg_[col] = i
            AnextNeg_[i] = head

            if head ~= -1 then AprevNeg_[head] = i end
        end
    end

    return rowindex
end

local function unlinkRange(self, start, end_)
    local ARindex_, ARvalue_ = self.ARindex_, self.ARvalue_
    local AprevPos_, AnextPos_, AprevNeg_, AnextNeg_ = self.AprevPos_, self.AnextPos_, self.AprevNeg_, self.AnextNeg_
    local AheadPos_, AheadNeg_ = self.AheadPos_, self.AheadNeg_
    for i = start, end_ - 1 do
        local col = ARindex_[i]

        if ARvalue_[i] > 0 then
            local prev = AprevPos_[i]
            local next = AnextPos_[i]

            if next ~= -1 then AprevPos_[next] = prev end

            if prev ~= -1 then
                AnextPos_[prev] = next
            else
                AheadPos_[col] = next
            end
        else
            local prev = AprevNeg_[i]
            local next = AnextNeg_[i]

            if next ~= -1 then AprevNeg_[next] = prev end

            if prev ~= -1 then
                AnextNeg_[prev] = next
            else
                AheadNeg_[col] = next
            end
        end
    end
end

-- (unlinkColumns and removeRow have the same unlinking loop in the C++)
function HighsDynamicRowMatrix:unlinkColumns(rowindex)
    if not self.colsLinked[rowindex] then return end

    self.colsLinked[rowindex] = false
    local start = self.ARrange_[rowindex].first
    local end_ = self.ARrange_[rowindex].second
    unlinkRange(self, start, end_)
end

-- removes the row with the given index from the matrix, afterwards the index
-- can be reused for new rows
function HighsDynamicRowMatrix:removeRow(rowindex)
    local start = self.ARrange_[rowindex].first
    local end_ = self.ARrange_[rowindex].second

    if self.colsLinked[rowindex] then unlinkRange(self, start, end_) end

    -- register the space of the deleted row and the index so that it can be
    -- reused
    vecPush(self.deletedrows_, rowindex)
    self.freespaces_:emplace(end_ - start, start)

    -- set the range to -1,-1 to indicate a deleted row
    self.ARrange_[rowindex].first = -1
    self.ARrange_[rowindex].second = -1
end

function HighsDynamicRowMatrix:nonzeroCapacity() return self.ARvalue_.n end

-- calls the given function object for each entry in the given column.
-- The function object should accept the row index as first argument and
-- the nonzero value of the column in that row as the second argument;
-- it returns false to stop.
function HighsDynamicRowMatrix:forEachPositiveColumnEntry(col, f)
    local iter = self.AheadPos_[col]

    while iter ~= -1 do
        if not f(self.ARrowindex_[iter], self.ARvalue_[iter]) then break end
        iter = self.AnextPos_[iter]
    end
end

function HighsDynamicRowMatrix:forEachNegativeColumnEntry(col, f)
    local iter = self.AheadNeg_[col]

    while iter ~= -1 do
        if not f(self.ARrowindex_[iter], self.ARvalue_[iter]) then break end
        iter = self.AnextNeg_[iter]
    end
end

function HighsDynamicRowMatrix:getNumRows() return self.ARrange_.n end

function HighsDynamicRowMatrix:getNumDelRows() return self.deletedrows_.n end

function HighsDynamicRowMatrix:getRowStart(row) return self.ARrange_[row].first end

function HighsDynamicRowMatrix:getRowEnd(row) return self.ARrange_[row].second end

function HighsDynamicRowMatrix:getARindex() return self.ARindex_ end

function HighsDynamicRowMatrix:getARvalue() return self.ARvalue_ end
