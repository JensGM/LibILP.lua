-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsMachineSchedSeparator.cpp and HighsMachineSchedSeparator.h, HiGHS 1.16.0. MIT licence.
--
-- Cuts for a single machine schedule found in the big-M ordering rows
-- (M y_ji + s_i - s_j >= p_ji).
--
-- Differences in form:
--   - findSingleMachineScheduleClique(vals, inds, rhss, globaldom, mipsolver)
--     fills the three vectors in place, as in C++.
--   - The values of adjacency (std::tuple<double, HighsInt, ArcType>) are
--     tables { p = , binCol = , t = }; the keys of jobOrder
--     (std::tuple<HighsInt, HighsInt, HighsInt>) are { [1] = , [2] = , [3] = },
--     hashed as three 32-bit words. The pair keys of adjacency and arcToBin
--     are { first = , second = } and hash as in HiGHS, so the two tables are
--     iterated in HiGHS's order.
--   - pdqsort of potentialNeighbours by degree is a stable sort: neighbours of
--     equal degree stay in the order of the adjacency table.
--   - CliqueVar(col, bool) takes the boolean as 0 or 1; the clique and the
--     cut are passed as vectors where the C++ passes pointers to their data.
local H = LibILP.highs

local vec, vecNew, vecPush, vecPop, vecResize = H.vec, H.vecNew, H.vecPush, H.vecPop, H.vecResize
local HighsHashTable = H.HighsHashTable
local hash_words = H.HighsHashHelpers.hash_words
local kHighsInf = H.kHighsInf
local math_min, math_max = math.min, math.max
local band, bor = bit.band, bit.bor
local setmetatable = setmetatable
local table_sort = table.sort

local TWO32 = 4294967296

local function class(name)
    local c = H[name]
    if not c or not c.new then H.notPorted(name) end
    return c
end

local function newCliqueVar(col, val)
    local HighsCliqueTable = H.HighsCliqueTable
    if not HighsCliqueTable or not HighsCliqueTable.CliqueVar or not HighsCliqueTable.CliqueVar.new then
        H.notPorted("HighsCliqueTable::CliqueVar")
    end
    return HighsCliqueTable.CliqueVar.new(col, val)
end

-- enum class ArcType
local ArcType = { kImplicationWhenOne = 0, kImplicationWhenZero = 1 }

-- HighsHashTable<std::tuple<HighsInt, HighsInt, HighsInt>, uint8_t>
local tripleWords = {}
local jobOrderFunctions = {
    hash = function(key)
        tripleWords[0], tripleWords[1], tripleWords[2] = key[1] % TWO32, key[2] % TWO32, key[3] % TWO32
        return hash_words(tripleWords, 3)
    end,
    equal = function(a, b) return a[1] == b[1] and a[2] == b[2] and a[3] == b[3] end,
    default = 0,
}

local HighsMachineSchedSeparator = setmetatable({}, { __index = H.HighsSeparator })
HighsMachineSchedSeparator.__index = HighsMachineSchedSeparator
H.HighsMachineSchedSeparator = HighsMachineSchedSeparator
HighsMachineSchedSeparator.ArcType = ArcType

function HighsMachineSchedSeparator.new(mipsolver)
    local self = H.HighsSeparator.new(mipsolver, H.kMachineSchedSepaString)
    self.randgen = class("HighsRandom").new()
    self.has_single_machine_schedule = false
    self.already_tried = false
    self.randgen:initialise(mipsolver.options_mip_.random_seed)
    self.has_single_machine_schedule = false
    self.already_tried = false
    return setmetatable(self, HighsMachineSchedSeparator)
end

function HighsMachineSchedSeparator:findSingleMachineScheduleClique(vals, inds, rhss, globaldom, mipsolver)
    local mipdata = mipsolver.mipdata_
    local largestDegree = 0
    local largestDegreeCol = -1
    local numRows = 0
    local degrees = vecNew(mipsolver:numCol(), 0)
    local maxRows = math_min(50000, 2 * mipsolver:numRow())
    -- keys are (j,i) to values (p_ji, y_ji, implication-when-one-or-zero)
    -- entries map: y_ji = val -> s_i >= s_j + p_ji - M * val
    local adjacency = HighsHashTable.new(maxRows + 2)
    -- Used to track binaries that imply the same order in both directions
    local arcToBin = HighsHashTable.new(nil, { default = function() return vec() end })
    -- The keys in this map are triples of column indices representing the arc
    -- endpoints (continuous variables) i, j and the binary variable y.
    -- The values are bit-fields representing which values of y imply
    -- which dependency relationships between i and j, as follows:
    -- 1 -> (i,j) y = 0, 2 -> (i,j) y = 1, 4 -> (j,i) y = 0, 8 -> (j,i) y = 1
    local jobOrder = HighsHashTable.new(nil, jobOrderFunctions)

    local function addEntry(posCol, negCol, binCol, p, t)
        -- My_ji + s_i - s_j >= p_ji
        -- y_ji = val -> s_i >= s_j + p_ji - M * val
        -- Make an arc from negCol (j) to posCol (i)
        if p < 0 then return end
        local it = adjacency:find({ first = negCol, second = posCol })
        if it ~= nil then
            if it.value_.p < p then
                adjacency:index({ first = negCol, second = posCol }).value_ = { p = p, binCol = binCol, t = t }
            end
        else
            degrees[posCol] = degrees[posCol] + 1
            if degrees[posCol] > largestDegree or (degrees[posCol] == largestDegree and posCol < largestDegreeCol) then
                largestDegreeCol = posCol
                largestDegree = degrees[posCol]
            end
            adjacency:insert({ first = negCol, second = posCol }, { p = p, binCol = binCol, t = t })
        end
        -- Store binaries to later check if any two binaries
        -- imply the same ordering of two jobs.
        local u = math_min(negCol, posCol)
        local v = math_max(negCol, posCol)
        if jobOrder:find({ u, v, binCol }) == nil then jobOrder:index({ u, v, binCol }).value_ = 0 end
        if negCol < posCol then
            vecPush(arcToBin:index({ first = negCol, second = posCol }).value_, binCol)
            local entry = jobOrder:index({ negCol, posCol, binCol })
            entry.value_ = bor(entry.value_, t == ArcType.kImplicationWhenOne and 2 or 1)
        else
            local entry = jobOrder:index({ posCol, negCol, binCol })
            entry.value_ = bor(entry.value_, t == ArcType.kImplicationWhenOne and 8 or 4)
        end
    end

    local function tryAddArc(posCol, negCol, binCol, rhs_0, rhs_1)
        if rhs_0 > 0 or rhs_1 > 0 then
            if rhs_0 > rhs_1 then
                addEntry(posCol, negCol, binCol, rhs_0, ArcType.kImplicationWhenZero)
            else
                addEntry(posCol, negCol, binCol, rhs_1, ArcType.kImplicationWhenOne)
            end
            numRows = numRows + 1
        end
    end

    local ARstart_, ARindex_, ARvalue_ = mipdata.ARstart_, mipdata.ARindex_, mipdata.ARvalue_
    for row = 0, mipsolver:numRow() - 1 do
        local rowLower = mipsolver.model_.row_lower_[row]
        local rowUpper = mipsolver.model_.row_upper_[row]
        local start = ARstart_[row]
        local end_ = ARstart_[row + 1]
        -- (a `continue` of the C++ loop is the end of this block)
        if rowLower ~= rowUpper and end_ - start == 3 then
            local machineSchedRow = true
            local posContCol = -1
            local negContCol = -1
            local binCol = -1
            local binCoef = 0
            for i = start, end_ - 1 do
                local col = ARindex_[i]
                if globaldom.col_lower_[col] == -kHighsInf then
                    machineSchedRow = false
                    break
                end
                if globaldom:isBinary(col) then
                    if binCol ~= -1 then
                        machineSchedRow = false
                        break
                    end
                    binCol = col
                    binCoef = ARvalue_[i]
                elseif ARvalue_[i] == -1 then
                    if negContCol ~= -1 then
                        machineSchedRow = false
                        break
                    end
                    negContCol = col
                elseif ARvalue_[i] == 1 then
                    if posContCol ~= -1 then
                        machineSchedRow = false
                        break
                    end
                    posContCol = col
                else
                    machineSchedRow = false
                    break
                end
            end
            if machineSchedRow and binCol ~= -1 and negContCol ~= -1 and posContCol ~= -1 then
                -- We want to put the row into form:
                -- My_ji + s_i - s_j >= p_ji, p_ji >= 0
                -- y_ji = 1 -> s_i >= s_j + p_ji - M
                if rowUpper ~= kHighsInf then
                    -- Given My_ij + s_i - s_j <= d
                    -- The row becomes (after multiplying by -1):
                    -- -My_ij + s_j - s_i >= -d
                    -- Add implication s_j >= s_i + p_ij + M, p_ij + M > 0 when binCol = 1
                    -- Add implication s_j >= s_i + p_ij, p_ij > 0 when binCol = 0
                    tryAddArc(negContCol, posContCol, binCol, -rowUpper, -rowUpper + binCoef)
                end
                if rowLower ~= -kHighsInf then
                    -- Given My_ij + s_i - s_j >= d
                    -- Add implication s_i >= s_j + p_ji - M, p_ji - M > 0 when binCol = 1
                    -- Add implication s_i >= s_j + p_ji, p_ji > 0 when binCol = 0
                    tryAddArc(posContCol, negContCol, binCol, rowLower, rowLower - binCoef)
                end
                if numRows >= maxRows then break end
            end
        end
    end

    -- Extract binary variables that imply the same job ordering
    if not mipdata:parallelLockActive() then
        local clique = vec(nil, nil)
        for entry in arcToBin:iter() do
            local arc = entry:key()
            local baseBinCol = -1
            local baseArcImplicationWhenOne = false
            local binCols = entry:value()
            for b = 0, binCols.n - 1 do
                local binCol = binCols[b]
                local arcImplicationWhenOne = false
                local impliesOrder = false
                if band(jobOrder:index({ arc.first, arc.second, binCol }).value_, 9) == 9 then
                    impliesOrder = true
                elseif band(jobOrder:index({ arc.first, arc.second, binCol }).value_, 6) == 6 then
                    impliesOrder = true
                    arcImplicationWhenOne = true
                end
                if impliesOrder and binCol ~= baseBinCol then
                    if baseBinCol == -1 then
                        baseBinCol = binCol
                        baseArcImplicationWhenOne = arcImplicationWhenOne
                    else
                        -- Add cliques x1 + ~x2 <= 1 and ~x1 + x2 <= 1 which together imply x1
                        -- == x2 (depending on signs may also have x1 == ~x2)
                        local stayCliqueVar = newCliqueVar(baseBinCol, baseArcImplicationWhenOne and 1 or 0)
                        local substCliqueVar = newCliqueVar(binCol, arcImplicationWhenOne and 1 or 0)
                        clique[0] = stayCliqueVar
                        clique[1] = substCliqueVar:complement()
                        mipdata.cliquetable:addClique(mipsolver, clique, 2)
                        clique[0] = stayCliqueVar:complement()
                        clique[1] = substCliqueVar
                        mipdata.cliquetable:addClique(mipsolver, clique, 2)
                        if globaldom:infeasible() then return false end
                    end
                end
            end
        end
    end

    -- Skip any clique smaller than size 3
    if numRows <= 5 then return false end

    -- Greedily search neighbours of largest degree column for a double-sided
    -- clique (corresponds to a single machine schedule)
    local potentialNeighbours = vec()
    for entry in adjacency:iter() do
        local arc = entry:key()
        local col = arc.second
        if col == largestDegreeCol then vecPush(potentialNeighbours, arc.first) end
    end
    do
        -- pdqsort by degrees[c1] > degrees[c2]: a stable sort here
        local list = {}
        for i = 0, potentialNeighbours.n - 1 do list[i + 1] = { potentialNeighbours[i], i } end
        table_sort(list, function(a, b)
            if degrees[a[1]] ~= degrees[b[1]] then return degrees[a[1]] > degrees[b[1]] end
            return a[2] < b[2]
        end)
        for i = 0, potentialNeighbours.n - 1 do potentialNeighbours[i] = list[i + 1][1] end
    end

    local neighbours = vec()
    vecPush(neighbours, largestDegreeCol)
    local releaseDate = globaldom.col_lower_[largestDegreeCol]
    local processingTimes = vecNew(largestDegree + 1, kHighsInf)
    -- Iterate over potential neighbours and check validity
    -- Greedily add neighbours if they're valid
    for c = 0, potentialNeighbours.n - 1 do
        local col = potentialNeighbours[c]
        local valid_neighbour = true
        for k = 0, neighbours.n - 1 do
            local neighbour = neighbours[k]
            local fromArc = adjacency:find({ first = col, second = neighbour })
            local toArc = adjacency:find({ first = neighbour, second = col })
            -- Need to verify that the to and fromArc exist and are opposites
            if toArc == nil or fromArc == nil or fromArc.value_.binCol ~= toArc.value_.binCol or
                fromArc.value_.t == toArc.value_.t then
                valid_neighbour = false
                break
            end
        end
        if valid_neighbour then
            local minProcessingTime = kHighsInf
            -- Extract the processing times from the arcs
            -- Turn pair-wise dependent times p_ji into p_j = min{p_ji : i \in N / j}
            for i = 0, neighbours.n - 1 do
                local neighbour = neighbours[i]
                local fromArc = adjacency:find({ first = col, second = neighbour })
                local toArc = adjacency:find({ first = neighbour, second = col })
                minProcessingTime = math_min(minProcessingTime, fromArc.value_.p)
                processingTimes[i] = math_min(processingTimes[i], toArc.value_.p)
            end
            releaseDate = math_min(globaldom.col_lower_[col], releaseDate)
            processingTimes[neighbours.n] = minProcessingTime
            vecPush(neighbours, col)
        end
    end
    if neighbours.n < 3 then return false end

    -- Now populate the actual inequalities
    for i = vals.n, neighbours.n - 1 do vals[i] = vec() end
    for i = inds.n, neighbours.n - 1 do inds[i] = vec() end
    vals.n = neighbours.n
    inds.n = neighbours.n
    vecResize(rhss, neighbours.n, 0.0)
    local binColCutPositions = vecNew(mipsolver:numCol(), -1)
    for i = 0, neighbours.n - 1 do
        local valsi, indsi = vals[i], inds[i]
        rhss[i] = rhss[i] - releaseDate
        local col = neighbours[i]
        for j = 0, neighbours.n - 1 do
            if i ~= j then
                local neighbour = neighbours[j]
                local toArc = adjacency:find({ first = neighbour, second = col })
                local binCol = toArc.value_.binCol
                local val = processingTimes[j]
                if toArc.value_.t == ArcType.kImplicationWhenZero then
                    rhss[i] = rhss[i] - val
                    val = -val
                end
                local pos = binColCutPositions[binCol]
                if pos == -1 then
                    binColCutPositions[binCol] = indsi.n
                    vecPush(indsi, binCol)
                    vecPush(valsi, val)
                else
                    valsi[pos] = valsi[pos] + val
                end
            end
        end
        -- Drop any potential zeros (if the same binary sets the order of many jobs)
        local j = 0
        while j ~= indsi.n do
            binColCutPositions[indsi[j]] = -1
            if valsi[j] == 0.0 then
                indsi[j], indsi[indsi.n - 1] = indsi[indsi.n - 1], indsi[j]
                valsi[j], valsi[valsi.n - 1] = valsi[valsi.n - 1], valsi[j]
                vecPop(indsi)
                vecPop(valsi)
            else
                j = j + 1
            end
        end
        -- Put the job start time on the LHS
        vecPush(indsi, col)
        vecPush(valsi, -1)
    end

    return true
end

function HighsMachineSchedSeparator:separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool)
    -- Only try to separate once
    if self.already_tried then return end
    local mip = lpRelaxation:getMipSolver()
    local vals = vec()
    local inds = vec()
    local rhss = vec()
    self.has_single_machine_schedule = self:findSingleMachineScheduleClique(vals, inds, rhss, transLp:getGlobaldom(),
        mip)
    if not self.has_single_machine_schedule then
        self.already_tried = true
        return
    end

    -- Load the cuts
    local lpSolution = lpRelaxation:getSolution().col_value
    for i = 0, inds.n - 1 do
        local viol = -rhss[i]
        for j = 0, inds[i].n - 1 do viol = viol + lpSolution[inds[i][j]] * vals[i][j] end
        if viol >= 10 * mip.mipdata_.feastol then cutpool:addCut(mip, inds[i], vals[i], inds[i].n, rhss[i]) end
    end
    self.already_tried = true
end
