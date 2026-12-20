-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveCliqueTable.cpp and HPresolveCliqueTable.h, HiGHS 1.16.0. MIT licence.
--
-- class HPresolveCliqueTable (not in namespace presolve) is H.HPresolveCliqueTable.
-- It works on the members of HighsCliqueTable (src/mip/HighsCliqueTable.lua)
-- under their HiGHS names: colDeleted, cliques (Clique: start, end, origin,
-- numZeroFixed, equality, numActive()), cliqueentries (CliqueVar: col, val,
-- index(), complement()), invertedHashList (HighsHashTree<HighsInt, HighsInt>),
-- invertedHashListSizeTwo (HighsHashTree<HighsInt>), inPresolveProbing,
-- removeClique, doAddClique, replaceLiteral. The field `end` of a Clique is a
-- Lua keyword: it is read as clique["end"].
--
-- A ColState is its enumerator, a number (ColState.kActive, ...). A pointer
-- to an array plus a count (doAddClique(shortenedClique.data(), size, ...))
-- is the vector plus the count. The incident cliques and the overlaps are
-- sorted stably where HiGHS uses pdqsort (their keys are distinct).
local H = LibILP.highs

local HPresolveCliqueTable = {}
HPresolveCliqueTable.__index = HPresolveCliqueTable
H.HPresolveCliqueTable = HPresolveCliqueTable

-- struct ColState { enum Value : int8_t { kActive, kFixedZero, kFixedOne, kEliminated }; }
local ColState = {
    kActive = 0,
    kFixedZero = 1,
    kFixedOne = 2,
    kEliminated = 3,
}
HPresolveCliqueTable.ColState = ColState

local function isActive(state) return state == ColState.kActive end

local function isEliminated(state) return state == ColState.kEliminated end

local function isFixed(state) return state == ColState.kFixedOne or state == ColState.kFixedZero end

local function isFixedTo(state, val)
    if val == true or val == 1 then return state == ColState.kFixedOne end
    return state == ColState.kFixedZero
end

local function fixed(val)
    if val == true or val == 1 then return ColState.kFixedOne end
    return ColState.kFixedZero
end

-- a bool argument of the C++ given as a number 0 / 1 or a boolean
local function toVal(val)
    if val == true then return 1 end
    if val == false then return 0 end
    return val
end

local function cliqueEnd(clique) return clique["end"] end

local function newCliqueVar(col, val) return H.HighsCliqueTable.CliqueVar.new(col, val) end

function HPresolveCliqueTable.new()
    return setmetatable({
        table = nil,
        colStates = H.vec(),
        fixingQueue = H.vec(),
        incidentCliques = H.vec(),
        shortenedClique = H.vec(),
    }, HPresolveCliqueTable)
end

function HPresolveCliqueTable:setCliqueTable(table) self.table = table end

function HPresolveCliqueTable:rebuild(table)
    self:setCliqueTable(table)
    H.vecAssign(self.colStates, table.colDeleted.n, ColState.kActive)
end

function HPresolveCliqueTable:checkCompactClique(cliqueId, threshold, activeSize, actualSize, equality, origin)
    local table = self.table
    local clique = table.cliques[cliqueId]
    if activeSize == 2 or clique.numZeroFixed >= math.max(threshold, math.floor(actualSize / 2)) then
        local shortenedClique = self.shortenedClique
        H.vecClear(shortenedClique)
        for i = clique.start, cliqueEnd(clique) - 1 do
            if not table.colDeleted[table.cliqueentries[i].col] then
                H.vecPush(shortenedClique, table.cliqueentries[i])
            end
        end
        table:removeClique(cliqueId, false)
        table:doAddClique(shortenedClique, shortenedClique.n, equality, origin)
    end
end

-- bool fixCol(HighsInt col, bool val, std::vector<CliqueVar>& impliedFixings)
function HPresolveCliqueTable:fixCol(col, val, impliedFixings)
    val = toVal(val)
    local table = self.table
    local colStates = self.colStates
    local state = colStates[col]
    if not isActive(state) then
        if isEliminated(state) then return true end
        return isFixedTo(state, val)
    end

    if table.invertedHashList[2 * col]:empty() and table.invertedHashList[2 * col + 1]:empty() and
        table.invertedHashListSizeTwo[2 * col]:empty() and table.invertedHashListSizeTwo[2 * col + 1]:empty() then
        colStates[col] = fixed(val)
        table.colDeleted[col] = true
        return true
    end

    local fixingQueue = self.fixingQueue
    local incidentCliques = self.incidentCliques
    H.vecClear(fixingQueue)
    H.vecPush(fixingQueue, newCliqueVar(col, val))
    local nextFixing = 0

    local function collectIncidentCliques(v)
        H.vecClear(incidentCliques)
        table.invertedHashList[v:index()]:for_each(function(cliqueId) H.vecPush(incidentCliques, cliqueId) end)
        table.invertedHashListSizeTwo[v:index()]:for_each(function(cliqueId) H.vecPush(incidentCliques, cliqueId) end)
    end

    while nextFixing ~= fixingQueue.n do
        local v = fixingQueue[nextFixing]
        nextFixing = nextFixing + 1
        local vstate = colStates[v.col]
        if not (isEliminated(vstate) or isFixedTo(vstate, v.val)) then
            if isFixed(vstate) then return false end
            colStates[v.col] = fixed(v.val)
            table.colDeleted[v.col] = true
            if not (v.val == val and v.col == col) then H.vecPush(impliedFixings, v) end

            -- Fix all other literals in incident cliques to be inactive
            collectIncidentCliques(v)
            for k = 0, incidentCliques.n - 1 do
                local cliqueId = incidentCliques[k]
                if table.cliques[cliqueId].start ~= -1 then
                    for i = table.cliques[cliqueId].start, cliqueEnd(table.cliques[cliqueId]) - 1 do
                        local v2 = table.cliqueentries[i]
                        if v.col ~= v2.col then
                            local otherState = colStates[v2.col]
                            if isFixedTo(otherState, v2.val) then return false end
                            if isActive(otherState) then H.vecPush(fixingQueue, newCliqueVar(v2.col, 1 - v2.val)) end
                        end
                    end
                    table:removeClique(cliqueId)
                end
            end

            -- Remove complement-literal from cliques
            collectIncidentCliques(v:complement())
            table.invertedHashList[v:complement():index()]:clear()
            table.invertedHashListSizeTwo[v:complement():index()]:clear()
            for k = 0, incidentCliques.n - 1 do
                local cliqueId = incidentCliques[k]
                local clique = table.cliques[cliqueId]
                if clique.start ~= -1 then
                    local equality = clique.equality
                    local origin = clique.origin
                    clique.numZeroFixed = clique.numZeroFixed + 1
                    local actualSize = cliqueEnd(clique) - clique.start
                    local activeSize = clique:numActive()
                    if activeSize <= 1 then
                        if equality then
                            if activeSize == 0 then return false end
                            for i = clique.start, cliqueEnd(clique) - 1 do
                                if not table.colDeleted[table.cliqueentries[i].col] then
                                    H.vecPush(fixingQueue, table.cliqueentries[i])
                                    break
                                end
                            end
                        end
                        table:removeClique(cliqueId)
                    elseif not table.inPresolveProbing then
                        self:checkCompactClique(cliqueId, 10, activeSize, actualSize, equality, origin)
                    end
                end
            end
        end
    end
    return true
end

function HPresolveCliqueTable:eliminateCol(col)
    local table = self.table
    local colStates = self.colStates
    if isEliminated(colStates[col]) then return end
    colStates[col] = ColState.kEliminated
    if table.colDeleted[col] then return end
    table.colDeleted[col] = true

    local incidentCliques = self.incidentCliques
    H.vecClear(incidentCliques)
    local function push(cliqueId) H.vecPush(incidentCliques, cliqueId) end
    table.invertedHashList[2 * col]:for_each(push)
    table.invertedHashList[2 * col]:clear()
    table.invertedHashListSizeTwo[2 * col]:for_each(push)
    table.invertedHashListSizeTwo[2 * col]:clear()
    table.invertedHashList[2 * col + 1]:for_each(push)
    table.invertedHashList[2 * col + 1]:clear()
    table.invertedHashListSizeTwo[2 * col + 1]:for_each(push)
    table.invertedHashListSizeTwo[2 * col + 1]:clear()

    H.HPresolveSort(incidentCliques, 0, incidentCliques.n, function(a, b) return a < b end)

    for k = 0, incidentCliques.n - 1 do
        local cliqueId = incidentCliques[k]
        local clique = table.cliques[cliqueId]
        if clique.start ~= -1 then
            clique.numZeroFixed = clique.numZeroFixed + 1
            clique.origin = -1
            clique.equality = false
            local actualSize = cliqueEnd(clique) - clique.start
            local activeSize = clique:numActive()
            if activeSize <= 1 then
                table:removeClique(cliqueId, false)
            elseif not table.inPresolveProbing then
                self:checkCompactClique(cliqueId, 10, activeSize, actualSize, false, -1)
            end
        end
    end
end

-- bool substituteCol(HighsInt substCol, CliqueVar replacement, std::vector<CliqueVar>& impliedFixings)
function HPresolveCliqueTable:substituteCol(substCol, replacement, impliedFixings)
    local table = self.table
    local colStates = self.colStates
    if substCol == replacement.col then
        -- Substituting itself is either redundant or infeasible
        return replacement.val == 1
    end
    if not isActive(colStates[substCol]) then
        -- Don't do anything if col to be substituted is already handled
        return true
    end
    if isEliminated(colStates[replacement.col]) then
        -- Eliminate substituted column if replacement is eliminated
        self:eliminateCol(substCol)
        return true
    end
    if isFixed(colStates[replacement.col]) then
        -- If replacement is fixed then bypass direct substitutions via fixings
        local fixVal = isFixedTo(colStates[replacement.col], replacement.val)
        H.vecPush(impliedFixings, newCliqueVar(substCol, fixVal and 1 or 0))
        if not self:fixCol(substCol, fixVal, impliedFixings) then return false end
        return true
    end
    -- struct Overlap: { cliqueId = , substPos = , replacePos = }
    local overlaps = H.vec()
    local function collectOverlaps(v)
        table.invertedHashList[v:index()]:for_each(function(cliqueId, substPos)
            local replacePos = table.invertedHashList[replacement:index()]:find(cliqueId)
            if replacePos == nil then
                replacePos = table.invertedHashList[replacement:complement():index()]:find(cliqueId)
            end
            if replacePos ~= nil then
                H.vecPush(overlaps, { cliqueId = cliqueId, substPos = substPos, replacePos = replacePos.value_ })
            end
        end)
        table.invertedHashListSizeTwo[v:index()]:for_each(function(cliqueId)
            local substPos = table.cliques[cliqueId].start
            local replacePos = substPos + 1
            local entry = table.cliqueentries[replacePos]
            if entry.col == v.col and entry.val == v.val then substPos, replacePos = replacePos, substPos end
            if table.cliqueentries[replacePos].col == replacement.col then
                H.vecPush(overlaps, { cliqueId = cliqueId, substPos = substPos, replacePos = replacePos })
            end
        end)
    end
    collectOverlaps(newCliqueVar(substCol, 0))
    collectOverlaps(newCliqueVar(substCol, 1))
    H.HPresolveSort(overlaps, 0, overlaps.n, function(a, b) return a.cliqueId < b.cliqueId end)

    local potentialFixings = H.vec()
    local shortenedClique = self.shortenedClique

    for k = 0, overlaps.n - 1 do
        local overlap = overlaps[k]
        local cliqueId = overlap.cliqueId
        if table.cliques[cliqueId].start ~= -1 then
            local substPos = overlap.substPos
            local replacePos = overlap.replacePos
            table.cliques[cliqueId].origin = -1
            local equality = table.cliques[cliqueId].equality

            local substVar
            if table.cliqueentries[substPos].val ~= 0 then
                substVar = replacement
            else
                substVar = replacement:complement()
            end
            local replacementVar = table.cliqueentries[replacePos]

            -- If both replacement and its complement will exist in new clique
            -- then clique is automatically fulfilled. Set all other literals to 0
            if substVar.val ~= replacementVar.val then
                for i = table.cliques[cliqueId].start, cliqueEnd(table.cliques[cliqueId]) - 1 do
                    if i ~= substPos and i ~= replacePos and not table.colDeleted[table.cliqueentries[i].col] then
                        H.vecPush(potentialFixings, table.cliqueentries[i]:complement())
                    end
                end
                table:removeClique(cliqueId, false)
            else
                -- If replacement will exist twice in new clique then the literal
                -- has to take value 0
                H.vecPush(potentialFixings, substVar:complement())
                H.vecClear(shortenedClique)
                for i = table.cliques[cliqueId].start, cliqueEnd(table.cliques[cliqueId]) - 1 do
                    if i ~= substPos and i ~= replacePos and not table.colDeleted[table.cliqueentries[i].col] then
                        H.vecPush(shortenedClique, table.cliqueentries[i])
                    end
                end
                table:removeClique(cliqueId, false)

                if shortenedClique.n >= 2 then
                    table:doAddClique(shortenedClique, shortenedClique.n, equality, -1)
                elseif equality then
                    if shortenedClique.n == 0 then return false end
                    H.vecPush(potentialFixings, shortenedClique[0])
                end
            end
        end
    end

    -- Now substitute all entries
    table:replaceLiteral(newCliqueVar(substCol, 1), replacement)
    table:replaceLiteral(newCliqueVar(substCol, 0), replacement:complement())
    colStates[substCol] = ColState.kEliminated
    table.colDeleted[substCol] = true

    for k = 0, potentialFixings.n - 1 do
        local v = potentialFixings[k]
        local state = colStates[v.col]
        if not (isEliminated(state) or isFixedTo(state, v.val)) then
            if isFixed(state) then return false end
            H.vecPush(impliedFixings, v)
            if not self:fixCol(v.col, v.val, impliedFixings) then return false end
        end
    end

    return true
end
