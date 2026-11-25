-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HighsSymmetry.cpp and HighsSymmetry.h, HiGHS 1.16.0. MIT licence.
--
-- Facilities for symmetry detection (Leona Gottwald): the graph of a model,
-- partition refinement and the search tree for its automorphisms
-- (HighsSymmetryDetection), the symmetries found (HighsSymmetries), full
-- orbitopes (HighsOrbitopeMatrix) and orbital fixing (StabilizerOrbits).
--
-- Conventions of this file:
--   - A u64 hash value is two numbers, hi and lo (see util/HighsHash.lua). The
--     values of vertexHash (HighsHashTable<HighsInt, u64>) are tables
--     { hi = , lo = }.
--   - std::pair<HighsInt, HighsUInt> in Gedge is { first = , second = };
--     std::tuple<HighsInt, HighsInt, HighsUInt>, the key of the graph tables,
--     is { [1] = , [2] = , [3] = }, hashed as three 32-bit words.
--   - A pointer into an array (HighsInt* distinguishCands, the columns of an
--     orbitope matrix, a permutation inside a vector of permutations) is the
--     array and an offset.
--   - pdqsort is HiGHS's own (sortRange calls H.pdqsort): where the order of
--     the C++ is not total, elements that compare equal end in HiGHS's order.
--   - HighsSymmetryDetection:run(symmetries, timer, timeLimit): the timer is
--     not passed in the port (PORTING.md); run(symmetries, timeLimit) and
--     run(symmetries) are accepted, and a timer that is passed is read.
--     checkInterrupt() of the task executor is H.tick(): a cancelled run
--     stops the search as the time limit does.
--   - HighsOrbitopeMatrix: orbitope(i, j) is operator()(i, j) (__call).
--   - HighsSymmetries:mergeOrbits and :getOrbit take the arrays as optional
--     trailing arguments, as the two overloads of each do.
--   - computeStabilizerOrbits returns the StabilizerOrbits table (a
--     std::shared_ptr<const StabilizerOrbits> in C++).
local H = LibILP.highs

local vec, vecNew, vecPush, vecPop, vecClear, vecResize, vecAssign, vecCopy =
    H.vec, H.vecNew, H.vecPush, H.vecPop, H.vecClear, H.vecResize, H.vecAssign, H.vecCopy
local HighsHashTable = H.HighsHashTable
local HighsHashHelpers = H.HighsHashHelpers
local pair_hash = HighsHashHelpers.pair_hash
local sparse_combine = HighsHashHelpers.sparse_combine
local hash_words = HighsHashHelpers.hash_words
-- (the port's yield point in updateCellMembership: the hashes updated since
-- the last one, counted over calls)
local yieldWork = 0
local u64add = H.u64.add
local u64lt = H.u64.lt
local u64sub, u64shl = H.u64.sub, H.u64.shl
local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsBoundType = H.HighsBoundType or { kLower = 0, kUpper = 1 }

local math_floor, math_min = math.floor, math.min
local band = bit.band
local setmetatable = setmetatable

local TWO32 = 4294967296

-- HighsHashHelpers::sparse_combine(hash, index, value) in two parts, for the
-- loops that combine many values with the same index (cell): the factor
-- modexp_M61(c[index & 63] & M61(), (index >> 6) + 1) depends on the index
-- alone, so it is computed once per index (combinePower) and each value is
-- then combined with it (combineWithPower). The steps are those of
-- sparse_combine in util/HighsHash.lua, in the same order, on exact integers.
local TWO29 = 536870912
local M61_HI, M61_LO = 0x1fffffff, 0xffffffff
local hash_c_hi, hash_c_lo = HighsHashHelpers.c_hi, HighsHashHelpers.c_lo
local modexp_M61, multiply_modM61 = HighsHashHelpers.modexp_M61, HighsHashHelpers.multiply_modM61

local function combinePower(index)
    local i = index % 64
    return modexp_M61(hash_c_hi[i] % TWO29, hash_c_lo[i], math.floor(index / 64) + 1)
end

-- the hash (hhi, hlo) combined with the value (0, value_lo) and the factor (thi, tlo)
local function combineWithPower(hhi, hlo, thi, tlo, value_lo)
    -- value = ((value << 1) & M61()) | 1;
    local vhi, vlo = u64shl(0, value_lo, 1)
    vhi = vhi % TWO29
    vlo = vlo + 1 -- the low bit is zero after the shift
    thi, tlo = multiply_modM61(vhi, vlo, thi, tlo)
    -- hash += ...; hash = (hash >> 61) + (hash & M61()); if (hash >= M61()) hash -= M61();
    hhi, hlo = u64add(hhi, hlo, thi, tlo)
    hhi, hlo = u64add(0, math.floor(hhi / TWO29), hhi % TWO29, hlo)
    if not u64lt(hhi, hlo, M61_HI, M61_LO) then hhi, hlo = u64sub(hhi, hlo, M61_HI, M61_LO) end
    return hhi, hlo
end

--------------------------------------------------------------------------
-- helpers for the algorithms of <algorithm> on ranges of a vector
--------------------------------------------------------------------------

-- pdqsort(v.begin() + first, v.begin() + last, less): HiGHS's own (H.pdqsort);
-- pdqsort(v.begin() + first, v.begin() + last) on integers is
-- sortRange(v, first, last) (std::less: the branchless partition, as in C++)
local function sortRange(v, first, last, less) H.pdqsort(v, first, last, less) end

-- std::partition(v.begin() + first, v.begin() + last, pred) as libstdc++
-- does it for bidirectional iterators; returns the position of the first
-- element of the second group
local function partitionRange(v, first, last, pred)
    local tested = 0 -- (for the port's yield point: pred may be costly)
    while true do
        while true do
            if first == last then return first end
            tested = tested + 1
            if tested % 64 == 0 then H.tick() end -- (the port's yield point)
            if pred(v[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then return first end
            tested = tested + 1
            if tested % 64 == 0 then H.tick() end -- (the port's yield point)
            if not pred(v[last]) then
                last = last - 1
            else
                break
            end
        end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

-- std::push_heap / std::pop_heap with std::greater<HighsInt> (a min-heap),
-- the steps of libstdc++
local function pushHeapHole(h, holeIndex, topIndex, value)
    local parent = math_floor((holeIndex - 1) / 2)
    while holeIndex > topIndex and h[parent] > value do
        h[holeIndex] = h[parent]
        holeIndex = parent
        parent = math_floor((holeIndex - 1) / 2)
    end
    h[holeIndex] = value
end

local function pushHeap(h) pushHeapHole(h, h.n - 1, 0, h[h.n - 1]) end

-- moves the smallest element to the back, leaves h.n unchanged
local function popHeap(h)
    local len = h.n
    if len > 1 then
        local value = h[len - 1]
        h[len - 1] = h[0]
        local n = len - 1
        local holeIndex = 0
        local secondChild = 0
        while secondChild < math_floor((n - 1) / 2) do
            secondChild = 2 * (secondChild + 1)
            if h[secondChild] > h[secondChild - 1] then secondChild = secondChild - 1 end
            h[holeIndex] = h[secondChild]
            holeIndex = secondChild
        end
        if n % 2 == 0 and secondChild == math_floor((n - 2) / 2) then
            secondChild = 2 * (secondChild + 1)
            h[holeIndex] = h[secondChild - 1]
            holeIndex = secondChild - 1
        end
        pushHeapHole(h, holeIndex, 0, value)
    end
end

-- std::binary_search on a sorted vector
local function binarySearch(v, x)
    local lo, hi = 0, v.n
    while lo < hi do
        local mid = math_floor((lo + hi) / 2)
        if v[mid] < x then
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo < v.n and not (x < v[lo])
end

-- HighsHashTable<std::tuple<HighsInt, HighsInt, HighsUInt>>
local tupleWords = {}
local function tupleHash(key)
    tupleWords[0] = key[1] % TWO32
    tupleWords[1] = key[2] % TWO32
    tupleWords[2] = key[3] % TWO32
    return hash_words(tupleWords, 3)
end
local function tupleEqual(a, b) return a[1] == b[1] and a[2] == b[2] and a[3] == b[3] end
local tupleFunctions = { hash = tupleHash, equal = tupleEqual }
local function newTupleTable() return HighsHashTable.new(nil, tupleFunctions) end

-- HighsHashTable<HighsInt, u64>: values are { hi = , lo = }
local vertexHashFunctions = { default = function() return { hi = 0, lo = 0 } end }

-- what other agents' classes provide, read at call time
local function reasonUnspecified()
    local HighsDomain = H.HighsDomain
    if not HighsDomain or not HighsDomain.Reason or not HighsDomain.Reason.unspecified then
        H.notPorted("HighsDomain::Reason::unspecified")
    end
    return HighsDomain.Reason.unspecified()
end

local function newCliqueVar(col, val)
    local HighsCliqueTable = H.HighsCliqueTable
    if not HighsCliqueTable or not HighsCliqueTable.CliqueVar or not HighsCliqueTable.CliqueVar.new then
        H.notPorted("HighsCliqueTable::CliqueVar")
    end
    return HighsCliqueTable.CliqueVar.new(col, val)
end

local function newDisjointSets()
    local HighsDisjointSets = H.HighsDisjointSets
    if not HighsDisjointSets or not HighsDisjointSets.new then H.notPorted("HighsDisjointSets") end
    return HighsDisjointSets.new()
end

--------------------------------------------------------------------------
-- class HighsMatrixColoring: responsible for assigning distinct colors for
-- each distinct double value
--------------------------------------------------------------------------
local HighsMatrixColoring = {}
HighsMatrixColoring.__index = HighsMatrixColoring
H.HighsMatrixColoring = HighsMatrixColoring

-- std::map<double, u32> colorMap is a sorted array of keys and one of values
-- initialize with exact 0.0 and 1.0, to not have differing results due tiny
-- numerical differences on those values
function HighsMatrixColoring.new(tolerance)
    return setmetatable({
        colorKeys = vec(-kHighsInf, 0.0, 1.0, kHighsInf),
        colorValues = vec(3, 1, 2, 4),
        tolerance = tolerance,
    }, HighsMatrixColoring)
end

function HighsMatrixColoring:color(value)
    local keys, values = self.colorKeys, self.colorValues
    -- iterator points to smallest element in map which fulfills key >= value -
    -- tolerance
    local x = value - self.tolerance
    local lo, hi = 0, keys.n
    while lo < hi do
        local mid = math_floor((lo + hi) / 2)
        if keys[mid] < x then
            lo = mid + 1
        else
            hi = mid
        end
    end
    local it = lo
    -- check if there is no such element, or if this element has a key value +
    -- tolerance in which case we create a new color and store it with the key
    -- value
    if it == keys.n or keys[it] > value + self.tolerance then
        local newColor = keys.n + 1
        for k = keys.n, it + 1, -1 do
            keys[k] = keys[k - 1]
            values[k] = values[k - 1]
        end
        keys[it] = value
        values[it] = newColor
        keys.n = keys.n + 1
        values.n = values.n + 1
    end
    return values[it]
end

--------------------------------------------------------------------------
-- struct StabilizerOrbitWorkspace
--------------------------------------------------------------------------
local StabilizerOrbitWorkspace = {}
StabilizerOrbitWorkspace.__index = StabilizerOrbitWorkspace
H.StabilizerOrbitWorkspace = StabilizerOrbitWorkspace

function StabilizerOrbitWorkspace.new()
    return setmetatable({ orbitPartition = vec(), orbitSize = vec(), linkCompressionStack = vec() },
        StabilizerOrbitWorkspace)
end

--------------------------------------------------------------------------
-- struct StabilizerOrbits
--------------------------------------------------------------------------
local StabilizerOrbits = {}
StabilizerOrbits.__index = StabilizerOrbits
H.StabilizerOrbits = StabilizerOrbits

function StabilizerOrbits.new()
    return setmetatable({ orbitCols = vec(), orbitStarts = vec(), stabilizedCols = vec(), symmetries = nil },
        StabilizerOrbits)
end

--------------------------------------------------------------------------
-- struct HighsOrbitopeMatrix
--------------------------------------------------------------------------
local HighsOrbitopeMatrix = {}
H.HighsOrbitopeMatrix = HighsOrbitopeMatrix

-- enum Type
HighsOrbitopeMatrix.Type = { kFull = 0, kPacking = 1 }
HighsOrbitopeMatrix.kFull = 0
HighsOrbitopeMatrix.kPacking = 1
-- enum RowPackingStatus : int8_t
local kRowUndetermined, kRowNotPacking, kRowPacking, kRowPackingNegated = -1, 0, 1, 2
HighsOrbitopeMatrix.RowPackingStatus = {
    kRowUndetermined = kRowUndetermined,
    kRowNotPacking = kRowNotPacking,
    kRowPacking = kRowPacking,
    kRowPackingNegated = kRowPackingNegated,
}
HighsOrbitopeMatrix.kRowUndetermined = kRowUndetermined
HighsOrbitopeMatrix.kRowNotPacking = kRowNotPacking
HighsOrbitopeMatrix.kRowPacking = kRowPacking
HighsOrbitopeMatrix.kRowPackingNegated = kRowPackingNegated

local orbitopeMeta = {
    __index = HighsOrbitopeMatrix,
    -- HighsInt& operator()(HighsInt i, HighsInt j) { return entry(i, j); }
    __call = function(self, i, j) return self.matrix[i + j * self.numRows] end,
}
HighsOrbitopeMatrix.meta = orbitopeMeta

function HighsOrbitopeMatrix.new()
    return setmetatable({
        rowLength = 0,
        numRows = 0,
        numSetPackingRows = 0,
        columnToRow = HighsHashTable.new(),
        rowIsSetPacking = vec(),
        matrix = vec(),
    }, orbitopeMeta)
end

function HighsOrbitopeMatrix:entry(i, j) return self.matrix[i + j * self.numRows] end

--------------------------------------------------------------------------
-- struct HighsSymmetries
--------------------------------------------------------------------------
local HighsSymmetries = {}
HighsSymmetries.__index = HighsSymmetries
H.HighsSymmetries = HighsSymmetries

function HighsSymmetries.new()
    return setmetatable({
        permutationColumns = vec(),
        permutations = vec(),
        orbitPartition = vec(),
        orbitSize = vec(),
        columnPosition = vec(),
        linkCompressionStack = vec(),
        orbitopes = vec(),
        columnToOrbitope = HighsHashTable.new(),
        numPerms = 0,
        numGenerators = 0,
    }, HighsSymmetries)
end

--------------------------------------------------------------------------
-- class HighsSymmetryDetection
--------------------------------------------------------------------------
local HighsSymmetryDetection = {}
HighsSymmetryDetection.__index = HighsSymmetryDetection
H.HighsSymmetryDetection = HighsSymmetryDetection

-- struct Node: node in the search tree for finding automorphisms
local function newNode() return { stackStart = 0, certificateEnd = 0, targetCell = 0, lastDistiguished = 0 } end
HighsSymmetryDetection.Node = { new = newNode }

function HighsSymmetryDetection.new()
    return setmetatable({
        model = nil,
        -- compressed graph storage
        Gstart = vec(),
        Gend = vec(),
        Gedge = vec(),

        edgeBuffer = vec(),

        currentPartition = vec(),
        currentPartitionLinks = vec(),
        vertexToCell = vec(),
        vertexPosition = vec(),
        vertexGroundSet = vec(),
        orbitPartition = vec(),
        orbitSize = vec(),

        cellCreationStack = vec(),
        cellInRefinementQueue = vec(),
        refinementQueue = vec(),
        -- std::vector<HighsInt*>: positions in currentPartition
        distinguishCands = vec(),
        automorphisms = vec(),

        linkCompressionStack = vec(),

        currNodeCertificate = vec(),
        firstLeaveCertificate = vec(),
        bestLeaveCertificate = vec(),
        firstLeavePartition = vec(),
        bestLeavePartition = vec(),

        vertexHash = HighsHashTable.new(nil, vertexHashFunctions),
        firstLeaveGraph = newTupleTable(),
        bestLeaveGraph = newTupleTable(),

        firstLeavePrefixLen = 0,
        bestLeavePrefixLen = 0,
        firstPathDepth = 0,
        bestPathDepth = 0,

        numAutomorphisms = 0,
        numCol = 0,
        numRow = 0,
        numVertices = 0,
        numActiveCols = 0,

        nodeStack = vec(),
    }, HighsSymmetryDetection)
end

function HighsSymmetryDetection:cellSize(cell) return self.currentPartitionLinks[cell] - cell end

function HighsSymmetryDetection:removeFixPoints()
    local Gstart, Gend, Gedge = self.Gstart, self.Gend, self.Gedge
    local vertexToCell = self.vertexToCell
    local currentPartitionLinks = self.currentPartitionLinks
    local numVertices = self.numVertices
    local function edgeToNonUnitCell(edge)
        local cell = vertexToCell[edge.first]
        return currentPartitionLinks[cell] - cell > 1
    end
    vecResize(Gend, numVertices)
    for i = 0, numVertices - 1 do
        Gend[i] = partitionRange(Gedge, Gstart[i], Gstart[i + 1], edgeToNonUnitCell)
    end

    local unitCellIndex = numVertices
    -- currentPartition.erase(std::remove_if(...), end)
    local currentPartition = self.currentPartition
    local out = 0
    for k = 0, currentPartition.n - 1 do
        local vertex = currentPartition[k]
        local cell = vertexToCell[vertex]
        if currentPartitionLinks[cell] - cell == 1 then
            unitCellIndex = unitCellIndex - 1
            vertexToCell[vertex] = unitCellIndex
        else
            currentPartition[out] = vertex
            out = out + 1
        end
    end
    vecResize(currentPartition, out)

    for i = 0, numVertices - 1 do
        if Gend[i] ~= Gstart[i + 1] then
            for j = Gend[i], Gstart[i + 1] - 1 do Gedge[j].first = vertexToCell[Gedge[j].first] end
        end
    end

    if currentPartition.n < numVertices then
        numVertices = currentPartition.n
        self.numVertices = numVertices
        if numVertices == 0 then
            self.numActiveCols = 0
            return
        end
        vecResize(currentPartitionLinks, numVertices)
        vecAssign(self.cellInRefinementQueue, numVertices, false)
        vecClear(self.refinementQueue)
        local cellStart = 0
        local cellNumber = 0
        for i = 0, numVertices - 1 do
            local vertex = currentPartition[i]
            -- if the cell number is different to the current cell number this is the
            -- start of a new cell
            if cellNumber ~= vertexToCell[vertex] then
                -- remember the number of this cell to identify its end
                cellNumber = vertexToCell[vertex]
                -- set the link of the cell start to point to its end
                currentPartitionLinks[cellStart] = i
                -- remember start of this cell
                cellStart = i
            end

            -- correct the vertexToCell array to store the start index of the
            -- cell, not its number
            self:updateCellMembership(i, cellStart, false)
        end

        -- set the column partition link of the last started cell to point past the
        -- end
        currentPartitionLinks[cellStart] = numVertices

        -- std::partition_point(..., [&](HighsInt v) { return v < numCol; })
        local numCol = self.numCol
        local lo, hi = 0, numVertices
        while lo < hi do
            local mid = math_floor((lo + hi) / 2)
            if currentPartition[mid] < numCol then
                lo = mid + 1
            else
                hi = mid
            end
        end
        self.numActiveCols = lo
    else
        self.numActiveCols = self.numCol
    end
end

function HighsSymmetries:clear()
    vecClear(self.permutationColumns)
    vecClear(self.permutations)
    vecClear(self.orbitPartition)
    vecClear(self.orbitSize)
    vecClear(self.columnPosition)
    vecClear(self.linkCompressionStack)
    self.columnToOrbitope:clear()
    vecClear(self.orbitopes)
    self.numPerms = 0
    self.numGenerators = 0
end

-- void mergeOrbits(HighsInt col1, HighsInt col2, orbitPartition, orbitSize, linkCompressionStack)
-- void mergeOrbits(HighsInt col1, HighsInt col2): with the members
function HighsSymmetries:mergeOrbits(v1, v2, orbitPartition, orbitSize, linkCompressionStack)
    if orbitPartition == nil then
        orbitPartition, orbitSize, linkCompressionStack = self.orbitPartition, self.orbitSize,
            self.linkCompressionStack
    end
    if v1 == v2 then return end

    local orbit1 = self:getOrbit(v1, orbitPartition, linkCompressionStack)
    local orbit2 = self:getOrbit(v2, orbitPartition, linkCompressionStack)

    if orbit1 == orbit2 then return end

    if orbitSize[orbit2] < orbitSize[orbit1] then
        orbitPartition[orbit2] = orbit1
        orbitSize[orbit1] = orbitSize[orbit1] + orbitSize[orbit2]
    else
        orbitPartition[orbit1] = orbit2
        orbitSize[orbit2] = orbitSize[orbit2] + orbitSize[orbit1]
    end
end

-- HighsInt getOrbit(HighsInt col, orbitPartition, linkCompressionStack)
-- HighsInt getOrbit(HighsInt col): with the members
function HighsSymmetries:getOrbit(col, orbitPartition, linkCompressionStack)
    if orbitPartition == nil then
        orbitPartition, linkCompressionStack = self.orbitPartition, self.linkCompressionStack
    end
    local i = self.columnPosition[col]
    if i == -1 then return -1 end

    local orbit = orbitPartition[i]
    if orbit ~= orbitPartition[orbit] then
        repeat
            vecPush(linkCompressionStack, i)
            i = orbit
            orbit = orbitPartition[orbit]
        until orbit == orbitPartition[orbit]

        repeat
            i = vecPop(linkCompressionStack)
            orbitPartition[i] = orbit
        until linkCompressionStack.n == 0
    end

    return orbit
end

function HighsSymmetries:propagateOrbitopes(domain)
    if self.columnToOrbitope:size() == 0 or domain:getBranchDepth() == 0 then return 0 end

    -- std::set<HighsInt> propagationOrbitopes: iterated in increasing order
    local inSet = {}
    local propagationOrbitopes = {}
    local domchgstack = domain:getDomainChangeStack()
    local branchingPositions = domain:getBranchingPositions()
    for k = 0, branchingPositions.n - 1 do
        local pos = branchingPositions[k]
        local orbitope = self.columnToOrbitope:find(domchgstack[pos].column)
        if orbitope and not inSet[orbitope.value_] then
            inSet[orbitope.value_] = true
            propagationOrbitopes[#propagationOrbitopes + 1] = orbitope.value_
        end
    end
    table.sort(propagationOrbitopes)

    local numFixed = 0
    for k = 1, #propagationOrbitopes do
        local i = propagationOrbitopes[k]
        numFixed = numFixed + self.orbitopes[i]:orbitalFixing(domain)
        if domain:infeasible() then break end
    end

    -- if (numFixed)
    --   printf("orbital fixing for full orbitope found %d fixings\n", numFixed);

    return numFixed
end

-- HighsInt getBranchingColumn(const std::vector<double>& colLower,
--                             const std::vector<double>& colUpper, HighsInt col) const
function HighsSymmetries:getBranchingColumn(colLower, colUpper, col)
    if self.columnToOrbitope:size() == 0 then return col end
    local orbitope = self.columnToOrbitope:find(col)
    if not orbitope or self.orbitopes[orbitope.value_].numSetPackingRows == 0 then return col end

    return self.orbitopes[orbitope.value_]:getBranchingColumn(colLower, colUpper, col)
end

function HighsSymmetries:computeStabilizerOrbits(localdom, workspace)
    local domchgStack = localdom:getDomainChangeStack()
    local branchingPos = localdom:getBranchingPositions()
    local permutationColumns = self.permutationColumns
    local columnPosition = self.columnPosition

    local stabilizerOrbits = StabilizerOrbits.new()
    local stabilizedCols = stabilizerOrbits.stabilizedCols
    for k = 0, branchingPos.n - 1 do
        local i = branchingPos[k]
        local col = domchgStack[i].column
        if columnPosition[col] ~= -1 then
            -- if we branch a variable upwards it is either binary and branched to one
            -- and needs to be stabilized or it is a general integer and needs to be
            -- stabilized regardless of branching direction.
            -- if we branch downwards we only need to stabilize on this
            -- branching column if it is a general integer
            if domchgStack[i].boundtype == HighsBoundType.kLower or not localdom:isGlobalBinary(col) then
                vecPush(stabilizedCols, columnPosition[col])
            end
        end
    end

    local permLength = permutationColumns.n
    local orbitPartition = workspace.orbitPartition
    vecResize(orbitPartition, permLength)
    for k = 0, permLength - 1 do orbitPartition[k] = k end
    vecAssign(workspace.orbitSize, permLength, 1)
    vecClear(workspace.linkCompressionStack)

    local permutations = self.permutations
    for i = 0, self.numPerms - 1 do
        local perm = i * permutationColumns.n

        local permRespectsBranchings = true
        for k = 0, stabilizedCols.n - 1 do
            local s = stabilizedCols[k]
            if permutationColumns[s] ~= permutations[perm + s] then
                permRespectsBranchings = false
                break
            end
        end

        if permRespectsBranchings then
            for j = 0, permLength - 1 do
                self:mergeOrbits(permutationColumns[j], permutations[perm + j], workspace.orbitPartition,
                    workspace.orbitSize, workspace.linkCompressionStack)
            end
        end
    end

    vecClear(stabilizedCols)

    local orbitCols = stabilizerOrbits.orbitCols
    for i = 0, permLength - 1 do
        if localdom:variableType(permutationColumns[i]) ~= HighsVarType.kContinuous then
            local orbit = self:getOrbit(permutationColumns[i], workspace.orbitPartition, workspace.linkCompressionStack)
            if workspace.orbitSize[orbit] == 1 then
                vecPush(stabilizedCols, permutationColumns[i])
            elseif localdom:isGlobalBinary(permutationColumns[i]) then
                vecPush(orbitCols, permutationColumns[i])
            end
        end
    end
    stabilizerOrbits.symmetries = self
    sortRange(stabilizedCols, 0, stabilizedCols.n)
    if orbitCols.n ~= 0 then
        local function orbitOf(col)
            return self:getOrbit(col, workspace.orbitPartition, workspace.linkCompressionStack)
        end
        sortRange(orbitCols, 0, orbitCols.n, function(col1, col2) return orbitOf(col1) < orbitOf(col2) end)
        local numOrbitCols = orbitCols.n
        local orbitStarts = stabilizerOrbits.orbitStarts
        vecPush(orbitStarts, 0)

        for i = 1, numOrbitCols - 1 do
            if orbitOf(orbitCols[i]) ~= orbitOf(orbitCols[i - 1]) then vecPush(orbitStarts, i) end
        end
        vecPush(orbitStarts, numOrbitCols)
    end

    return stabilizerOrbits
end

function StabilizerOrbits:orbitalFixing(domain)
    local numFixed = self.symmetries:propagateOrbitopes(domain)
    local orbitCols, orbitStarts = self.orbitCols, self.orbitStarts
    if domain:infeasible() or orbitCols.n == 0 then return numFixed end

    local numOrbits = orbitStarts.n - 1
    local i = 0
    while i < numOrbits do
        local fixcol = -1
        for j = orbitStarts[i], orbitStarts[i + 1] - 1 do
            if domain:isFixed(orbitCols[j]) then
                fixcol = orbitCols[j]
                break
            end
        end

        if fixcol ~= -1 then
            local oldNumFixed = numFixed
            local oldSize = domain:getDomainChangeStack().n
            if domain.col_lower_[fixcol] == 1.0 then
                for j = orbitStarts[i], orbitStarts[i + 1] - 1 do
                    if domain.col_lower_[orbitCols[j]] ~= 1.0 then
                        numFixed = numFixed + 1
                        domain:changeBound(HighsBoundType.kLower, orbitCols[j], 1.0, reasonUnspecified())
                        if domain:infeasible() then return numFixed end
                    end
                end
            else
                for j = orbitStarts[i], orbitStarts[i + 1] - 1 do
                    if domain.col_upper_[orbitCols[j]] ~= 0.0 then
                        numFixed = numFixed + 1
                        domain:changeBound(HighsBoundType.kUpper, orbitCols[j], 0.0, reasonUnspecified())
                        if domain:infeasible() then return numFixed end
                    end
                end
            end

            local newFixed = numFixed - oldNumFixed

            if newFixed ~= 0 then
                domain:propagate()
                if domain:infeasible() then return numFixed end
                if domain:getDomainChangeStack().n - oldSize > newFixed then i = -1 end
            end
        end
        i = i + 1
    end

    return numFixed
end

function StabilizerOrbits:isStabilized(col)
    return self.symmetries.columnPosition[col] == -1 or binarySearch(self.stabilizedCols, col)
end

function HighsOrbitopeMatrix:detectSetPackingRows(cliquetable, cliqueVal)
    local resultStatus = (cliqueVal == 1) and kRowPacking or kRowPackingNegated
    local matrix, numRows, rowLength = self.matrix, self.numRows, self.rowLength
    local rowIsSetPacking = self.rowIsSetPacking

    for j = 1, rowLength - 1 do
        local colj1 = j * numRows

        for j0 = 0, j - 1 do
            local colj0 = j0 * numRows

            for i = 0, numRows - 1 do
                if rowIsSetPacking[i] == kRowUndetermined then
                    local xj0 = matrix[colj0 + i]
                    local xj1 = matrix[colj1 + i]

                    -- commonClique.first is the vector of the clique's entries (nil for
                    -- nullptr), commonClique.second its length
                    local commonCliqueFirst, commonCliqueSecond =
                        cliquetable:findCommonClique(newCliqueVar(xj0, cliqueVal), newCliqueVar(xj1, cliqueVal))

                    if commonCliqueFirst == nil then
                        rowIsSetPacking[i] = kRowNotPacking
                    else
                        local overlap = 0

                        for k = 0, commonCliqueSecond - 1 do
                            local entry = commonCliqueFirst[k]
                            if entry.val ~= 1 - cliqueVal then
                                local cliqueColRow = self.columnToRow:find(entry.col)
                                if cliqueColRow and cliqueColRow.value_ == i then overlap = overlap + 1 end
                            end
                        end

                        if overlap == rowLength then
                            rowIsSetPacking[i] = resultStatus
                            self.numSetPackingRows = self.numSetPackingRows + 1
                            if self.numSetPackingRows == numRows then return end
                        end
                    end
                end
            end
        end
    end
end

function HighsOrbitopeMatrix:determineOrbitopeType(cliquetable)
    for j = 0, self.rowLength - 1 do
        for i = 0, self.numRows - 1 do self.columnToRow:insert(self:entry(i, j), i) end
    end

    vecAssign(self.rowIsSetPacking, self.numRows, kRowUndetermined)
    self.numSetPackingRows = 0

    self:detectSetPackingRows(cliquetable, 1)

    if self.numSetPackingRows == self.numRows then return end

    -- now for the rows that do not have a set packing structure check
    -- if we have such structure when all columns in the row are negated

    for i = 0, self.numRows - 1 do
        if self.rowIsSetPacking[i] == kRowNotPacking then self.rowIsSetPacking[i] = kRowUndetermined end
    end

    self:detectSetPackingRows(cliquetable, 0)
end

function HighsOrbitopeMatrix:getBranchingColumn(colLower, colUpper, col)
    local i = self.columnToRow:find(col)
    if i and self.rowIsSetPacking[i.value_] > kRowNotPacking then
        for j = 0, self.rowLength - 1 do
            local branchCol = self:entry(i.value_, j)
            if branchCol == col then break end
            if colLower[branchCol] ~= colUpper[branchCol] then return branchCol end
        end
    end

    return col
end

function HighsOrbitopeMatrix:orbitalFixingForPackingOrbitope(rows, domain)
    local numDynamicRows = rows.n
    local rowLength = self.rowLength
    local rowIsSetPacking = self.rowIsSetPacking

    -- printf("propagate packing orbitope\n");

    local firstOneInRow = vecNew(numDynamicRows, -1)

    for j = 0, rowLength - 1 do
        for i = 0, numDynamicRows - 1 do
            if firstOneInRow[i] == -1 then
                local r = rows[i]
                local colrj = self:entry(r, j)
                if rowIsSetPacking[r] == kRowPacking then
                    if domain.col_lower_[colrj] > 0.5 then firstOneInRow[i] = j end
                else
                    if domain.col_upper_[colrj] < 0.5 then firstOneInRow[i] = j end
                end
            end
        end
    end

    -- we start looping over the rows and keep the index j at the column that
    -- is the right most possible location for a 1 entry.
    -- For the first row this position is 0.

    local j = 0
    local numFixed = 0

    -- Fix row entries from 0 to kEnd - 1 at orbitope column to zero.
    -- Returns true if the domain becomes infeasible.
    local function fixColumnsToZero(kEnd, col_j)
        for k = 0, kEnd - 1 do
            local col_kj = self:entry(rows[k], col_j)
            local negate_k = rowIsSetPacking[rows[k]] == kRowPackingNegated
            local skip
            if negate_k then
                skip = domain.col_lower_[col_kj] > 0.5
                if not skip then domain:changeBound(HighsBoundType.kLower, col_kj, 1.0, reasonUnspecified()) end
            else
                skip = domain.col_upper_[col_kj] < 0.5
                if not skip then domain:changeBound(HighsBoundType.kUpper, col_kj, 0.0, reasonUnspecified()) end
            end
            if not skip then
                numFixed = numFixed + 1
                if domain:infeasible() then return true end
            end
        end
        return false
    end

    for i = 0, numDynamicRows - 1 do
        -- at this position we know that the last possible position
        -- of a 1-entry in this row is j. If we have a 1 behind j
        -- the face of the orbitope intersecting the set of initial fixings is empty
        if firstOneInRow[i] > j then
            domain:markInfeasible()
            return numFixed
        end
        local col_ij = self:entry(rows[i], j)

        local negate_i = rowIsSetPacking[rows[i]] == kRowPackingNegated

        local notZeroFixed
        if negate_i then
            notZeroFixed = domain.col_lower_[col_ij] < 0.5
        else
            notZeroFixed = domain.col_upper_[col_ij] > 0.5
        end

        -- as long as the entry is fixed to zero
        -- the frontier stays at the same column
        -- if we encounter an entry that is not fixed to zero
        -- we need to proceed with the next column and found a frontier step
        if notZeroFixed then
            -- found a frontier step. Now we first check for the current column
            -- if it can be fixed to 1.
            -- For this we check if we find an infeasibility in the case where this
            -- column was fixed to zero in which case the frontier would have stayed
            -- at j for the following rows.
            local j0 = j
            for k = i + 1, numDynamicRows - 1 do
                if firstOneInRow[k] > j0 then
                    if negate_i then
                        domain:changeBound(HighsBoundType.kUpper, col_ij, 0.0, reasonUnspecified())
                    else
                        domain:changeBound(HighsBoundType.kLower, col_ij, 1.0, reasonUnspecified())
                    end

                    numFixed = numFixed + 1
                    if domain:infeasible() then return numFixed end
                    break
                end

                local negate_k = rowIsSetPacking[rows[k]] == kRowPackingNegated
                local notZeroFixedK
                if negate_k then
                    notZeroFixedK = domain.col_lower_[self:entry(rows[k], j0)] < 0.5
                else
                    notZeroFixedK = domain.col_upper_[self:entry(rows[k], j0)] > 0.5
                end

                if notZeroFixedK then
                    j0 = j0 + 1
                    if j0 == rowLength then break end
                end
            end

            j = j + 1
            if j == rowLength then break end

            if fixColumnsToZero(i + 1, j) then return numFixed end
        end
    end

    -- check if there are more columns that can be completely fixed to zero
    while true do
        j = j + 1
        if not (j < rowLength) then break end
        if fixColumnsToZero(numDynamicRows, j) then return numFixed end
    end

    if not domain:infeasible() and numFixed ~= 0 then domain:propagate() end

    -- if (numFixed)
    --  printf("orbital fixing for packing case fixed %d columns\n", numFixed);

    return numFixed
end

function HighsOrbitopeMatrix:orbitalFixingForFullOrbitope(rows, domain)
    local numDynamicRows = rows.n
    local rowLength, numRows, matrix = self.rowLength, self.numRows, self.matrix
    -- std::vector<int8_t>
    local Mminimal = vecNew(numDynamicRows * rowLength, -1)

    for j = 0, rowLength - 1 do
        for i = 0, numDynamicRows - 1 do
            local r = rows[i]
            local colij = matrix[r + j * numRows]
            if domain.col_lower_[colij] == 1.0 then
                Mminimal[i + j * numDynamicRows] = 1
            elseif domain.col_upper_[colij] == 0.0 then
                Mminimal[i + j * numDynamicRows] = 0
            end
        end
    end

    local Mmaximal = vecCopy(Mminimal)

    local MminimaljLast = numDynamicRows * (rowLength - 1)
    local MmaximaljFirst = 0
    for k = 0, numDynamicRows - 1 do
        if Mminimal[MminimaljLast + k] == -1 then Mminimal[MminimaljLast + k] = 0 end
        if Mmaximal[MmaximaljFirst + k] == -1 then Mmaximal[MmaximaljFirst + k] = 1 end
    end

    -- the columns colj0 and colj1 are offsets into the array M
    local function i_fixed(M, colj0, colj1)
        for i = 0, numDynamicRows - 1 do
            if M[colj0 + i] ~= -1 and M[colj1 + i] ~= -1 and M[colj0 + i] ~= M[colj1 + i] then return i end
        end

        return numDynamicRows
    end

    local function i_discr(M, colj0, colj1, i_f)
        for i = i_f, 0, -1 do
            if M[colj0 + i] ~= 0 and M[colj1 + i] ~= 1 then return i end
        end

        return -1
    end

    -- Propagate lexicographic bounds column by column.
    -- direction = -1: compute minimal matrix (right to left)
    -- direction = +1: compute maximal matrix (left to right)
    local function propagateColumns(M, jStart, jEnd, direction, fixedVal, fillAbove)
        local j = jStart
        while j ~= jEnd do
            local colj0 = j * numDynamicRows
            local colj1 = colj0 - direction * numDynamicRows

            local first = (direction < 0) and colj0 or colj1
            local second = (direction < 0) and colj1 or colj0
            local i_f = i_fixed(M, first, second)

            if i_f == numDynamicRows then
                for k = 0, numDynamicRows - 1 do
                    local isFree = (M[colj0 + k] == -1) and 1 or 0
                    M[colj0 + k] = M[colj0 + k] + band(isFree, M[colj1 + k]) + isFree
                end
            else
                local i_d = i_discr(M, first, second, i_f)
                if i_d == -1 then
                    domain:markInfeasible()
                    return
                end
                for k = 0, i_d - 1 do
                    local isFree = (M[colj0 + k] == -1) and 1 or 0
                    M[colj0 + k] = M[colj0 + k] + band(isFree, M[colj1 + k]) + isFree
                end
                M[colj0 + i_d] = fixedVal
                for k = i_d + 1, numDynamicRows - 1 do
                    if M[colj0 + k] == -1 then M[colj0 + k] = M[colj0 + k] + fillAbove end
                end
            end
            j = j + direction
        end
    end

    propagateColumns(Mminimal, rowLength - 2, -1, -1, 1, 1)
    if domain:infeasible() then return 0 end

    propagateColumns(Mmaximal, 1, rowLength, 1, 0, 2)
    if domain:infeasible() then return 0 end

    local numFixed = 0

    for j = 0, rowLength - 1 do
        local colMaximal = j * numDynamicRows
        local colMinimal = j * numDynamicRows

        for i = 0, numDynamicRows - 1 do
            if Mminimal[colMinimal + i] ~= Mmaximal[colMaximal + i] then break end

            local r = rows[i]
            local colrj = matrix[r + j * numRows]
            if not domain:isFixed(colrj) then
                numFixed = numFixed + 1
                if Mminimal[colMinimal + i] == 1 then
                    domain:changeBound(HighsBoundType.kLower, colrj, 1.0, reasonUnspecified())
                else
                    domain:changeBound(HighsBoundType.kUpper, colrj, 0.0, reasonUnspecified())
                end
                if domain:infeasible() then break end
            end
        end
        if domain:infeasible() then break end
    end

    if not domain:infeasible() then domain:propagate() end

    return numFixed
end

function HighsOrbitopeMatrix:orbitalFixing(domain)
    local rows = vec()
    -- std::vector<HighsBool> rowUsed(numRows)
    local rowUsed = vecNew(self.numRows, false)

    local branchpos = domain:getBranchingPositions()
    local domchgstack = domain:getDomainChangeStack()

    local isPacking = true
    for k = 0, branchpos.n - 1 do
        local pos = branchpos[k]
        local i = self.columnToRow:find(domchgstack[pos].column)
        if i and not rowUsed[i.value_] then
            rowUsed[i.value_] = true
            isPacking = isPacking and self.rowIsSetPacking[i.value_] > kRowNotPacking
            vecPush(rows, i.value_)
        end
    end

    if rows.n == 0 then return 0 end

    if isPacking then return self:orbitalFixingForPackingOrbitope(rows, domain) end

    return self:orbitalFixingForFullOrbitope(rows, domain)
end

function HighsSymmetryDetection:initializeGroundSet()
    local numVertices = self.numVertices
    self.vertexGroundSet = vecCopy(self.currentPartition)
    local vertexGroundSet = self.vertexGroundSet
    sortRange(vertexGroundSet, 0, vertexGroundSet.n)
    vecResize(self.vertexPosition, self.vertexToCell.n, -1)
    for i = 0, numVertices - 1 do self.vertexPosition[vertexGroundSet[i]] = i end

    local orbitPartition = self.orbitPartition
    vecResize(orbitPartition, numVertices)
    for i = 0, numVertices - 1 do orbitPartition[i] = i end
    vecAssign(self.orbitSize, numVertices, 1)

    vecResize(self.automorphisms, numVertices * 64)
    self.numAutomorphisms = 0
end

function HighsSymmetryDetection:mergeOrbits(v1, v2)
    if v1 == v2 then return false end

    local orbit1 = self:getOrbit(v1)
    local orbit2 = self:getOrbit(v2)

    if orbit1 == orbit2 then return false end

    local orbitPartition, orbitSize = self.orbitPartition, self.orbitSize
    if orbit1 < orbit2 then
        orbitPartition[orbit2] = orbit1
        orbitSize[orbit1] = orbitSize[orbit1] + orbitSize[orbit2]
    else
        orbitPartition[orbit1] = orbit2
        orbitSize[orbit2] = orbitSize[orbit2] + orbitSize[orbit1]
    end

    return true
end

function HighsSymmetryDetection:getOrbit(vertex)
    local orbitPartition = self.orbitPartition
    local linkCompressionStack = self.linkCompressionStack
    local i = self.vertexPosition[vertex]
    local orbit = orbitPartition[i]
    if orbit ~= orbitPartition[orbit] then
        repeat
            vecPush(linkCompressionStack, i)
            i = orbit
            orbit = orbitPartition[orbit]
        until orbit == orbitPartition[orbit]

        repeat
            i = vecPop(linkCompressionStack)
            orbitPartition[i] = orbit
        until linkCompressionStack.n == 0
    end

    return orbit
end

function HighsSymmetryDetection:initializeHashValues()
    local Gstart, Gend, Gedge = self.Gstart, self.Gend, self.Gedge
    local vertexHash = self.vertexHash
    for i = 0, self.numVertices - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local cell = self.vertexToCell[i]
        local start, stop = Gstart[i], Gend[i]
        -- (sparse_combine(h, cell, value) with its factor for cell computed once)
        local thi, tlo
        if start < stop then thi, tlo = combinePower(cell) end
        for j = start, stop - 1 do
            if (j - start) % 32 == 31 then H.tick() end -- (the port's yield point: a long row)
            local edge = Gedge[j]
            local h = vertexHash:index(edge.first).value_
            h.hi, h.lo = combineWithPower(h.hi, h.lo, thi, tlo, edge.second)
        end
        self:markCellForRefinement(cell)
    end
end

function HighsSymmetryDetection:updateCellMembership(i, cell, markForRefinement)
    if markForRefinement == nil then markForRefinement = true end
    local vertex = self.currentPartition[i]
    local vertexToCell = self.vertexToCell
    if vertexToCell[vertex] ~= cell then
        -- set new cell id
        vertexToCell[vertex] = cell
        if i ~= cell then self.currentPartitionLinks[i] = cell end

        -- update hashes of affected rows
        if markForRefinement then
            local Gedge = self.Gedge
            local currentPartitionLinks = self.currentPartitionLinks
            local vertexHash = self.vertexHash
            -- (sparse_combine(h, cell, value) with its factor for cell computed at the first use)
            local thi, tlo
            for j = self.Gstart[vertex], self.Gend[vertex] - 1 do
                local edge = Gedge[j]
                local edgeDestinationCell = vertexToCell[edge.first]
                if currentPartitionLinks[edgeDestinationCell] - edgeDestinationCell ~= 1 then
                    yieldWork = yieldWork + 1
                    if yieldWork >= 32 then yieldWork = 0; H.tick() end -- (the port's yield point)
                    local h = vertexHash:index(edge.first).value_
                    if thi == nil then thi, tlo = combinePower(cell) end
                    h.hi, h.lo = combineWithPower(h.hi, h.lo, thi, tlo, edge.second)
                    self:markCellForRefinement(edgeDestinationCell)
                end
            end
        end

        return true
    end

    return false
end

function HighsSymmetryDetection:splitCell(cell, splitPoint)
    local currentPartition = self.currentPartition
    local currentPartitionLinks = self.currentPartitionLinks
    local currNodeCertificate = self.currNodeCertificate
    -- static_cast<u32>(getVertexHash(...)): the low word
    local _, hSplit = self:getVertexHash(currentPartition[splitPoint])
    local _, hCell = self:getVertexHash(currentPartition[cell])

    local ahi, alo = pair_hash(0, hSplit, hCell)
    local bhi, blo = pair_hash(1, cell, currentPartitionLinks[cell] - splitPoint)
    ahi, alo = u64add(ahi, alo, bhi, blo)
    bhi, blo = pair_hash(2, splitPoint, splitPoint - cell)
    ahi, alo = u64add(ahi, alo, bhi, blo)
    -- (...) >> 32
    local certificateVal = ahi

    -- employ prefix pruning scheme as in bliss
    local firstLeaveCertificate = self.firstLeaveCertificate
    if firstLeaveCertificate.n ~= 0 then
        local bestLeaveCertificate = self.bestLeaveCertificate
        local size = currNodeCertificate.n
        if self.firstLeavePrefixLen == size and certificateVal == firstLeaveCertificate[size] then
            self.firstLeavePrefixLen = self.firstLeavePrefixLen + 1
        end
        if self.bestLeavePrefixLen == size and certificateVal == bestLeaveCertificate[size] then
            self.bestLeavePrefixLen = self.bestLeavePrefixLen + 1
        end

        -- if the node certificate is not a prefix of the first leave's certificate
        -- and it comes lexicographically after the certificate value of the
        -- lexicographically smallest leave certificate we prune the node
        if self.firstLeavePrefixLen <= size and self.bestLeavePrefixLen <= size then
            local diffVal
            if self.bestLeavePrefixLen == size then
                diffVal = certificateVal
            else
                diffVal = currNodeCertificate[self.bestLeavePrefixLen]
            end
            if diffVal > bestLeaveCertificate[self.bestLeavePrefixLen] then return false end
        end
    end

    currentPartitionLinks[splitPoint] = currentPartitionLinks[cell]
    currentPartitionLinks[cell] = splitPoint
    vecPush(self.cellCreationStack, splitPoint)
    vecPush(currNodeCertificate, certificateVal)

    return true
end

function HighsSymmetryDetection:markCellForRefinement(cell)
    if self.currentPartitionLinks[cell] - cell == 1 or self.cellInRefinementQueue[cell] then return end

    self.cellInRefinementQueue[cell] = true
    vecPush(self.refinementQueue, cell)
    pushHeap(self.refinementQueue)
end

function HighsSymmetryDetection:clearRefinementState()
    local refinementQueue = self.refinementQueue
    for k = 0, refinementQueue.n - 1 do self.cellInRefinementQueue[refinementQueue[k]] = false end
    vecClear(refinementQueue)
    self.vertexHash:clear()
end

-- u64 getVertexHash(HighsInt vertex): returns hi, lo
function HighsSymmetryDetection:getVertexHash(v)
    local h = self.vertexHash:find(v)
    if h then return h.value_.hi, h.value_.lo end
    return 0, 0
end

function HighsSymmetryDetection:partitionRefinement()
    local refinementQueue = self.refinementQueue
    local currentPartition = self.currentPartition
    local currentPartitionLinks = self.currentPartitionLinks
    local cellInRefinementQueue = self.cellInRefinementQueue
    local vertexHash = self.vertexHash
    local function notHashed(v) return vertexHash:find(v) == nil end
    local function hashLess(v1, v2)
        local h1 = vertexHash:index(v1).value_
        local h2 = vertexHash:index(v2).value_
        return u64lt(h1.hi, h1.lo, h2.hi, h2.lo)
    end

    while refinementQueue.n ~= 0 do
        H.tick() -- (the port's yield point)
        popHeap(refinementQueue)

        local cellStart = refinementQueue[refinementQueue.n - 1]
        local firstCellStart = cellStart
        vecPop(refinementQueue)
        cellInRefinementQueue[cellStart] = false

        if currentPartitionLinks[cellStart] - cellStart ~= 1 then
            local cellEnd = currentPartitionLinks[cellStart]

            local startCreationStackSize = self.cellCreationStack.n
            local startCertificateSize = self.currNodeCertificate.n

            -- first check which vertices do have updated hash values and put them to
            -- the end of the partition
            local refineStart = partitionRange(currentPartition, cellStart, cellEnd, notHashed)

            -- if there are none there is nothing to refine
            if refineStart ~= cellEnd then
                -- sort the vertices that have updated hash values by their hash values
                sortRange(currentPartition, refineStart, cellEnd, hashLess)

                -- if not all vertices have updated hash values directly create the first
                -- new cell at the start of the range that we want to refine
                if refineStart ~= cellStart then
                    if not self:splitCell(cellStart, refineStart) then
                        -- node can be pruned, make sure hash values are cleared and queue is
                        -- empty
                        self:clearRefinementState()
                        return false
                    end
                    cellStart = refineStart
                    self:updateCellMembership(cellStart, cellStart)
                end

                -- now update the remaining vertices
                local prune = false
                -- store value of first hash
                local lastHash = vertexHash:index(currentPartition[cellStart]).value_
                local lastHi, lastLo = lastHash.hi, lastHash.lo
                local i = cellStart + 1
                while i < cellEnd do
                    if i % 32 == 31 then H.tick() end -- (the port's yield point)
                    local vertex = currentPartition[i]
                    -- get this vertex hash value
                    local hash = vertexHash:index(vertex).value_

                    if hash.hi ~= lastHi or hash.lo ~= lastLo then
                        -- hash values do not match -> start of new cell
                        if not self:splitCell(cellStart, i) then
                            -- refinement process yielded bad prefix of certificate
                            -- -> node can be pruned
                            prune = true
                            break
                        end
                        cellStart = i
                        -- remember hash value of this new cell under lastHash
                        lastHi, lastLo = hash.hi, hash.lo
                    end

                    -- update membership of vertex to new cell
                    self:updateCellMembership(i, cellStart)
                    i = i + 1
                end

                if prune then
                    -- node can be pruned, make sure hash values are cleared and queue is
                    -- empty
                    self:clearRefinementState()
                    currentPartitionLinks[firstCellStart] = cellEnd

                    -- undo possibly incomplete changes done to the cells
                    i = i - 1
                    while i >= refineStart do
                        self:updateCellMembership(i, firstCellStart, false)
                        i = i - 1
                    end

                    vecResize(self.cellCreationStack, startCreationStackSize)
                    vecResize(self.currNodeCertificate, startCertificateSize)
                    if self.firstLeaveCertificate.n ~= 0 then
                        self.firstLeavePrefixLen = math_min(self.firstLeavePrefixLen, startCertificateSize)
                        self.bestLeavePrefixLen = math_min(self.bestLeavePrefixLen, startCertificateSize)
                    end

                    return false
                end
            end
        end
    end

    vertexHash:clear()

    return true
end

function HighsSymmetryDetection:selectTargetCell()
    local i = 0
    local nodeStack = self.nodeStack
    if nodeStack.n > 1 then i = nodeStack[nodeStack.n - 2].targetCell end

    local currentPartitionLinks = self.currentPartitionLinks
    while i < self.numVertices do
        if currentPartitionLinks[i] - i > 1 then return i end

        i = i + 1
    end

    return -1
end

function HighsSymmetryDetection:checkStoredAutomorphism(vertex)
    local numCheck = math_min(self.numAutomorphisms, 64)
    local automorphisms = self.automorphisms
    local numVertices = self.numVertices
    local nodeStack = self.nodeStack
    local vertexPosition = self.vertexPosition
    local vertexGroundSet = self.vertexGroundSet

    for i = 0, numCheck - 1 do
        local automorphism = i * numVertices
        local automorphismUseful = true
        for j = nodeStack.n - 2, self.firstPathDepth, -1 do
            local fixPos = vertexPosition[nodeStack[j].lastDistiguished]

            if automorphisms[automorphism + fixPos] ~= vertexGroundSet[fixPos] then
                automorphismUseful = false
                break
            end
        end

        if automorphismUseful then
            if automorphisms[automorphism + vertexPosition[vertex]] < vertex then return false end
        end
    end

    return true
end

function HighsSymmetryDetection:determineNextToDistinguish()
    local nodeStack = self.nodeStack
    local currNode = nodeStack[nodeStack.n - 1]
    local distinguishCands = self.distinguishCands
    local currentPartition = self.currentPartition
    vecClear(distinguishCands)
    local cellStart = currNode.targetCell
    local cellEnd = self.currentPartitionLinks[currNode.targetCell]

    if currNode.lastDistiguished == -1 then
        -- std::min_element(cellStart, cellEnd)
        local nextDistinguishPos = cellStart
        for i = cellStart + 1, cellEnd - 1 do
            if currentPartition[i] < currentPartition[nextDistinguishPos] then nextDistinguishPos = i end
        end
        vecPush(distinguishCands, nextDistinguishPos)
    else
        if nodeStack.n > self.firstPathDepth then
            for i = cellStart, cellEnd - 1 do
                if currentPartition[i] > currNode.lastDistiguished and self:checkStoredAutomorphism(currentPartition[i]) then
                    vecPush(distinguishCands, i)
                end
            end
        else
            local vertexGroundSet = self.vertexGroundSet
            for i = cellStart, cellEnd - 1 do
                if currentPartition[i] > currNode.lastDistiguished and
                    vertexGroundSet[self:getOrbit(currentPartition[i])] == currentPartition[i] then
                    vecPush(distinguishCands, i)
                end
            end
        end
        if distinguishCands.n == 0 then return false end
        local nextDistinguishPos = 0
        for k = 1, distinguishCands.n - 1 do
            if currentPartition[distinguishCands[k]] < currentPartition[distinguishCands[nextDistinguishPos]] then
                nextDistinguishPos = k
            end
        end
        distinguishCands[0], distinguishCands[nextDistinguishPos] =
            distinguishCands[nextDistinguishPos], distinguishCands[0]
        vecResize(distinguishCands, 1)
    end

    return true
end

function HighsSymmetryDetection:distinguishVertex(targetCell)
    local currentPartition = self.currentPartition
    local targetCellEnd = self.currentPartitionLinks[targetCell]
    local newCell = targetCellEnd - 1
    local cand = self.distinguishCands[0]
    currentPartition[cand], currentPartition[newCell] = currentPartition[newCell], currentPartition[cand]
    self.nodeStack[self.nodeStack.n - 1].lastDistiguished = currentPartition[newCell]

    if not self:splitCell(targetCell, newCell) then return false end

    self:updateCellMembership(newCell, newCell)

    return true
end

function HighsSymmetryDetection:backtrack(backtrackStackNewEnd, backtrackStackEnd)
    -- we assume that we always backtrack from a leaf node, i.e. a discrete
    -- partition therefore we do not need to remember the values of the hash
    -- contributions as it is the indentity for each position and all new cells
    -- are on the cell creation stack.
    local cellCreationStack = self.cellCreationStack
    local currentPartitionLinks = self.currentPartitionLinks
    for stackPos = backtrackStackEnd - 1, backtrackStackNewEnd, -1 do
        local cell = cellCreationStack[stackPos]
        -- look up the cell start of the preceding cell with link compression
        local newStart = self:getCellStart(cell - 1)
        -- remember the current end
        local currEnd = currentPartitionLinks[cell]
        -- change the link to point to the start of the preceding cell
        currentPartitionLinks[cell] = newStart
        -- change the link of the start pointer of the preceding cell to point to
        -- the end of this cell
        currentPartitionLinks[newStart] = currEnd
    end
end

function HighsSymmetryDetection:cleanupBacktrack(cellCreationStackPos)
    -- the links have been updated. Even though they might still not be fully
    -- compressed the cell starts will all point to the correct cell end and the
    -- lookup with path compression will give the correct start
    local cellCreationStack = self.cellCreationStack
    local currentPartition = self.currentPartition
    local vertexToCell = self.vertexToCell
    for stackPos = cellCreationStack.n - 1, cellCreationStackPos, -1 do
        local cell = cellCreationStack[stackPos]

        local cellStart = self:getCellStart(cell)
        local cellEnd = self.currentPartitionLinks[cellStart]

        local v = cell
        while v < cellEnd and vertexToCell[currentPartition[v]] == cell do
            self:updateCellMembership(v, cellStart, false)
            v = v + 1
        end
    end

    vecResize(cellCreationStack, cellCreationStackPos)
end

function HighsSymmetryDetection:getCellStart(pos)
    local currentPartitionLinks = self.currentPartitionLinks
    local linkCompressionStack = self.linkCompressionStack
    local startPos = currentPartitionLinks[pos]
    if startPos > pos then return pos end
    if currentPartitionLinks[startPos] < startPos then
        repeat
            vecPush(linkCompressionStack, pos)
            pos = startPos
            startPos = currentPartitionLinks[startPos]
        until not (currentPartitionLinks[startPos] < startPos)

        repeat
            currentPartitionLinks[linkCompressionStack[linkCompressionStack.n - 1]] = startPos
            vecPop(linkCompressionStack)
        until linkCompressionStack.n == 0
    end

    return startPos
end

function HighsSymmetryDetection:createNode()
    local node = newNode()
    vecPush(self.nodeStack, node)
    node.stackStart = self.cellCreationStack.n
    node.certificateEnd = self.currNodeCertificate.n
    node.targetCell = -1
    node.lastDistiguished = -1
end

-- struct MatrixColumn { uint32_t cost, lb, ub, integral, len; } and
-- struct MatrixRow { uint32_t lb, ub, len; }: keys of hash tables, compared
-- by their bytes (memcmp) and hashed as their 32-bit words
local columnWords = {}
local matrixColumnFunctions = {
    hash = function(key)
        columnWords[0], columnWords[1], columnWords[2], columnWords[3], columnWords[4] =
            key.cost, key.lb, key.ub, key.integral, key.len
        return hash_words(columnWords, 5)
    end,
    equal = function(a, b)
        return a.cost == b.cost and a.lb == b.lb and a.ub == b.ub and a.integral == b.integral and a.len == b.len
    end,
    default = 0,
}
local rowWords = {}
local matrixRowFunctions = {
    hash = function(key)
        rowWords[0], rowWords[1], rowWords[2] = key.lb, key.ub, key.len
        return hash_words(rowWords, 3)
    end,
    equal = function(a, b) return a.lb == b.lb and a.ub == b.ub and a.len == b.len end,
    default = 0,
}

function HighsSymmetryDetection:loadModelAsGraph(model, epsilon)
    self.model = model
    local numCol = model.num_col_
    local numRow = model.num_row_
    local numVertices = numRow + numCol
    self.numCol = numCol
    self.numRow = numRow
    self.numVertices = numVertices

    vecResize(self.cellInRefinementQueue, numVertices, false)
    local vertexToCell = self.vertexToCell
    vecResize(vertexToCell, numVertices)

    local columnSet = HighsHashTable.new(nil, matrixColumnFunctions)
    local rowSet = HighsHashTable.new(nil, matrixRowFunctions)
    local coloring = HighsMatrixColoring.new(epsilon)
    vecResize(self.edgeBuffer, numVertices)
    -- set up row and column based incidence matrix
    local a_index, a_value, a_start = model.a_matrix_.index_, model.a_matrix_.value_, model.a_matrix_.start_
    local numNz = a_index.n
    local Gedge = self.Gedge
    for k = Gedge.n, 2 * numNz - 1 do
        if k % 1024 == 1023 then H.tick() end -- (the port's yield point)
        Gedge[k] = { first = 0, second = 0 }
    end
    Gedge.n = 2 * numNz
    for k = 0, numNz - 1 do
        if k % 2048 == 2047 then H.tick() end -- (the port's yield point)
        Gedge[k].first = a_index[k] + numCol
        Gedge[k].second = 0
    end

    local Gstart = self.Gstart
    vecResize(Gstart, numVertices + 1)
    for k = 0, a_start.n - 1 do
        if k % 2048 == 2047 then H.tick() end -- (the port's yield point)
        Gstart[k] = a_start[k]
    end

    -- set up the column colors and count row sizes
    local rowSizes = vecNew(numRow, 0)
    for i = 0, numCol - 1 do
        if i % 32 == 31 then H.tick() end -- (the port's yield point)
        for j = Gstart[i], Gstart[i + 1] - 1 do
            Gedge[j].second = coloring:color(a_value[j])
            rowSizes[a_index[j]] = rowSizes[a_index[j]] + 1
        end
    end

    -- next set up the row starts using the computed row sizes
    local offset = numNz
    for i = 0, numRow - 1 do
        Gstart[numCol + i] = offset
        offset = offset + rowSizes[i]
    end
    Gstart[numCol + numRow] = offset

    local Gend = self.Gend
    vecResize(Gend, numVertices)
    for k = 0, numVertices - 1 do Gend[k] = Gstart[k + 1] end

    -- finally add the nonzeros to the row major matrix
    for i = 0, numCol - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        for j = Gstart[i], Gstart[i + 1] - 1 do
            local row = a_index[j]
            local ARpos = Gstart[numCol + row + 1] - rowSizes[row]
            rowSizes[row] = rowSizes[row] - 1
            Gedge[ARpos].first = i
            Gedge[ARpos].second = Gedge[j].second
        end
    end

    -- loop over the columns and assign them a number that is distinct based on
    -- their upper/lower bounds, cost, and integrality status. Use the columnSet
    -- hash table to look up whether a column with similar properties exists and
    -- use the previous number in that case. The number is stored in the
    -- colToCell array which is subsequently used to sort an initial column
    -- permutation.
    local indexOffset = numCol + 1
    for i = 0, numCol - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local matrixCol = {
            cost = coloring:color(model.col_cost_[i]),
            lb = coloring:color(model.col_lower_[i]),
            ub = coloring:color(model.col_upper_[i]),
            integral = model.integrality_[i] % TWO32,
            len = Gstart[i + 1] - Gstart[i],
        }

        local columnCell = columnSet:index(matrixCol)

        if columnCell.value_ == 0 then
            columnCell.value_ = columnSet:size()
            if model.col_lower_[i] ~= 0.0 or model.col_upper_[i] ~= 1.0 or
                model.integrality_[i] == HighsVarType.kContinuous then
                columnCell.value_ = columnCell.value_ + indexOffset
            end
        end

        vertexToCell[i] = columnCell.value_
    end

    indexOffset = 2 * numCol + 1
    for i = 0, numRow - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local matrixRow = {
            lb = coloring:color(model.row_lower_[i]),
            ub = coloring:color(model.row_upper_[i]),
            len = Gstart[numCol + i + 1] - Gstart[numCol + i],
        }

        local rowCell = rowSet:index(matrixRow)

        if rowCell.value_ == 0 then rowCell.value_ = rowSet:size() end

        vertexToCell[numCol + i] = indexOffset + rowCell.value_
    end

    -- set up the initial partition array, sort by the colToCell value
    -- assigned above
    local currentPartition = self.currentPartition
    vecResize(currentPartition, numVertices)
    for k = 0, numVertices - 1 do currentPartition[k] = k end
    sortRange(currentPartition, 0, numVertices, function(v1, v2) return vertexToCell[v1] < vertexToCell[v2] end)

    -- now set up partition links and correct the colToCell array to the
    -- correct cell index
    local currentPartitionLinks = self.currentPartitionLinks
    vecResize(currentPartitionLinks, numVertices)
    local cellStart = 0
    local cellNumber = 0
    for i = 0, numVertices - 1 do
        local vertex = currentPartition[i]
        -- if the cell number is different to the current cell number this is the
        -- start of a new cell
        if cellNumber ~= vertexToCell[vertex] then
            -- remember the number of this cell to identify its end
            cellNumber = vertexToCell[vertex]
            -- set the link of the cell start to point to its end
            currentPartitionLinks[cellStart] = i
            -- remember start of this cell
            cellStart = i
        end

        -- correct the colToCell array to not store the start index of the
        -- cell, not its number
        vertexToCell[vertex] = cellStart
        -- set the link of the column to the cellStart
        currentPartitionLinks[i] = cellStart
    end

    -- set the column partition link of the last started cell to point past the
    -- end
    currentPartitionLinks[cellStart] = numVertices
end

function HighsSymmetryDetection:dumpCurrentGraph()
    local graphTriplets = newTupleTable()
    local Gstart, Gend, Gedge = self.Gstart, self.Gend, self.Gedge
    local vertexToCell = self.vertexToCell

    for i = 0, self.numCol - 1 do
        local colCell = vertexToCell[i]
        for j = Gstart[i], Gend[i] - 1 do
            graphTriplets:insert({ vertexToCell[Gedge[j].first], colCell, Gedge[j].second })
        end
        for j = Gend[i], Gstart[i + 1] - 1 do graphTriplets:insert({ Gedge[j].first, colCell, Gedge[j].second }) end
    end

    return graphTriplets
end

function HighsSymmetryDetection:switchToNextNode(backtrackDepth)
    local nodeStack = self.nodeStack
    local stackEnd = self.cellCreationStack.n
    -- we need to backtrack the datastructures
    vecResize(nodeStack, backtrackDepth)
    if backtrackDepth == 0 then return end
    repeat
        local currNode = nodeStack[nodeStack.n - 1]
        self:backtrack(currNode.stackStart, stackEnd)
        stackEnd = currNode.stackStart
        self.firstPathDepth = math_min(nodeStack.n, self.firstPathDepth)
        self.bestPathDepth = math_min(nodeStack.n, self.bestPathDepth)
        self.firstLeavePrefixLen = math_min(currNode.certificateEnd, self.firstLeavePrefixLen)
        self.bestLeavePrefixLen = math_min(currNode.certificateEnd, self.bestLeavePrefixLen)
        vecResize(self.currNodeCertificate, currNode.certificateEnd)
        local continue = false
        if not self:determineNextToDistinguish() then
            vecPop(nodeStack)
            continue = true
        end

        if not continue then
            -- call cleanup backtrack with the final stackEnd
            -- so that all hashes are up to date and the link arrays do not contain
            -- chains anymore
            self:cleanupBacktrack(stackEnd)
            local targetCell = currNode.targetCell

            if not self:distinguishVertex(targetCell) then
                -- if distinguishing the next vertex fails, it means that its certificate
                -- value is lexicographically larger than that of the best leave
                vecPop(nodeStack)
                continue = true
            end
        end

        if not continue then
            if not self:partitionRefinement() then
                stackEnd = self.cellCreationStack.n
                continue = true
            end
        end

        if not continue then
            self:createNode()
            break
        end
    until nodeStack.n == 0
end

-- bool compareCurrentGraph(otherGraph, HighsInt& wrongCell) const: returns
-- the result and wrongCell
function HighsSymmetryDetection:compareCurrentGraph(otherGraph, wrongCell)
    local Gstart, Gend, Gedge = self.Gstart, self.Gend, self.Gedge
    local vertexToCell = self.vertexToCell
    local key = {}
    for i = 0, self.numCol - 1 do
        local colCell = vertexToCell[i]

        for j = Gstart[i], Gend[i] - 1 do
            key[1], key[2], key[3] = vertexToCell[Gedge[j].first], colCell, Gedge[j].second
            if not otherGraph:find(key) then
                -- return which cell does not match in its neighbourhood as this should
                -- have been detected with the hashing it can very rarely happen due to
                -- a hash collision. In such a case we want to backtrack to the last
                -- time where we targeted this particular cell. Otherwise we could spent
                -- a long time searching for a matching leave value until every
                -- combination is exhausted and for each leave in this subtree the graph
                -- comparison will fail on this edge.
                wrongCell = colCell
                return false, wrongCell
            end
        end
        for j = Gend[i], Gstart[i + 1] - 1 do
            key[1], key[2], key[3] = Gedge[j].first, colCell, Gedge[j].second
            if not otherGraph:find(key) then
                wrongCell = colCell
                return false, wrongCell
            end
        end
    end

    return true, wrongCell
end

function HighsSymmetryDetection:isFromBinaryColumn(pos)
    if pos >= self.numActiveCols then return false end

    local col = self.currentPartition[pos]
    local model = self.model

    if model.col_lower_[col] ~= 0.0 or model.col_upper_[col] ~= 1.0 or
        model.integrality_[col] == HighsVarType.kContinuous then
        return false
    end

    return true
end

--------------------------------------------------------------------------
-- struct ComponentData
--------------------------------------------------------------------------
local ComponentData = {}
ComponentData.__index = ComponentData
HighsSymmetryDetection.ComponentData = ComponentData

function ComponentData.new()
    return setmetatable({
        components = newDisjointSets(),
        componentStarts = vec(),
        componentSets = vec(),
        componentNumOrbits = vec(),
        componentNumber = vec(),
        permComponentStarts = vec(),
        permComponents = vec(),
        firstUnfixed = vec(),
        numUnfixed = vec(),
    }, ComponentData)
end

function ComponentData:getComponentByIndex(compIndex) return self.componentNumber[compIndex] end

function ComponentData:numComponents() return self.componentStarts.n - 1 end

function ComponentData:componentSize(component)
    return self.componentStarts[component + 1] - self.componentStarts[component]
end

function ComponentData:getVertexComponent(vertexPosition) return self.components:getSet(vertexPosition) end

function ComponentData:getPermuationComponent(permIndex) return self.components:getSet(self.firstUnfixed[permIndex]) end

function HighsSymmetryDetection:computeComponentData(symmetries)
    local componentData = ComponentData.new()
    local components = componentData.components
    local numActiveCols = self.numActiveCols
    local vertexGroundSet = self.vertexGroundSet
    local vertexPosition = self.vertexPosition
    local permutations = symmetries.permutations
    local firstUnfixed, numUnfixed = componentData.firstUnfixed, componentData.numUnfixed

    components:reset(numActiveCols)
    vecAssign(firstUnfixed, symmetries.numPerms, -1)
    vecAssign(numUnfixed, symmetries.numPerms, 0)
    for i = 0, symmetries.numPerms - 1 do
        local perm = i * numActiveCols

        for j = 0, numActiveCols - 1 do
            if permutations[perm + j] ~= vertexGroundSet[j] then
                local pos = vertexPosition[permutations[perm + j]]
                numUnfixed[i] = numUnfixed[i] + 1
                if firstUnfixed[i] ~= -1 then
                    components:merge(firstUnfixed[i], pos)
                else
                    firstUnfixed[i] = pos
                end
            end
        end
    end

    local componentSets = componentData.componentSets
    vecResize(componentSets, numActiveCols)
    for k = 0, numActiveCols - 1 do componentSets[k] = vertexGroundSet[k] end
    sortRange(componentSets, 0, componentSets.n, function(u, v)
        local uComp = components:getSet(vertexPosition[u])
        local vComp = components:getSet(vertexPosition[v])
        -- std::make_pair(getSetSize(uComp) == 1, uComp) < std::make_pair(getSetSize(vComp) == 1, vComp)
        local uSingle = components:getSetSize(uComp) == 1 and 1 or 0
        local vSingle = components:getSetSize(vComp) == 1 and 1 or 0
        if uSingle ~= vSingle then return uSingle < vSingle end
        return uComp < vComp
    end)

    local currentComponentStart = -1
    local currentComponent = -1
    local currComponentOrbits = HighsHashTable.new()
    for i = 0, numActiveCols - 1 do
        local comp = components:getSet(vertexPosition[componentSets[i]])
        if components:getSetSize(comp) == 1 then break end
        if comp ~= currentComponent then
            currentComponent = comp
            currentComponentStart = i
            vecPush(componentData.componentStarts, currentComponentStart)
            vecPush(componentData.componentNumber, currentComponent)
            vecPush(componentData.componentNumOrbits, 0)
            currComponentOrbits:clear()
        end

        if currComponentOrbits:insert(self:getOrbit(componentSets[i])) then
            local numOrbits = componentData.componentNumOrbits
            numOrbits[numOrbits.n - 1] = numOrbits[numOrbits.n - 1] + 1
        end
    end

    local permComponents = componentData.permComponents

    for i = 0, symmetries.numPerms - 1 do
        if firstUnfixed[i] ~= -1 then vecPush(permComponents, i) end
    end

    sortRange(permComponents, 0, permComponents.n, function(i, j)
        local seti = components:getSet(firstUnfixed[i])
        local setj = components:getSet(firstUnfixed[j])
        if seti ~= setj then return seti < setj end
        return numUnfixed[i] < numUnfixed[j]
    end)

    currentComponentStart = -1
    currentComponent = -1

    local numUsedPerms = permComponents.n

    for i = 0, numUsedPerms - 1 do
        local p = permComponents[i]
        local comp = components:getSet(firstUnfixed[p])
        if comp ~= currentComponent then
            currentComponent = comp
            currentComponentStart = i
            vecPush(componentData.permComponentStarts, currentComponentStart)
        end
    end

    vecPush(componentData.permComponentStarts, numUsedPerms)

    -- HighsInt numComponents = componentData.componentStarts.size();
    -- printf("found %d components\n", numComponents);
    vecPush(componentData.componentStarts, numActiveCols)

    return componentData
end

function HighsSymmetryDetection:isFullOrbitope(componentData, component, symmetries)
    local componentStarts = componentData.componentStarts
    local componentSize = componentStarts[component + 1] - componentStarts[component]
    if componentSize == 1 then return false end
    local model = self.model
    local numActiveCols = self.numActiveCols
    local vertexPosition = self.vertexPosition
    local vertexGroundSet = self.vertexGroundSet
    local permutations = symmetries.permutations
    local permComponents = componentData.permComponents
    local permComponentStarts = componentData.permComponentStarts
    local numUnfixed = componentData.numUnfixed

    -- check that component acts only on binary variables
    for i = componentStarts[component], componentStarts[component + 1] - 1 do
        local col = componentData.componentSets[i]
        if model.integrality_[col] == HighsVarType.kContinuous or model.col_lower_[col] ~= 0.0 or
            model.col_upper_[col] ~= 1.0 then
            return false
        end
    end

    -- check that the number of unfixed variables in the first permutation is even
    local p0 = permComponents[permComponentStarts[component]]
    if numUnfixed[p0] % 2 == 1 then return false end

    -- check that the other permutations in the component have the same number of
    -- unfixed variables as the first one
    for k = permComponentStarts[component] + 1, permComponentStarts[component + 1] - 1 do
        local p = permComponents[k]
        if numUnfixed[p] ~= numUnfixed[p0] then
            -- printf("wrong number of unfixed columns in permutation\n");
            return false
        end
    end

    -- all unfixed variables in the permutation must be part of a two cycle
    -- and each two cycle defines one row of the orbitope. Hence the number
    -- of unfixed variables in each permutation must be even and the number of
    -- rows is the number of unfixed variables divided by two
    local orbitopeNumRows = math_floor(numUnfixed[p0] / 2)

    -- if this component is a full orbitope the component size must be
    -- divisible by the number of orbits and the result is the size of each
    -- orbit
    local orbitopeOrbitSize = math_floor(componentSize / orbitopeNumRows)
    if orbitopeOrbitSize * orbitopeNumRows ~= componentSize then return false end

    -- the number of permutations must be n-1 where n is the size of the
    -- orbits in the orbitope
    local componentNumPerms = permComponentStarts[component + 1] - permComponentStarts[component]
    if componentNumPerms ~= (orbitopeOrbitSize - 1) then
        -- printf("wrong number of perms\n");
        return false
    end

    -- set up the first two columns of the orbitope matrix based on the first
    -- permutation.
    local orbitopeMatrix = HighsOrbitopeMatrix.new()
    local matrix = orbitopeMatrix.matrix
    vecResize(matrix, componentSize, -1)
    orbitopeMatrix.numRows = orbitopeNumRows
    orbitopeMatrix.rowLength = orbitopeOrbitSize

    local perm = p0 * numActiveCols
    local colSet = HighsHashTable.new()
    local m = 0
    for j = 0, numActiveCols - 1 do
        local jImagePos = vertexPosition[permutations[perm + j]]
        if jImagePos > j then
            if m == orbitopeNumRows then return false end

            -- permutation should consist of two cycles
            if permutations[perm + jImagePos] ~= vertexGroundSet[j] then return false end

            matrix[m] = vertexGroundSet[j]
            matrix[orbitopeMatrix.numRows + m] = permutations[perm + j]

            -- Remember set of variables of the orbtiope matrix. Each variable should
            -- occur only once, otherwise the permutation do not work out. Since we

            if not colSet:insert(vertexGroundSet[j]) then return false end
            if not colSet:insert(permutations[perm + j]) then return false end
            m = m + 1
        end
    end

    -- printf("set up first two columns of possible orbitope with permutation %d\n", p0);

    local numColsAdded = 2
    local triedLeftExtension = false
    local numRows = orbitopeMatrix.numRows

    while numColsAdded < orbitopeMatrix.rowLength do
        if colSet:size() ~= numColsAdded * numRows then return false end

        -- HighsInt* thisCol = &orbitopeMatrix(0, numColsAdded): offsets into matrix
        local thisCol = numColsAdded * numRows
        local prevCol = (numColsAdded - 1) * numRows

        local foundCand = false

        while true do
            local movePos = vertexPosition[matrix[prevCol]]
            perm = nil

            for k = permComponentStarts[component] + 1, permComponentStarts[component + 1] - 1 do
                local p = permComponents[k]
                perm = p * numActiveCols

                if permutations[perm + movePos] ~= vertexGroundSet[movePos] and
                    not colSet:find(permutations[perm + movePos]) then
                    foundCand = true
                    break
                end
            end

            if not foundCand and not triedLeftExtension then
                -- if we fail to find a permutation extending the last column directly
                -- after we set up the first two columns we might try to extend column
                -- zero instead of the previous one
                prevCol = 0
                triedLeftExtension = true
            else
                break
            end
        end

        if not foundCand then
            -- printf("did not find next permutation moving col %d\n", prevCol[0]);
            return false
        end

        for j = 0, numRows - 1 do
            local nextVertex = permutations[perm + vertexPosition[matrix[prevCol + j]]]

            matrix[thisCol + j] = nextVertex

            -- check if this is a two cycle
            if permutations[perm + vertexPosition[nextVertex]] ~= matrix[prevCol + j] then return false end

            if not colSet:insert(matrix[thisCol + j]) then
                -- printf("col already exists\n");
                return false
            end
        end

        numColsAdded = numColsAdded + 1
    end

    if colSet:size() ~= componentSize then
        -- printf("not all columns of component are mapped\n");
        return false
    end

    for k = 0, matrix.n - 1 do symmetries.columnToOrbitope:insert(matrix[k], symmetries.orbitopes.n) end

    vecPush(symmetries.orbitopes, orbitopeMatrix)

    -- printf("component %d is full orbitope: size %d and %d orbits\n", ...);
    return true
end

function HighsSymmetryDetection:initializeDetection()
    self:initializeHashValues()
    self:partitionRefinement()
    self:removeFixPoints()
    if self.numActiveCols == 0 then return false end
    return true
end

-- bool recordAutomorphism(leavePartition, symmetries, maxPerms, pathDepth,
--                         HighsInt& backtrackDepth): returns the result and backtrackDepth
function HighsSymmetryDetection:recordAutomorphism(leavePartition, symmetries, maxPerms, pathDepth, backtrackDepth)
    local k = self.numAutomorphisms % 64
    self.numAutomorphisms = self.numAutomorphisms + 1
    local numVertices = self.numVertices
    local automorphisms = self.automorphisms
    local vertexPosition = self.vertexPosition
    local currentPartition = self.currentPartition
    local vertexGroundSet = self.vertexGroundSet
    local permutation = k * numVertices
    for i = 0, numVertices - 1 do
        automorphisms[permutation + vertexPosition[currentPartition[i]]] = leavePartition[i]
    end

    local report = false
    for i = 0, numVertices - 1 do
        if self:mergeOrbits(automorphisms[permutation + i], vertexGroundSet[i]) and i < self.numActiveCols then
            report = true
        end
    end

    if report then
        local permutations = symmetries.permutations
        for i = 0, self.numActiveCols - 1 do vecPush(permutations, automorphisms[permutation + i]) end
        symmetries.numPerms = symmetries.numPerms + 1
        if symmetries.numPerms == maxPerms then return true, backtrackDepth end
    end

    backtrackDepth = math_min(backtrackDepth, pathDepth)
    return false, backtrackDepth
end

-- void run(HighsSymmetries& symmetries, const HighsTimer* timer = nullptr,
--          double timeLimit = kHighsInf): see the top of the file
function HighsSymmetryDetection:run(symmetries, timer, timeLimit)
    if type(timer) == "number" then timer, timeLimit = nil, timer end
    if timeLimit == nil then timeLimit = kHighsInf end
    self:initializeGroundSet()
    vecClear(self.currNodeCertificate)
    vecClear(self.cellCreationStack)
    self:createNode()
    local maxPerms = math_floor(64000000 / self.numActiveCols)
    local nodeStack = self.nodeStack
    while nodeStack.n ~= 0 do
        -- stop if the task was cancelled, e.g. if the MIP solver returned before
        -- finishing symmetry detection, or if the time limit is reached
        -- (workerDeque->checkInterrupt() is H.tick())
        if H.tick() then break end
        if timer and timer:read() >= timeLimit then break end
        local targetCell = self:selectTargetCell()
        if targetCell == -1 then
            if self.firstLeavePartition.n == 0 then
                self.firstLeavePartition = vecCopy(self.currentPartition)
                self.firstLeaveCertificate = vecCopy(self.currNodeCertificate)
                self.bestLeaveCertificate = vecCopy(self.currNodeCertificate)
                self.firstLeaveGraph = self:dumpCurrentGraph()
                self.firstPathDepth = nodeStack.n
                self.bestPathDepth = nodeStack.n
                self.firstLeavePrefixLen = self.currNodeCertificate.n
                self.bestLeavePrefixLen = self.currNodeCertificate.n

                local backtrackDepth = self.firstPathDepth - 1
                while backtrackDepth > 0 and not self:isFromBinaryColumn(nodeStack[backtrackDepth - 1].targetCell) do
                    backtrackDepth = backtrackDepth - 1
                end
                self:switchToNextNode(backtrackDepth)
            else
                local wrongCell = -1
                local backtrackDepth = nodeStack.n - 1
                local currNodeCertificate = self.currNodeCertificate
                local bestLeaveCertificate = self.bestLeaveCertificate
                local size = currNodeCertificate.n
                local stop = false
                if self.firstLeavePrefixLen == size or self.bestLeavePrefixLen == size then
                    local same = false
                    if self.firstLeavePrefixLen == size then
                        same, wrongCell = self:compareCurrentGraph(self.firstLeaveGraph, wrongCell)
                    end
                    local sameBest = false
                    if not same and self.bestLeavePartition.n ~= 0 and self.bestLeavePrefixLen == size then
                        sameBest, wrongCell = self:compareCurrentGraph(self.bestLeaveGraph, wrongCell)
                    end
                    if same then
                        stop, backtrackDepth = self:recordAutomorphism(self.firstLeavePartition, symmetries, maxPerms,
                            self.firstPathDepth, backtrackDepth)
                    elseif sameBest then
                        stop, backtrackDepth = self:recordAutomorphism(self.bestLeavePartition, symmetries, maxPerms,
                            self.bestPathDepth, backtrackDepth)
                    elseif self.bestLeavePrefixLen < size and
                        currNodeCertificate[self.bestLeavePrefixLen] > bestLeaveCertificate[self.bestLeavePrefixLen] then
                        -- certificate value is lexicographically above the smallest one
                        -- seen so far, so we might be able to backtrack to a higher level
                        local possibleBacktrackDepth = self.firstPathDepth - 1
                        while nodeStack[possibleBacktrackDepth].certificateEnd <= self.bestLeavePrefixLen do
                            possibleBacktrackDepth = possibleBacktrackDepth + 1
                        end

                        backtrackDepth = math_min(possibleBacktrackDepth, backtrackDepth)
                    else
                        -- This case can be caused by a hash collision which was now
                        -- detected in the graph comparison call. The graph comparison call
                        -- will return the cell where the vertex neighbourhood caused a
                        -- mismatch on the edges. This would have been detected by
                        -- an exact partition refinement when we targeted that cell the last
                        -- time, so that is where we can backtrack to.
                        for possibleBacktrackDepth = backtrackDepth, 0, -1 do
                            if nodeStack[possibleBacktrackDepth].targetCell == wrongCell then
                                backtrackDepth = possibleBacktrackDepth
                                break
                            end
                        end
                    end
                else
                    -- leave must have a lexicographically smaller certificate value
                    -- than the current best leave, because its prefix length is smaller
                    -- than the best leaves and it would have been already pruned if
                    -- it's certificate value was larger unless it is equal to the first
                    -- leaf nodes certificate value which is caught by the first case
                    -- of the if condition. Hence, having a lexicographically smaller
                    -- certificate value than the best leave is the only way to get
                    -- here.
                    self.bestLeaveCertificate = vecCopy(currNodeCertificate)
                    self.bestLeaveGraph = self:dumpCurrentGraph()
                    self.bestLeavePartition = vecCopy(self.currentPartition)
                    self.bestPathDepth = nodeStack.n
                    self.bestLeavePrefixLen = currNodeCertificate.n
                end

                if stop then break end
                self:switchToNextNode(backtrackDepth)
            end
        else
            local currNode = nodeStack[nodeStack.n - 1]
            currNode.targetCell = targetCell
            self:determineNextToDistinguish()
            if not self:distinguishVertex(targetCell) then
                self:switchToNextNode(nodeStack.n - 1)
            elseif not self:partitionRefinement() then
                self:switchToNextNode(nodeStack.n)
            else
                self:createNode()
            end
        end
    end

    symmetries.numGenerators = symmetries.numPerms
    if symmetries.numPerms > 0 then
        local numCol = self.numCol
        vecResize(self.vertexPosition, numCol)
        local vertexPosition = self.vertexPosition
        local vertexGroundSet = self.vertexGroundSet
        local numActiveCols = self.numActiveCols

        local componentData = self:computeComponentData(symmetries)
        local numComponents = componentData:numComponents()

        for i = 0, numComponents - 1 do
            if componentData:componentSize(i) ~= 1 then self:isFullOrbitope(componentData, i, symmetries) end
        end

        local permutations = symmetries.permutations
        local deletedPerms = HighsHashTable.new()
        for p = 0, symmetries.numPerms - 1 do
            local perm = p * numActiveCols
            for i = 0, numActiveCols - 1 do
                if permutations[perm + i] ~= vertexGroundSet[i] and symmetries.columnToOrbitope:find(permutations[perm + i]) then
                    deletedPerms:insert(p)
                    break
                end
            end
        end

        -- check which columns have non-trivial orbits
        local numFixed = 0
        for i = 0, numActiveCols - 1 do
            if self.orbitSize[self:getOrbit(vertexGroundSet[i])] == 1 or
                symmetries.columnToOrbitope:find(vertexGroundSet[i]) then
                vertexPosition[vertexGroundSet[i]] = -1
                vertexGroundSet[i] = -1
                numFixed = numFixed + 1
            end
        end

        if numFixed ~= 0 then
            -- now compress symmetries and the groundset to only contain the unfixed
            -- columns and columns not handled by full orbitopes
            local p = 0
            local perms = 0
            local permEnd = symmetries.numPerms * numActiveCols
            local permOutput = 0
            while perms ~= permEnd do
                if not deletedPerms:find(p) then
                    for i = 0, numActiveCols - 1 do
                        if vertexGroundSet[i] ~= -1 then
                            permutations[permOutput] = permutations[perms + i]
                            permOutput = permOutput + 1
                        end
                    end
                else
                    symmetries.numPerms = symmetries.numPerms - 1
                end
                perms = perms + numActiveCols
                p = p + 1
            end

            local outPos = 0
            for i = 0, numActiveCols - 1 do
                if vertexGroundSet[i] ~= -1 then
                    vertexGroundSet[outPos] = vertexGroundSet[i]
                    vertexPosition[vertexGroundSet[outPos]] = outPos
                    outPos = outPos + 1
                end
            end

            numActiveCols = numActiveCols - numFixed
            self.numActiveCols = numActiveCols
        end

        vecResize(vertexGroundSet, numActiveCols)
        symmetries.permutationColumns = vertexGroundSet
        self.vertexGroundSet = vec()
        symmetries.columnPosition = vertexPosition
        self.vertexPosition = vec()
        vecResize(permutations, symmetries.numPerms * numActiveCols)
    end
end
