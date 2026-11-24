-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsObjectiveFunction.cpp and HighsObjectiveFunction.h, HiGHS 1.16.0. MIT licence.
--
-- The objective of the MIP: its nonzeros, binaries first, and the partition
-- of the binaries into cliques that the objective propagation uses.
--
-- std::partition is done with the steps of libstdc++'s (bidirectional)
-- algorithm, so the order of objectiveNonzeros is HiGHS's.
local H = LibILP.highs

local vec, vecPush, vecResize = H.vec, H.vecPush, H.vecResize
local HighsHashHelpers = H.HighsHashHelpers
local HighsIntegers = H.HighsIntegers
local setmetatable = setmetatable
local table_sort = table.sort

-- std::partition(first, last, pred) on v[first .. last - 1]: returns the
-- position of the first element of the second group
local function partition(v, first, last, pred)
    while true do
        while true do
            if first == last then return first end
            if pred(v[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then return first end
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

local HighsObjectiveFunction = {}
HighsObjectiveFunction.__index = HighsObjectiveFunction
H.HighsObjectiveFunction = HighsObjectiveFunction

-- HighsObjectiveFunction(const HighsMipSolver& mipsolver)
function HighsObjectiveFunction.new(mipsolver)
    local self = setmetatable({
        model = mipsolver.model_,
        objIntScale = 0.0,
        numIntegral = 0,
        numBinary = 0,
        objectiveNonzeros = vec(),
        objectiveVals = vec(),
        cliquePartitionStart = vec(),
        colToPartition = vec(),
    }, HighsObjectiveFunction)
    local model = self.model
    local objectiveNonzeros = self.objectiveNonzeros

    for i = 0, model.num_col_ - 1 do
        if model.col_cost_[i] ~= 0.0 then vecPush(objectiveNonzeros, i) end
    end

    vecResize(self.colToPartition, model.num_col_, -1)
    vecResize(self.cliquePartitionStart, 1)

    if objectiveNonzeros.n == 0 then
        self.numBinary = 0
        self.numIntegral = 0
        self.objIntScale = 1.0
        return self
    end

    self.numIntegral = partition(objectiveNonzeros, 0, objectiveNonzeros.n,
        function(i) return not mipsolver:isColContinuous(i) end)

    if self.numIntegral == 0 then
        self.numBinary = 0
    else
        self.numBinary = partition(objectiveNonzeros, 0, self.numIntegral,
            function(i) return mipsolver.model_.col_lower_[i] == 0.0 and mipsolver.model_.col_upper_[i] == 1.0 end)
    end

    for k = 0, objectiveNonzeros.n - 1 do vecPush(self.objectiveVals, model.col_cost_[objectiveNonzeros[k]]) end

    self.objIntScale = 0.0
    return self
end

-- the pair ((HighsUInt)colToPartition[i], HighsHashHelpers::hash(i)) as three numbers
local function partitionKey(colToPartition, i)
    local hhi, hlo = HighsHashHelpers.hash(i)
    return colToPartition[i] % 4294967296, hhi, hlo
end

-- objectiveFunction = HighsObjectiveFunction(...): the implicit (memberwise)
-- move assignment from a temporary, into the table that others hold
function HighsObjectiveFunction:assign(other)
    if self == other then return self end
    for k in pairs(self) do self[k] = nil end
    for k, v in pairs(other) do self[k] = v end
    return self
end

function HighsObjectiveFunction:setupCliquePartition(globaldom, cliqueTable)
    -- skip if not more than 1 binary column is present
    if self.numBinary <= 1 then return end

    local model = self.model
    local objectiveNonzeros = self.objectiveNonzeros
    local cliquePartitionStart = self.cliquePartitionStart
    local colToPartition = self.colToPartition
    local clqvars = vec()

    for k = 0, self.numBinary - 1 do
        local col = objectiveNonzeros[k]
        vecPush(clqvars, H.HighsCliqueTable.CliqueVar.new(col, model.col_cost_[col] < 0.0 and 1 or 0))
    end

    cliqueTable:cliquePartition(model.col_cost_, clqvars, cliquePartitionStart)
    local numPartitions = cliquePartitionStart.n - 1
    if numPartitions == self.numBinary then
        vecResize(cliquePartitionStart, 1)
    else
        local p = 0
        local k = 0

        for i = 0, numPartitions - 1 do
            if cliquePartitionStart[i + 1] - cliquePartitionStart[i] ~= 1 then
                cliquePartitionStart[p] = k

                for j = cliquePartitionStart[i], cliquePartitionStart[i + 1] - 1 do
                    colToPartition[clqvars[j].col] = k
                    k = k + 1
                end

                p = p + 1
            end
        end

        cliquePartitionStart[p] = k
        vecResize(cliquePartitionStart, p + 1)

        -- pdqsort of the binaries by (partition, hash): a total order, so any
        -- correct sort gives the same result
        local tmp = {}
        for i = 0, self.numBinary - 1 do tmp[i + 1] = objectiveNonzeros[i] end
        table_sort(tmp, function(i, j)
            local pi, hi_i, lo_i = partitionKey(colToPartition, i)
            local pj, hi_j, lo_j = partitionKey(colToPartition, j)
            if pi ~= pj then return pi < pj end
            if hi_i ~= hi_j then return hi_i < hi_j end
            return lo_i < lo_j
        end)
        for i = 0, self.numBinary - 1 do objectiveNonzeros[i] = tmp[i + 1] end

        for i = 0, self.numBinary - 1 do self.objectiveVals[i] = model.col_cost_[objectiveNonzeros[i]] end
    end
end

function HighsObjectiveFunction:checkIntegrality(epsilon)
    if self.numIntegral == self.objectiveNonzeros.n then
        if self.numIntegral ~= 0 then
            self.objIntScale = HighsIntegers.integralScale(self.objectiveVals, epsilon, epsilon)
            if self.objIntScale * H.kHighsTiny > epsilon then self.objIntScale = 0.0 end
        else
            self.objIntScale = 1.0
        end
    end
end

-- returns the vector of column indices with nonzero objective value
-- They will be ordered so that binary columns come first
function HighsObjectiveFunction:getObjectiveNonzeros() return self.objectiveNonzeros end

function HighsObjectiveFunction:getObjectiveValuesPacked() return self.objectiveVals end

function HighsObjectiveFunction:getNumBinariesInObjective() return self.numBinary end

function HighsObjectiveFunction:getCliquePartitionStarts() return self.cliquePartitionStart end

function HighsObjectiveFunction:getNumCliquePartitions() return self.cliquePartitionStart.n - 1 end

function HighsObjectiveFunction:getColCliquePartition(col) return self.colToPartition[col] end

function HighsObjectiveFunction:integralScale() return self.objIntScale end

function HighsObjectiveFunction:isIntegral() return self.objIntScale ~= 0.0 end

function HighsObjectiveFunction:isZero() return self.objectiveNonzeros.n == 0 end
