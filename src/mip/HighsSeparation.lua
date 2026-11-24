-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsSeparation.cpp and HighsSeparation.h, HiGHS 1.16.0. MIT licence.
--
-- The separation rounds at a node: implied bounds, cliques, the separators
-- (tableau, path aggregation, mod-k, single machine scheduling) and the cut
-- pools.
--
--   HighsSeparation.new(mipworker)
--   ncuts, status = separation:separationRound(propdomain, status)
--       (HighsLpRelaxation::Status& status is passed in and returned)
--   separation:separate(propdomain)
--   separation:setLpRelaxation(lp)
--
-- Differences in form:
--   - `&propdomain == &mipdata.getDomain()` compares the tables (rawequal).
--   - The int64_t& that HighsMipWorker::getSepaLpIterations() and
--     getNumNeighbourhoodQueries() return, and that
--     HighsCliqueTable::getNumNeighbourhoodQueries() returns, cannot be
--     written through in Lua: the counter is written to the member the
--     reference is to (worker.sepa_stats.sepa_lp_iterations,
--     worker.sepa_stats.numNeighbourhoodQueries,
--     cliquetable.numNeighbourhoodQueries). HighsCliqueTable::separateCliques
--     takes the count of neighbourhood queries as an in-out scalar: passed in
--     and returned.
--   - The profiling clocks (implBoundClock, cliqueClock) are kept as numbers
--     and not started: the port has no timers.
local H = LibILP.highs

local kHighsInf = H.kHighsInf
local stdmax = H.stdmax
local setmetatable, rawequal = setmetatable, rawequal

-- a class of another part of the port, read when it is used
local function class(name)
    local c = H[name]
    if not c or not c.new then H.notPorted(name) end
    return c
end

local function lpStatus()
    local HighsLpRelaxation = H.HighsLpRelaxation
    if not HighsLpRelaxation or not HighsLpRelaxation.Status then H.notPorted("HighsLpRelaxation::Status") end
    return HighsLpRelaxation.Status
end

local HighsSeparation = {}
HighsSeparation.__index = HighsSeparation
H.HighsSeparation = HighsSeparation

function HighsSeparation.new(mipworker)
    local self = setmetatable({
        mipworker_ = mipworker,
        implBoundClock = 0,
        cliqueClock = 0,
        separators = H.vec(),
        cutset = class("HighsCutSet").new(),
        lp = nil,
    }, HighsSeparation)
    -- (the clock indices from mipworker.mipsolver_.profiling_ are commented out in HiGHS)
    self.implBoundClock = 990
    self.cliqueClock = 991
    local mipsolver = mipworker:getMipSolver()
    H.vecPush(self.separators, class("HighsTableauSeparator").new(mipsolver))
    H.vecPush(self.separators, class("HighsPathSeparator").new(mipsolver))
    H.vecPush(self.separators, class("HighsModkSeparator").new(mipsolver))
    H.vecPush(self.separators, class("HighsMachineSchedSeparator").new(mipsolver))
    return self
end

function HighsSeparation:setLpRelaxation(lp) self.lp = lp end

function HighsSeparation:separationRound(propdomain, status)
    local lp = self.lp
    local mipworker_ = self.mipworker_
    local Status = lpStatus()
    local sol = lp:getLpSolver():getSolution()

    local mipdata = lp:getMipSolver().mipdata_

    local function propagateAndResolve()
        if propdomain:infeasible() or mipworker_:getGlobalDomain():infeasible() then
            status = Status.kInfeasible
            propdomain:clearChangedCols()
            return -1
        end

        propdomain:propagate()
        if propdomain:infeasible() then
            status = Status.kInfeasible
            propdomain:clearChangedCols()
            return -1
        end

        -- only modify cliquetable for master worker.
        if rawequal(propdomain, mipdata:getDomain()) then mipdata.cliquetable:cleanupFixed(mipdata:getDomain()) end

        if mipworker_:getGlobalDomain():infeasible() then
            status = Status.kInfeasible
            propdomain:clearChangedCols()
            return -1
        end

        local numBoundChgs = propdomain:getChangedCols().n

        while propdomain:getChangedCols().n ~= 0 do
            lp:setObjectiveLimit(mipworker_.upper_limit)
            status = lp:resolveLp(propdomain)
            if not lp:scaledOptimal(status) then return -1 end

            if rawequal(propdomain, mipdata:getDomain()) and lp:unscaledDualFeasible(status) then
                mipdata.redcostfixing:addRootRedcost(mipdata.mipsolver, lp:getSolution().col_dual, lp:getObjective())
                if mipworker_.upper_limit ~= kHighsInf then
                    mipdata.redcostfixing:propagateRootRedcost(mipdata.mipsolver)
                end
            end
        end

        return numBoundChgs
    end

    -- (profiling_->start(implBoundClock): dropped)
    mipdata.implications:separateImpliedBounds(lp, lp:getSolution().col_value, mipworker_:getCutPool(),
        mipdata.feastol, mipworker_:getGlobalDomain(), mipdata:parallelLockActive())
    -- (profiling_->stop(implBoundClock): dropped)
    H.tick() -- (the port's yield point)

    local ncuts = 0
    local numboundchgs = propagateAndResolve()
    if numboundchgs == -1 then
        return 0, status
    else
        ncuts = ncuts + numboundchgs
    end

    -- (profiling_->start(cliqueClock): dropped)
    if mipdata:parallelLockActive() then
        local queries = mipdata.cliquetable:separateCliques(lp:getMipSolver(), sol.col_value,
            mipworker_:getCutPool(), mipdata.feastol, mipworker_.randgen,
            mipworker_:getNumNeighbourhoodQueries())
        if queries ~= nil then mipworker_.sepa_stats.numNeighbourhoodQueries = queries end
    else
        local queries = mipdata.cliquetable:separateCliques(lp:getMipSolver(), sol.col_value,
            mipworker_:getCutPool(), mipdata.feastol, mipdata.cliquetable:getRandgen(),
            mipdata.cliquetable:getNumNeighbourhoodQueries())
        if queries ~= nil then mipdata.cliquetable.numNeighbourhoodQueries = queries end
    end
    -- (profiling_->stop(cliqueClock): dropped)
    H.tick() -- (the port's yield point)

    numboundchgs = propagateAndResolve()
    if numboundchgs == -1 then
        return 0, status
    else
        ncuts = ncuts + numboundchgs
    end

    if not rawequal(propdomain, mipworker_:getGlobalDomain()) then
        lp:computeBasicDegenerateDuals(mipdata.feastol, propdomain, mipworker_:getGlobalDomain(),
            mipworker_:getConflictPool(), mipworker_:getPseudocost(), true)
    end
    H.tick() -- (the port's yield point)

    local transLp = class("HighsTransformedLp").new(lp, mipdata.implications, mipworker_:getGlobalDomain())
    H.tick() -- (the port's yield point)
    if mipworker_:getGlobalDomain():infeasible() then
        status = Status.kInfeasible
        return 0, status
    end
    local lpAggregator = class("HighsLpAggregator").new(lp)

    local separators = self.separators
    for k = 0, separators.n - 1 do
        H.tick() -- (the port's yield point)
        separators[k]:run(lp, lpAggregator, transLp, mipworker_:getCutPool())
        if mipworker_:getGlobalDomain():infeasible() then
            status = Status.kInfeasible
            return 0, status
        end
    end

    numboundchgs = propagateAndResolve()
    if numboundchgs == -1 then
        return 0, status
    else
        ncuts = ncuts + numboundchgs
    end

    local cutset = self.cutset
    H.tick() -- (the port's yield point)
    mipworker_:getCutPool():separate(sol.col_value, propdomain, cutset, mipdata.feastol, mipdata.cutpools)
    -- Also separate the global cut pool
    if not rawequal(mipworker_:getCutPool(), mipdata:getCutPool()) then
        mipdata:getCutPool():separate(sol.col_value, propdomain, cutset, mipdata.feastol, mipdata.cutpools, true)
    end

    if cutset:numCuts() > 0 then
        ncuts = ncuts + cutset:numCuts()
        lp:addCuts(cutset)
        H.tick() -- (the port's yield point)
        status = lp:resolveLp(propdomain)
        H.tick() -- (the port's yield point)
        lp:performAging(true)

        -- only for the master domain.
        if rawequal(propdomain, mipdata:getDomain()) and lp:unscaledDualFeasible(status) then
            mipdata.redcostfixing:addRootRedcost(mipdata.mipsolver, lp:getSolution().col_dual, lp:getObjective())
            if mipdata.upper_limit ~= kHighsInf then mipdata.redcostfixing:propagateRootRedcost(mipdata.mipsolver) end
        end
    end

    return ncuts, status
end

function HighsSeparation:separate(propdomain)
    local lp = self.lp
    local mipworker_ = self.mipworker_
    local status = lp:getStatus()
    local mipsolver = lp:getMipSolver()

    if lp:scaledOptimal(status) and lp:getFractionalIntegers().n ~= 0 then
        -- double firstobj = lp->getObjective();
        local firstobj = mipsolver.mipdata_.rootlpsolobj

        while lp:getObjective() < mipworker_.optimality_limit do
            local lastobj = lp:getObjective()

            local nlpiters = -lp:getNumLpIterations()
            local ncuts
            ncuts, status = self:separationRound(propdomain, status)
            nlpiters = nlpiters + lp:getNumLpIterations()

            if mipsolver.mipdata_:parallelLockActive() then
                -- mipworker_.getSepaLpIterations() += nlpiters;
                mipworker_.sepa_stats.sepa_lp_iterations = mipworker_.sepa_stats.sepa_lp_iterations + nlpiters
            else
                mipsolver.mipdata_.sepa_lp_iterations = mipsolver.mipdata_.sepa_lp_iterations + nlpiters
                mipsolver.mipdata_.total_lp_iterations = mipsolver.mipdata_.total_lp_iterations + nlpiters
            end

            if ncuts == 0 or not lp:scaledOptimal(status) or lp:getFractionalIntegers().n == 0 then break end

            -- if the objective improved considerably we continue
            if (lp:getObjective() - firstobj) <= stdmax((lastobj - firstobj), mipsolver.mipdata_.feastol) * 1.01 then
                break
            end
        end
    else
        lp:performAging(true)

        mipworker_:getCutPool():performAging()
    end
end
