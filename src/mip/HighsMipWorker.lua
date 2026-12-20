-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsMipWorker.cpp and HighsMipWorker.h, HiGHS 1.16.0. MIT licence.
--
-- A worker of the MIP search: H.HighsMipWorker.new(mipsolver, lp, domain, cutpool, conflictpool,
-- pseudocost), the pointers being the tables themselves.
--
-- Members keep their names: the private mipsolver_, mipdata_, lp_, globaldom_, cutpool_,
-- conflictpool_, pseudocost_, heuristics_allowed, heur_stats and sepa_stats (the structs
-- HeurStatistics and SepaStatistics, with their C++ fields), and the public search_ptr_,
-- sepa_ptr_ (std::unique_ptr: the object), processedNodes (a vector of { first = OpenNode,
-- second = bool }), preparedNodes, prepNodeIdx, upper_bound, upper_limit, optimality_limit,
-- early_termination, solutions_ and randgen.
--
-- Calling conventions of this file:
--   * The getters that return a reference (getNumNeighbourhoodQueries, getSepaLpIterations,
--     getHeurLpIterations, getHeurNumSuccessObservations, getHeurNumInfeasObservations,
--     getHeurSuccessObservations, getHeurInfeasObservations) return the value; what C++ writes
--     through the reference is written to the field it refers to: sepa_stats.numNeighbourhoodQueries,
--     sepa_stats.sepa_lp_iterations, heur_stats.lp_iterations, heur_stats.numSuccessObservations,
--     heur_stats.numInfeasObservations, heur_stats.successObservations, heur_stats.infeasObservations.
--   * transformNewIntegerFeasibleSolution(sol) returns the pair as two values: feasible, objective.
--   * getHeurStatsValues() returns its ten out-parameters, in their order.
--   * solutions_ is a vector of std::tuple<std::vector<double>, double, int>, each a table with
--     std::get<0..2> at [0] (the solution, a copy), [1] (its objective) and [2] (its source).
--
-- Classes of other files (HighsSearch, HighsSeparation, HighsRandom) are read from H when they
-- are called; one that is not there raises "not ported: <name>".
local H = LibILP.highs

local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local vec, vecPush, vecCopy = H.vec, H.vecPush, H.vecCopy
local math_max = math.max
local setmetatable = setmetatable

-- A class or function of a file that may not be written yet, by its name in H
local function need(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

local HighsMipWorker = {}
HighsMipWorker.__index = HighsMipWorker
H.HighsMipWorker = HighsMipWorker

-- struct SepaStatistics
local function SepaStatistics()
    return { numNeighbourhoodQueries = 0, sepa_lp_iterations = 0 }
end

-- struct HeurStatistics
local function HeurStatistics()
    return {
        total_repair_lp = 0,
        total_repair_lp_feasible = 0,
        total_repair_lp_iterations = 0,
        lp_iterations = 0,
        successObservations = 0,
        numSuccessObservations = 0,
        infeasObservations = 0,
        numInfeasObservations = 0,
        max_submip_level = 0,
        termination_status_ = HighsModelStatus.kNotset,
    }
end

function HighsMipWorker.new(mipsolver, lp, domain, cutpool, conflictpool, pseudocost)
    local self = setmetatable({
        mipsolver_ = mipsolver,
        mipdata_ = mipsolver.mipdata_,
        lp_ = lp,
        globaldom_ = domain,
        cutpool_ = cutpool,
        conflictpool_ = conflictpool,
        pseudocost_ = pseudocost,

        heuristics_allowed = true,
        heur_stats = HeurStatistics(),
        sepa_stats = SepaStatistics(),

        search_ptr_ = nil,
        sepa_ptr_ = nil,
        processedNodes = vec(),
        preparedNodes = vec(),
        prepNodeIdx = 0,

        upper_bound = 0,
        upper_limit = 0,
        optimality_limit = 0,
        early_termination = false,

        solutions_ = vec(),

        randgen = need("HighsRandom").new(mipsolver.options_mip_.random_seed),
    }, HighsMipWorker)
    local mipdata_ = self.mipdata_
    self.upper_bound = mipdata_.upper_bound
    self.upper_limit = mipdata_.upper_limit
    self.optimality_limit = mipdata_.optimality_limit
    self.heuristics_allowed = true
    self.early_termination = false
    self.search_ptr_ = need("HighsSearch").new(self, self:getPseudocost())
    self.sepa_ptr_ = need("HighsSeparation").new(self)
    self.search_ptr_:setLpRelaxation(self.lp_)
    self.sepa_ptr_:setLpRelaxation(self.lp_)
    return self
end

function HighsMipWorker:getMipSolver() return self.mipsolver_ end

function HighsMipWorker:resetSearch()
    self.search_ptr_ = nil
    self.search_ptr_ = need("HighsSearch").new(self, self:getPseudocost())
    self.search_ptr_:setLpRelaxation(self.lp_)
end

function HighsMipWorker:resetSepa()
    self.sepa_ptr_ = nil
    self.sepa_ptr_ = need("HighsSeparation").new(self)
    self.sepa_ptr_:setLpRelaxation(self.lp_)
end

function HighsMipWorker:getGlobalDomain() return self.globaldom_ end

function HighsMipWorker:setGlobalDomain(globaldom) self.globaldom_ = globaldom end

function HighsMipWorker:getPseudocost() return self.pseudocost_ end

function HighsMipWorker:setPseudocost(pseudocost) self.pseudocost_ = pseudocost end

function HighsMipWorker:getConflictPool() return self.conflictpool_ end

function HighsMipWorker:setConflictPool(conflictpool) self.conflictpool_ = conflictpool end

function HighsMipWorker:getCutPool() return self.cutpool_ end

function HighsMipWorker:setCutPool(cutpool) self.cutpool_ = cutpool end

function HighsMipWorker:getLpRelaxation() return self.lp_ end

function HighsMipWorker:setLpRelaxation(lp) self.lp_ = lp end

function HighsMipWorker:addIncumbent(sol, solobj, solution_source)
    if solobj < self.upper_bound then
        -- Get the transformed objective and solution if required
        local transformed_feasible, transformed_solobj = self:transformNewIntegerFeasibleSolution(sol)
        if transformed_feasible and transformed_solobj < self.upper_bound then
            self.upper_bound = transformed_solobj
            local new_upper_limit = self.mipdata_:computeNewUpperLimit(self.upper_bound, 0.0, 0.0)
            if new_upper_limit < self.upper_limit then
                self.upper_limit = new_upper_limit
                self.optimality_limit = self.mipdata_:computeNewUpperLimit(self.upper_bound,
                    self.mipsolver_.options_mip_.mip_abs_gap, self.mipsolver_.options_mip_.mip_rel_gap)
            end
        end
        -- Can't repair solutions locally, so also buffer infeasible ones
        vecPush(self.solutions_, { [0] = vecCopy(sol), [1] = solobj, [2] = solution_source })
    end
    return true
end

-- std::pair<bool, double> transformNewIntegerFeasibleSolution(sol) const: returns the two
function HighsMipWorker:transformNewIntegerFeasibleSolution(sol)
    local mipsolver_ = self.mipsolver_
    local solution = H.HighsSolution.new()
    solution.col_value = vecCopy(sol)
    solution.value_valid = true

    -- Perform primal postsolve to get the original column values
    mipsolver_.mipdata_.postSolveStack:undoPrimal(mipsolver_.options_mip_, solution, -1, true)

    -- Determine the row values, as they aren't computed in primal
    -- postsolve
    local return_status = need("calculateRowValuesQuad")(mipsolver_.orig_model_, solution)
    local _ = return_status

    -- compute the objective value in the original space
    local violation = need("MipViolation").new()
    local mipsolver_quad_objective_value = HighsCDouble.new(0)
    local feasible = mipsolver_:solutionFeasible(mipsolver_.orig_model_, solution.col_value, solution.row_value,
        violation, mipsolver_quad_objective_value)
    local bound_violation_, row_violation_, integrality_violation_ = violation:copy()
    local _ = bound_violation_ or row_violation_ or integrality_violation_
    local transformed_solobj = (mipsolver_.orig_model_.sense_ * mipsolver_quad_objective_value -
        mipsolver_.model_.offset_):double()

    return feasible, transformed_solobj
end

function HighsMipWorker:trySolution(solution, solution_source)
    local mipsolver_ = self.mipsolver_
    local mipdata_ = self.mipdata_
    local model_ = mipsolver_.model_
    if solution.n ~= model_.num_col_ then return false end
    local fractionality = need("fractionality")

    local obj = HighsCDouble.new(0)
    local term = HighsCDouble.new(0)

    for i = 0, model_.num_col_ - 1 do
        if solution[i] < model_.col_lower_[i] - mipdata_.feastol then return false end
        if solution[i] > model_.col_upper_[i] + mipdata_.feastol then return false end
        if mipsolver_:variableType(i) == HighsVarType.kInteger and (fractionality(solution[i])) > mipdata_.feastol then
            return false
        end

        term:set(mipsolver_:colCost(i))
        term:mul(solution[i])
        obj:add(term)
    end

    local ARstart_, ARindex_, ARvalue_ = mipdata_.ARstart_, mipdata_.ARindex_, mipdata_.ARvalue_
    for i = 0, model_.num_row_ - 1 do
        local rowactivity = 0.0

        local start = ARstart_[i]
        local finish = ARstart_[i + 1]

        for j = start, finish - 1 do rowactivity = rowactivity + solution[ARindex_[j]] * ARvalue_[j] end

        if rowactivity > mipsolver_:rowUpper(i) + mipdata_.feastol then return false end
        if rowactivity < mipsolver_:rowLower(i) - mipdata_.feastol then return false end
    end

    return self:addIncumbent(solution, obj:double(), solution_source)
end

function HighsMipWorker:setAllowHeuristics(allowed) self.heuristics_allowed = allowed end

function HighsMipWorker:getAllowHeuristics() return self.heuristics_allowed end

function HighsMipWorker:getOptimalityLimit()
    if not self.mipdata_:parallelLockActive() then
        return self.mipdata_.optimality_limit
    else
        return self.optimality_limit
    end
end

-- int64_t& getNumNeighbourhoodQueries(): the value of sepa_stats.numNeighbourhoodQueries
function HighsMipWorker:getNumNeighbourhoodQueries() return self.sepa_stats.numNeighbourhoodQueries end

-- int64_t& getSepaLpIterations(): the value of sepa_stats.sepa_lp_iterations
function HighsMipWorker:getSepaLpIterations() return self.sepa_stats.sepa_lp_iterations end

function HighsMipWorker:resetSepaStats()
    self.sepa_stats.numNeighbourhoodQueries = 0
    self.sepa_stats.sepa_lp_iterations = 0
end

function HighsMipWorker:updateHeurStatsLpIters(lp_iters, total_repair_lp, total_repair_lp_feasible,
                                               total_repair_lp_iters)
    local heur_stats = self.heur_stats
    heur_stats.lp_iterations = heur_stats.lp_iterations + lp_iters
    heur_stats.total_repair_lp = heur_stats.total_repair_lp + total_repair_lp
    heur_stats.total_repair_lp_feasible = heur_stats.total_repair_lp_feasible + total_repair_lp_feasible
    heur_stats.total_repair_lp_iterations = heur_stats.total_repair_lp_iterations + total_repair_lp_iters
end

function HighsMipWorker:updateHeurStatsInfeasObservations(fixingRate)
    local heur_stats = self.heur_stats
    heur_stats.infeasObservations = heur_stats.infeasObservations + fixingRate
    heur_stats.numInfeasObservations = heur_stats.numInfeasObservations + 1
end

function HighsMipWorker:updateHeurStatsSuccessObservations(fixingRate)
    local heur_stats = self.heur_stats
    heur_stats.successObservations = heur_stats.successObservations + fixingRate
    heur_stats.numSuccessObservations = heur_stats.numSuccessObservations + 1
end

-- int64_t& getHeurLpIterations(): the value of heur_stats.lp_iterations
function HighsMipWorker:getHeurLpIterations() return self.heur_stats.lp_iterations end

-- HighsInt& getHeurNumSuccessObservations(): the value of heur_stats.numSuccessObservations
function HighsMipWorker:getHeurNumSuccessObservations() return self.heur_stats.numSuccessObservations end

-- HighsInt& getHeurNumInfeasObservations(): the value of heur_stats.numInfeasObservations
function HighsMipWorker:getHeurNumInfeasObservations() return self.heur_stats.numInfeasObservations end

-- double& getHeurSuccessObservations(): the value of heur_stats.successObservations
function HighsMipWorker:getHeurSuccessObservations() return self.heur_stats.successObservations end

-- double& getHeurInfeasObservations(): the value of heur_stats.infeasObservations
function HighsMipWorker:getHeurInfeasObservations() return self.heur_stats.infeasObservations end

function HighsMipWorker:setHeurTerminationStatus(status) self.heur_stats.termination_status_ = status end

function HighsMipWorker:getHeurTerminationStatus() return self.heur_stats.termination_status_ end

function HighsMipWorker:terminatorTerminated()
    return self.heur_stats.termination_status_ ~= HighsModelStatus.kNotset
end

function HighsMipWorker:updateHeurStatsMaxSubMipLevel(new_level)
    self.heur_stats.max_submip_level = math_max(new_level, self.heur_stats.max_submip_level)
end

-- void getHeurStatsValues(int64_t& total_repair_lp, ..., HighsModelStatus& termination_status) const:
-- returns the ten values in the order of the parameters
function HighsMipWorker:getHeurStatsValues()
    local heur_stats = self.heur_stats
    return heur_stats.total_repair_lp, heur_stats.total_repair_lp_feasible, heur_stats.total_repair_lp_iterations,
        heur_stats.lp_iterations, heur_stats.successObservations, heur_stats.numSuccessObservations,
        heur_stats.infeasObservations, heur_stats.numInfeasObservations, heur_stats.max_submip_level,
        heur_stats.termination_status_
end

function HighsMipWorker:resetHeurStats()
    local heur_stats = self.heur_stats
    heur_stats.total_repair_lp = 0
    heur_stats.total_repair_lp_feasible = 0
    heur_stats.total_repair_lp_iterations = 0
    heur_stats.lp_iterations = 0
    heur_stats.max_submip_level = 0
    heur_stats.termination_status_ = HighsModelStatus.kNotset
    heur_stats.successObservations = 0
    heur_stats.numSuccessObservations = 0
    heur_stats.infeasObservations = 0
    heur_stats.numInfeasObservations = 0
end
