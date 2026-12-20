-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/restart.cc and restart.hpp, HiGHS 1.16.0. MIT licence.
--
-- The restart scheme of HiPDLP: H.RestartInfo and H.RestartScheme.
--   RestartInfo.new(should_restart, restart_to_average) (no arguments: false, true)
-- passParams, passLogOptions, passDebugPdlpLogFile and passDebugPdlpData keep
-- what they are given (a pointer in C++: the table itself). The debug log
-- file is never open (PDLP_DEBUG_LOG is 0).
local H = LibILP.highs

local math_sqrt = math.sqrt

local RestartInfo = {}
RestartInfo.__index = RestartInfo
H.RestartInfo = RestartInfo

function RestartInfo.new(should_restart_, restart_to_average_)
    if should_restart_ == nil then
        -- RestartInfo() = default
        return setmetatable({ should_restart = false, restart_to_average = true }, RestartInfo)
    end
    return setmetatable({ should_restart = should_restart_, restart_to_average = restart_to_average_ }, RestartInfo)
end

local RestartScheme = {}
RestartScheme.__index = RestartScheme
H.RestartScheme = RestartScheme

function RestartScheme.new()
    return setmetatable({
        last_restart_iter_ = 0,
        primal_feas_last_restart_ = 0.0,
        dual_feas_last_restart_ = 0.0,
        duality_gap_last_restart_ = 0.0,
        params_ = nil,
        log_options_ = nil,
        debug_pdlp_log_file_ = nil,
        debug_pdlp_data_ = nil,
        strategy_ = H.RestartStrategy.NO_RESTART,
        fixed_restart_interval_ = 100,
        beta_ = 0, -- uninitialised in C++
        primal_feas_last_candidate_ = 0.0,
        dual_feas_last_candidate_ = 0.0,
        duality_gap_last_candidate_ = 0.0,
        sufficient_decay_factor_ = 0.2,
        necessary_decay_factor_ = 0.8,
        artificial_restart_threshold_ = 0.36,
    }, RestartScheme)
end

function RestartScheme:getLastRestartIter() return self.last_restart_iter_ end
function RestartScheme:passParams(params) self.params_ = params end
function RestartScheme:passLogOptions(log_options) self.log_options_ = log_options end
function RestartScheme:passDebugPdlpLogFile(debug_pdlp_log_file) self.debug_pdlp_log_file_ = debug_pdlp_log_file end
function RestartScheme:passDebugPdlpData(debug_pdlp_data) self.debug_pdlp_data_ = debug_pdlp_data end
function RestartScheme:getBeta() return self.beta_ end
function RestartScheme:updateBeta(beta)
    self.beta_ = beta
    self.params_.omega = math_sqrt(beta)
end
function RestartScheme:setLastRestartIter(iter) self.last_restart_iter_ = iter end
function RestartScheme:getSufficientDecayFactor() return self.sufficient_decay_factor_ end
function RestartScheme:getNecessaryDecayFactor() return self.necessary_decay_factor_ end
function RestartScheme:getArtificialRestartThreshold() return self.artificial_restart_threshold_ end

-- Helper function to compute the score (static in the original)
local function compute_score(beta, primal_feas, dual_feas, duality_gap)
    return math_sqrt(beta * primal_feas * primal_feas + dual_feas * dual_feas / beta + duality_gap * duality_gap)
end

-- Initializes the restart scheme with parameters and initial results
function RestartScheme:initialize(results)
    self.strategy_ = self.params_.restart_strategy
    self.fixed_restart_interval_ = self.params_.fixed_restart_interval
    self.last_restart_iter_ = 0

    -- Stepsize ratio,
    --  β = dBeta = dDualStep / dPrimalStep,
    --    in the paper, primal weight is the ω:
    --    ω = √β
    self.beta_ = self.params_.omega * self.params_.omega
end

function RestartScheme:check(current_iter, current_results, average_results)
    if self.strategy_ ~= H.RestartStrategy.ADAPTIVE_RESTART then
        if self.strategy_ == H.RestartStrategy.FIXED_RESTART and
            current_iter - self.last_restart_iter_ >= self.fixed_restart_interval_ then
            return RestartInfo.new(true, true)
        end
        return RestartInfo.new(false, false)
    end

    -- Base Case: First check after a restart. Initialize state and exit.
    if current_iter == self.last_restart_iter_ then
        self.primal_feas_last_restart_ = current_results.primal_feasibility
        self.dual_feas_last_restart_ = current_results.dual_feasibility
        self.duality_gap_last_restart_ = current_results.duality_gap

        self.primal_feas_last_candidate_ = current_results.primal_feasibility
        self.dual_feas_last_candidate_ = current_results.dual_feasibility
        self.duality_gap_last_candidate_ = current_results.duality_gap

        return RestartInfo.new(false, false)
    end

    -- 1. Calculate scores and determine the best candidate
    local mu_current = compute_score(self.beta_, current_results.primal_feasibility,
        current_results.dual_feasibility, current_results.duality_gap)
    local mu_average = compute_score(self.beta_, average_results.primal_feasibility,
        average_results.dual_feasibility, average_results.duality_gap)
    local candidate_score
    local restart_to_average = false
    if mu_current < mu_average then
        candidate_score = mu_current
        restart_to_average = false
    else
        candidate_score = mu_average
        restart_to_average = true
    end

    -- 2. Check the three restart conditions in order
    local should_restart = false

    if (current_iter - self.last_restart_iter_) >= self.artificial_restart_threshold_ * current_iter then
        -- Condition 1: Artificial Restart
        should_restart = true
    else
        local mu_last_restart = compute_score(self.beta_, self.primal_feas_last_restart_,
            self.dual_feas_last_restart_, self.duality_gap_last_restart_)

        if candidate_score < self.sufficient_decay_factor_ * mu_last_restart then
            -- Condition 2: Sufficient Decay
            should_restart = true
        else
            local mu_last_candidate = compute_score(self.beta_, self.primal_feas_last_candidate_,
                self.dual_feas_last_candidate_, self.duality_gap_last_candidate_)

            if candidate_score < self.necessary_decay_factor_ * mu_last_restart and
                candidate_score > mu_last_candidate then
                -- Condition 3: Necessary Decay
                should_restart = true
            end
        end
    end

    -- 3. ALWAYS update the "last candidate" metrics for the next check
    if restart_to_average then
        self.primal_feas_last_candidate_ = average_results.primal_feasibility
        self.dual_feas_last_candidate_ = average_results.dual_feasibility
        self.duality_gap_last_candidate_ = average_results.duality_gap
    else
        self.primal_feas_last_candidate_ = current_results.primal_feasibility
        self.dual_feas_last_candidate_ = current_results.dual_feasibility
        self.duality_gap_last_candidate_ = current_results.duality_gap
    end
    return RestartInfo.new(should_restart, restart_to_average)
end
