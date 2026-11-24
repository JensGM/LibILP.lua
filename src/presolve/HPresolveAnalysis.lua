-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveAnalysis.cpp and HPresolveAnalysis.h, HiGHS 1.16.0. MIT licence.
--
-- Also holds, as HPresolveAnalysis.cpp does, HighsPresolveLog:clear() (the
-- struct is declared in lp_data/HStruct.lua).
--
-- Calling conventions of this file:
--   * setup(model, options, numDeletedRows, numDeletedCols): C++ keeps
--     pointers to HPresolve's two counters and reads them whenever a rule log
--     starts or stops. Lua has no pointer to a number, so each of the two is
--     given as a function returning the current count
--     (function() return presolve.numDeletedRows end); *numDeletedRows is
--     numDeletedRows().
--     The timer argument is left out (PORTING.md: timers are not passed).
--   * Timing (setupPresolveTime, presolveTimerStart/Stop, reportPresolveTimer,
--     presolve_clocks_) is dropped: analyse_presolve_time_ stays false, as
--     PresolveTimer.h is not ported.
--   * The printf calls of the debugging reports are dropped (no output);
--     highsLogUser of analysePresolveRuleLog is kept.
local H = LibILP.highs

local vecResize = H.vecResize

local HPresolveAnalysis = {}
HPresolveAnalysis.__index = HPresolveAnalysis
H.HPresolveAnalysis = HPresolveAnalysis

function HPresolveAnalysis.new()
    return setmetatable({
        timer_ = nil,
        model = nil,
        options = nil,
        numDeletedRows = nil,
        numDeletedCols = nil,

        -- store original problem sizes for reference
        original_num_col_ = 0,
        original_num_row_ = 0,

        allow_logging_ = false,
        logging_on_ = false,
        called_analyse_presolve_rule_log_ = false,

        log_rule_type_ = H.kPresolveRuleIllegal,
        num_deleted_rows0_ = 0,
        num_deleted_cols0_ = 0,
        presolve_log_ = H.HighsPresolveLog.new(),

        presolve_clocks_ = nil,
        analyse_presolve_time_ = false,
    }, HPresolveAnalysis)
end

-- *numDeletedRows and *numDeletedCols
local function numDeletedRows(self) return self.numDeletedRows() end

local function numDeletedCols(self) return self.numDeletedCols() end

function HPresolveAnalysis:setup(model_, options_, numDeletedRows_, numDeletedCols_)
    self.model = model_
    self.options = options_
    self.numDeletedRows = numDeletedRows_
    self.numDeletedCols = numDeletedCols_

    self.timer_ = nil
    local lp_presolve = not model_:isMip() or options_.solve_relaxation
    -- kHighsAnalysisLevelPresolveTime & options->highs_analysis_level && lp_presolve:
    -- the clocks of PresolveTimer.h are not ported, so presolve time is never analysed
    self.analyse_presolve_time_ = false

    -- Allow logging if option is set and LP presolve is being used
    self.allow_logging_ = options_.presolve_rule_logging and lp_presolve and true or false
    -- NB logging_on_ is also used to determine whether logging has
    -- started to prevent double-accounting. Specifically,
    --
    -- * If allow_logging_ is false, then startPresolveRuleLog is never called
    --
    -- * If allow_logging_ is true, then startPresolveRuleLog will be
    --   called at some point, and within startPresolveRuleLog,
    --   allow_logging_ is set to false. Hence, it's never called again -
    --   which would lead to double-accounting. When stopPresolveRuleLog
    --   is called - and this is done by saving the value of allow_logging_
    --   before a posible call to startPresolveRuleLog - allow_logging_
    --   is set to true
    --
    -- Since all reductions are logged, logging_on_ must be false in all
    -- calls to markRowDeleted and markColDeleted

    self.logging_on_ = self.allow_logging_
    self.called_analyse_presolve_rule_log_ = false
    self.log_rule_type_ = H.kPresolveRuleIllegal
    self:resetNumDeleted()
    self.presolve_log_:clear()
    self.original_num_col_ = self.model.num_col_
    self.original_num_row_ = self.model.num_row_
end

function HPresolveAnalysis:setupPresolveTime(options)
    -- (timing is not ported)
end

function H.HighsPresolveLog:clear()
    local kPresolveRuleCount = H.kPresolveRuleCount
    vecResize(self.rule, kPresolveRuleCount)
    for rule_type = 0, kPresolveRuleCount - 1 do
        local rule = self.rule[rule_type]
        if type(rule) ~= "table" then
            rule = H.HighsPresolveRuleLog.new()
            self.rule[rule_type] = rule
        end
        rule.call = 0
        rule.col_removed = 0
        rule.row_removed = 0
    end
end

function HPresolveAnalysis:resetNumDeleted()
    self.num_deleted_rows0_ = 0
    self.num_deleted_cols0_ = 0
end

function HPresolveAnalysis:startPresolveRuleLog(rule_type)
    -- Prevent any future calls to "start" until logging is on again
    self.logging_on_ = false
    local rule = self.presolve_log_.rule[rule_type]
    rule.call = rule.call + 1
    -- Check that stop has been called since the last start
    self.log_rule_type_ = rule_type
    -- Check that no un-logged reductions have been performed
    -- (the report of a mismatch is dropped, as are the asserts)
    self.num_deleted_rows0_ = numDeletedRows(self)
    self.num_deleted_cols0_ = numDeletedCols(self)
end

function HPresolveAnalysis:stopPresolveRuleLog(rule_type)
    if rule_type == nil then rule_type = -1 end
    if rule_type < 0 then
        -- Calling from HPRESOLVE_CHECKED_CALL, so return if no logging is
        -- currently being performed (indicated by log_rule_type_ ==
        -- kPresolveRuleIllegal)
        if self.log_rule_type_ == H.kPresolveRuleIllegal then return end
        -- The trick of setting logging_on_ to be true before calling
        -- stopPresolveRuleLog (so that start/stop calls are paired in a
        -- method) won't have been done, so do it here
        self.logging_on_ = true
    end
    local use_rule_type = rule_type >= 0 and rule_type or self.log_rule_type_
    local num_removed_row = numDeletedRows(self) - self.num_deleted_rows0_
    local num_removed_col = numDeletedCols(self) - self.num_deleted_cols0_
    local rule = self.presolve_log_.rule[use_rule_type]
    rule.col_removed = rule.col_removed + num_removed_col
    rule.row_removed = rule.row_removed + num_removed_row

    -- Set the rule type to be illegal to indicate that stop has been
    -- called, and update the record of num_deleted_rows/cols
    self.log_rule_type_ = H.kPresolveRuleIllegal
    self.num_deleted_rows0_ = numDeletedRows(self)
    self.num_deleted_cols0_ = numDeletedCols(self)
end

function HPresolveAnalysis:analysePresolveRuleLog(report)
    report = report or false
    if not self.allow_logging_ then return true end
    if self.called_analyse_presolve_rule_log_ then return true end
    if report then self.called_analyse_presolve_rule_log_ = true end
    local log_options = self.options.log_options
    local presolve_log_ = self.presolve_log_
    local kPresolveRuleMin, kPresolveRuleCount = H.kPresolveRuleMin, H.kPresolveRuleCount
    local kPresolveRuleInitialSweep = H.kPresolveRuleInitialSweep
    local kInfo = H.HighsLogType.kInfo
    local sum_removed_row = 0
    local sum_removed_col = 0
    for rule_type = kPresolveRuleMin, kPresolveRuleCount - 1 do
        sum_removed_row = sum_removed_row + presolve_log_.rule[rule_type].row_removed
        sum_removed_col = sum_removed_col + presolve_log_.rule[rule_type].col_removed
    end
    if report and sum_removed_row + sum_removed_col ~= 0 then
        local rule = "-------------------------------------------------------"
        H.highsLogUser(log_options, kInfo, "%s\n", rule)
        H.highsLogUser(log_options, kInfo, "%-25s      Rows      Cols     Calls\n", "Presolve rule removed")
        H.highsLogUser(log_options, kInfo, "%s\n", rule)
        for k = kPresolveRuleMin, kPresolveRuleCount - 1 do
            local rule_type = k
            -- Hack so that initial logging is of initial sweep
            if k == 0 then
                rule_type = kPresolveRuleInitialSweep
            elseif k <= kPresolveRuleInitialSweep then
                rule_type = k - 1
            else
                rule_type = k
            end
            local log = presolve_log_.rule[rule_type]
            if log.call ~= 0 or log.row_removed ~= 0 or log.col_removed ~= 0 then
                H.highsLogUser(log_options, kInfo, "%-25s %9d %9d %9d\n", H.utilPresolveRuleTypeToString(rule_type),
                    log.row_removed, log.col_removed, log.call)
            end
        end
        H.highsLogUser(log_options, kInfo, "%s\n", rule)
        H.highsLogUser(log_options, kInfo, "%-25s %9d %9d\n", "Total reductions", sum_removed_row, sum_removed_col)
        H.highsLogUser(log_options, kInfo, "%s\n", rule)
        H.highsLogUser(log_options, kInfo, "%-25s %9d %9d\n", "Original  model", self.original_num_row_,
            self.original_num_col_)
        H.highsLogUser(log_options, kInfo, "%-25s %9d %9d\n", "Presolved model",
            self.original_num_row_ - sum_removed_row, self.original_num_col_ - sum_removed_col)
        H.highsLogUser(log_options, kInfo, "%s\n", rule)
    end
    if self.original_num_row_ == self.model.num_row_ and self.original_num_col_ == self.model.num_col_ then
        -- (the highsLogDev reports are dropped)
        if sum_removed_row ~= numDeletedRows(self) then return false end
        if sum_removed_col ~= numDeletedCols(self) then return false end
    end
    return true
end

-- Timing is not ported: analyse_presolve_time_ is false, so these return at once
function HPresolveAnalysis:presolveTimerStart(presolve_clock)
    if not self.analyse_presolve_time_ then return end
end

function HPresolveAnalysis:presolveTimerStop(presolve_clock)
    if not self.analyse_presolve_time_ then return end
end

function HPresolveAnalysis:reportPresolveTimer()
    if not self.analyse_presolve_time_ then return end
end

-- Clock interface for HighsClockScope
function HPresolveAnalysis:start(presolve_clock) self:presolveTimerStart(presolve_clock) end

function HPresolveAnalysis:stop(presolve_clock) self:presolveTimerStop(presolve_clock) end

-- presolveReductionTypeToString is declared in HPresolveAnalysis.h and
-- defined nowhere in HiGHS
function HPresolveAnalysis:presolveReductionTypeToString(reduction_type)
    H.notPorted("HPresolveAnalysis::presolveReductionTypeToString (not defined in HiGHS)")
end
