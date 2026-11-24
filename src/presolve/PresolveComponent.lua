-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/PresolveComponent.cpp and PresolveComponent.h, HiGHS 1.16.0. MIT licence.
--
-- Also holds the structs of util/HighsComponent.h that it derives from:
-- HighsComponentData, HighsComponentInfo, HighsComponentOptions.
--
-- Calling conventions of this file:
--   * init(lp [, mip]): the HighsTimer& argument of the original is left out
--     (PORTING.md: timers are not passed); HPresolve:setInput is called
--     without its timer too. The caller may set the field `timer` after
--     init (Highs:runPresolve sets its timer_), and run hands it to the
--     HPresolve's field `timer`, which its log lines read.
--   * getReducedProblem() and getPresolveLog() return the tables of data_,
--     which stay the same across clear(), init() and run() (live
--     references); data_.postSolveStack is replaced by clear(), as in C++.
local H = LibILP.highs

-- util/HighsComponent.h
local function component(name, init)
    local class = {}
    class.__index = class
    H[name] = class
    function class.new()
        local self = setmetatable({ is_valid = false }, class)
        if init then init(self) end
        return self
    end
    return class
end

component("HighsComponentData")
component("HighsComponentInfo")
component("HighsComponentOptions")

local PresolveComponentData = component("PresolveComponentData", function(self)
    self.reduced_lp_ = H.HighsLp.new()
    self.postSolveStack = H.HighsPostsolveStack.new()
    self.recovered_solution_ = H.HighsSolution.new()
    self.recovered_basis_ = H.HighsBasis.new()
    self.presolve_log_ = H.HighsPresolveLog.new()
end)

function PresolveComponentData:clear()
    self.is_valid = false

    self.postSolveStack = H.HighsPostsolveStack.new()

    self.reduced_lp_:clear()
    self.recovered_solution_:clear()
    self.recovered_basis_:clear()
end

-- HighsComponentInfo is a placeholder for details we want to query from outside
-- of HiGHS like execution information. Times are recorded at the end of
-- Highs::run()
component("PresolveComponentInfo", function(self)
    self.n_rows_removed = 0
    self.n_cols_removed = 0
    self.n_nnz_removed = 0

    self.presolve_time = 0
    self.postsolve_time = 0
end)

local PresolveComponent = {}
PresolveComponent.__index = PresolveComponent
H.PresolveComponent = PresolveComponent

function PresolveComponent.new()
    return setmetatable({
        info_ = H.PresolveComponentInfo.new(),
        data_ = H.PresolveComponentData.new(),
        options_ = nil,
        timer = nil,

        presolve_status_ = H.HighsPresolveStatus.kNotPresolved,
        postsolve_status_ = H.HighsPostsolveStatus.kNotPresolved,
    }, PresolveComponent)
end

function PresolveComponent:init(lp, mip)
    self.data_.postSolveStack:initializeIndexMaps(lp.num_row_, lp.num_col_)
    self.data_.reduced_lp_:assign(lp)
    self.timer = nil
    return H.HighsStatus.kOk
end

function PresolveComponent:run()
    if not (H.HPresolve and H.HPresolve.new) then H.notPorted("HPresolve") end
    for _, method in ipairs({ "setInput", "run", "getPresolveStatus", "failed", "getPresolveLog" }) do
        if not H.HPresolve[method] then H.notPorted("HPresolve::" .. method) end
    end
    local presolve = H.HPresolve.new()
    presolve:setInput(self.data_.reduced_lp_, self.options_, self.options_.presolve_reduction_limit)
    presolve.timer = self.timer
    presolve:run(self.data_.postSolveStack)
    self.presolve_status_ = presolve:getPresolveStatus()
    if not presolve:failed() then
        -- data_.presolve_log_ = presolve.getPresolveLog(): a copy, into the same table
        local log = presolve:getPresolveLog()
        local rules = H.vec()
        for k = 0, log.rule.n - 1 do
            local rule = H.HighsPresolveRuleLog.new()
            rule.call = log.rule[k].call
            rule.col_removed = log.rule[k].col_removed
            rule.row_removed = log.rule[k].row_removed
            H.vecPush(rules, rule)
        end
        self.data_.presolve_log_.rule = rules
    end
    return self.presolve_status_
end

function PresolveComponent:getReducedProblem() return self.data_.reduced_lp_ end

function PresolveComponent:getPresolveLog() return self.data_.presolve_log_ end

function PresolveComponent:clear() self.data_:clear() end

-- HighsComponent::getInfo, getData, getOptions
function PresolveComponent:getInfo() return self.info_ end

function PresolveComponent:getData() return self.data_ end

function PresolveComponent:getOptions()
    self.componentOptions_ = self.componentOptions_ or H.HighsComponentOptions.new()
    return self.componentOptions_
end

-- HighsStatus HighsComponent::run() and setOptions(options) are declared in
-- util/HighsComponent.h and defined nowhere in HiGHS (PresolveComponent::run
-- hides run).
function PresolveComponent:setOptions(options)
    H.notPorted("HighsComponent::setOptions (not defined in HiGHS)")
end
