-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsCallback.cpp and HighsCallback.h, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--   HighsCallbackFunctionType     function(callback_type, message, data_out, data_in, user_callback_data)
--   H.HighsCallback.new(highs)    highs may be nil
--   data_in:setSolution(num_entries, value)            the two overloads are told apart by the number
--   data_in:setSolution(num_entries, index, value)     of arguments; index may be nil
--   data_out:HighsCallbackDataOut()     operator HighsCallbackDataOut() const
--   data_in:HighsCallbackDataIn()       operator HighsCallbackDataIn() const
--   data_in:assign(c_data_in)           HighsCallbackInput operator=(const HighsCallbackDataIn&)
--
-- Read from other packages when called, not when loaded: the `Highs` class
-- (H.Highs, lp_data/Highs) by HighsCallbackInput:repairSolution, and
-- assessUserColValues and assignUserColValues of lp_data/HighsLpUtils.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsLogType = H.HighsLogType
local HighsVarType = H.HighsVarType
local HighsModelStatus = H.HighsModelStatus
local kHighsInf, kHighsUndefined = H.kHighsInf, H.kHighsUndefined
local vec, vecAssign, vecClear = H.vec, H.vecAssign, H.vecClear
local setmetatable, select, math_floor = setmetatable, select, math.floor

local function enum(name, values)
    H[name] = values
    for key, value in pairs(values) do H[key] = value end
end

enum("ExternalMipSolutionQueryOrigin", {
    kExternalMipSolutionQueryOriginAfterSetup = 0,
    kExternalMipSolutionQueryOriginBeforeDive = 1,
    kExternalMipSolutionQueryOriginEvaluateRootNode0 = 2,
    kExternalMipSolutionQueryOriginEvaluateRootNode1 = 3,
    kExternalMipSolutionQueryOriginEvaluateRootNode2 = 4,
    kExternalMipSolutionQueryOriginEvaluateRootNode3 = 5,
    kExternalMipSolutionQueryOriginEvaluateRootNode4 = 6,
})

-- Struct to handle callback output data
local HighsCallbackOutput = {}
HighsCallbackOutput.__index = HighsCallbackOutput
H.HighsCallbackOutput = HighsCallbackOutput

function HighsCallbackOutput.new()
    return setmetatable({
        highs = nil,
        log_type = HighsLogType.kInfo,
        running_time = 0,
        simplex_iteration_count = 0,
        ipm_iteration_count = 0,
        pdlp_iteration_count = 0,
        qpasm_iteration_count = 0,
        objective_function_value = 0,
        mip_node_count = 0,
        mip_total_lp_iterations = 0,
        mip_primal_bound = 0,
        mip_dual_bound = 0,
        mip_gap = 0,
        mip_solution = vec(),
        cutpool_num_col = 0,
        cutpool_num_cut = 0,
        cutpool_start = vec(),
        cutpool_index = vec(),
        cutpool_value = vec(),
        cutpool_lower = vec(),
        cutpool_upper = vec(),
        qp_solution = vec(),
        external_solution_query_origin = H.kExternalMipSolutionQueryOriginAfterSetup,
    }, HighsCallbackOutput)
end

local HighsCallbackInput = {}
HighsCallbackInput.__index = HighsCallbackInput
H.HighsCallbackInput = HighsCallbackInput

function HighsCallbackInput.new()
    return setmetatable({
        highs = nil,
        user_interrupt = false,
        user_has_solution = false,
        user_solution = vec(),
    }, HighsCallbackInput)
end

local HighsCallback = {}
HighsCallback.__index = HighsCallback
H.HighsCallback = HighsCallback

function HighsCallback.new(highs)
    local self = setmetatable({
        -- Function pointers cannot be used for Pybind11, so use std::function
        user_callback = nil,
        c_callback = nil,
        user_callback_data = nil,
        highs = highs,
        active = vec(),
        data_out = HighsCallbackOutput.new(),
        data_in = HighsCallbackInput.new(),
    }, HighsCallback)
    self.data_out.highs = highs
    self.data_in.highs = highs
    self:clear()
    return self
end

function HighsCallback:clearHighsCallbackOutput()
    local data_out = self.data_out
    data_out.log_type = HighsLogType.kInfo
    data_out.running_time = -1
    data_out.simplex_iteration_count = -1
    data_out.ipm_iteration_count = -1
    data_out.pdlp_iteration_count = -1
    data_out.qpasm_iteration_count = -1
    data_out.objective_function_value = -kHighsInf
    data_out.mip_node_count = -1
    data_out.mip_primal_bound = kHighsInf
    data_out.mip_dual_bound = -kHighsInf
    data_out.mip_gap = -1
    vecClear(data_out.mip_solution)
    vecClear(data_out.cutpool_start)
    vecClear(data_out.cutpool_index)
    vecClear(data_out.cutpool_value)
    vecClear(data_out.cutpool_lower)
    vecClear(data_out.cutpool_upper)
    vecClear(data_out.qp_solution)
    data_out.external_solution_query_origin = H.kExternalMipSolutionQueryOriginAfterSetup
end

function HighsCallback:clearHighsCallbackInput()
    local highs = self.highs
    local num_col = highs ~= nil and highs:getNumCol() or 0
    -- make sure buffer size is correct and reset the contents if previously used
    if self.data_in.user_has_solution or num_col ~= self.data_in.user_solution.n then
        vecAssign(self.data_in.user_solution, num_col, kHighsUndefined)
    end
    self.data_in.user_interrupt = false
    self.data_in.user_has_solution = false
end

function HighsCallback:clear()
    self.user_callback = nil
    self.user_callback_data = nil
    vecAssign(self.active, H.kNumCallbackType, false)
    self:clearHighsCallbackOutput()
    self:clearHighsCallbackInput()
end

function HighsCallback:callbackActive(callback_type)
    -- Check that callback function has been defined
    if not self.user_callback then return false end
    -- Check that callback_type is within range
    local callback_type_ok = callback_type >= H.kCallbackMin and callback_type <= H.kCallbackMax
    if not callback_type_ok then return false end
    -- Don't call callback if it is not active
    if not self.active[callback_type] then return false end
    return true
end

function HighsCallback:callbackAction(callback_type, message)
    if message == nil then message = "" end
    if not self:callbackActive(callback_type) then return false end
    self.user_callback(callback_type, message, self.data_out, self.data_in, self.user_callback_data)
    -- Assess any action
    local action = self.data_in.user_interrupt
    -- (the original asserts that there is no action for the callbacks that
    -- are not handled internally)
    return action
end

-- Conversions for C API

-- Return HighsCallbackDataOut (ie pointer-based) data structure from
-- HighsCallbackOutput
function HighsCallbackOutput:HighsCallbackDataOut()
    local data = H.HighsCallbackDataOut.new()
    data.cbdata = self
    data.log_type = self.log_type
    data.running_time = self.running_time
    data.simplex_iteration_count = self.simplex_iteration_count
    data.ipm_iteration_count = self.ipm_iteration_count
    data.pdlp_iteration_count = self.pdlp_iteration_count
    data.qpasm_iteration_count = self.qpasm_iteration_count
    data.objective_function_value = self.objective_function_value
    data.mip_node_count = self.mip_node_count
    data.mip_total_lp_iterations = self.mip_total_lp_iterations
    data.mip_primal_bound = self.mip_primal_bound
    data.mip_dual_bound = self.mip_dual_bound
    data.mip_gap = self.mip_gap
    data.mip_solution_size = self.mip_solution.n
    data.mip_solution = self.mip_solution.n ~= 0 and self.mip_solution or nil
    data.cutpool_num_col = self.cutpool_num_col
    data.cutpool_num_cut = self.cutpool_lower.n
    data.cutpool_num_nz = self.cutpool_value.n
    data.cutpool_start = self.cutpool_start.n ~= 0 and self.cutpool_start or nil
    data.cutpool_index = self.cutpool_index.n ~= 0 and self.cutpool_index or nil
    data.cutpool_value = self.cutpool_value.n ~= 0 and self.cutpool_value or nil
    data.cutpool_lower = self.cutpool_lower.n ~= 0 and self.cutpool_lower or nil
    data.cutpool_upper = self.cutpool_upper.n ~= 0 and self.cutpool_upper or nil
    data.qp_solution_size = self.qp_solution.n
    data.qp_solution = self.qp_solution.n ~= 0 and self.qp_solution or nil
    data.external_solution_query_origin = self.external_solution_query_origin
    return data
end

function HighsCallbackInput:HighsCallbackDataIn()
    local data = H.HighsCallbackDataIn.new()
    data.cbdata = self
    data.user_interrupt = self.user_interrupt and 1 or 0
    data.user_has_solution = self.user_has_solution and 1 or 0
    data.user_solution_size = self.user_solution.n
    data.user_solution = self.user_solution.n ~= 0 and self.user_solution or nil
    return data
end

-- we assume that user_solution.data() == data_in.user_solution
-- and that user_solution.size() == data_in.user_solution_size
function HighsCallbackInput:assign(data_in)
    self.user_interrupt = data_in.user_interrupt ~= 0
    self.user_has_solution = data_in.user_has_solution ~= 0
    return self
end

-- User provides a full solution:
--   HighsStatus setSolution(HighsInt num_entries, const double* value)
-- or a partial solution which, in a special case could - via the call from
-- setSolution(num_entries, value), or by a user - be a full solution
-- with/without index being nullptr:
--   HighsStatus setSolution(HighsInt num_entries, const HighsInt* index, const double* value)
function HighsCallbackInput:setSolution(num_entries, index, value, ...)
    if value == nil and select("#", ...) == 0 and index ~= nil then
        -- two arguments: (num_entries, value)
        value, index = index, nil
    end
    local highs = self.highs
    local lp = highs:getLp()
    local options = highs:getOptions()
    local return_status = H.assessUserColValues(lp, options, num_entries, index, value)
    if return_status ~= HighsStatus.kOk then return return_status end
    H.assignUserColValues(lp.num_col_, self.user_solution, num_entries, index, value)
    self.user_has_solution = true
    return HighsStatus.kOk
end

function HighsCallbackInput:repairSolution()
    local highs = self.highs
    if not self.user_has_solution then
        return HighsStatus.kError
    elseif self.user_solution.n ~= highs:getNumCol() then
        return HighsStatus.kError
    else
        -- naive approach to get/check feasible solution
        -- solve another MIP after fixing variables
        local user_solution = self.user_solution
        local clone = H.Highs.new()
        clone:setOptionValue("output_flag", false)
        clone:passModel(highs:getModel())
        local vtype = HighsVarType.kContinuous
        local tolerance = highs:getOptions().mip_feasibility_tolerance
        local _
        -- fix the variables
        for i = 0, user_solution.n - 1 do
            if user_solution[i] ~= kHighsUndefined then
                local value = user_solution[i]
                _, vtype = highs:getColIntegrality(i)
                if vtype == HighsVarType.kInteger then
                    -- check if the provided solution value is integerfeasible
                    if not H.HighsIntegers.isIntegral(value, tolerance) then
                        return HighsStatus.kError
                    else
                        -- since the variable is integral, round it to avoid numerical
                        -- issues (std::round: halves away from zero)
                        value = value < 0 and -math_floor(-value + 0.5) or math_floor(value + 0.5)
                    end
                end
                clone:changeColBounds(i, value, value)
            end
        end
        -- set callback to stop at first feasible solution
        local user_interrupt = false
        local mip_callback = function(callback_type, message, data_out, data_in, user_callback_data)
            if callback_type == H.kCallbackMipSolution then
                user_interrupt = true
            else
                data_in.user_interrupt = user_interrupt
            end
        end
        clone:setCallback(mip_callback)
        clone:startCallback(H.kCallbackMipSolution)
        clone:startCallback(H.kCallbackMipInterrupt)
        clone:startCallback(H.kCallbackSimplexInterrupt)
        clone:startCallback(H.kCallbackIpmInterrupt)
        clone:run()
        local status = clone:getModelStatus()
        -- check if the solution is feasible
        if status == HighsModelStatus.kOptimal or status == HighsModelStatus.kInterrupt then
            -- copy the solution (into the same vector, which the caller may hold)
            local col_value = clone:getSolution().col_value
            for i = 0, col_value.n - 1 do user_solution[i] = col_value[i] end
            user_solution.n = col_value.n
            self.user_has_solution = true
            return HighsStatus.kOk
        else
            self.user_has_solution = false
            return HighsStatus.kError
        end
    end
end
