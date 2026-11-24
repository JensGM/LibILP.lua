-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsCallbackStruct.h, HiGHS 1.16.0. MIT licence.
--
-- The plain structs HiGHS hands to a C-style callback (Highs:setCallbackC).
-- A pointer to an array is the vector itself, or nil for a null pointer (an
-- empty vector); `cbdata`, a void* cast of the C++ struct, is that table.
--
--   HighsCCallbackType           function(callback_type, message, data_out, data_in, user_callback_data)
--                                with a HighsCallbackDataOut and a HighsCallbackDataIn
--   HighsCHessianFunctionType    as HighsHessianFunctionType (see model/HighsHessian.lua)
local H = LibILP.highs

local function struct(name, init)
    local class = {}
    class.__index = class
    H[name] = class
    function class.new()
        local self = setmetatable({}, class)
        init(self)
        return self
    end
    return class
end

-- Struct to handle callback output data
struct("HighsCallbackDataOut", function(self)
    self.cbdata = nil -- cast of HighsCallbackOutput
    self.log_type = 0 -- cast of HighsLogType
    self.running_time = 0
    self.simplex_iteration_count = 0
    self.ipm_iteration_count = 0
    self.pdlp_iteration_count = 0
    self.qpasm_iteration_count = 0
    self.objective_function_value = 0
    self.mip_node_count = 0
    self.mip_total_lp_iterations = 0
    self.mip_primal_bound = 0
    self.mip_dual_bound = 0
    self.mip_gap = 0
    self.mip_solution = nil
    self.mip_solution_size = 0
    self.cutpool_num_col = 0
    self.cutpool_num_cut = 0
    self.cutpool_num_nz = 0
    self.cutpool_start = nil
    self.cutpool_index = nil
    self.cutpool_value = nil
    self.cutpool_lower = nil
    self.cutpool_upper = nil
    self.qp_solution = nil
    self.qp_solution_size = 0
    self.external_solution_query_origin = 0
end)

-- Some external packages (e.g., jump) currently assume that the first 2 fields
-- of this struct are interrupt and solution. Rearranging the struct may be a
-- breaking change.
struct("HighsCallbackDataIn", function(self)
    self.user_interrupt = 0
    self.user_solution = nil
    self.cbdata = nil -- cast of HighsCallbackInput (for internal use)
    self.user_has_solution = 0
    self.user_solution_size = 0
end)
