-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HStruct.h, HiGHS 1.16.0. MIT licence.
--
-- Each struct is a class table in H with new(): H.HighsSolution.new(). The
-- fields have HiGHS's names and defaults; a field the C++ leaves uninitialised
-- starts at 0, false or an empty vector. The methods HStruct.h only declares
-- are defined, as in HiGHS, by the file that holds their C++ definition:
--
--   HighsSolution, HighsBasis, HighsObjectiveSolution   lp_data/HighsSolution
--   RefactorInfo                                        util/HFactor (HFactorRefactor.cpp)
--   HighsLpMods, HighsNameHash                          lp_data/HighsLp
--   HessianOracle                                       model/HighsHessian
--   HighsPresolveLog                                    presolve/HPresolveAnalysis
--   HighsIllConditioning, HighsLinearObjective,
--   HighsProfiling                                      lp_data/HighsInterface
--   HighsUserScaleData                                  lp_data/HighsLpUtils
--   HighsSimplexStats                                   simplex/HEkk
--
-- (they add `function H.HighsSolution:clear() ... end` and so on).
local H = LibILP.highs

local vec = H.vec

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

struct("HighsSolution", function(self)
    self.value_valid = false
    self.dual_valid = false
    self.col_value = vec()
    self.col_dual = vec()
    self.row_value = vec()
    self.row_dual = vec()
end)

struct("HighsObjectiveSolution", function(self)
    self.objective = 0
    self.col_value = vec()
end)

struct("RefactorInfo", function(self)
    self.use = false
    self.pivot_row = vec()
    self.pivot_var = vec()
    self.pivot_type = vec()
    self.build_synthetic_tick = 0
end)

-- Unused, but retained since there is a const reference to this in a
-- deprecated method
struct("HotStart", function(self)
    self.valid = false
    self.refactor_info = H.RefactorInfo.new()
    self.nonbasicMove = vec()
end)

struct("HighsBasis", function(self)
    -- Logical flags for a HiGHS basis:
    --
    -- valid: has been factored by HiGHS
    --
    -- alien: a basis that's been set externally, so cannot be assumed
    -- to even have the right number of basic and nonbasic variables
    --
    -- useful: a basis that may be useful
    --
    -- Need useful since, by default, a basis is alien but not useful
    self.valid = false
    self.alien = true
    self.useful = false
    self.was_alien = true
    self.debug_id = -1
    self.debug_update_count = -1
    self.debug_origin_name = "None"
    self.col_status = vec()
    self.row_status = vec()
end)

struct("HighsScale", function(self)
    self.strategy = 0
    self.has_scaling = false
    self.num_col = 0
    self.num_row = 0
    self.cost = 0
    self.col = vec()
    self.row = vec()
end)

struct("HighsLpMods", function(self)
    -- Semi-variables with zero lower bound that are treated as non-semi
    self.save_non_semi_variable_index = vec()

    -- Semi-variables with inconsistent bounds that are fixed at zero
    self.save_inconsistent_semi_variable_index = vec()
    self.save_inconsistent_semi_variable_lower_bound_value = vec()
    self.save_inconsistent_semi_variable_upper_bound_value = vec()
    self.save_inconsistent_semi_variable_type = vec()

    -- Semi-variables whose lower bound is ignored when solving the
    -- relaxation
    self.save_relaxed_semi_variable_lower_bound_index = vec()
    self.save_relaxed_semi_variable_lower_bound_value = vec()

    -- Semi-variables whose upper bound is too large to be used as a
    -- big-M when converting them to an integer variables plus an
    -- integer/continuous variables as appropriate
    self.save_tightened_semi_variable_upper_bound_index = vec()
    self.save_tightened_semi_variable_upper_bound_value = vec()

    -- Variables with infinite costs that are fixed during solve
    self.save_inf_cost_variable_index = vec()
    self.save_inf_cost_variable_cost = vec()
    self.save_inf_cost_variable_lower = vec()
    self.save_inf_cost_variable_upper = vec()
end)

-- std::unordered_map<std::string, int> name2index is a plain Lua table from
-- name to index: name2index[name] is nil where the C++ find() gives end().
-- Its number of entries is kept in num_name_, so that size() is constant
-- time as in C++: every method that adds a name or erases one (form,
-- hasDuplicate, addNameFindsDuplicate, updateFindsDuplicate in
-- lp_data/HighsLp.lua, clear here) keeps it up to date; whoever replaces
-- name2index directly must call clear() instead.
local HighsNameHash = struct("HighsNameHash", function(self)
    self.name2index = {}
    self.num_name_ = 0
end)

function HighsNameHash:size() return self.num_name_ end

function HighsNameHash:clear()
    self.name2index = {}
    self.num_name_ = 0
end

struct("HighsPresolveRuleLog", function(self)
    self.call = 0
    self.col_removed = 0
    self.row_removed = 0
end)

struct("HighsPresolveLog", function(self)
    self.rule = vec()
end)

struct("HighsIllConditioningRecord", function(self)
    self.index = 0
    self.multiplier = 0
end)

struct("HighsIllConditioning", function(self)
    self.record = vec()
end)

struct("HighsLinearObjective", function(self)
    self.weight = 0
    self.offset = 0
    self.coefficients = vec()
    self.abs_tolerance = -1
    self.rel_tolerance = -1
    self.priority = 0
end)

struct("HighsProfilingRecord", function(self)
    self.num_call = vec()
    self.run_time = vec()
    self.start_time = vec()
end)

-- Timers are not ported (PORTING.md, "No output"): the fields are kept, timer is nil.
struct("HighsProfiling", function(self)
    self.timer = nil
    self.multi_threaded = true
    self.model_name_ = ""
    self.sub_solver_ = false
    self.mip_ = false
    self.num_profiling_clock_ = -1
    self.name = vec()
    -- These vectors are over threads
    self.submip = vec()
    self.record = vec()
    self.submip_record = vec()
    self.initialized = false
end)

struct("HighsSimplexStats", function(self)
    self.valid = false
    self.iteration_count = 0
    self.num_invert = 0
    self.last_invert_num_el = 0
    self.last_factored_basis_num_el = 0
    self.col_aq_density = 0
    self.row_ep_density = 0
    self.row_ap_density = 0
    self.row_DSE_density = 0
end)

struct("HighsUserScaleData", function(self)
    self.user_objective_scale = 0
    self.user_bound_scale = 0
    self.infinite_cost = 0
    self.infinite_bound = 0
    self.small_matrix_value = 0
    self.large_matrix_value = 0
    self.num_infinite_costs = 0
    self.num_infinite_hessian_values = 0
    self.num_infinite_col_bounds = 0
    self.num_infinite_row_bounds = 0
    self.num_small_matrix_values = 0
    self.num_large_matrix_values = 0
    self.suggested_user_objective_scale = 0
    self.suggested_user_bound_scale = 0
    self.applied = false
end)

-- Oracle to obtain values of Q' = multiplier_*Q + shift_*I and form
-- products with Q', by calling a user-supplied function (call_) to
-- form products with Q and then apply any non-trivial multiplier_
-- or shift_
--
-- HighsHessianFunctionType in Lua is
--
--   status, hessian_x_num_entries =
--       call_(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
--
-- where the vectors are zero-based tables (or nil where the C++ passes
-- nullptr), x_num_entries is a number or nil, and hessian_x_num_entries, an
-- out-parameter in C++, is the second return value. See model/HighsHessian.lua.
local HessianOracle = struct("HessianOracle", function(self)
    self.dim_ = 0
    self.multiplier_ = 1.0 -- Minimize
    self.shift_ = 0.0 -- No regularization
    self.call_ = nil
    self.data_ = nil
end)

function HessianOracle:isValid() return self:hasProductCall() end

struct("StatusString", function(self)
    self.full_ = ""
    self.s2_ = ""
end)
