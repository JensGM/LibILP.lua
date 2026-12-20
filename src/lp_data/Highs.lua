-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/Highs.h and highs/lp_data/Highs.cpp, HiGHS 1.16.0. MIT licence.
--
-- The class Highs, the interface of the solver: `local highs = H.Highs.new()`. The methods are in
-- the order of Highs.cpp, the ones that Highs.h defines inline standing where their neighbours of
-- Highs.cpp are. The private methods of the class that are defined in HighsInterface.cpp are in
-- lp_data/HighsInterface.lua, which loads after this file; until it has defined one, calling it
-- raises "not ported: Highs::<name>" (the list at the end of this file). The deprecated methods are
-- in lp_data/HighsDeprecated.lua.
--
-- Data members keep their names (model_, presolved_model_, options_, info_, solution_, basis_,
-- ekk_instance_, ...). Those that are structs are tables that are never replaced, only changed in
-- place, so that what getLp(), getModel(), getSolution(), getBasis(), getInfo(), getOptions(),
-- getRunData(), getPresolvedLp(), getPresolvedModel() and getPresolveLog() return stays live, as
-- a reference does in C++.
--
-- Members whose class is not ported yet are nil: timer_ (H.HighsTimer), ranging_ (H.HighsRanging),
-- iis_ (H.HighsIis), icrash_info_ (H.ICrashInfo) and presolve_ (H.PresolveComponent). Clearing or
-- invalidating a member that is not there does nothing; anything else that needs it raises
-- "not ported: <class>". Without a timer the run clock reads 0.
--
-- Calling conventions of this file (PORTING.md): a scalar that C++ returns through a reference or
-- a pointer is returned after the status, in the order of the parameters; an array that C++ fills
-- through a pointer stays an argument (nil for nullptr); a struct that a method only fills is
-- returned.
--
--   status, value = getOptionValue(option), getInfoValue(info), getRunDataValue(run_data)
--   status, type = getOptionType(option), getInfoType(info), getRunDataType(run_data)
--   status, name = getOptionName(index)
--   status, current_value, default_value = getBoolOptionValues(option), getStringOptionValues(option)
--   status, current_value, min_value, max_value, default_value = getIntOptionValues(option),
--                                                                getDoubleOptionValues(option)
--   status, valid, integral, feasible = assessPrimalSolution()
--   status, num_col, num_row, num_nz, offset = getStandardFormLp(cost, rhs, start, index, value)
--   status, lp = getFixedLp()
--   status, has_dual_ray = getDualRay(dual_ray_value), getDualRaySparse(row_ep_buffer)
--   status, has_dual_unboundedness_direction = getDualUnboundednessDirection(value)
--   status, has_primal_ray = getPrimalRay(primal_ray_value)
--   status, ranging = getRanging()
--   status, ill_conditioning = getIllConditioning(constraint [, method [, ill_conditioning_bound]])
--   status, suggested_objective_scale, suggested_bound_scale = getObjectiveBoundScaling()
--   status, iis = getIis()
--   status, dual_objective_value = getDualObjectiveValue()
--   status, row_num_nz = getBasisInverseRow(row, row_vector [, row_indices])
--   status, col_num_nz = getBasisInverseCol(col, col_vector [, col_indices])
--   status, solution_num_nz = getBasisSolve(rhs, solution_vector [, solution_indices])
--   status, solution_num_nz = getBasisTransposeSolve(rhs, solution_vector [, solution_indices])
--   status, row_num_nz = getReducedRow(row, row_vector [, row_indices [, pass_basis_inverse_row_vector]])
--   status, col_num_nz = getReducedColumn(col, col_vector [, col_indices])
--       (the number of nonzeros is counted only when the indices are asked for)
--   status, kappa = getKappa([exact [, report]])
--   status, sense = getObjectiveSense()
--   status, offset = getObjectiveOffset()
--   status, num_col, num_nz = getCols(..., cost, lower, upper, start, index, value)
--   status, num_row, num_nz = getRows(..., lower, upper, start, index, value)
--   status, name = getColName(col), getRowName(row), getColOrRowName(lp, is_col, index)
--   status, col = getColByName(name);   status, row = getRowByName(name)
--   status, integrality = getColIntegrality(col)
--   status, value = getCoeff(row, col)
--   status, file, file_type = openWriteFile(filename, method_name)
--
-- Overloads are one method, told apart by the Lua type or the number of the arguments:
--   setOptionValue(option, value)    a boolean, a string, or a number (a whole number or an
--                                    infinity is the HighsInt overload, any other the double one)
--   passModel(model) / (lp) / (num_col, num_row, num_nz, a_format, sense, offset, costs, ...) /
--       (num_col, num_row, a_num_nz, q_num_nz, a_format, q_format, sense, offset, costs, ...)
--       the last two by their seventh argument: costs, a vector or nil, or sense, a number
--   passHessian(hessian) / (dim, num_nz, format, start, index, value) /
--       (dim, oracleCall, oracle_data [, c_oracleCall])
--   postsolve(solution [, basis]);   setSolution(solution) / (num_entries, index, value)
--   setBasis() / (basis [, origin])
--   by range, by set and by mask: (from, to, ...) two numbers, (num_set_entries, set, ...) a number
--       and a vector, (mask, ...) a vector: getCols, getRows, deleteCols, deleteVars, deleteRows,
--       changeColsIntegrality, changeColsCost, changeColsBounds, changeRowsBounds
--   setCallback(user_callback [, user_callback_data]); the overload for a C callback is
--       setCallbackC(c_callback [, user_callback_data])
--   startCallback(callback_type), stopCallback(callback_type): int and HighsCallbackType are one
--   getModelStatus() / (scaled_model), the second being deprecated
--
-- What a method receives by value it copies (passModel, passHessian, setSolution, setBasis,
-- addLinearObjective, postsolve); what it returns by value is a copy (getRanging, getIis,
-- getFixedLp).
--
-- Functions of the files this one builds on are read from H when they are called, through `F`:
-- F.assessLp(lp, options) is H.assessLp(lp, options), and raises "not ported: assessLp" if there is
-- no such function yet. So a call that needs a part of HiGHS that is not ported (presolve, a solver,
-- ranging, IIS, ICrash, crossover, the pictures of a matrix) fails with the name of that part.
--
-- Differences from HiGHS in this file:
--   * optimizeModelTryCatch calls calledOptimizeModel directly, and calledOptimizeModel calls
--     callSolveQp directly: no solver code runs inside pcall, which a coroutine cannot yield across.
--   * There is no thread scheduler: initializeMultiThreading sets max_threads_ to 1 and does not
--     compare it with the option `threads`; resetThreadScheduler does nothing unless there is an
--     H.HighsTaskExecutor.
--   * The destructor, which closes the log file, has no counterpart: call closeLogFile().
--   * highsLogDev calls are dropped, highsLogUser calls are kept.
--   * The methods of HighsProfiling are in lp_data/HighsInterface.lua: until they are there, a run
--     raises "not ported: HighsProfiling::initialize".
--   * The debug functions of lp_data/HighsSolutionDebug and HighsInfoDebug (debugHighsSolution,
--     debugHighsBasisConsistent, debugPrimalSolutionRightSize, debugDualSolutionRightSize,
--     debugBasisRightSize, debugInfo) are read from H; while one is not ported, its first line
--     stands for it (kNotChecked below highs_debug_level kHighsDebugLevelCheap, the default), and
--     at a higher debug level the call raises "not ported: <name>".
--   * assert is dropped (PORTING.md), and with it the checks of returnFromOptimizeModel that are
--     asserts only; highsLogDev messages, and so the timing report of calledOptimizeModel, are dropped.
--   * There is no HighsTimer yet: the clocks of timer_ (run, solve, presolve, postsolve) read 0.
--   * getThirdPartyNotice gives the table of HighsExternalApi with no rows when there is no
--     H.HighsExternalApi: the port has no external dependencies.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsPresolveStatus = H.HighsPresolveStatus
local HighsPostsolveStatus = H.HighsPostsolveStatus
local HighsBasisStatus = H.HighsBasisStatus
local HighsDebugStatus = H.HighsDebugStatus
local HighsVarType = H.HighsVarType
local HighsLogType = H.HighsLogType
local HighsOptionType = H.HighsOptionType
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local HighsModel = H.HighsModel
local HighsLp = H.HighsLp
local HighsHessian = H.HighsHessian
local HighsSparseMatrix = H.HighsSparseMatrix
local HighsIndexCollection = H.HighsIndexCollection
local interpretCallStatus = H.interpretCallStatus
local create = H.create
local sortSetData = H.sortSetData
local doubleUserDataNotNull = H.doubleUserDataNotNull
local fractionality = H.fractionality
local kHighsInf = H.kHighsInf
local kHighsTiny = H.kHighsTiny
local kHighsUndefined = H.kHighsUndefined
local kHighsOffString, kHighsChooseString, kHighsOnString = H.kHighsOffString, H.kHighsChooseString, H.kHighsOnString
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecAssign,
    H.vecPush, H.vecClear, H.vecCopy
local band = bit.band
local type, setmetatable, pairs = type, setmetatable, pairs
local math_abs = math.abs
local stdmax = H.stdmax
local string_sub = string.sub

-- HConfig.h: the version of HiGHS that is ported, and the commit of the reference
H.HIGHS_VERSION_MAJOR = 1
H.HIGHS_VERSION_MINOR = 16
H.HIGHS_VERSION_PATCH = 0
H.HIGHS_GITHASH = "f3f113d"

-- A function of a file that loads after this one, or that is not written yet, by its name in H:
-- F.name(...) calls H.name(...), and raises "not ported: name" where there is none.
local F = setmetatable({}, {
    __index = function(_, name)
        local found = H[name]
        if found == nil then H.notPorted(name) end
        return found
    end,
})

-- A class of H by its name, to make an object of
local function class(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

-- A data member whose class is not ported yet is nil
local function optional(name)
    local found = H[name]
    if found == nil or found.new == nil then return nil end
    return found.new()
end

-- A data member that the code cannot do without: self.presolve_ is member(self, "presolve_",
-- "PresolveComponent")
local function member(self, field, class_name)
    local found = self[field]
    if found == nil then H.notPorted(class_name) end
    return found
end

-- timer_.start(i_clock), stop, read and running. The clock is left out for the run clock, as in
-- C++; a clock of a timer that is not there has no index.
local function timerStart(timer, i_clock)
    if timer then timer:start(i_clock) end
end

local function timerStop(timer, i_clock)
    if timer then timer:stop(i_clock) end
end

local function timerRead(timer, i_clock)
    if timer then return timer:read(i_clock) end
    return 0
end

local function timerRunning(timer, i_clock)
    if timer then return timer:running(i_clock) end
    return false
end

-- v.assign(p, p + n)
local function vecAssignRange(v, p, n)
    for index = 0, n - 1 do v[index] = p[index] end
    v.n = n
end

-- std::vector<T> to = from, where `to` is a table that others may hold
local function vecSet(to, from)
    local n = from.n
    for index = 0, n - 1 do to[index] = from[index] end
    to.n = n
end

-- std::vector<T> v{p, p + n}: a new vector with the first n entries of p
local function vecAssignRangeCopy(p, n)
    local v = { n = n }
    for index = 0, n - 1 do v[index] = p[index] end
    return v
end

-- A method of an object whose class is ported without it yet: profiling:initialize(...) is
-- method(profiling, "initialize", "HighsProfiling::initialize")(profiling, ...)
local function method(object, name, full_name)
    local found = object[name]
    if found == nil then H.notPorted(full_name) end
    return found
end

-- A debug function of lp_data/HighsSolutionDebug or HighsInfoDebug, by its name in H. Each of them
-- returns kNotChecked at once when options.highs_debug_level < kHighsDebugLevelCheap (the default):
-- that first line of theirs stands here while they are not ported, and at a higher debug level the
-- call raises "not ported: <name>".
local function debugCall(name, options, ...)
    local found = H[name]
    if found ~= nil then return found(...) end
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    H.notPorted(name)
end

-- to = std::move(from) for a struct: `to`, which stays the same table, takes over the members of
-- a temporary
local function moveStruct(to, from)
    for key, value in pairs(from) do to[key] = value end
end

-- to = from for a HighsModel that others may hold: its LP and its Hessian stay the same tables
local function assignModel(to, from)
    to.lp_:assign(from.lp_)
    to.hessian_:assign(from.hessian_)
end

-- const HighsLinearObjective copy = linear_objective
local function copyLinearObjective(linear_objective)
    local copy = H.HighsLinearObjective.new()
    copy.weight = linear_objective.weight
    copy.offset = linear_objective.offset
    copy.coefficients = vecCopy(linear_objective.coefficients)
    copy.abs_tolerance = linear_objective.abs_tolerance
    copy.rel_tolerance = linear_objective.rel_tolerance
    copy.priority = linear_objective.priority
    return copy
end

-- std::once_flag flag of Highs::logHeader
local log_header_flag = false

function H.highsVersion()
    return H.HIGHS_VERSION_MAJOR .. "." .. H.HIGHS_VERSION_MINOR .. "." .. H.HIGHS_VERSION_PATCH
end
function H.highsVersionMajor() return H.HIGHS_VERSION_MAJOR end
function H.highsVersionMinor() return H.HIGHS_VERSION_MINOR end
function H.highsVersionPatch() return H.HIGHS_VERSION_PATCH end
function H.highsGithash() return H.HIGHS_GITHASH end
function H.highsCompilationDate() return "deprecated" end

local Highs = {}
H.Highs = Highs
Highs.__index = Highs

-- Highs::Highs() : callback_(this) {}
function Highs.new()
    local self = setmetatable({
        solution_ = H.HighsSolution.new(),
        basis_ = H.HighsBasis.new(),
        icrash_info_ = optional("ICrashInfo"),

        model_ = HighsModel.new(),
        multi_linear_objective_ = vec(),

        presolved_model_ = HighsModel.new(),
        timer_ = optional("HighsTimer"),

        callback_ = nil,
        options_ = H.HighsOptions.new(),
        info_ = H.HighsInfo.new(),
        run_data_ = H.HighsRunData.new(),
        ranging_ = optional("HighsRanging"),
        iis_ = optional("HighsIis"),
        saved_objective_and_solution_ = vec(),

        model_presolve_status_ = HighsPresolveStatus.kNotPresolved,
        model_status_ = HighsModelStatus.kNotset,

        standard_form_valid_ = false,
        standard_form_offset_ = 0,
        standard_form_cost_ = vec(),
        standard_form_rhs_ = vec(),
        standard_form_matrix_ = HighsSparseMatrix.new(),

        ekk_instance_ = H.HEkk.new(),

        presolve_log_ = H.HighsPresolveLog.new(),

        profiling_ = nil,

        max_threads_ = 0,
        -- This is strictly for debugging. It's used to check whether
        -- returnFromOptimizeModel() was called after the previous call to
        -- Highs::optimizeModel() and, assuming that this is always done,
        -- it checks whether Highs::optimizeModel() is called recursively.
        called_return_from_optimize_model = true,
        debug_optimize_call_num_ = 0,

        presolve_ = optional("PresolveComponent"),
    }, Highs)
    self.callback_ = H.HighsCallback.new(self)
    return self
end

function Highs:version() return H.highsVersion() end

function Highs:versionMajor() return H.highsVersionMajor() end

function Highs:versionMinor() return H.highsVersionMinor() end

function Highs:versionPatch() return H.highsVersionPatch() end

function Highs:githash() return H.highsGithash() end

function Highs:getThirdPartyNotice()
    local HighsExternalApi = H.HighsExternalApi
    if HighsExternalApi then return HighsExternalApi.getThirdPartyNotice(H.HighsExtras.all) end
    -- HighsExternalApi::getThirdPartyNotice<HighsExtras::all>() where no feature is available
    local headers = vec("key", "name", "version", "license")
    local table = class("HighsTextTable").new(headers)
    -- table.sortRows<0>(): sort by key for consistent ordering (there are no rows to sort)
    return "Third-party components:\n\n" .. table:render()
end

function Highs:clear()
    self:resetOptions()
    return self:clearModel()
end

function Highs:clearModel()
    self.model_:clear()
    vecClear(self.multi_linear_objective_)
    vecClear(self.saved_objective_and_solution_)
    return self:clearSolver()
end

function Highs:clearSolver()
    self:clearDerivedModelProperties()
    self:invalidateSolverData()
    self.ekk_instance_:clear()
    return self:returnFromHighs(HighsStatus.kOk)
end

function Highs:clearSolverDualData()
    self:clearDerivedModelProperties()
    self:invalidateSolverDualData()
    return self:returnFromHighs(HighsStatus.kOk)
end

function Highs:releaseMemory()
    -- 1. Clear all model and solver state (same as clear()).
    self:clearModel()

    -- 2. Clear and shrink vectors that clearModel/clearSolver only
    --    invalidate or leave with residual capacity.  After this block the
    --    instance holds zero allocated heap memory for solver state —
    --    equivalent to a freshly constructed Highs.
    --    (shrink_to_fit has no counterpart: a vector is a table)
    self.solution_:clear()
    self.basis_:clear()
    if self.ranging_ then self.ranging_:clear() end
    if self.iis_ then self.iis_:clear() end

    -- 4. Reset timer clocks (accumulated timing data).
    if self.timer_ then self.timer_:zeroAllClocks() end

    return self:returnFromHighs(HighsStatus.kOk)
end

-- HighsStatus setOptionValue(const std::string& option, const bool value), and the overloads for
-- HighsInt, double, std::string and const char*
function Highs:setOptionValue(option, value)
    local options_ = self.options_
    if type(value) == "string" then
        local report_log_options = options_.log_options:copy()
        if F.setLocalOptionValue(report_log_options, option, options_.log_options, options_.records, value) ==
            H.OptionStatus.kOk then
            return self:optionChangeAction()
        end
        return HighsStatus.kError
    end
    if F.setLocalOptionValue(options_.log_options, option, options_.records, value) == H.OptionStatus.kOk then
        return self:optionChangeAction()
    end
    return HighsStatus.kError
end

function Highs:readOptions(filename)
    local options_ = self.options_
    if #filename <= 0 then
        F.highsLogUser(options_.log_options, HighsLogType.kWarning, "Empty file name so not reading options\n")
        return HighsStatus.kWarning
    end
    local report_log_options = options_.log_options:copy()
    local load_status = F.loadOptionsFromFile(report_log_options, options_, filename)
    if load_status == H.HighsLoadOptionsStatus.kError or load_status == H.HighsLoadOptionsStatus.kEmpty then
        return HighsStatus.kError
    end
    return self:optionChangeAction()
end

function Highs:passOptions(options)
    if F.passLocalOptions(self.options_.log_options, options, self.options_) == H.OptionStatus.kOk then
        return self:optionChangeAction()
    end
    return HighsStatus.kError
end

function Highs:getOptions() return self.options_ end

-- HighsStatus getOptionValue(const std::string& option, bool& value) const, and the overloads for
-- HighsInt&, double& and std::string&: returns status, value
function Highs:getOptionValue(option)
    local options_ = self.options_
    local status, current_value = F.getLocalOptionValues(options_.log_options, option, options_.records)
    if status ~= H.OptionStatus.kOk then return HighsStatus.kError end
    return HighsStatus.kOk, current_value
end

function Highs:resetOptions()
    self:logHeader()
    F.resetLocalOptions(self.options_.records)
    return self:optionChangeAction()
end

function Highs:writeOptions(filename, report_only_deviations)
    if report_only_deviations == nil then report_only_deviations = false end
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local call_status, file, file_type = self:openWriteFile(filename, "writeOptions")
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "openWriteFile")
    if return_status == HighsStatus.kError then return return_status end
    if filename == "" then file_type = H.HighsFileType.kMinimal end
    -- Report to user that options are being written to a file
    if filename ~= "" then
        F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Writing the option values to %s\n", filename)
    end
    return_status = interpretCallStatus(options_.log_options,
        F.writeOptionsToFile(file, options_.log_options, options_.records, report_only_deviations, file_type),
        return_status, "writeOptionsToFile")
    if file ~= H.stdout then file:close() end
    return return_status
end

function Highs:getNumOptions() return self.options_.num_user_settable_options_ end

-- HighsStatus getOptionName(const HighsInt index, std::string* name) const: returns status, name
function Highs:getOptionName(index)
    local options_ = self.options_
    local num_option = options_.records.n
    if index < 0 or index >= num_option then
        F.highsLogUser(options_.log_options, HighsLogType.kInfo,
            "Index %d passed to getOptionName is not in the valid range [0, %d)\n", index, num_option)
        return HighsStatus.kError
    end
    return HighsStatus.kOk, options_.records[index].name
end

-- HighsStatus getOptionType(const std::string& option, HighsOptionType* type) const, and the
-- overload for HighsOptionType&: returns status, type
function Highs:getOptionType(option)
    local options_ = self.options_
    local status, option_type = F.getLocalOptionType(options_.log_options, option, options_.records)
    if status == H.OptionStatus.kOk then return HighsStatus.kOk, option_type end
    return HighsStatus.kError
end

-- returns status, current_value, default_value
function Highs:getBoolOptionValues(option)
    local options_ = self.options_
    local status, current_value, default_value =
        F.getLocalOptionValues(options_.log_options, option, options_.records, HighsOptionType.kBool)
    if status ~= H.OptionStatus.kOk then return HighsStatus.kError end
    return HighsStatus.kOk, current_value, default_value
end

-- returns status, current_value, min_value, max_value, default_value
function Highs:getIntOptionValues(option)
    local options_ = self.options_
    local status, current_value, min_value, max_value, default_value =
        F.getLocalOptionValues(options_.log_options, option, options_.records, HighsOptionType.kInt)
    if status ~= H.OptionStatus.kOk then return HighsStatus.kError end
    return HighsStatus.kOk, current_value, min_value, max_value, default_value
end

-- returns status, current_value, min_value, max_value, default_value
function Highs:getDoubleOptionValues(option)
    local options_ = self.options_
    local status, current_value, min_value, max_value, default_value =
        F.getLocalOptionValues(options_.log_options, option, options_.records, HighsOptionType.kDouble)
    if status ~= H.OptionStatus.kOk then return HighsStatus.kError end
    return HighsStatus.kOk, current_value, min_value, max_value, default_value
end

-- returns status, current_value, default_value
function Highs:getStringOptionValues(option)
    local options_ = self.options_
    local status, current_value, default_value =
        F.getLocalOptionValues(options_.log_options, option, options_.records, HighsOptionType.kString)
    if status ~= H.OptionStatus.kOk then return HighsStatus.kError end
    return HighsStatus.kOk, current_value, default_value
end

function Highs:getRunData() return self.run_data_ end

-- HighsStatus getRunDataValue(const std::string& run_data, HighsInt& value) const, and the
-- overloads for int64_t& and double&: returns status, value
function Highs:getRunDataValue(run_data)
    self:logHeader()
    local run_data_ = self.run_data_
    local status, value =
        F.getLocalRunDataValue(self.options_.log_options, run_data, run_data_.valid, run_data_.records)
    if status == H.RunDataStatus.kOk then
        return HighsStatus.kOk, value
    elseif status == H.RunDataStatus.kUnavailable then
        return HighsStatus.kWarning
    else
        return HighsStatus.kError
    end
end

-- returns status, type
function Highs:getRunDataType(run_data)
    self:logHeader()
    local status, run_data_type = F.getLocalRunDataType(self.options_.log_options, run_data, self.run_data_.records)
    if status == H.RunDataStatus.kOk then return HighsStatus.kOk, run_data_type end
    return HighsStatus.kError
end

function Highs:writeRunData(filename)
    if filename == nil then filename = "" end
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local call_status, file, file_type = self:openWriteFile(filename, "writeRunData")
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "openWriteFile")
    if return_status == HighsStatus.kError then return return_status end
    -- Report to user that options are being written to a file
    if filename ~= "" then
        F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Writing the run_data values to %s\n", filename)
    end
    return_status = interpretCallStatus(options_.log_options,
        F.writeRunDataToFile(file, self.run_data_.valid, self.run_data_.records, file_type), return_status,
        "writeRunDataToFile")
    if file ~= H.stdout then file:close() end
    return return_status
end

function Highs:getInfo() return self.info_ end

-- HighsStatus getInfoValue(const std::string& info, HighsInt& value) const, and the overloads for
-- int64_t& and double&: returns status, value
function Highs:getInfoValue(info)
    self:logHeader()
    local info_ = self.info_
    local status, value = F.getLocalInfoValue(self.options_.log_options, info, info_.valid, info_.records)
    if status == H.InfoStatus.kOk then
        return HighsStatus.kOk, value
    elseif status == H.InfoStatus.kUnavailable then
        return HighsStatus.kWarning
    else
        return HighsStatus.kError
    end
end

-- returns status, type
function Highs:getInfoType(info)
    self:logHeader()
    local status, info_type = F.getLocalInfoType(self.options_.log_options, info, self.info_.records)
    if status == H.InfoStatus.kOk then return HighsStatus.kOk, info_type end
    return HighsStatus.kError
end

function Highs:writeInfo(filename)
    if filename == nil then filename = "" end
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local call_status, file, file_type = self:openWriteFile(filename, "writeInfo")
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "openWriteFile")
    if return_status == HighsStatus.kError then return return_status end
    -- Report to user that options are being written to a file
    if filename ~= "" then
        F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Writing the info values to %s\n", filename)
    end
    return_status = interpretCallStatus(options_.log_options,
        F.writeInfoToFile(file, self.info_.valid, self.info_.records, file_type), return_status, "writeInfoToFile")
    if file ~= H.stdout then file:close() end
    return return_status
end

function Highs:getInfinity() return kHighsInf end

-- sizeof(options_.num_user_settable_options_): a HighsInt is 4 bytes unless HIGHSINT64 is defined
function Highs:getSizeofHighsInt() return H.HIGHSINT64 and 8 or 4 end

function Highs:getRunTime() return timerRead(self.timer_) end

-- Methods below change the incumbent model or solver information
-- associated with it. Hence returnFromHighs is called at the end of
-- each

-- HighsStatus Highs::passModel(HighsModel model), for a model that is the caller's own copy (the
-- parameter is passed by value in C++): it is moved into the Highs
local function passModelMove(self, model)
    self:logHeader()
    -- This is the "master" Highs::passModel, in that all the others
    -- (and readModel) eventually call it
    --
    local options_ = self.options_
    local log_options = options_.log_options
    -- Possibly analyse the LP data
    if band(H.kHighsAnalysisLevelModelData, options_.highs_analysis_level) ~= 0 then
        F.analyseLp(log_options, model.lp_)
    end
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local hessian = self.model_.hessian_
    -- Clear the incumbent model and any associated data
    self:clearModel()
    -- Move the model's LP and Hessian to the internal LP and Hessian
    lp:moveAssign(model.lp_)
    -- (model is the caller's copy and is dropped on return, so the Hessian it shares is no one's)
    moveStruct(hessian, model.hessian_)

    local function clearModelAndReturnError()
        -- Clear the incumbent model and any associated data
        self:clearModel()
        return HighsStatus.kError
    end

    if lp.num_col_ == 0 or lp.num_row_ == 0 then
        -- Model constraint matrix has either no columns or no
        -- rows. Clearly the matrix is empty, so may have no orientation
        -- or starts assigned. HiGHS assumes that such a model will have
        -- null starts, so make it column-wise
        F.highsLogUser(log_options, HighsLogType.kInfo,
            "Model has either no columns or no rows, so ignoring user " ..
            "constraint matrix data and initialising empty matrix\n")
        lp.a_matrix_:setEmptyColwise(lp.num_col_)
    else
        -- Matrix has rows and columns, so a_matrix format must be valid
        if not lp.a_matrix_:formatOk() then return clearModelAndReturnError() end
    end
    lp.origin_name_ = "User"
    lp.a_matrix_.name_ = "User matrix"
    -- Dimensions in a_matrix_ may not be set, so take them from lp.
    lp:setMatrixDimensions()
    -- Residual scale factors may be present. ToDo Allow user-defined
    -- scale factors to be passed
    lp:resetScale()
    -- Check that the LP array dimensions are legal (ie at least the
    -- size required by num_col_ and num_row_)
    if not lp:legalDimensions("passModel", log_options) then return clearModelAndReturnError() end
    -- Check that the Hessian format is valid
    if not hessian:formatOk() then return clearModelAndReturnError() end
    -- Check validity of the LP, normalising its values
    return_status = interpretCallStatus(log_options, F.assessLp(lp, options_), return_status, "assessLp")
    if return_status == HighsStatus.kError then return clearModelAndReturnError() end
    -- Now legality of matrix is established, ensure that it is
    -- column-wise
    lp:ensureColwise()
    -- First check raw consistency of LP and Hessian (column dimensions)
    if self.model_:lpHessianDimensionsCompatible(log_options) == HighsStatus.kError then
        return clearModelAndReturnError()
    end

    -- Check validity of any Hessian, normalising its entries
    return_status = interpretCallStatus(log_options, F.assessHessian(hessian, options_), return_status,
        "assessHessian")
    if return_status == HighsStatus.kError then return clearModelAndReturnError() end
    if hessian.dim_ ~= 0 then
        -- Clear any zero Hessian
        if hessian:numNz() == 0 then
            F.highsLogUser(log_options, HighsLogType.kInfo, "Hessian has dimension %d but no nonzeros, so is ignored\n",
                hessian.dim_)
            hessian:clear()
        end
    end
    -- Ensure that any non-zero Hessian of dimension less than the
    -- number of columns in the model is completed
    if hessian.dim_ ~= 0 then F.completeHessian(self.model_.lp_.num_col_, hessian) end
    -- Possibly create image files of the constraint matrix and Hessian
    if options_.write_matrix_image then F.writeLpMatrixPicToFile(options_, "LpMatrix", self.model_.lp_) end
    if options_.write_hessian_image then F.writeHessianPicToFile(options_, "Hessian", self.model_.hessian_) end

    -- Clear solver status, solution, basis and info associated with any
    -- previous model
    return_status = interpretCallStatus(log_options, self:clearSolver(), return_status, "clearSolver")
    return self:returnFromHighs(return_status)
end

-- HighsStatus Highs::passModel(num_col, num_row, a_num_nz, q_num_nz, a_format, q_format, sense,
--                              offset, costs, col_lower, col_upper, row_lower, row_upper, a_start,
--                              a_index, a_value, q_start, q_index, q_value, integrality = nullptr)
local function passModelArrays(self, num_col, num_row, a_num_nz, q_num_nz, a_format, q_format, sense, offset, costs,
                               col_lower, col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index,
                               q_value, integrality)
    self:logHeader()
    local options_ = self.options_
    local model = HighsModel.new()
    local lp = model.lp_
    -- Check that the formats of the constraint matrix and Hessian are valid
    if not self:aFormatOk(a_num_nz, a_format) then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Model has illegal constraint matrix format\n")
        return HighsStatus.kError
    end
    if not self:qFormatOk(q_num_nz, q_format) then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Model has illegal Hessian matrix format\n")
        return HighsStatus.kError
    end
    local a_rowwise = false
    if a_num_nz > 0 then a_rowwise = a_format == MatrixFormat.kRowwise end

    lp.num_col_ = num_col
    lp.num_row_ = num_row
    if num_col > 0 then
        vecAssignRange(lp.col_cost_, costs, num_col)
        vecAssignRange(lp.col_lower_, col_lower, num_col)
        vecAssignRange(lp.col_upper_, col_upper, num_col)
    end
    if num_row > 0 then
        vecAssignRange(lp.row_lower_, row_lower, num_row)
        vecAssignRange(lp.row_upper_, row_upper, num_row)
    end
    if a_num_nz > 0 then
        if a_rowwise then
            vecAssignRange(lp.a_matrix_.start_, a_start, num_row)
        else
            vecAssignRange(lp.a_matrix_.start_, a_start, num_col)
        end
        vecAssignRange(lp.a_matrix_.index_, a_index, a_num_nz)
        vecAssignRange(lp.a_matrix_.value_, a_value, a_num_nz)
    end
    if a_rowwise then
        vecResize(lp.a_matrix_.start_, num_row + 1)
        lp.a_matrix_.start_[num_row] = a_num_nz
        lp.a_matrix_.format_ = MatrixFormat.kRowwise
    else
        vecResize(lp.a_matrix_.start_, num_col + 1)
        lp.a_matrix_.start_[num_col] = a_num_nz
        lp.a_matrix_.format_ = MatrixFormat.kColwise
    end
    if sense == ObjSense.kMaximize then
        lp.sense_ = ObjSense.kMaximize
    else
        lp.sense_ = ObjSense.kMinimize
    end
    lp.offset_ = offset
    if num_col > 0 and integrality ~= nil then
        vecResize(lp.integrality_, num_col, HighsVarType.kContinuous)
        for iCol = 0, num_col - 1 do
            local integrality_status = integrality[iCol]
            local legal_integrality_status = integrality_status == HighsVarType.kContinuous or
                integrality_status == HighsVarType.kInteger or integrality_status == HighsVarType.kSemiContinuous or
                integrality_status == HighsVarType.kSemiInteger or integrality_status == HighsVarType.kImplicitInteger
            if not legal_integrality_status then
                F.highsLogUser(options_.log_options, HighsLogType.kError,
                    "Model has illegal integer value of %d (type %s) for integrality[%d]\n", integrality_status,
                    F.highsVarTypeToString(integrality_status), iCol)
                return HighsStatus.kError
            end
            lp.integrality_[iCol] = integrality_status
        end
    end
    if q_num_nz > 0 then
        local hessian = model.hessian_
        hessian.dim_ = num_col
        hessian.format_ = q_format
        vecAssignRange(hessian.start_, q_start, num_col)
        vecResize(hessian.start_, num_col + 1)
        hessian.start_[num_col] = q_num_nz
        vecAssignRange(hessian.index_, q_index, q_num_nz)
        vecAssignRange(hessian.value_, q_value, q_num_nz)
    end
    return passModelMove(self, model)
end

-- HighsStatus passModel(HighsModel model);
-- HighsStatus passModel(HighsLp lp);
-- HighsStatus passModel(num_col, num_row, num_nz, q_num_nz, a_format, q_format, sense, offset, col_cost, col_lower,
--                       col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index, q_value,
--                       integrality = nullptr);
-- HighsStatus passModel(num_col, num_row, num_nz, a_format, sense, offset, col_cost, col_lower, col_upper,
--                       row_lower, row_upper, a_start, a_index, a_value, integrality = nullptr);
function Highs:passModel(a, b, c, d, e, f, g, ...)
    if type(a) == "table" then
        if a.lp_ ~= nil then
            -- (HighsModel model)
            return passModelMove(self, a:copy())
        end
        -- (HighsLp lp)
        self:logHeader()
        local model = HighsModel.new()
        model.lp_ = a:copy()
        return passModelMove(self, model)
    end
    if type(g) == "number" then
        -- (num_col, num_row, a_num_nz, q_num_nz, a_format, q_format, sense, offset, ...)
        return passModelArrays(self, a, b, c, d, e, f, g, ...)
    end
    -- (num_col, num_row, num_nz, a_format, sense, offset, costs, col_lower, col_upper, row_lower, row_upper,
    --  a_start, a_index, a_value, integrality)
    self:logHeader()
    local col_lower, col_upper, row_lower, row_upper, a_start, a_index, a_value, integrality = ...
    return passModelArrays(self, a, b, c, 0, d, 0, e, f, g, col_lower, col_upper, row_lower, row_upper, a_start,
        a_index, a_value, nil, nil, nil, integrality)
end

-- HighsStatus passHessian(HighsHessian hessian_);
-- HighsStatus passHessian(const HighsInt dim, const HighsInt num_nz, const HighsInt format, const HighsInt* start,
--                         const HighsInt* index, const double* value);
-- HighsStatus passHessian(const HighsInt dim, HighsHessianFunctionType oracleCall, void* oracle_data,
--                         HighsCHessianFunctionType c_oracleCall = nullptr);
function Highs:passHessian(a, b, c, d, e, f)
    local options_ = self.options_
    if type(a) == "table" then
        local hessian_ = a
        self:logHeader()
        local return_status = HighsStatus.kOk
        local hessian = self.model_.hessian_
        -- hessian = std::move(hessian_), hessian_ being a copy of what the caller has
        hessian:assign(hessian_)

        local function clearHessianAndReturnError()
            -- Clear the incumbent hessian and any associated data
            hessian:clear()
            return HighsStatus.kError
        end

        -- First check raw consistency of LP and Hessian (column dimensions)
        if self.model_:lpHessianDimensionsCompatible(options_.log_options) == HighsStatus.kError then
            return clearHessianAndReturnError()
        end

        -- Check validity of any Hessian, normalising its entries
        return_status = interpretCallStatus(options_.log_options, F.assessHessian(hessian, options_), return_status,
            "assessHessian")
        if return_status == HighsStatus.kError then return clearHessianAndReturnError() end
        if hessian.dim_ ~= 0 then
            -- Clear any zero Hessian
            if hessian:numNz() == 0 then
                F.highsLogUser(options_.log_options, HighsLogType.kInfo,
                    "Hessian has dimension %d but no nonzeros, so is ignored\n", hessian.dim_)
                hessian:clear()
            end
        end
        -- Ensure that any non-zero Hessian of dimension less than the
        -- number of columns in the model is completed
        if hessian.dim_ ~= 0 then F.completeHessian(self.model_.lp_.num_col_, hessian) end

        return_status = interpretCallStatus(options_.log_options, self:clearSolver(), return_status, "clearSolver")
        return self:returnFromHighs(return_status)
    elseif type(b) == "function" or (b == nil and type(d) == "function") then
        local dim, oracleCall, oracle_data, c_oracleCall = a, b, c, d
        self:logHeader()
        if dim <= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kWarning,
                "Ignoring Hessian oracle data since dimension is %d\n", dim)
            return HighsStatus.kWarning
        end
        local test_hessian = HighsHessian.new()
        local oracle = test_hessian.oracle_
        oracle.dim_ = dim
        if c_oracleCall then
            oracle.call_ = function(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
                return c_oracleCall(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
            end
        else
            oracle.call_ = oracleCall
        end
        oracle.data_ = oracle_data
        -- Check whether the new oracle is valid
        if not oracle:isValid() then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Cannot solve QP when Hessian oracle has no product call\n")
            return HighsStatus.kError
        end
        -- Update the incumbent Hessian
        self.model_.hessian_:assign(test_hessian)
        return HighsStatus.kOk
    end
    local dim, num_nz, format, start, index, value = a, b, c, d, e, f
    self:logHeader()
    local hessian = HighsHessian.new()
    if not self:qFormatOk(num_nz, format) then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Model has illegal Hessian matrix format\n")
        return HighsStatus.kError
    end
    local num_col = self.model_.lp_.num_col_
    if dim ~= num_col then return HighsStatus.kError end
    hessian.dim_ = num_col
    hessian.format_ = format
    if dim > 0 then
        vecAssignRange(hessian.start_, start, num_col)
        vecResize(hessian.start_, num_col + 1)
        hessian.start_[num_col] = num_nz
    end
    if num_nz > 0 then
        vecAssignRange(hessian.index_, index, num_nz)
        vecAssignRange(hessian.value_, value, num_nz)
    end
    return self:passHessian(hessian)
end

function Highs:checkHessianOracle(exit_on_first_error)
    if exit_on_first_error == nil then exit_on_first_error = false end
    self:logHeader()
    return self.model_.hessian_:checkOracle(self.options_.log_options, exit_on_first_error)
end

function Highs:passLinearObjectives(num_linear_objective, linear_objective)
    self:logHeader()
    if num_linear_objective < 0 then return HighsStatus.kOk end
    vecClear(self.multi_linear_objective_)
    for iObj = 0, num_linear_objective - 1 do
        if self:addLinearObjective(linear_objective[iObj], iObj) ~= HighsStatus.kOk then return HighsStatus.kError end
    end
    return HighsStatus.kOk
end

function Highs:addLinearObjective(linear_objective, iObj)
    if iObj == nil then iObj = -1 end
    self:logHeader()
    if self.model_:isQp() then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Cannot define additional linear objective for QP\n")
        return HighsStatus.kError
    end
    if not self:validLinearObjective(linear_objective, iObj) then return HighsStatus.kError end
    vecPush(self.multi_linear_objective_, copyLinearObjective(linear_objective))
    return HighsStatus.kOk
end

function Highs:getNumLinearObjectives() return self.multi_linear_objective_.n end

function Highs:getLinearObjective(idx) return self.multi_linear_objective_[idx] end

function Highs:clearLinearObjectives()
    self:logHeader()
    vecClear(self.multi_linear_objective_)
    return HighsStatus.kOk
end

function Highs:passColName(col, name)
    self:logHeader()
    local lp = self.model_.lp_
    local num_col = lp.num_col_
    if col < 0 or col >= num_col then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Index %d for column name \"%s\" is outside the range [0, num_col = %d)\n", col, name, num_col)
        return HighsStatus.kError
    end
    if #name <= 0 then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError, "Cannot define empty column names\n")
        return HighsStatus.kError
    end
    vecResize(lp.col_names_, num_col, "")
    if lp.col_hash_:size() == 0 then lp.col_hash_:form(lp.col_names_) end
    local is_duplicate = lp.col_hash_:updateFindsDuplicate(col, lp.col_names_[col], name)
    if is_duplicate then
        F.highsLogUser(self.options_.log_options, HighsLogType.kWarning,
            "Name \"%s\" passed for column %d is a duplicate, but accepted\n", name, col)
    end
    lp.col_names_[col] = name
    return is_duplicate and HighsStatus.kWarning or HighsStatus.kOk
end

function Highs:passRowName(row, name)
    self:logHeader()
    local lp = self.model_.lp_
    local num_row = lp.num_row_
    if row < 0 or row >= num_row then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Index %d for row name \"%s\" is outside the range [0, num_row = %d)\n", row, name, num_row)
        return HighsStatus.kError
    end
    if #name <= 0 then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError, "Cannot define empty row names\n")
        return HighsStatus.kError
    end
    vecResize(lp.row_names_, num_row, "")
    if lp.row_hash_:size() == 0 then lp.row_hash_:form(lp.row_names_) end
    local is_duplicate = lp.row_hash_:updateFindsDuplicate(row, lp.row_names_[row], name)
    if is_duplicate then
        F.highsLogUser(self.options_.log_options, HighsLogType.kWarning,
            "Name \"%s\" passed for row %d is a duplicate, but accepted\n", name, row)
    end
    lp.row_names_[row] = name
    return is_duplicate and HighsStatus.kWarning or HighsStatus.kOk
end

function Highs:passModelName(name)
    self:logHeader()
    self.model_.lp_.model_name_ = name
    return HighsStatus.kOk
end

function Highs:readModel(filename)
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local reader = class("Filereader").getFilereader(options_.log_options, filename)
    if reader == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Model file %s not supported\n", filename)
        return HighsStatus.kError
    end

    local model = HighsModel.new()
    local call_code = reader:readModelFromFile(options_, filename, model)
    local FilereaderRetcode = H.FilereaderRetcode
    if call_code ~= FilereaderRetcode.kOk then
        F.interpretFilereaderRetcode(options_.log_options, filename, call_code)
        local call_status = call_code == FilereaderRetcode.kWarning and HighsStatus.kWarning or HighsStatus.kError
        return_status = interpretCallStatus(options_.log_options, call_status, return_status, "readModelFromFile")
        if return_status == HighsStatus.kError then return return_status end
    end
    model.lp_.model_name_ = F.extractModelName(filename)
    local remove_rows_of_count_1 = false
    if remove_rows_of_count_1 then
        -- .lp files from PWSC (notably st-test23.lp) have bounds for
        -- semi-continuous variables in the constraints section. By default,
        -- these are interpreted as constraints, so the semi-continuous
        -- variables are not set up correctly. Fix is to remove all rows of
        -- count 1, interpreting their bounds as bounds on the corresponding
        -- variable.
        F.removeRowsOfCountOne(options_.log_options, model.lp_)
    end
    return_status = interpretCallStatus(options_.log_options, passModelMove(self, model), return_status, "passModel")
    return self:returnFromHighs(return_status)
end

function Highs:matrixImage(matrix_image_filename, hessian_image_filename)
    if hessian_image_filename == nil then hessian_image_filename = "" end
    self:logHeader()
    local status = HighsStatus.kOk
    if matrix_image_filename ~= "" then
        status = F.writeLpMatrixPicToFile(self.options_, matrix_image_filename, self.model_.lp_)
        if status ~= HighsStatus.kOk then return status end
    end
    if hessian_image_filename ~= "" then
        status = F.writeHessianPicToFile(self.options_, hessian_image_filename, self.model_.hessian_)
    end
    return status
end

function Highs:readBasis(filename)
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    -- Try to read basis file into read_basis
    local read_basis = self.basis_:copy()
    return_status = interpretCallStatus(options_.log_options,
        F.readBasisFile(options_.log_options, self.model_.lp_, read_basis, filename), return_status, "readBasis")
    if return_status ~= HighsStatus.kOk then return return_status end
    -- Basis read OK: check whether it's consistent with the LP
    if not F.isBasisConsistent(self.model_.lp_, read_basis) then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "readBasis: invalid basis\n")
        return HighsStatus.kError
    end
    -- Update the HiGHS basis and invalidate any simplex basis for the model
    self.basis_:assign(read_basis)
    self.basis_.valid = true
    self.basis_.useful = true
    -- Follow implications of a new HiGHS basis
    self:newHighsBasis()
    -- Can't use returnFromHighs since...
    return HighsStatus.kOk
end

function Highs:writeModel(filename)
    if filename == nil then filename = "" end
    self:logHeader()
    return self:writeLocalModel(self.model_, filename)
end

function Highs:writePresolvedModel(filename)
    if filename == nil then filename = "" end
    self:logHeader()
    return self:writeLocalModel(self.presolved_model_, filename)
end

function Highs:writeIisModel(filename)
    if filename == nil then filename = "" end
    self:logHeader()
    local return_status = self:getIisInterface()
    if return_status == HighsStatus.kError then return return_status end
    return self:writeLocalModel(member(self, "iis_", "HighsIis").model_, filename)
end

function Highs:writeLocalModel(model, filename)
    if filename == nil then filename = "" end
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local call_status
    local lp = model.lp_

    -- Dimensions in a_matrix_ may not be set, so take them from lp
    lp:setMatrixDimensions()

    -- Normalise names according to file type
    local file_type = F.getFileType(filename)
    call_status = F.normaliseNames(options_.log_options, lp, file_type)
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "normaliseNames")

    -- Ensure that the LP is column-wise
    lp:ensureColwise()

    -- Ensure that the dimensions are OK
    if not lp:legalDimensions("writeLocalModel", options_.log_options) then return HighsStatus.kError end

    if model.hessian_.dim_ > 0 and not model.hessian_:legalDimensions(options_.log_options) then
        return HighsStatus.kError
    end

    -- Check that the matrix starts are OK
    call_status = lp.a_matrix_:assessStart(options_.log_options)
    if call_status == HighsStatus.kError then return call_status end

    -- Check that the matrix indices are within bounds
    call_status = lp.a_matrix_:assessIndexBounds(options_.log_options)
    if call_status == HighsStatus.kError then return call_status end

    -- Check for repeated column or row names that would corrupt the file
    if model.lp_.col_hash_:hasDuplicate(model.lp_.col_names_) then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Model has repeated column names\n")
        return self:returnFromHighs(HighsStatus.kError)
    end
    if model.lp_.row_hash_:hasDuplicate(model.lp_.row_names_) then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Model has repeated row names\n")
        return self:returnFromHighs(HighsStatus.kError)
    end
    if filename == "" then
        -- Empty file name: report model on logging stream
        self:reportModel(model)
    else
        if model.hessian_:isOracle() then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Cannot write QP to an %s file with Hessian represented via an oracle\n", F.getFilenameExt(filename))
            return self:returnFromHighs(HighsStatus.kError)
        end
        local writer = class("Filereader").getFilereader(options_.log_options, filename)
        if writer == nil then
            F.highsLogUser(options_.log_options, HighsLogType.kError, "Model file %s not supported\n", filename)
            return HighsStatus.kError
        end
        -- Report to user that model is being written
        F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Writing the model to %s\n", filename)
        return_status = interpretCallStatus(options_.log_options, writer:writeModelToFile(options_, filename, model),
            return_status, "writeModelToFile")
    end
    return self:returnFromHighs(return_status)
end

function Highs:writeBasis(filename)
    if filename == nil then filename = "" end
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local call_status, file, file_type = self:openWriteFile(filename, "writeBasis")
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "openWriteFile")
    if return_status == HighsStatus.kError then return return_status end
    call_status = F.normaliseNames(options_.log_options, self.model_.lp_)
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "normaliseNames")

    -- Report to user that basis is being written
    if filename ~= "" then
        if not self.basis_.valid then
            F.highsLogUser(options_.log_options, HighsLogType.kWarning,
                "No basis to write: generated null basis file %s\n", filename)
            return_status = HighsStatus.kWarning
        else
            F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Writing the basis to %s\n", filename)
        end
    end
    F.writeBasisFile(file, options_, self.model_.lp_, self.basis_)
    if file ~= H.stdout then file:close() end
    return return_status
end

function Highs:presolve()
    self:logHeader()
    local options_ = self.options_
    local log_options = options_.log_options
    if self.model_:needsMods(options_.infinite_cost) then
        F.highsLogUser(log_options, HighsLogType.kError,
            "Model contains infinite costs or semi-variables, so cannot be presolved independently\n")
        return HighsStatus.kError
    end
    if self.model_:isQp() then
        F.highsLogUser(log_options, HighsLogType.kError,
            "Model is a QP, for which no presolve techniques are implemented\n")
        return HighsStatus.kError
    end
    local return_status = HighsStatus.kOk
    self:reportModelStats()
    self:clearPresolve()
    if self.model_:isEmpty() then
        self.model_presolve_status_ = HighsPresolveStatus.kNotReduced
    else
        local force_presolve = true
        -- make sure scheduler is initialized before calling presolve, since
        -- MIP presolve may use parallelism
        --
        return_status = self:initializeMultiThreading()
        if return_status ~= HighsStatus.kOk then return return_status end
        local profiling = class("HighsProfiling").new()
        local already_profiling = self.profiling_ ~= nil
        if not already_profiling then self:initializeProfiling(profiling) end
        -- If problem is a MIP and solve_relaxation is true, it's natural
        -- to force LP presolve. It means that someone wanting the
        -- presolved relaxation of a MIP just has to set solve_relaxation
        -- to true, rather than clearing the integrality of the model (cf
        -- #2234)
        local force_lp_presolve = options_.solve_relaxation
        self.model_presolve_status_ = self:runPresolve(force_lp_presolve, force_presolve)
        if not already_profiling then self:clearProfiling() end
    end

    local using_reduced_lp = false
    F.reportPresolveReductions(log_options, self.model_presolve_status_, self.model_.lp_,
        member(self, "presolve_", "PresolveComponent"):getReducedProblem())
    local model_presolve_status_ = self.model_presolve_status_
    if model_presolve_status_ == HighsPresolveStatus.kNotPresolved then
        -- Shouldn't happen
        return_status = HighsStatus.kError
    elseif model_presolve_status_ == HighsPresolveStatus.kNotReduced or
        model_presolve_status_ == HighsPresolveStatus.kInfeasible or
        model_presolve_status_ == HighsPresolveStatus.kReduced or
        model_presolve_status_ == HighsPresolveStatus.kReducedToEmpty or
        model_presolve_status_ == HighsPresolveStatus.kUnboundedOrInfeasible then
        -- All OK
        if model_presolve_status_ == HighsPresolveStatus.kInfeasible then
            -- Infeasible model, so indicate that the incumbent model is
            -- known as such
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kInfeasible)
        elseif model_presolve_status_ == HighsPresolveStatus.kNotReduced then
            -- No reduction, so fill Highs presolved model with the
            -- incumbent model
            assignModel(self.presolved_model_, self.model_)
        elseif model_presolve_status_ == HighsPresolveStatus.kReduced or
            model_presolve_status_ == HighsPresolveStatus.kReducedToEmpty then
            -- Nontrivial reduction, so fill Highs presolved model with the
            -- presolved model
            using_reduced_lp = true
        end
        return_status = HighsStatus.kOk
    elseif model_presolve_status_ == HighsPresolveStatus.kTimeout then
        -- Timeout, so assume that it's OK to fill the Highs presolved model with
        -- the presolved model, but return warning.
        using_reduced_lp = true
        return_status = HighsStatus.kWarning
    else
        local model_status
        if model_presolve_status_ == HighsPresolveStatus.kOutOfMemory then
            model_status = HighsModelStatus.kMemoryLimit
        else
            model_status = HighsModelStatus.kPresolveError
        end
        self:setHighsModelStatusAndClearSolutionAndBasis(model_status)
        return_status = HighsStatus.kError
    end
    if using_reduced_lp then
        self.presolved_model_.lp_:assign(self.presolve_:getReducedProblem())
        self.presolved_model_.lp_:setMatrixDimensions()
    end

    F.highsLogUser(log_options, HighsLogType.kInfo, "Presolve status: %s\n",
        self:presolveStatusToString(self.model_presolve_status_))
    return self:returnFromHighs(return_status)
end

function Highs:run()
    self:logHeader()
    -- Level 0 of Highs::run()
    -- Action the file operations associated with running HiGHS, and
    -- call Highs::runFromUserScaling()
    local options_ = self.options_
    local status = HighsStatus.kOk
    if options_.read_solution_file ~= "" then status = self:readSolution(options_.read_solution_file) end
    if options_.read_basis_file ~= "" then status = self:readBasis(options_.read_basis_file) end
    if options_.write_model_file ~= "" then status = self:writeModel(options_.write_model_file) end

    if status ~= HighsStatus.kOk then return status end

    self:reportModelStats()

    -- Apply any user objective and bound scaling
    local user_scale_data = H.HighsUserScaleData.new()
    if self:userScale(user_scale_data) == HighsStatus.kError then return HighsStatus.kError end

    -- Determine coefficient ranges and possibly warn the user about
    -- excessive values, obtaining suggested values for user_objective_scale
    -- and user_bound_scale
    self.model_.lp_.a_matrix_:ensureColwise()
    F.assessExcessiveObjectiveBoundScaling(options_, self.model_, user_scale_data)

    status = self.model_:assess(options_)
    if status ~= HighsStatus.kOk then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "Highs::run: model_.assess returns status %s\n",
            self:highsStatusToString(status))
        return HighsStatus.kError
    end

    -- Optimize the model in the Highs instance
    status = self:optimizeHighs()
    if status == HighsStatus.kError then return status end

    -- Assume that run data are valid
    self.run_data_.valid = true

    -- Undo any user objective and bound scaling
    if self:userUnscale(user_scale_data) == HighsStatus.kError then return HighsStatus.kError end

    if options_.write_iis_model_file ~= "" then status = self:writeIisModel(options_.write_iis_model_file) end
    if options_.solution_file ~= "" then
        status = self:writeSolution(options_.solution_file, options_.write_solution_style)
    end
    if options_.write_basis_file ~= "" then status = self:writeBasis(options_.write_basis_file) end

    return status
end

function Highs:optimizeHighs()
    self:logHeader()
    -- Level 1 of Highs::run()
    --
    -- Move the "mods" to here
    if self.multi_linear_objective_.n ~= 0 then return self:multiobjectiveSolve() end
    return self:optimizeModel()
end

function Highs:optimizeLp()
    self:logHeader()
    -- Solve what's in the HighsLp instance Highs::model_.lp_
    return self:optimizeModelTryCatch()
end

function Highs:optimizeModel()
    self:logHeader()
    -- Level 2a of Highs::run()
    --
    local status = self:initializeMultiThreading()
    if status ~= HighsStatus.kOk then return status end

    local already_profiling = self.profiling_ ~= nil
    local profiling = class("HighsProfiling").new()
    if not already_profiling then self:initializeProfiling(profiling) end
    status = self:optimizeModelTryCatch()
    if not already_profiling then
        self:reportProfiling()
        self:clearProfiling()
    end
    return status
end

function Highs:optimizeModelTryCatch()
    self:logHeader()
    -- Wrap the call to Highs::calledOptimizeModel() in a try-catch
    -- block
    --
    -- (No solver code runs inside pcall, which a coroutine cannot yield across: an error raised
    -- by the solver is not caught, so the handler of the original - which sets the model status
    -- kMemoryLimit or kSolveError and clears the solver - has no counterpart)
    return self:calledOptimizeModel()
end

-- Checks the options calls presolve and postsolve if needed.
--
-- LP solvers are called with callSolveLp(..)
function Highs:calledOptimizeModel()
    self:logHeader()
    -- Level 2b of Highs::run()
    --
    local options_ = self.options_
    local model_ = self.model_
    local min_highs_debug_level = H.kHighsDebugLevelMin
    -- kHighsDebugLevelCostly;
    -- kHighsDebugLevelMax;
    if options_.highs_debug_level < min_highs_debug_level then options_.highs_debug_level = min_highs_debug_level end

    local possibly_use_log_dev_level_2 = false
    local log_dev_level = options_.log_dev_level
    local output_flag = options_.output_flag
    local use_log_dev_level = log_dev_level
    local use_output_flag = output_flag
    local check_debug_run_call_num = -103757
    local check_num_col = -317
    local check_num_row = -714
    if possibly_use_log_dev_level_2 then
        if self.debug_optimize_call_num_ == check_debug_run_call_num and model_.lp_.num_col_ == check_num_col and
            model_.lp_.num_row_ == check_num_row then
            use_log_dev_level = 2
            use_output_flag = true
        end
    end

    -- As exposed by #1819, retaining the name hashes generated when
    -- adding names using addColName/addRowName can lead to serious
    -- performance regression, so clear them now
    model_.lp_:clearAllNameHash()

    if not options_.use_warm_start then self:clearSolver() end

    -- returnFromOptimizeModel() is a common exit method to ensure
    -- consistency of values set by optimizeModel() and many other
    -- things. It's important to be able to check that it's been called,
    -- and this is done with this->called_return_from_optimize_model
    --
    -- Make sure here that returnFromOptimizeModel() has been called
    -- after any previous call to optimizeModel()
    if not self.called_return_from_optimize_model then return HighsStatus.kError end

    -- HiGHS solvers require models with no infinite costs, and no semi-variables
    --
    -- Since completeSolutionFromDiscreteAssignment() may require a call
    -- to optimizeModel() - with initial check that
    -- called_return_from_optimize_model is true
    -- - called_return_from_optimize_model cannot yet be set false.
    --
    -- This possible call to optimizeModel() means that any need to modify the
    -- problem to remove infinite costs must be done first.
    --
    -- Set undo_mods = false so that returnFromOptimizeModel() doesn't undo any
    -- mods that must be preserved - such as when solving a MIP node
    local undo_mods = false
    if model_.lp_.has_infinite_cost_ then
        -- If the model has infinite costs, then try to remove them. The
        -- return_status indicates the success of this operation and, if
        -- it's unsuccessful, the model will not have been modified and
        -- optimizeModel() can simply return an error with model status
        -- HighsModelStatus::kUnknown
        local return_status = self:handleInfCost()
        if return_status ~= HighsStatus.kOk then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kUnknown)
            return return_status
        end
        -- Modifications have been performed, so must be undone before
        -- this call to optimizeModel() returns
        undo_mods = true
    end

    -- Ensure that all vectors in the model have exactly the right size
    self:exactResizeModel()

    if model_:isMip() and self.solution_.value_valid then
        -- Determine whether the current (partial) solution of a MIP is
        -- feasible and, if not, try to complete the assignment with
        -- integer values (if necessary) and continuous values (if
        -- necessary) to achieve a feasible solution. Valuable in the case
        -- where users make a heuristic (partial) assignment of discrete variables
        local call_status = self:completeSolutionFromDiscreteAssignment()
        if call_status ~= HighsStatus.kOk then return HighsStatus.kError end
    end

    -- Set this so that calls to returnFromOptimizeModel() can be checked: from
    -- here all return statements execute returnFromOptimizeModel()
    self.called_return_from_optimize_model = false
    local return_status = HighsStatus.kOk
    local call_status
    -- Initialise the HiGHS model status
    self.model_status_ = HighsModelStatus.kNotset
    -- Clear the run info and data
    self:invalidateInfo()
    self:invalidateRunData()
    -- Zero the iteration counts
    self:zeroIterationCounts()
    -- Start the HiGHS run clock
    local timer_ = self.timer_
    timerStart(timer_)
    -- Return immediately if the model has no columns
    if model_.lp_.num_col_ == 0 then
        self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kModelEmpty)
        return self:returnFromOptimizeModel(HighsStatus.kOk, undo_mods)
    end
    -- Process the bounds, performing inward rounding of bounds on any
    -- integer variables and modifying any bounds with inconsistencies
    -- less than the primal feasibility tolerance, but returning
    -- infeasibility if the model is has any bounds with larger
    -- inconsistencies
    if self:processedBoundsFindsInfeasibility() then
        self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kInfeasible)
        return self:returnFromOptimizeModel(return_status, undo_mods)
    end
    -- Ensure that the HighsLp has the matrix column-wise
    model_.lp_:ensureColwise()
    -- Shouldn't have to check validity of the model since this is done
    -- when it is loaded or modified

    if options_.highs_debug_level > min_highs_debug_level then
        -- Shouldn't have to check validity of the LP since this is done when it is
        -- loaded or modified
        call_status = model_.lp_:assess(options_)
        -- If any errors have been found or normalisation carried out,
        -- call_status will be kError or kWarning, so only valid return is OK.
        return_status = interpretCallStatus(options_.log_options, call_status, return_status, "assessLp")
        if return_status == HighsStatus.kError then return self:returnFromOptimizeModel(return_status, undo_mods) end
        -- Shouldn't have to check that the options settings are legal,
        -- since they are checked when modified
        if F.checkOptions(options_.log_options, options_.records) ~= H.OptionStatus.kOk then
            return_status = HighsStatus.kError
            return self:returnFromOptimizeModel(return_status, undo_mods)
        end
    end

    if not options_.solve_relaxation then
        -- Not solving the relaxation, so check validity of any
        -- integrality, keeping a record of any bound and type
        -- modifications for semi-variables
        local made_semi_variable_mods
        call_status, made_semi_variable_mods = F.assessSemiVariables(model_.lp_, options_)
        undo_mods = undo_mods or made_semi_variable_mods
        if call_status == HighsStatus.kError then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kSolveError)
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        end
    end
    -- Choose method according to model class
    if model_:isQp() then
        if model_:isMip() then
            if options_.solve_relaxation then
                -- Relax any semi-variables
                local made_semi_variable_mods = F.relaxSemiVariables(model_.lp_)
                undo_mods = undo_mods or made_semi_variable_mods
            else
                F.highsLogUser(options_.log_options, HighsLogType.kError, "Cannot solve MIQP problems with HiGHS\n")
                return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
            end
        end
        -- Ensure that its diagonal entries are OK in the context of the
        -- objective sense. It's OK to be semi-definite
        if not F.okHessianDiagonal(options_, model_.hessian_, model_.lp_.sense_) then
            F.highsLogUser(options_.log_options, HighsLogType.kError, "Cannot solve non-convex QP problems with HiGHS\n")
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        end
        if not F.solverValidForQp(options_.solver) then F.warnSolverInvalid(options_, "QP") end
        -- (the catch of an exception of callSolveQp has no counterpart: no pcall)
        call_status = self:callSolveQp(self.model_, "Solve incumbent QP")
        return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveQp")
        return self:returnFromOptimizeModel(return_status, undo_mods)
    elseif model_:isMip() then
        -- Model is MIP
        if options_.solve_relaxation then
            -- Solving just the relaxation, so relax any semi-variables
            local made_semi_variable_mods = F.relaxSemiVariables(model_.lp_)
            undo_mods = undo_mods or made_semi_variable_mods
            F.highsLogUser(options_.log_options, HighsLogType.kInfo,
                "Solving LP relaxation since solve_relaxation is true\n")
        else
            -- Solve model as a MIP
            if not F.solverValidForMip(options_.solver) then F.warnSolverInvalid(options_, "MIP") end
            call_status = self:callSolveMip(model_.lp_, "Solve incumbent MIP")
            return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveMip")
            return self:returnFromOptimizeModel(return_status, undo_mods)
        end
    end
    -- Solve the model as an LP
    local incumbent_lp = model_.lp_
    local log_options = options_.log_options
    local no_incumbent_lp_solution_or_basis = false

    if not F.solverValidForLp(options_.solver) then F.warnSolverInvalid(options_, "LP") end

    --
    -- Record the initial time and set the component times and postsolve
    -- iteration count to -1 to identify whether they are not required
    local initial_time = timerRead(timer_)
    local this_presolve_time = -1
    local this_solve_presolved_lp_time = -1
    local this_postsolve_time = -1
    local this_solve_original_lp_time = -1
    local postsolve_iteration_count = -1
    local may_require_basis_postsolve = F.mayRequireBasisPostsolve(options_)
    local solution_ = self.solution_
    local basis_ = self.basis_
    local info_ = self.info_
    local ekk_instance_ = self.ekk_instance_
    if options_.icrash then
        local strategy_ok, strategy = F.parseICrashStrategy(options_.icrash_strategy)
        if not strategy_ok then
            -- std::cout << "ICrash error: unknown strategy." << std::endl;
            F.highsLogUser(options_.log_options, HighsLogType.kError, "ICrash error: unknown strategy.\n")
            return HighsStatus.kError
        end
        local icrash_options = class("ICrashOptions").new()
        icrash_options.dualize = options_.icrash_dualize
        icrash_options.strategy = strategy
        icrash_options.starting_weight = options_.icrash_starting_weight
        icrash_options.iterations = options_.icrash_iterations
        icrash_options.approximate_minimization_iterations = options_.icrash_approx_iter
        icrash_options.exact = options_.icrash_exact
        icrash_options.breakpoints = options_.icrash_breakpoints
        icrash_options.log_options = options_.log_options:copy()

        local icrash_info_ = member(self, "icrash_info_", "ICrashInfo")
        local icrash_status = F.callICrash(model_.lp_, icrash_options, icrash_info_)

        if icrash_status ~= HighsStatus.kOk then return self:returnFromOptimizeModel(icrash_status, undo_mods) end

        -- for now set the solution_.col_value
        vecSet(solution_.col_value, icrash_info_.x_values)
        -- Better not to use Highs::crossover
        local use_highs_crossover = false
        if use_highs_crossover then
            self:crossover(solution_)
            -- loops:
            self.called_return_from_optimize_model = true

            options_.icrash = false -- to avoid loop
        else
            local crossover_status
            crossover_status, self.model_status_ = F.callCrossover(options_, model_.lp_, basis_, solution_,
                self.model_status_, info_, self.callback_)
            -- callCrossover can return HighsStatus::kWarning due to
            -- imprecise dual values. Ignore this since primal simplex will
            -- be called to clean up duals
            F.highsLogUser(log_options, HighsLogType.kInfo,
                "Crossover following iCrash has return status of %s, and problem status is %s\n",
                self:highsStatusToString(crossover_status), self:modelStatusToString(self.model_status_))
            if crossover_status == HighsStatus.kError then
                return self:returnFromOptimizeModel(crossover_status, undo_mods)
            end
        end
        -- timer_.stop();
        -- run();

        -- todo: add "dual" values
        -- return HighsStatus::kOk;
    end

    -- Even if options_.solver == kHighsChooseString in isolation will,
    -- ultimately lead to a choice between simplex and IPM, if a basis
    -- is available, simplex should surely be chosen.
    local solver_will_use_basis = options_.solver == H.kSimplexString or options_.solver == kHighsChooseString

    if solver_will_use_basis then
        if not basis_.valid and solution_.value_valid then
            -- There is no valid basis, but there is a valid solution, so use
            -- it to construct a basis
            return_status = interpretCallStatus(options_.log_options, self:basisForSolution(), return_status,
                "basisForSolution")
            if return_status == HighsStatus.kError then
                return self:returnFromOptimizeModel(return_status, undo_mods)
            end
        end
    else
        -- The basis won't be used, so clear it to ensure that, after any
        -- presolve the solver choice won't be over-ruled by choosing
        -- simplex due to the existence of a basis - which mustn't be used
        -- after a strict reduction due to presolve!
        basis_:clear()
    end

    -- lambda for Lp solving: returns the time (a reference argument in C++)
    local function timedSolveLp(lp, lpSolveDescription)
        local solve_clock = timer_ and timer_.solve_clock
        local time = -timerRead(timer_, solve_clock)
        if possibly_use_log_dev_level_2 then
            options_.log_dev_level = use_log_dev_level
            options_.output_flag = use_output_flag
        end
        timerStart(timer_, solve_clock)
        call_status = self:callSolveLp(lp, lpSolveDescription)
        timerStop(timer_, solve_clock)
        if possibly_use_log_dev_level_2 then
            options_.log_dev_level = log_dev_level
            options_.output_flag = output_flag
        end
        time = time + timerRead(timer_, solve_clock)
        return time
    end

    local unconstrained_lp = incumbent_lp:numNz() == 0
    local has_basis = basis_.useful

    local without_presolve = options_.presolve == kHighsOffString
    if (has_basis and solver_will_use_basis) or without_presolve or unconstrained_lp then
        -- There is a valid basis for the problem and the solver will use
        -- it, or presolve is off, or LP has no constraint matrix
        --
        -- Determine a coherent message about how the LP is being solved
        local lp_solve
        if unconstrained_lp then
            lp_solve = "Solving unconstrained LP"
        elseif has_basis then
            if without_presolve then
                lp_solve = "Solving LP with useful basis"
            else
                lp_solve = "Solving LP with useful basis so presolve not used"
            end
        else
            -- One of unconstrained_lp, has_basis and without_presolve must
            -- be true, and the first two aren't
            lp_solve = "Solving LP without presolve or useful basis"
        end
        ekk_instance_.lp_name_ = lp_solve
        -- If there is a valid HiGHS basis, refine any status values that
        -- are simply HighsBasisStatus::kNonbasic
        if basis_.useful then F.refineBasis(incumbent_lp, solution_, basis_) end
        this_solve_original_lp_time = timedSolveLp(incumbent_lp, lp_solve)
        return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveLp")
        self.run_data_.solve_time = this_solve_original_lp_time
        if return_status == HighsStatus.kError then return self:returnFromOptimizeModel(return_status, undo_mods) end
    else
        -- Possibly presolve - according to option_.presolve
        --
        -- If solving the relaxation of a MIP, make sure that LP presolve
        -- is used - so that rules assuming MIP properties are not applied.
        local presolve_clock = timer_ and timer_.presolve_clock
        local from_presolve_time = timerRead(timer_, presolve_clock)
        this_presolve_time = -from_presolve_time
        timerStart(timer_, presolve_clock)
        local force_lp_presolve = true
        self.model_presolve_status_ = self:runPresolve(force_lp_presolve)
        timerStop(timer_, presolve_clock)
        local to_presolve_time = timerRead(timer_, presolve_clock)
        this_presolve_time = this_presolve_time + to_presolve_time
        local presolve_ = member(self, "presolve_", "PresolveComponent")
        presolve_.info_.presolve_time = this_presolve_time
        self.run_data_.presolve_time = this_presolve_time

        -- Set an illegal local pivot threshold value that's updated after
        -- solving the presolved LP - if simplex is used
        local factor_pivot_threshold = -1

        -- Run solver.
        local have_optimal_solution = false
        -- ToDo Put solution of presolved problem in a separate method

        -- Record the number of iterations when PDLP is used to solve the
        -- presolved problem, since the iteration count is reset to zero
        -- if PDLP is used to clean up after postsolve
        local presolved_lp_pdlp_iteration_count = 0
        -- Log the presolve reductions
        F.reportPresolveReductions(log_options, self.model_presolve_status_, incumbent_lp,
            presolve_:getReducedProblem())
        self.run_data_.presolved_model_num_col = presolve_:getReducedProblem().num_col_
        self.run_data_.presolved_model_num_row = presolve_:getReducedProblem().num_row_
        self.run_data_.presolved_model_num_nz = presolve_:getReducedProblem().a_matrix_:numNz()
        local model_presolve_status_ = self.model_presolve_status_
        if model_presolve_status_ == HighsPresolveStatus.kNotPresolved then
            ekk_instance_.lp_name_ = "Original LP"
            this_solve_original_lp_time = timedSolveLp(incumbent_lp, "Not presolved: solving the LP")
            self.run_data_.solve_time = this_solve_original_lp_time
            return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveLp")
            if return_status == HighsStatus.kError then
                return self:returnFromOptimizeModel(return_status, undo_mods)
            end
        elseif model_presolve_status_ == HighsPresolveStatus.kNotReduced then
            ekk_instance_.lp_name_ = "Unreduced LP"
            -- Log the presolve reductions
            this_solve_original_lp_time = timedSolveLp(incumbent_lp, "Problem not reduced by presolve: solving the LP")
            self.run_data_.solve_time = this_solve_original_lp_time
            return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveLp")
            if return_status == HighsStatus.kError then
                return self:returnFromOptimizeModel(return_status, undo_mods)
            end
        elseif model_presolve_status_ == HighsPresolveStatus.kReduced then
            local reduced_lp = presolve_:getReducedProblem()
            reduced_lp.origin_name_ = "Reduced LP"
            reduced_lp:setMatrixDimensions()
            if H.kAllowDeveloperAssert then
                -- Validate the reduced LP
                --
                -- Although presolve can yield small values in the matrix,
                -- they are only stripped out (by assessLp) in debug. This
                -- suggests that they are no real danger to the simplex
                -- solver. The only danger is pivoting on them, but that
                -- implies that values of roughly that size have been chosen
                -- in the ratio test. Even with the filter, values of 1e-9
                -- could be in the matrix, and these would be bad
                -- pivots. Hence, since the small values may play a
                -- meaningful role in postsolve, then it's better to keep
                -- them.
                --
                -- ToDo. Analyse the extent of small value creation. See #1187
                -- (an assert of assessLp(reduced_lp, options_) == kOk: assert is dropped)
            else
                -- Just analyse extreme values: none is changed
                reduced_lp.a_matrix_:assessExtremeValues("of presolved problem ", options_)
            end
            call_status = F.cleanBounds(options_, reduced_lp)
            -- Ignore any warning from clean bounds since the original LP
            -- is still solved after presolve
            if interpretCallStatus(options_.log_options, call_status, return_status, "cleanBounds") ==
                HighsStatus.kError then
                return HighsStatus.kError
            end
            -- Solving the presolved LP with strictly reduced dimensions
            -- so ensure that the Ekk instance is cleared
            ekk_instance_:clear()
            ekk_instance_.lp_name_ = "Presolved LP"
            -- Don't try dual cut-off when solving the presolved LP, as the
            -- objective values aren't correct
            local save_objective_bound = options_.objective_bound
            options_.objective_bound = kHighsInf
            this_solve_presolved_lp_time = timedSolveLp(reduced_lp, "Solving the presolved LP")
            self.run_data_.solve_time = this_solve_presolved_lp_time
            if ekk_instance_.status_.initialised_for_solve then
                -- Record the pivot threshold resulting from solving the presolved LP
                -- with simplex
                factor_pivot_threshold = ekk_instance_.info_.factor_pivot_threshold
            end
            -- Restore the dual objective cut-off
            options_.objective_bound = save_objective_bound
            return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveLp")
            if return_status == HighsStatus.kError then
                return self:returnFromOptimizeModel(return_status, undo_mods)
            end
            presolved_lp_pdlp_iteration_count = info_.pdlp_iteration_count
            local model_status_ = self.model_status_
            have_optimal_solution = model_status_ == HighsModelStatus.kOptimal
            no_incumbent_lp_solution_or_basis = model_status_ == HighsModelStatus.kInfeasible or
                model_status_ == HighsModelStatus.kUnbounded or
                model_status_ == HighsModelStatus.kUnboundedOrInfeasible or
                model_status_ == HighsModelStatus.kTimeLimit or
                model_status_ == HighsModelStatus.kIterationLimit or
                model_status_ == HighsModelStatus.kInterrupt
            if no_incumbent_lp_solution_or_basis then
                -- Postsolve won't be performed, so clear the HEkk data
                -- corresponding to the (strictly reduced) presolved LP here
                ekk_instance_:clear()
                self:setHighsModelStatusAndClearSolutionAndBasis(model_status_)
            end
        elseif model_presolve_status_ == HighsPresolveStatus.kReducedToEmpty then
            -- Create a trivial optimal solution for postsolve to use
            solution_:clear()
            basis_:clear()
            basis_.debug_origin_name = "Presolve to empty"
            basis_.valid = true
            basis_.alien = false
            basis_.useful = true
            basis_.was_alien = false
            solution_.value_valid = true
            solution_.dual_valid = true
            have_optimal_solution = true
            -- Optimality will not be spotted if there's no basis
            -- postsolve
            self.model_status_ = HighsModelStatus.kOptimal
            self.run_data_.solve_time = 0
        elseif model_presolve_status_ == HighsPresolveStatus.kInfeasible then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kInfeasible)
            F.highsLogUser(log_options, HighsLogType.kInfo, "Problem status detected on presolve: %s\n",
                self:modelStatusToString(self.model_status_))
            return self:returnFromOptimizeModel(return_status, undo_mods)
        elseif model_presolve_status_ == HighsPresolveStatus.kUnboundedOrInfeasible then
            F.highsLogUser(log_options, HighsLogType.kInfo, "Problem status detected on presolve: %s\n",
                self:modelStatusToString(HighsModelStatus.kUnboundedOrInfeasible))
            if options_.allow_unbounded_or_infeasible then
                self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kUnboundedOrInfeasible)
                return self:returnFromOptimizeModel(return_status, undo_mods)
            end
            -- Presolve has returned kUnboundedOrInfeasible, but HiGHS
            -- can't return this. Use primal simplex solver on the original
            -- LP
            local save_return_status = return_status
            local save_options = options_:copy()
            options_.solver = "simplex"
            options_.simplex_strategy = H.kSimplexStrategyPrimal
            this_solve_original_lp_time = timedSolveLp(incumbent_lp,
                "Solving the original LP with primal simplex to determine infeasible or unbounded")
            -- Recover the options
            options_:assign(save_options)
            -- Primal simplex doesn't necessarily resolve the
            -- kUnboundedOrInfeasible case, as it may time out or reach
            -- the iteration count (#3383), or even fail
            local resolved = self.model_status_ == HighsModelStatus.kInfeasible or
                self.model_status_ == HighsModelStatus.kUnbounded
            if resolved then
                info_.valid = true
            else
                -- Unresolved, so return with result from presolve
                F.highsLogUser(log_options, HighsLogType.kInfo,
                    "Unable to resolve whether LP is unbounded or infeasible: primal simplex yields model status of %s\n",
                    self:modelStatusToString(self.model_status_))

                self.model_status_ = HighsModelStatus.kUnboundedOrInfeasible
                return_status = save_return_status
                self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kUnboundedOrInfeasible)
            end
            return self:returnFromOptimizeModel(return_status, undo_mods)
        elseif model_presolve_status_ == HighsPresolveStatus.kTimeout then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kTimeLimit)
            return self:returnFromOptimizeModel(HighsStatus.kWarning, undo_mods)
        elseif model_presolve_status_ == HighsPresolveStatus.kOutOfMemory then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kMemoryLimit)
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        elseif model_presolve_status_ == HighsPresolveStatus.kException then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kSolveError)
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        elseif model_presolve_status_ == HighsPresolveStatus.kMatrixValueError then
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kPresolveError)
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        else
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kPresolveError)
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        end
        -- End of presolve
        --
        -- Cases of infeasibility/unboundedness timeout and memory errors
        -- all handled, so just the successes remain

        -- Postsolve. Does nothing if there were no reductions during presolve.

        -- If presolve has been run assuming that there's no basis
        -- postsolve - allowing sparsify to be used in presolve -
        -- invalidate any basis
        if not may_require_basis_postsolve then self:invalidateBasis() end
        model_presolve_status_ = self.model_presolve_status_
        local have_optimal_reduced_solution = model_presolve_status_ == HighsPresolveStatus.kReducedToEmpty or
            (model_presolve_status_ == HighsPresolveStatus.kReduced and
                self.model_status_ == HighsModelStatus.kOptimal)
        local have_unknown_reduced_solution = model_presolve_status_ == HighsPresolveStatus.kReduced and
            self.model_status_ == HighsModelStatus.kUnknown
        -- Take a copy of the HighsInfo and HighsModelStatus for the
        -- presolved LP to determine whether a PDLP clean-up should be
        -- carried out
        local presolved_lp_info = info_:copy()
        local presolved_lp_model_status = self.model_status_
        if have_optimal_reduced_solution or have_unknown_reduced_solution then
            -- ToDo Put this in a separate method
            if have_unknown_reduced_solution then
                F.highsLogUser(options_.log_options, HighsLogType.kWarning,
                    "Running postsolve on non-optimal solution of reduced LP\n\n")
            end
            -- If presolve is nontrivial, extract the optimal solution
            -- and (any) basis for the presolved problem in order to generate
            -- the solution and basis for postsolve to use to generate a
            -- solution and basis that is, hopefully, optimal.
            --
            -- If there is a basis, optimality is confirmed or corrected by
            -- hot-starting the simplex solver
            --
            -- If there is no basis, then a KKT check is carried out, and
            -- used to determine whether a PDLP clean-up should be done
            presolve_.data_.recovered_solution_:assign(solution_)
            presolve_.data_.recovered_basis_:assign(basis_)

            if model_presolve_status_ == HighsPresolveStatus.kReduced then
                self:callLpKktCheck(presolve_:getReducedProblem(), "Before postsolve")
            end

            local postsolve_clock = timer_ and timer_.postsolve_clock
            this_postsolve_time = -timerRead(timer_, postsolve_clock)
            timerStart(timer_, postsolve_clock)
            local postsolve_status = self:runPostsolve()
            timerStop(timer_, postsolve_clock)
            this_postsolve_time = this_postsolve_time + timerRead(timer_, postsolve_clock)
            presolve_.info_.postsolve_time = this_postsolve_time
            self.run_data_.postsolve_time = this_postsolve_time

            if postsolve_status == HighsPostsolveStatus.kSolutionRecovered then
                -- Indicate that nontrivial postsolve has been performed
                if model_presolve_status_ == HighsPresolveStatus.kReduced or
                    model_presolve_status_ == HighsPresolveStatus.kReducedToEmpty then
                    F.highsLogUser(log_options, HighsLogType.kInfo, "Performed postsolve\n")
                end
                -- Set solution and its status
                solution_:clear()
                solution_:assign(presolve_.data_.recovered_solution_)
                solution_.value_valid = true
                if not basis_.valid then
                    -- Have a primal-dual solution, but no basis, since PDLP or
                    -- IPX without crossover were used. In the case of IPX, this
                    -- was because either run_crossover was "off" or "choose"
                    -- and IPX determined optimality
                    solution_.dual_valid = true
                    self:invalidateBasis()
                else
                    --
                    -- Hot-start the simplex solver for the incumbent LP
                    --
                    solution_.dual_valid = true
                    -- Set basis and its status
                    basis_.valid = true
                    basis_.useful = true
                    vecSet(basis_.col_status, presolve_.data_.recovered_basis_.col_status)
                    vecSet(basis_.row_status, presolve_.data_.recovered_basis_.row_status)
                    basis_.debug_origin_name = basis_.debug_origin_name .. ": after postsolve"
                    -- Basic primal activities are wrong after postsolve, so
                    -- possibly skip KKT check
                    local perform_kkt_check = true
                    if perform_kkt_check then
                        -- Possibly force debug to perform KKT check on what's
                        -- returned from postsolve
                        local force_debug = false
                        local save_highs_debug_level = options_.highs_debug_level
                        if force_debug then options_.highs_debug_level = H.kHighsDebugLevelCostly end
                        if debugCall("debugHighsSolution", options_, "After returning from postsolve", options_,
                                self.model_, solution_, basis_) == HighsDebugStatus.kLogicalError then
                            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
                        end
                        options_.highs_debug_level = save_highs_debug_level
                    end
                    -- Save the options to allow the best simplex strategy to
                    -- be used
                    local save_options = options_:copy()
                    local full_logging = false
                    if full_logging then options_.log_dev_level = H.kHighsLogDevLevelVerbose end
                    -- Force the use of simplex to clean up
                    options_.solver = H.kSimplexString
                    options_.simplex_strategy = H.kSimplexStrategyChoose
                    -- Ensure that the parallel solver isn't used
                    options_.simplex_min_concurrency = 1
                    options_.simplex_max_concurrency = 1
                    -- Use any pivot threshold resulting from solving the presolved LP
                    if factor_pivot_threshold > 0 then options_.factor_pivot_threshold = factor_pivot_threshold end
                    -- The basis returned from postsolve is just basic/nonbasic
                    -- and EKK expects a refined basis, so set it up now
                    F.refineBasis(incumbent_lp, solution_, basis_)
                    -- Scrap the EKK data from solving the presolved LP
                    ekk_instance_:invalidate()
                    ekk_instance_.lp_name_ = "Postsolve LP"
                    -- Set up the iteration count and timing records so that
                    -- adding the corresponding values after callSolveLp gives
                    -- difference
                    postsolve_iteration_count = -info_.simplex_iteration_count
                    this_solve_original_lp_time = timedSolveLp(incumbent_lp,
                        "Solving the original LP from the solution after postsolve")
                    self.run_data_.postsolve_time = self.run_data_.postsolve_time + this_solve_original_lp_time
                    -- Determine the iteration count
                    postsolve_iteration_count = postsolve_iteration_count + info_.simplex_iteration_count
                    --
                    return_status = HighsStatus.kOk
                    return_status = interpretCallStatus(log_options, call_status, return_status, "callSolveLp")
                    -- Recover the options
                    options_:assign(save_options)
                    if return_status == HighsStatus.kError then
                        return self:returnFromOptimizeModel(return_status, undo_mods)
                    end
                    self.run_data_.num_simplex_iterations_after_postsolve = postsolve_iteration_count
                    if postsolve_iteration_count > 0 then
                        F.highsLogUser(log_options, HighsLogType.kInfo,
                            "Required %d simplex iterations after postsolve\n", postsolve_iteration_count)
                    end
                end
            else
                -- Postsolve has failed, so any simplex data for the presolved
                -- problem is useless
                ekk_instance_:clear()
                F.highsLogUser(log_options, HighsLogType.kError, "Postsolve return status: %s\n",
                    F.utilPostsolveStatusToString(postsolve_status))
                self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kPostsolveError)
                return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
            end
        else
            self.run_data_.postsolve_time = 0
        end
        -- Final chance to resolve model_status_ ==
        -- HighsModelStatus::kUnknown after solver that doesn't yield a
        -- basis
        --
        -- Possibly clean up using PDLP
        local consider_pdlp_cleanup = false
        --[[
          !basis_.valid && model_status_ == HighsModelStatus::kUnknown &&
          options_.allow_pdlp_cleanup && !options_.run_centring;
        --]]
        if consider_pdlp_cleanup then
            local pdlp_cleanup_iteration_limit = 0
            local try
            try, pdlp_cleanup_iteration_limit = self:tryPdlpCleanup(pdlp_cleanup_iteration_limit, presolved_lp_info)
            if try then
                -- Primal/dual infeasibilities/residuals can be magnified in
                -- postsolve after PDLP, and IPX without crossover can fail,
                -- both leading to model_status_ == HighsModelStatus::kUnknown,
                -- so run PDLP on the original problem, starting from the
                -- incumbent solution
                local solver = options_.solver
                local pdlp_iteration_limit = options_.pdlp_iteration_limit
                F.highsLogUser(log_options, HighsLogType.kInfo,
                    "Unknown model status and no basis after initial solve " ..
                    "so use PDLP with KKT tolerance = %g and iteration limit = %d to " ..
                    "solve " ..
                    "the original LP from the incumbent solution after postsolve\n",
                    options_.kkt_tolerance, pdlp_cleanup_iteration_limit)
                options_.solver = H.kPdlpString
                options_.pdlp_iteration_limit = pdlp_cleanup_iteration_limit
                this_solve_original_lp_time = timedSolveLp(incumbent_lp,
                    "Using PDLP to solve the original LP from the solution after postsolve")
                -- Recover solver and time limit option values
                options_.solver = solver
                options_.pdlp_iteration_limit = pdlp_iteration_limit
                return_status = HighsStatus.kOk
                return_status = interpretCallStatus(log_options, call_status, return_status, "callSolveLp")
                if return_status == HighsStatus.kError then
                    return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
                end
                -- Update the number of PDLP, iterations, since the
                -- iteration count is reset to zero if PDLP is used to
                -- clean up after postsolve
                info_.pdlp_iteration_count = info_.pdlp_iteration_count + presolved_lp_pdlp_iteration_count
            end
        end
    end
    -- Cycling can yield model_status_ == HighsModelStatus::kNotset,
    --  assert(model_status_ != HighsModelStatus::kNotset);

    -- Unless the model status was determined using the strictly reduced LP, the
    -- HiGHS info is valid
    if not no_incumbent_lp_solution_or_basis then
        self:callLpKktCheck(self.model_.lp_)
        info_.valid = true
    end

    -- (the timing report that follows in HiGHS is all highsLogDev, which is dropped)

    -- Assess success according to the model status, regardless of
    -- whether anything worse has happened earlier
    return_status = F.highsStatusFromHighsModelStatus(self.model_status_)
    return self:returnFromOptimizeModel(return_status, undo_mods)
end

-- HighsStatus getStandardFormLp(HighsInt& num_col, HighsInt& num_row, HighsInt& num_nz, double& offset,
--                               double* cost, double* rhs, HighsInt* start, HighsInt* index, double* value):
-- returns status, num_col, num_row, num_nz, offset
function Highs:getStandardFormLp(cost, rhs, start, index, value)
    self:logHeader()
    if not self.standard_form_valid_ then
        local status = self:formStandardFormLp()
        if status ~= HighsStatus.kOk then return status end
    end
    local standard_form_matrix_ = self.standard_form_matrix_
    local num_col = self.standard_form_cost_.n
    local num_row = self.standard_form_rhs_.n
    local num_nz = standard_form_matrix_.start_[num_col]
    local offset = self.standard_form_offset_
    for iCol = 0, num_col - 1 do
        if cost then cost[iCol] = self.standard_form_cost_[iCol] end
        if start then start[iCol] = standard_form_matrix_.start_[iCol] end
        if index or value then
            for iEl = standard_form_matrix_.start_[iCol], standard_form_matrix_.start_[iCol + 1] - 1 do
                if index then index[iEl] = standard_form_matrix_.index_[iEl] end
                if value then value[iEl] = standard_form_matrix_.value_[iEl] end
            end
        end
    end
    if start then start[num_col] = standard_form_matrix_.start_[num_col] end
    if rhs then
        for iRow = 0, num_row - 1 do rhs[iRow] = self.standard_form_rhs_[iRow] end
    end
    return HighsStatus.kOk, num_col, num_row, num_nz, offset
end

function Highs:getPresolvedLp() return self.presolved_model_.lp_ end

function Highs:getPresolvedModel() return self.presolved_model_ end

function Highs:getPresolveLog() return self.presolve_log_ end

-- const HighsInt* getPresolveOrigColsIndex() const: the vector
function Highs:getPresolveOrigColsIndex()
    return member(self, "presolve_", "PresolveComponent").data_.postSolveStack:getOrigColIndex()
end

function Highs:getPresolveOrigRowsIndex()
    return member(self, "presolve_", "PresolveComponent").data_.postSolveStack:getOrigRowIndex()
end

-- HighsStatus getFixedLp(HighsLp& lp) const: returns status, lp
function Highs:getFixedLp()
    self:logHeader()
    local options_ = self.options_
    local lp = HighsLp.new()
    if not self.model_.lp_:isMip() then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Incumbent model is not a MIP, so cannot form fixed LP\n")
        return HighsStatus.kError, lp
    end
    if not self.solution_.value_valid then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Incumbent model does not have a valid solution, so cannot form fixed LP\n")
        return HighsStatus.kError, lp
    end
    lp = self.model_.lp_:copy()
    local integrality = vecCopy(self.model_.lp_.integrality_)
    vecClear(lp.integrality_)
    local num_non_conts_fractional = 0
    local max_fractional = 0
    for iCol = 0, self.model_.lp_.num_col_ - 1 do
        local value = self.solution_.col_value[iCol]
        -- Fix integer and semi-integer variables at their
        -- value. Semi-continuous variables are fixed at zero if they are
        -- closer to zero than their lower bound
        if integrality[iCol] == HighsVarType.kInteger or integrality[iCol] == HighsVarType.kSemiInteger or
            (integrality[iCol] == HighsVarType.kSemiContinuous and value < lp.col_lower_[iCol] - value) then
            local fractional = fractionality(value)
            if fractional > options_.mip_feasibility_tolerance then
                num_non_conts_fractional = num_non_conts_fractional + 1
                max_fractional = stdmax(fractional, max_fractional)
            end
            lp.col_lower_[iCol] = value
            lp.col_upper_[iCol] = value
        end
    end
    if num_non_conts_fractional ~= 0 then
        F.highsLogUser(options_.log_options, HighsLogType.kWarning,
            "Fixed LP has %d variables fixed at max fractional value of %g\n", num_non_conts_fractional,
            max_fractional)
        return HighsStatus.kWarning, lp
    end
    return HighsStatus.kOk, lp
end

function Highs:getLp() return self.model_.lp_ end

function Highs:getModel() return self.model_ end

function Highs:getSolution() return self.solution_ end

function Highs:getIisLp() return member(self, "iis_", "HighsIis").model_.lp_ end

function Highs:zeroAllClocks()
    if self.timer_ then self.timer_:zeroAllClocks() end
end

function Highs:getSavedMipSolutions() return self.saved_objective_and_solution_ end

function Highs:getICrashInfo() return member(self, "icrash_info_", "ICrashInfo") end

function Highs:getBasis() return self.basis_ end

-- const HighsModelStatus& getModelStatus() const, and the deprecated
-- const HighsModelStatus& getModelStatus(const bool scaled_model) const (HighsDeprecated.cpp)
function Highs:getModelStatus(...)
    if select("#", ...) > 0 then
        self:deprecationMessage("getModelStatus(const bool scaled_model)", "getModelStatus()")
    end
    return self.model_status_
end

function Highs:getModelPresolveStatus() return self.model_presolve_status_ end

-- HighsStatus getDualRay(bool& has_dual_ray, double* dual_ray_value = nullptr): returns status, has_dual_ray
function Highs:getDualRay(dual_ray_value)
    self:logHeader()
    local has_dual_ray = false
    return self:getDualRayInterface(has_dual_ray, dual_ray_value)
end

-- HighsStatus getDualRaySparse(bool& has_dual_ray, HVector& row_ep_buffer): returns status, has_dual_ray
function Highs:getDualRaySparse(row_ep_buffer)
    self:logHeader()
    local ekk_instance_ = self.ekk_instance_
    local has_dual_ray = ekk_instance_.dual_ray_record_.index ~= H.kNoRayIndex
    if has_dual_ray then
        ekk_instance_:setNlaPointersForLpAndScale(self.model_.lp_)
        row_ep_buffer:clear()
        row_ep_buffer.count = 1
        row_ep_buffer.packFlag = true
        local iRow = ekk_instance_.dual_ray_record_.index
        row_ep_buffer.index[0] = iRow
        row_ep_buffer.array[iRow] = ekk_instance_.dual_ray_record_.sign

        ekk_instance_:btran(row_ep_buffer, ekk_instance_.info_.row_ep_density)
    end

    return HighsStatus.kOk, has_dual_ray
end

-- HighsStatus getDualUnboundednessDirection(bool& has_dual_unboundedness_direction,
--                                           double* dual_unboundedness_direction_value = nullptr):
-- returns status, has_dual_unboundedness_direction
function Highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
    self:logHeader()
    local has_dual_unboundedness_direction
    if dual_unboundedness_direction_value then
        local dual_ray_value = vecNew(self.model_.lp_.num_row_, 0)
        local status
        status, has_dual_unboundedness_direction = self:getDualRay(dual_ray_value)
        if status ~= HighsStatus.kOk or not has_dual_unboundedness_direction then
            return HighsStatus.kError, has_dual_unboundedness_direction
        end
        local dual_unboundedness_direction = vec()
        self.model_.lp_.a_matrix_:productTransposeQuad(dual_unboundedness_direction, dual_ray_value)
        for iCol = 0, self.model_.lp_.num_col_ - 1 do
            dual_unboundedness_direction_value[iCol] = dual_unboundedness_direction[iCol]
        end
    else
        return self:getDualRay(nil)
    end
    return HighsStatus.kOk, has_dual_unboundedness_direction
end

-- HighsStatus getPrimalRay(bool& has_primal_ray, double* primal_ray_value = nullptr):
-- returns status, has_primal_ray
function Highs:getPrimalRay(primal_ray_value)
    self:logHeader()
    local has_primal_ray = false
    return self:getPrimalRayInterface(has_primal_ray, primal_ray_value)
end

-- HighsStatus getRanging(HighsRanging& ranging): returns status, ranging (a copy of ranging_)
function Highs:getRanging()
    self:logHeader()
    local profiling = class("HighsProfiling").new()
    local already_profiling = self.profiling_ ~= nil
    if not already_profiling then self:initializeSingleThreadedProfiling(profiling) end
    local return_status = self:getRangingInterface()
    if not already_profiling then self:clearProfiling() end
    local ranging = member(self, "ranging_", "HighsRanging"):copy()
    return return_status, ranging
end

function Highs:feasibilityRelaxation(global_lower_penalty, global_upper_penalty, global_rhs_penalty,
                                     local_lower_penalty, local_upper_penalty, local_rhs_penalty)
    self:logHeader()
    return self:elasticityFilter(global_lower_penalty, global_upper_penalty, global_rhs_penalty, local_lower_penalty,
        local_upper_penalty, local_rhs_penalty)
end

-- HighsStatus getIllConditioning(HighsIllConditioning& ill_conditioning, const bool constraint,
--                                const HighsInt method = 0, const double ill_conditioning_bound = 1e-4):
-- returns status, ill_conditioning
function Highs:getIllConditioning(constraint, method, ill_conditioning_bound)
    if method == nil then method = 0 end
    if ill_conditioning_bound == nil then ill_conditioning_bound = 1e-4 end
    -- Cannot be const, as calculations ensure that the incumbent LP is
    -- column-wise
    self:logHeader()
    local ill_conditioning = H.HighsIllConditioning.new()
    if not self.basis_.valid then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Cannot get ill-conditioning without a valid basis\n")
        return HighsStatus.kError, ill_conditioning
    end
    return self:computeIllConditioning(ill_conditioning, constraint, method, ill_conditioning_bound),
        ill_conditioning
end

-- returns status, suggested_objective_scale, suggested_bound_scale
function Highs:getObjectiveBoundScaling()
    self:logHeader()
    local data = H.HighsUserScaleData.new()
    F.initialiseUserScaleData(self.options_, data)
    self.model_.lp_.a_matrix_:ensureColwise()
    F.assessExcessiveObjectiveBoundScaling(self.options_, self.model_, data)
    return HighsStatus.kOk, data.suggested_user_objective_scale, data.suggested_user_bound_scale
end

-- HighsStatus getIis(HighsIis& iis): returns status, iis (a copy of iis_)
function Highs:getIis()
    self:logHeader()
    local return_status = self:getIisInterface()
    local iis = member(self, "iis_", "HighsIis"):copy()
    return return_status, iis
end

function Highs:getObjectiveValue() return self.info_.objective_function_value end

-- returns status, dual_objective_value
function Highs:getDualObjectiveValue()
    self:logHeader()
    local have_dual_objective_value, dual_objective_function_value =
        F.computeDualObjectiveValue(self.model_, self.solution_)
    return have_dual_objective_value and HighsStatus.kOk or HighsStatus.kError, dual_objective_function_value
end

function Highs:hasInvert() return self.ekk_instance_.status_.has_invert end

function Highs:getBasicVariables(basic_variables)
    self:logHeader()
    if basic_variables == nil then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError, "getBasicVariables: basic_variables is NULL\n")
        return HighsStatus.kError
    end
    local profiling = class("HighsProfiling").new()
    local already_profiling = self.profiling_ ~= nil
    if not already_profiling then self:initializeSingleThreadedProfiling(profiling) end
    local status = self:getBasicVariablesInterface(basic_variables)
    if not already_profiling then self:clearProfiling() end
    return status
end

function Highs:getBasisInverseRowSparse(row, row_ep_buffer)
    self:logHeader()
    local ekk_instance_ = self.ekk_instance_
    ekk_instance_:setNlaPointersForLpAndScale(self.model_.lp_)
    row_ep_buffer:clear()
    row_ep_buffer.count = 1
    row_ep_buffer.index[0] = row
    row_ep_buffer.array[row] = 1
    row_ep_buffer.packFlag = true

    ekk_instance_:btran(row_ep_buffer, ekk_instance_.info_.row_ep_density)

    return HighsStatus.kOk
end

-- HighsStatus getBasisInverseRow(const HighsInt row, double* row_vector, HighsInt* row_num_nz = nullptr,
--                                HighsInt* row_indices = nullptr): returns status, row_num_nz
function Highs:getBasisInverseRow(row, row_vector, row_indices)
    self:logHeader()
    local options_ = self.options_
    if row_vector == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getBasisInverseRow: row_vector is NULL\n")
        return HighsStatus.kError
    end
    -- row_indices can be NULL - it's the trigger that determines
    -- whether they are identified or not
    local num_row = self.model_.lp_.num_row_
    if row < 0 or row >= num_row then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Row index %d out of range [0, %d] in getBasisInverseRow\n", row, num_row - 1)
        return HighsStatus.kError
    end
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getBasisInverseRow") end
    -- Compute a row i of the inverse of the basis matrix by solving B^Tx=e_i
    local rhs = vecNew(num_row, 0)
    rhs[row] = 1
    local _, row_num_nz = self:basisSolveInterface(rhs, row_vector, row_indices, true)
    return HighsStatus.kOk, row_num_nz
end

-- returns status, col_num_nz
function Highs:getBasisInverseCol(col, col_vector, col_indices)
    self:logHeader()
    local options_ = self.options_
    if col_vector == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getBasisInverseCol: col_vector is NULL\n")
        return HighsStatus.kError
    end
    -- col_indices can be NULL - it's the trigger that determines
    -- whether they are identified or not
    local num_row = self.model_.lp_.num_row_
    if col < 0 or col >= num_row then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Column index %d out of range [0, %d] in getBasisInverseCol\n", col, num_row - 1)
        return HighsStatus.kError
    end
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getBasisInverseCol") end
    -- Compute a col i of the inverse of the basis matrix by solving Bx=e_i
    local rhs = vecNew(num_row, 0)
    rhs[col] = 1
    local _, col_num_nz = self:basisSolveInterface(rhs, col_vector, col_indices, false)
    return HighsStatus.kOk, col_num_nz
end

-- returns status, solution_num_nz
function Highs:getBasisSolve(Xrhs, solution_vector, solution_indices)
    self:logHeader()
    local options_ = self.options_
    if Xrhs == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getBasisSolve: Xrhs is NULL\n")
        return HighsStatus.kError
    end
    if solution_vector == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getBasisSolve: solution_vector is NULL\n")
        return HighsStatus.kError
    end
    -- solution_indices can be NULL - it's the trigger that determines
    -- whether they are identified or not
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getBasisSolve") end
    local num_row = self.model_.lp_.num_row_
    local rhs = vecNew(num_row, 0)
    for row = 0, num_row - 1 do rhs[row] = Xrhs[row] end
    local _, solution_num_nz = self:basisSolveInterface(rhs, solution_vector, solution_indices, false)
    return HighsStatus.kOk, solution_num_nz
end

-- returns status, solution_num_nz
function Highs:getBasisTransposeSolve(Xrhs, solution_vector, solution_indices)
    self:logHeader()
    local options_ = self.options_
    if Xrhs == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getBasisTransposeSolve: Xrhs is NULL\n")
        return HighsStatus.kError
    end
    if solution_vector == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getBasisTransposeSolve: solution_vector is NULL\n")
        return HighsStatus.kError
    end
    -- solution_indices can be NULL - it's the trigger that determines
    -- whether they are identified or not
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getBasisTransposeSolve") end
    local num_row = self.model_.lp_.num_row_
    local rhs = vecNew(num_row, 0)
    for row = 0, num_row - 1 do rhs[row] = Xrhs[row] end
    local _, solution_num_nz = self:basisSolveInterface(rhs, solution_vector, solution_indices, true)
    return HighsStatus.kOk, solution_num_nz
end

-- HighsStatus getReducedRow(const HighsInt row, double* row_vector, HighsInt* row_num_nz = nullptr,
--                           HighsInt* row_indices = nullptr, const double* pass_basis_inverse_row_vector = nullptr):
-- returns status, row_num_nz. The number of nonzeros is counted when the indices are asked for (in
-- C++, when the pointer row_num_nz is given, which the callers pass together with row_indices).
function Highs:getReducedRow(row, row_vector, row_indices, pass_basis_inverse_row_vector)
    self:logHeader()
    local options_ = self.options_
    local lp = self.model_.lp_
    -- Ensure that the LP is column-wise
    lp:ensureColwise()
    if row_vector == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getReducedRow: row_vector is NULL\n")
        return HighsStatus.kError
    end
    -- row_indices can be NULL - it's the trigger that determines
    -- whether they are identified or not pass_basis_inverse_row_vector
    -- NULL - it's the trigger to determine whether it's computed or not
    if row < 0 or row >= lp.num_row_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Row index %d out of range [0, %d] in getReducedRow\n", row, lp.num_row_ - 1)
        return HighsStatus.kError
    end
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getReducedRow") end
    local num_row = lp.num_row_
    local basis_inverse_row = vec()
    local basis_inverse_row_vector = pass_basis_inverse_row_vector
    if basis_inverse_row_vector == nil then
        local rhs = vecNew(num_row, 0)
        rhs[row] = 1
        vecResize(basis_inverse_row, num_row, 0)
        -- Form B^{-T}e_{row}
        self:basisSolveInterface(rhs, basis_inverse_row, nil, true)
        basis_inverse_row_vector = basis_inverse_row
    end
    local return_indices = row_indices ~= nil
    local row_num_nz
    if return_indices then row_num_nz = 0 end
    for col = 0, lp.num_col_ - 1 do
        local value = 0
        for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
            local iRow = lp.a_matrix_.index_[el]
            value = value + lp.a_matrix_.value_[el] * basis_inverse_row_vector[iRow]
        end
        row_vector[col] = 0
        if math_abs(value) > kHighsTiny then
            if return_indices then
                row_indices[row_num_nz] = col
                row_num_nz = row_num_nz + 1
            end
            row_vector[col] = value
        end
    end
    return HighsStatus.kOk, row_num_nz
end

-- returns status, col_num_nz
function Highs:getReducedColumn(col, col_vector, col_indices)
    self:logHeader()
    local options_ = self.options_
    local lp = self.model_.lp_
    -- Ensure that the LP is column-wise
    lp:ensureColwise()
    if col_vector == nil then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "getReducedColumn: col_vector is NULL\n")
        return HighsStatus.kError
    end
    -- col_indices can be NULL - it's the trigger that determines
    -- whether they are identified or not
    if col < 0 or col >= lp.num_col_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Column index %d out of range [0, %d] in getReducedColumn\n", col, lp.num_col_ - 1)
        return HighsStatus.kError
    end
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getReducedColumn") end
    local num_row = lp.num_row_
    local rhs = vecNew(num_row, 0)
    for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
        rhs[lp.a_matrix_.index_[el]] = lp.a_matrix_.value_[el]
    end
    local _, col_num_nz = self:basisSolveInterface(rhs, col_vector, col_indices, false)
    return HighsStatus.kOk, col_num_nz
end

-- HighsStatus getKappa(double& kappa, const bool exact = false, const bool report = false) const:
-- returns status, kappa
function Highs:getKappa(exact, report)
    if exact == nil then exact = false end
    if report == nil then report = false end
    self:logHeader()
    if not self.ekk_instance_.status_.has_invert then return self:invertRequirementError("getKappa") end
    local kappa = self.ekk_instance_:computeBasisCondition(self.model_.lp_, exact, report)
    return HighsStatus.kOk, kappa
end

function Highs:getNumCol() return self.model_.lp_.num_col_ end

function Highs:getNumRow() return self.model_.lp_.num_row_ end

function Highs:getNumNz() return self.model_.lp_:numNz() end

function Highs:getHessianNumNz() return self.model_.hessian_:numNz() end

-- HighsStatus setSolution(const HighsSolution& solution);
-- HighsStatus setSolution(const HighsInt num_entries, const HighsInt* index, const double* value);
function Highs:setSolution(a, index, value)
    if type(a) == "number" then
        local num_entries = a
        self:logHeader()
        local options_ = self.options_
        local lp = self.model_.lp_
        if lp.num_col_ == 0 then return HighsStatus.kOk end
        -- Check for illegalities, and warn about duplicates in index, but
        -- don't check for feasibility of values, as this will be done when
        -- setSolution is called below.
        local perform_feasibility_check = false
        local return_status = F.assessUserColValues(lp, options_, num_entries, index, value,
            perform_feasibility_check)
        if return_status == HighsStatus.kError then return return_status end

        -- Clear the solution, indicate the values not determined by the
        -- user, and insert the values determined by the user
        local new_solution = H.HighsSolution.new()
        F.assignUserColValues(lp.num_col_, new_solution.col_value, num_entries, index, value)
        return interpretCallStatus(options_.log_options, self:setSolution(new_solution), return_status, "setSolution")
    end
    local solution = a
    self:logHeader()
    local options_ = self.options_
    local solution_ = self.solution_
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    -- Determine whether a new solution will be defined. If so,
    -- the old solution and any basis are cleared
    local new_primal_solution = lp.num_col_ > 0 and solution.col_value.n >= lp.num_col_
    local new_dual_solution = lp.num_row_ > 0 and solution.row_dual.n >= lp.num_row_
    local new_solution = new_primal_solution or new_dual_solution

    if new_solution then
        self:invalidateSolverData()
    else
        -- Solution is rejected, so give a logging message and error
        -- return
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "setSolution: User solution is rejected due to mismatch between " ..
            "size of col_value and row_dual vectors (%d, %d) and number " ..
            "of columns and rows in the model (%d, %d)\n",
            solution.col_value.n, solution.row_dual.n, lp.num_col_, lp.num_row_)
        return HighsStatus.kError
    end

    local modifiable_solution = solution:copy()
    if new_primal_solution then
        -- There should be no error return from assessUserColValues, since
        -- this corresponds to index illegalities, but use it to warn about
        -- infeasibilities in value
        return_status = F.assessUserColValues(lp, options_, lp.num_col_, nil, solution.col_value)
        if lp.num_row_ > 0 then
            -- Worth computing the row values
            vecResize(modifiable_solution.row_value, lp.num_row_)
            -- Matrix must be column-wise
            lp.a_matrix_:ensureColwise()
            return_status = interpretCallStatus(options_.log_options, F.calculateRowValuesQuad(lp, modifiable_solution),
                return_status, "calculateRowValuesQuad")
            if return_status == HighsStatus.kError then return return_status end
        end
        vecSet(solution_.col_value, modifiable_solution.col_value)
        vecSet(solution_.row_value, modifiable_solution.row_value)
        solution_.value_valid = true
    end
    if new_dual_solution then
        if lp.num_col_ > 0 then
            -- Worth computing the column duals
            vecResize(modifiable_solution.col_dual, lp.num_col_)
            -- Matrix must be column-wise
            lp.a_matrix_:ensureColwise()
            return_status = interpretCallStatus(options_.log_options, F.calculateColDualsQuad(lp, modifiable_solution),
                return_status, "calculateColDuals")
            if return_status == HighsStatus.kError then return return_status end
        end
        vecSet(solution_.col_dual, modifiable_solution.col_dual)
        vecSet(solution_.row_dual, modifiable_solution.row_dual)
        solution_.dual_valid = true
    end
    return self:returnFromHighs(return_status)
end

-- HighsStatus getColOrRowName(const HighsLp& lp, const bool is_col, const HighsInt index,
--                             std::string& name) const: returns status, name
function Highs:getColOrRowName(lp, is_col, index)
    self:logHeader()
    local num_index = is_col and lp.num_col_ or lp.num_row_
    if index < 0 or index >= num_index then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Index %d for %s name is outside the range [0, num_%s = %d)\n", index, is_col and "column" or "row",
            is_col and "col" or "row", num_index)
        return HighsStatus.kError
    end
    local num_index_name = is_col and lp.col_names_.n or lp.row_names_.n
    if index >= num_index_name then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Index %d for %s name is outside the range [0, num_%s_name = %d)\n", index, is_col and "column" or "row",
            is_col and "col" or "row", num_index_name)
        return HighsStatus.kError
    end
    return HighsStatus.kOk, is_col and lp.col_names_[index] or lp.row_names_[index]
end

-- HighsStatus setCallback(HighsCallbackFunctionType user_callback, void* user_callback_data = nullptr)
function Highs:setCallback(user_callback, user_callback_data)
    self:logHeader()
    local callback_ = self.callback_
    local log_options = self.options_.log_options
    callback_:clear()
    callback_.user_callback = user_callback
    callback_.user_callback_data = user_callback_data

    log_options.user_callback = callback_.user_callback
    log_options.user_callback_data = callback_.user_callback_data
    log_options.user_callback_active = false
    return HighsStatus.kOk
end

-- HighsStatus setCallback(HighsCCallbackType c_callback, void* user_callback_data = nullptr): the C-style
-- callback is given HighsCallbackDataOut and HighsCallbackDataIn
function Highs:setCallbackC(c_callback, user_callback_data)
    self:logHeader()
    local callback_ = self.callback_
    local log_options = self.options_.log_options
    callback_:clear()
    callback_.user_callback = function(a, b, cb_out, cb_in, e)
        local cc_out = cb_out:HighsCallbackDataOut()
        local cc_in = H.HighsCallbackDataIn.new()
        if cb_in then cc_in = cb_in:HighsCallbackDataIn() end
        c_callback(a, b, cc_out, cc_in, e)
        if cb_in then cb_in:assign(cc_in) end -- copy the data in
    end
    callback_.user_callback_data = user_callback_data

    log_options.user_callback = callback_.user_callback
    log_options.user_callback_data = callback_.user_callback_data
    log_options.user_callback_active = false
    return HighsStatus.kOk
end

-- HighsStatus startCallback(const int callback_type) and (const HighsCallbackType callback_type)
function Highs:startCallback(callback_type)
    self:logHeader()
    local callback_type_ok = callback_type >= H.kCallbackMin and callback_type <= H.kCallbackMax
    if not callback_type_ok then return HighsStatus.kError end
    if not self.callback_.user_callback then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Cannot start callback when user_callback not defined\n")
        return HighsStatus.kError
    end
    self.callback_.active[callback_type] = true
    -- Possibly modify the logging callback activity
    if callback_type == H.kCallbackLogging then self.options_.log_options.user_callback_active = true end
    return HighsStatus.kOk
end

-- HighsStatus stopCallback(const int callback_type) and (const HighsCallbackType callback_type)
function Highs:stopCallback(callback_type)
    self:logHeader()
    local callback_type_ok = callback_type >= H.kCallbackMin and callback_type <= H.kCallbackMax
    if not callback_type_ok then return HighsStatus.kError end
    if not self.callback_.user_callback then
        F.highsLogUser(self.options_.log_options, HighsLogType.kWarning,
            "Cannot stop callback when user_callback not defined\n")
        return HighsStatus.kWarning
    end
    self.callback_.active[callback_type] = false
    -- Possibly modify the logging callback activity
    if callback_type == H.kCallbackLogging then self.options_.log_options.user_callback_active = false end
    return HighsStatus.kOk
end

-- HighsStatus setBasis(const HighsBasis& basis, const std::string& origin = "");
-- HighsStatus setBasis();
function Highs:setBasis(basis, origin)
    self:logHeader()
    local basis_ = self.basis_
    if basis == nil then
        -- Invalidate the basis for HiGHS
        --
        -- Don't set to logical basis since that causes presolve to be
        -- skipped
        self:invalidateBasis()
        -- Follow implications of a new HiGHS basis
        self:newHighsBasis()
        -- Can't use returnFromHighs since...
        return HighsStatus.kOk
    end
    if origin == nil then origin = "" end
    local options_ = self.options_
    local lp = self.model_.lp_
    if basis.alien then
        -- An alien basis needs to be checked properly, since it may be
        -- singular, or even incomplete.
        if lp.num_row_ == 0 then
            -- Special case where there are no rows, so no singularity
            -- issues. All columns with basic status must be set nonbasic
            for iCol = 0, lp.num_col_ - 1 do
                basis_.col_status[iCol] = basis.col_status[iCol] == HighsBasisStatus.kBasic and
                    HighsBasisStatus.kNonbasic or basis.col_status[iCol]
            end
            basis_.alien = false
        else
            -- Check whether a new basis can be defined
            if not F.isBasisRightSize(lp, basis) then
                F.highsLogUser(options_.log_options, HighsLogType.kError,
                    "setBasis: User basis is rejected due to mismatch between " ..
                    "size of column and row status vectors (%d, %d) and number " ..
                    "of columns and rows in the model (%d, %d)\n",
                    basis_.col_status.n, basis_.row_status.n, lp.num_col_, lp.num_row_)
                return HighsStatus.kError
            end
            local modifiable_basis = basis:copy()
            modifiable_basis.was_alien = true
            -- May not have profiling set up - if Highs::setBasis is called
            -- before Highs::run, so have to do it here, and has to be
            -- single-threaded
            local profiling = class("HighsProfiling").new()
            local already_profiling = self.profiling_ ~= nil
            if not already_profiling then self:initializeSingleThreadedProfiling(profiling) end
            local solver_object = class("HighsLpSolverObject").new(lp, modifiable_basis, self.solution_, self.info_,
                self.ekk_instance_, self.callback_, options_, self.timer_)
            solver_object:setProfiling(self.profiling_)
            local return_status = F.formSimplexLpBasisAndFactor(solver_object)
            if not already_profiling then self:clearProfiling() end
            if return_status ~= HighsStatus.kOk then return HighsStatus.kError end
            -- Update the HiGHS basis
            basis_:assign(modifiable_basis)
        end
    else
        -- Check the user-supplied basis
        if not F.isBasisConsistent(lp, basis) then
            F.highsLogUser(options_.log_options, HighsLogType.kError, "setBasis: invalid basis\n")
            return HighsStatus.kError
        end
        -- Update the HiGHS basis
        basis_:assign(basis)
    end
    basis_.valid = true
    basis_.useful = true
    if origin ~= "" then basis_.debug_origin_name = origin end

    -- Follow implications of a new HiGHS basis
    self:newHighsBasis()
    -- Can't use returnFromHighs since...
    return HighsStatus.kOk
end

function Highs:putIterate()
    -- Check that there is a simplex iterate to put
    if not self.ekk_instance_.status_.has_invert then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError, "putIterate: no simplex iterate to put\n")
        return HighsStatus.kError
    end
    self.ekk_instance_:putIterate()
    return self:returnFromHighs(HighsStatus.kOk)
end

function Highs:getIterate()
    -- Check that there is a simplex iterate to get
    if not self.ekk_instance_.status_.initialised_for_new_lp then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError, "getIterate: no simplex iterate to get\n")
        return HighsStatus.kError
    end
    local call_status = self.ekk_instance_:getIterate()
    if call_status ~= HighsStatus.kOk then return call_status end
    -- Get the corresponding HiGHS basis
    self.basis_:assign(self.ekk_instance_:getHighsBasis(self.model_.lp_))
    -- Clear everything else
    self:invalidateModelStatusSolutionAndInfo()
    return self:returnFromHighs(HighsStatus.kOk)
end

-- HighsStatus addCol(const double cost, const double lower_bound, const double upper_bound,
--                    const HighsInt num_new_nz, const HighsInt* indices, const double* values)
function Highs:addCol(cost, lower_bound, upper_bound, num_new_nz, indices, values)
    self:logHeader()
    local starts = vec(0)
    return self:addCols(1, vec(cost), vec(lower_bound), vec(upper_bound), num_new_nz, starts, indices, values)
end

function Highs:addCols(num_new_col, costs, lower_bounds, upper_bounds, num_new_nz, starts, indices, values)
    self:logHeader()
    local return_status = HighsStatus.kOk
    self:clearDerivedModelProperties()
    return_status = interpretCallStatus(self.options_.log_options,
        self:addColsInterface(num_new_col, costs, lower_bounds, upper_bounds, num_new_nz, starts, indices, values),
        return_status, "addCols")
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

-- HighsStatus addVar(const double lower = 0, const double upper = kHighsInf)
function Highs:addVar(lower, upper)
    if lower == nil then lower = 0 end
    if upper == nil then upper = kHighsInf end
    return self:addVars(1, vec(lower), vec(upper))
end

function Highs:addVars(num_new_var, lower, upper)
    self:logHeader()
    local return_status = HighsStatus.kOk
    -- Avoid touching entry [0] of a vector of size 0
    if num_new_var <= 0 then return self:returnFromHighs(return_status) end
    local cost = vecNew(num_new_var, 0)
    return self:addCols(num_new_var, cost, lower, upper, 0, nil, nil, nil)
end

function Highs:addRow(lower_bound, upper_bound, num_new_nz, indices, values)
    self:logHeader()
    local starts = vec(0)
    return self:addRows(1, vec(lower_bound), vec(upper_bound), num_new_nz, starts, indices, values)
end

function Highs:addRows(num_new_row, lower_bounds, upper_bounds, num_new_nz, starts, indices, values)
    self:logHeader()
    local return_status = HighsStatus.kOk
    self:clearDerivedModelProperties()
    return_status = interpretCallStatus(self.options_.log_options,
        self:addRowsInterface(num_new_row, lower_bounds, upper_bounds, num_new_nz, starts, indices, values),
        return_status, "addRows")
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

function Highs:changeObjectiveSense(sense)
    self:logHeader()
    if (sense == ObjSense.kMinimize) ~= (self.model_.lp_.sense_ == ObjSense.kMinimize) then
        self.model_.lp_.sense_ = sense
        -- Nontrivial change
        self:clearDerivedModelProperties()
        self:invalidateModelStatusSolutionAndInfo()
    end
    return self:returnFromHighs(HighsStatus.kOk)
end

function Highs:changeObjectiveOffset(offset)
    self:logHeader()
    -- Update the objective value
    self.info_.objective_function_value = self.info_.objective_function_value + (offset - self.model_.lp_.offset_)
    self.model_.lp_.offset_ = offset
    self.presolved_model_.lp_.offset_ = self.presolved_model_.lp_.offset_ + offset
    return self:returnFromHighs(HighsStatus.kOk)
end

function Highs:changeColIntegrality(col, integrality)
    self:logHeader()
    return self:changeColsIntegrality(1, vec(col), vec(integrality))
end

-- static HighsStatus analyseSetCreateError(...)
local function analyseSetCreateError(log_options, method, create_error, ordered, num_set_entries, set, dimension)
    if create_error == H.kIndexCollectionCreateIllegalSetSize then
        F.highsLogUser(log_options, HighsLogType.kError, "Set supplied to Highs::%s has illegal size of %d\n", method,
            num_set_entries)
    elseif create_error == H.kIndexCollectionCreateIllegalSetOrder then
        if ordered then
            -- Creating an index_collection data structure for the set
            -- includes a test that the indices increase strictly. If this
            -- is not the case then, since an increasing set was created
            -- locally, it must contain duplicate entries. return with an
            -- error
            F.highsLogUser(log_options, HighsLogType.kError, "Set supplied to Highs::%s contains duplicate entries\n",
                method)
        else
            F.highsLogUser(log_options, HighsLogType.kError, "Set supplied to Highs::%s not ordered\n", method)
        end
    elseif create_error < 0 then
        local illegal_set_index = -1 - create_error
        local illegal_set_entry = set[illegal_set_index]
        F.highsLogUser(log_options, HighsLogType.kError,
            "Set supplied to Highs::%s has entry %d of %d out of range [0, %d)\n", method, illegal_set_index,
            illegal_set_entry, dimension)
    end
    return HighsStatus.kError
end

-- HighsStatus changeColsIntegrality(const HighsInt from_col, const HighsInt to_col, const HighsVarType* integrality);
-- HighsStatus changeColsIntegrality(const HighsInt num_set_entries, const HighsInt* set,
--                                   const HighsVarType* integrality);
-- HighsStatus changeColsIntegrality(const HighsInt* mask, const HighsVarType* integrality);
function Highs:changeColsIntegrality(a, b, c)
    self:logHeader()
    local options_ = self.options_
    local num_col = self.model_.lp_.num_col_
    if type(a) == "table" then
        local mask, integrality = a, b
        self:clearPresolve()
        local index_collection = HighsIndexCollection.new()
        create(index_collection, mask, num_col)
        local return_status = self:changeIntegralityInterface(index_collection, integrality)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    elseif type(b) == "number" then
        local from_col, to_col, integrality = a, b, c
        self:clearPresolve()
        local index_collection = HighsIndexCollection.new()
        local create_error = create(index_collection, from_col, to_col, num_col)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::changeColsIntegrality is out of range [0, %d)\n", from_col,
                to_col, num_col)
            return HighsStatus.kError
        end
        local call_status = self:changeIntegralityInterface(index_collection, integrality)
        local return_status = HighsStatus.kOk
        return_status = interpretCallStatus(options_.log_options, call_status, return_status, "changeIntegrality")
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    end
    local num_set_entries, set, integrality = a, b, c
    if num_set_entries == 0 then return HighsStatus.kOk end
    self:clearPresolve()
    -- Ensure that the set and data are in ascending order
    local local_integrality = vecAssignRangeCopy(integrality, num_set_entries)
    local local_set = vecAssignRangeCopy(set, num_set_entries)
    sortSetData(num_set_entries, local_set, integrality, local_integrality)
    local index_collection = HighsIndexCollection.new()
    local create_error = create(index_collection, num_set_entries, local_set, num_col)
    if create_error ~= 0 then
        return analyseSetCreateError(options_.log_options, "changeColsIntegrality", create_error, true,
            num_set_entries, local_set, num_col)
    end
    local return_status = self:changeIntegralityInterface(index_collection, local_integrality)
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

function Highs:clearIntegrality()
    vecClear(self.model_.lp_.integrality_)
    return HighsStatus.kOk
end

function Highs:changeColCost(col, cost)
    return self:changeColsCost(1, vec(col), vec(cost))
end

-- by range (from_col, to_col, cost), by set (num_set_entries, set, cost) and by mask (mask, cost)
function Highs:changeColsCost(a, b, c)
    self:logHeader()
    local options_ = self.options_
    local num_col = self.model_.lp_.num_col_
    if type(a) == "table" then
        local mask, cost = a, b
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        create(index_collection, mask, num_col)
        local return_status = self:changeCostsInterface(index_collection, cost)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    elseif type(b) == "number" then
        local from_col, to_col, cost = a, b, c
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        local create_error = create(index_collection, from_col, to_col, num_col)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::changeColsCost is out of range [0, %d)\n", from_col, to_col,
                num_col)
            return HighsStatus.kError
        end
        local return_status = self:changeCostsInterface(index_collection, cost)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    end
    local num_set_entries, set, cost = a, b, c
    if num_set_entries == 0 then return HighsStatus.kOk end
    -- Check for NULL data in "set" version of changeColsCost since
    -- values are sorted with set
    if doubleUserDataNotNull(options_.log_options, cost, "column costs") then return HighsStatus.kError end
    self:clearDerivedModelProperties()
    -- Ensure that the set and data are in ascending order
    local local_cost = vecAssignRangeCopy(cost, num_set_entries)
    local local_set = vecAssignRangeCopy(set, num_set_entries)
    sortSetData(num_set_entries, local_set, cost, nil, nil, local_cost, nil, nil)
    local index_collection = HighsIndexCollection.new()
    local create_error = create(index_collection, num_set_entries, local_set, num_col)
    if create_error ~= 0 then
        return analyseSetCreateError(options_.log_options, "changeColsCost", create_error, true, num_set_entries,
            local_set, num_col)
    end
    local return_status = self:changeCostsInterface(index_collection, local_cost)
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

function Highs:changeColBounds(col, lower, upper)
    self:logHeader()
    return self:changeColsBounds(1, vec(col), vec(lower), vec(upper))
end

-- by range (from_col, to_col, lower, upper), by set (num_set_entries, set, lower, upper) and by
-- mask (mask, lower, upper)
function Highs:changeColsBounds(a, b, c, d)
    self:logHeader()
    local options_ = self.options_
    local num_col = self.model_.lp_.num_col_
    if type(a) == "table" then
        local mask, lower, upper = a, b, c
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        create(index_collection, mask, num_col)
        local return_status = self:changeColBoundsInterface(index_collection, lower, upper)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    elseif type(b) == "number" then
        local from_col, to_col, lower, upper = a, b, c, d
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        local create_error = create(index_collection, from_col, to_col, num_col)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::changeColsBounds is out of range [0, %d)\n", from_col, to_col,
                num_col)
            return HighsStatus.kError
        end
        local return_status = self:changeColBoundsInterface(index_collection, lower, upper)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    end
    local num_set_entries, set, lower, upper = a, b, c, d
    if num_set_entries == 0 then return HighsStatus.kOk end
    -- Check for NULL data in "set" version of changeColsBounds since
    -- values are sorted with set
    local null_data = false
    null_data = doubleUserDataNotNull(options_.log_options, lower, "column lower bounds") or null_data
    null_data = doubleUserDataNotNull(options_.log_options, upper, "column upper bounds") or null_data
    if null_data then return HighsStatus.kError end
    self:clearDerivedModelProperties()
    -- Ensure that the set and data are in ascending order
    local local_lower = vecAssignRangeCopy(lower, num_set_entries)
    local local_upper = vecAssignRangeCopy(upper, num_set_entries)
    local local_set = vecAssignRangeCopy(set, num_set_entries)
    sortSetData(num_set_entries, local_set, lower, upper, nil, local_lower, local_upper, nil)
    local index_collection = HighsIndexCollection.new()
    local create_error = create(index_collection, num_set_entries, local_set, num_col)
    if create_error ~= 0 then
        return analyseSetCreateError(options_.log_options, "changeColsBounds", create_error, true, num_set_entries,
            local_set, num_col)
    end
    local return_status = self:changeColBoundsInterface(index_collection, local_lower, local_upper)
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

function Highs:changeRowBounds(row, lower, upper)
    self:logHeader()
    return self:changeRowsBounds(1, vec(row), vec(lower), vec(upper))
end

-- by range (from_row, to_row, lower, upper), by set (num_set_entries, set, lower, upper) and by
-- mask (mask, lower, upper)
function Highs:changeRowsBounds(a, b, c, d)
    self:logHeader()
    local options_ = self.options_
    local num_row = self.model_.lp_.num_row_
    if type(a) == "table" then
        local mask, lower, upper = a, b, c
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        create(index_collection, mask, num_row)
        local return_status = self:changeRowBoundsInterface(index_collection, lower, upper)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    elseif type(b) == "number" then
        local from_row, to_row, lower, upper = a, b, c, d
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        local create_error = create(index_collection, from_row, to_row, num_row)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::changeRowsBounds is out of range [0, %d)\n", from_row, to_row,
                num_row)
            return HighsStatus.kError
        end
        local return_status = self:changeRowBoundsInterface(index_collection, lower, upper)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        return self:returnFromHighs(return_status)
    end
    local num_set_entries, set, lower, upper = a, b, c, d
    if num_set_entries == 0 then return HighsStatus.kOk end
    -- Check for NULL data in "set" version of changeRowsBounds since
    -- values are sorted with set
    local null_data = false
    null_data = doubleUserDataNotNull(options_.log_options, lower, "row lower bounds") or null_data
    null_data = doubleUserDataNotNull(options_.log_options, upper, "row upper bounds") or null_data
    if null_data then return HighsStatus.kError end
    self:clearDerivedModelProperties()
    -- Ensure that the set and data are in ascending order
    local local_lower = vecAssignRangeCopy(lower, num_set_entries)
    local local_upper = vecAssignRangeCopy(upper, num_set_entries)
    local local_set = vecAssignRangeCopy(set, num_set_entries)
    sortSetData(num_set_entries, local_set, lower, upper, nil, local_lower, local_upper, nil)
    local index_collection = HighsIndexCollection.new()
    local create_error = create(index_collection, num_set_entries, local_set, num_row)
    if create_error ~= 0 then
        return analyseSetCreateError(options_.log_options, "changeRowsBounds", create_error, true, num_set_entries,
            local_set, num_row)
    end
    local return_status = self:changeRowBoundsInterface(index_collection, local_lower, local_upper)
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

function Highs:changeCoeff(row, col, value)
    self:logHeader()
    local options_ = self.options_
    if row < 0 or row >= self.model_.lp_.num_row_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Row %d supplied to Highs::changeCoeff is not in the range [0, %d]\n", row, self.model_.lp_.num_row_)
        return HighsStatus.kError
    end
    if col < 0 or col >= self.model_.lp_.num_col_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Col %d supplied to Highs::changeCoeff is not in the range [0, %d]\n", col, self.model_.lp_.num_col_)
        return HighsStatus.kError
    end
    local abs_value = math_abs(value)
    if abs_value >= options_.large_matrix_value then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "|Value| of %g supplied to Highs::changeCoeff is greater than %g\n", abs_value,
            options_.large_matrix_value)
        return HighsStatus.kError
    end
    return self:returnFromHighs(self:changeCoeffInterface(row, col, value))
end

function Highs:setMatrixFormat(desired_format)
    self.model_.lp_:setFormat(desired_format)
    return HighsStatus.kOk
end

function Highs:ensureColwise()
    self.model_.lp_:ensureColwise()
    return HighsStatus.kOk
end

function Highs:ensureRowwise()
    self.model_.lp_:ensureRowwise()
    return HighsStatus.kOk
end

-- returns status, sense
function Highs:getObjectiveSense() return HighsStatus.kOk, self.model_.lp_.sense_ end

-- returns status, offset
function Highs:getObjectiveOffset() return HighsStatus.kOk, self.model_.lp_.offset_ end

-- by range (from_col, to_col, ...), by set (num_set_entries, set, ...) and by mask (mask, ...), then
-- costs, lower, upper, start, index, value: returns status, num_col, num_nz
function Highs:getCols(a, b, ...)
    self:logHeader()
    local options_ = self.options_
    local num_col = self.model_.lp_.num_col_
    local index_collection = HighsIndexCollection.new()
    local costs, lower, upper, start, index, value
    if type(a) == "table" then
        local mask = a
        costs, lower, upper, start, index, value = b, ...
        create(index_collection, mask, num_col)
    elseif type(b) == "number" then
        local from_col, to_col = a, b
        costs, lower, upper, start, index, value = ...
        if from_col > to_col then
            -- Empty interval
            return HighsStatus.kOk, 0, 0
        end
        local create_error = create(index_collection, from_col, to_col, num_col)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::getCols is out of range [0, %d)\n", from_col, to_col, num_col)
            return HighsStatus.kError
        end
    else
        local num_set_entries, set = a, b
        costs, lower, upper, start, index, value = ...
        if num_set_entries == 0 then
            -- Empty interval
            return HighsStatus.kOk, 0, 0
        end
        local create_error = create(index_collection, num_set_entries, set, num_col)
        if create_error ~= 0 then
            return analyseSetCreateError(options_.log_options, "getCols", create_error, false, num_set_entries, set,
                num_col)
        end
    end
    local get_num_col, num_nz = self:getColsInterface(index_collection, costs, lower, upper, start, index, value)
    return HighsStatus.kOk, get_num_col, num_nz
end

-- returns status, name
function Highs:getColName(col)
    self:logHeader()
    return self:getColOrRowName(self.model_.lp_, true, col)
end

-- returns status, col
function Highs:getColByName(name)
    self:logHeader()
    local lp = self.model_.lp_
    if lp.col_names_.n == 0 then return HighsStatus.kError end
    if lp.col_hash_:size() == 0 then lp.col_hash_:form(lp.col_names_) end
    local from_method = "Highs::getColByName"
    local is_column = true
    return F.getIndexFromName(self.options_.log_options, from_method, is_column, name, lp.col_hash_, lp.col_names_)
end

-- returns status, integrality
function Highs:getColIntegrality(col)
    self:logHeader()
    local lp = self.model_.lp_
    if col < 0 or col >= lp.num_col_ then
        F.highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Index %d for column integrality is outside the range [0, num_col = %d)\n", col, lp.num_col_)
        return HighsStatus.kError
    end
    local integrality = col < lp.integrality_.n and lp.integrality_[col] or HighsVarType.kContinuous
    return HighsStatus.kOk, integrality
end

-- by range (from_row, to_row, ...), by set (num_set_entries, set, ...) and by mask (mask, ...), then
-- lower, upper, start, index, value: returns status, num_row, num_nz
function Highs:getRows(a, b, ...)
    self:logHeader()
    local options_ = self.options_
    local num_row = self.model_.lp_.num_row_
    local index_collection = HighsIndexCollection.new()
    local lower, upper, start, index, value
    if type(a) == "table" then
        local mask = a
        lower, upper, start, index, value = b, ...
        create(index_collection, mask, num_row)
    elseif type(b) == "number" then
        local from_row, to_row = a, b
        lower, upper, start, index, value = ...
        if from_row > to_row then
            -- Empty interval
            return HighsStatus.kOk, 0, 0
        end
        local create_error = create(index_collection, from_row, to_row, num_row)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::getRows is out of range [0, %d)\n", from_row, to_row, num_row)
            return HighsStatus.kError
        end
    else
        local num_set_entries, set = a, b
        lower, upper, start, index, value = ...
        if num_set_entries == 0 then return HighsStatus.kOk, 0, 0 end
        local create_error = create(index_collection, num_set_entries, set, num_row)
        if create_error ~= 0 then
            return analyseSetCreateError(options_.log_options, "getRows", create_error, false, num_set_entries, set,
                num_row)
        end
    end
    local get_num_row, num_nz = self:getRowsInterface(index_collection, lower, upper, start, index, value)
    return HighsStatus.kOk, get_num_row, num_nz
end

-- returns status, name
function Highs:getRowName(row)
    self:logHeader()
    return self:getColOrRowName(self.model_.lp_, false, row)
end

-- returns status, row
function Highs:getRowByName(name)
    self:logHeader()
    local lp = self.model_.lp_
    if lp.row_names_.n == 0 then return HighsStatus.kError end
    if lp.row_hash_:size() == 0 then lp.row_hash_:form(lp.row_names_) end
    local from_method = "Highs::getRowByName"
    local is_column = false
    return F.getIndexFromName(self.options_.log_options, from_method, is_column, name, lp.row_hash_, lp.row_names_)
end

-- returns status, value
function Highs:getCoeff(row, col)
    self:logHeader()
    local options_ = self.options_
    if row < 0 or row >= self.model_.lp_.num_row_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Row %d supplied to Highs::getCoeff is not in the range [0, %d]\n", row, self.model_.lp_.num_row_)
        return HighsStatus.kError
    end
    if col < 0 or col >= self.model_.lp_.num_col_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Col %d supplied to Highs::getCoeff is not in the range [0, %d]\n", col, self.model_.lp_.num_col_)
        return HighsStatus.kError
    end
    local value = self:getCoeffInterface(row, col)
    return HighsStatus.kOk, value
end

-- by range (from_col, to_col), by set (num_set_entries, set) and by mask (mask): the mask is
-- rewritten in place, as in C++
function Highs:deleteCols(a, b)
    self:logHeader()
    local options_ = self.options_
    if type(a) == "table" then
        local mask = a
        self:clearDerivedModelProperties()
        local original_num_col = self.model_.lp_.num_col_
        local index_collection = HighsIndexCollection.new()
        create(index_collection, mask, original_num_col)
        self:deleteColsInterface(index_collection)
        for iCol = 0, original_num_col - 1 do mask[iCol] = index_collection.mask_[iCol] end
        return self:returnFromHighs(HighsStatus.kOk)
    elseif type(b) == "number" then
        local from_col, to_col = a, b
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        local create_error = create(index_collection, from_col, to_col, self.model_.lp_.num_col_)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::deleteCols is out of range [0, %d)\n", from_col, to_col,
                self.model_.lp_.num_col_)
            return HighsStatus.kError
        end
        self:deleteColsInterface(index_collection)
        return self:returnFromHighs(HighsStatus.kOk)
    end
    local num_set_entries, set = a, b
    if num_set_entries == 0 then return HighsStatus.kOk end
    self:clearDerivedModelProperties()
    local index_collection = HighsIndexCollection.new()
    local create_error = create(index_collection, num_set_entries, set, self.model_.lp_.num_col_)
    if create_error ~= 0 then
        return analyseSetCreateError(options_.log_options, "deleteCols", create_error, false, num_set_entries, set,
            self.model_.lp_.num_col_)
    end
    self:deleteColsInterface(index_collection)
    return self:returnFromHighs(HighsStatus.kOk)
end

-- deleteVars(from_var, to_var), (num_set_entries, set) and (mask) are deleteCols
function Highs:deleteVars(a, b) return self:deleteCols(a, b) end

-- by range (from_row, to_row), by set (num_set_entries, set) and by mask (mask)
function Highs:deleteRows(a, b)
    self:logHeader()
    local options_ = self.options_
    if type(a) == "table" then
        local mask = a
        self:clearDerivedModelProperties()
        local original_num_row = self.model_.lp_.num_row_
        local index_collection = HighsIndexCollection.new()
        create(index_collection, mask, original_num_row)
        self:deleteRowsInterface(index_collection)
        for iRow = 0, original_num_row - 1 do mask[iRow] = index_collection.mask_[iRow] end
        return self:returnFromHighs(HighsStatus.kOk)
    elseif type(b) == "number" then
        local from_row, to_row = a, b
        self:clearDerivedModelProperties()
        local index_collection = HighsIndexCollection.new()
        local create_error = create(index_collection, from_row, to_row, self.model_.lp_.num_row_)
        if create_error ~= 0 then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Interval [%d, %d] supplied to Highs::deleteRows is out of range [0, %d)\n", from_row, to_row,
                self.model_.lp_.num_row_)
            return HighsStatus.kError
        end
        self:deleteRowsInterface(index_collection)
        return self:returnFromHighs(HighsStatus.kOk)
    end
    local num_set_entries, set = a, b
    if num_set_entries == 0 then return HighsStatus.kOk end
    self:clearDerivedModelProperties()
    local index_collection = HighsIndexCollection.new()
    local create_error = create(index_collection, num_set_entries, set, self.model_.lp_.num_row_)
    if create_error ~= 0 then
        return analyseSetCreateError(options_.log_options, "deleteRows", create_error, false, num_set_entries, set,
            self.model_.lp_.num_row_)
    end
    self:deleteRowsInterface(index_collection)
    return self:returnFromHighs(HighsStatus.kOk)
end

function Highs:scaleCol(col, scale_value)
    self:logHeader()
    local return_status = HighsStatus.kOk
    self:clearDerivedModelProperties()
    local call_status = self:scaleColInterface(col, scale_value)
    return_status = interpretCallStatus(self.options_.log_options, call_status, return_status, "scaleCol")
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

function Highs:scaleRow(row, scale_value)
    self:logHeader()
    local return_status = HighsStatus.kOk
    self:clearDerivedModelProperties()
    local call_status = self:scaleRowInterface(row, scale_value)
    return_status = interpretCallStatus(self.options_.log_options, call_status, return_status, "scaleRow")
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    return self:returnFromHighs(return_status)
end

-- HighsStatus postsolve(const HighsSolution& solution);
-- HighsStatus postsolve(const HighsSolution& solution, const HighsBasis& basis);
function Highs:postsolve(solution, basis)
    self:logHeader()
    if basis == nil then
        return self:postsolve(solution, H.HighsBasis.new())
    end
    local model_presolve_status_ = self.model_presolve_status_
    local can_run_postsolve = model_presolve_status_ == HighsPresolveStatus.kNotPresolved or
        model_presolve_status_ == HighsPresolveStatus.kNotReduced or
        model_presolve_status_ == HighsPresolveStatus.kReduced or
        model_presolve_status_ == HighsPresolveStatus.kReducedToEmpty or
        model_presolve_status_ == HighsPresolveStatus.kTimeout
    if not can_run_postsolve then
        F.highsLogUser(self.options_.log_options, HighsLogType.kWarning,
            "Cannot run postsolve with presolve status: %s\n", self:presolveStatusToString(model_presolve_status_))
        return HighsStatus.kWarning
    end
    local profiling = class("HighsProfiling").new()
    local already_profiling = self.profiling_ ~= nil
    if not already_profiling then self:initializeSingleThreadedProfiling(profiling) end
    local return_status = self:callRunPostsolve(solution, basis)
    if not already_profiling then self:clearProfiling() end
    return self:returnFromHighs(return_status)
end

-- HighsStatus writeSolution(const std::string& filename = "", const HighsInt style = kSolutionStyleRaw)
function Highs:writeSolution(filename, style)
    if filename == nil then filename = "" end
    if style == nil then style = H.kSolutionStyleRaw end
    self:logHeader()
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local call_status, file, file_type = self:openWriteFile(filename, "writeSolution")
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "openWriteFile")
    if return_status == HighsStatus.kError then return return_status end
    call_status = F.normaliseNames(options_.log_options, self.model_.lp_)
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "normaliseNames")

    -- Report to user that solution is being written
    if filename ~= "" then
        F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Writing the solution to %s\n", filename)
    end
    F.writeSolutionFile(file, options_, self.model_, self.basis_, self.solution_, self.info_, self.model_status_,
        style)
    if style == H.kSolutionStyleSparse then return self:returnFromWriteSolution(file, return_status) end
    if style == H.kSolutionStyleRaw then
        file:write("\n# Basis\n")
        F.writeBasisFile(file, options_, self.model_.lp_, self.basis_)
    end
    if options_.ranging == kHighsOnString then
        if self.model_:isMip() or self.model_:isQp() then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Cannot determine ranging information for MIP or QP\n")
            return_status = HighsStatus.kError
            return self:returnFromWriteSolution(file, return_status)
        end
        return_status = interpretCallStatus(options_.log_options, self:getRangingInterface(), return_status,
            "getRangingInterface")
        if return_status == HighsStatus.kError then return self:returnFromWriteSolution(file, return_status) end
        file:write("\n# Ranging\n")
        F.writeRangingFile(file, self.model_.lp_, self.info_.objective_function_value, self.basis_, self.solution_,
            member(self, "ranging_", "HighsRanging"), style)
    end
    return self:returnFromWriteSolution(file, return_status)
end

-- HighsStatus readSolution(const std::string& filename, const HighsInt style = kSolutionStyleRaw)
function Highs:readSolution(filename, style)
    if style == nil then style = H.kSolutionStyleRaw end
    self:logHeader()
    return F.readSolutionFile(filename, self.options_, self.model_.lp_, self.basis_, self.solution_, style)
end

-- returns status, valid, integral, feasible
function Highs:assessPrimalSolution()
    self:logHeader()
    return F.assessLpPrimalSolution("", self.options_, self.model_.lp_, self.solution_)
end

function Highs:highsStatusToString(status)
    if status == HighsStatus.kOk then
        return "Ok"
    elseif status == HighsStatus.kWarning then
        return "Warning"
    elseif status == HighsStatus.kError then
        return "Error"
    end
    return "Unrecognised Highs status"
end

function Highs:presolveStatusToString(presolve_status)
    if presolve_status == HighsPresolveStatus.kNotPresolved then
        return "Not presolved"
    elseif presolve_status == HighsPresolveStatus.kNotReduced then
        return "Not reduced"
    elseif presolve_status == HighsPresolveStatus.kInfeasible then
        return "Infeasible"
    elseif presolve_status == HighsPresolveStatus.kUnboundedOrInfeasible then
        return "Unbounded or infeasible"
    elseif presolve_status == HighsPresolveStatus.kReduced then
        return "Reduced"
    elseif presolve_status == HighsPresolveStatus.kReducedToEmpty then
        return "Reduced to empty"
    elseif presolve_status == HighsPresolveStatus.kTimeout then
        return "Timeout"
    elseif presolve_status == HighsPresolveStatus.kOutOfMemory then
        return "Memory allocation error"
    elseif presolve_status == HighsPresolveStatus.kException then
        return "Exception error"
    elseif presolve_status == HighsPresolveStatus.kMatrixValueError then
        return "Matrix value error"
    end
    return "Unrecognised presolve status"
end

function Highs:modelStatusToString(model_status) return F.utilModelStatusToString(model_status) end

function Highs:solutionStatusToString(solution_status) return F.utilSolutionStatusToString(solution_status) end

function Highs:basisStatusToString(basis_status) return F.utilBasisStatusToString(basis_status).full_ end

function Highs:basisValidityToString(basis_validity) return F.utilBasisValidityToString(basis_validity) end

function Highs:presolveRuleTypeToString(presolve_rule) return F.utilPresolveRuleTypeToString(presolve_rule) end

-- Private methods
function Highs:deprecationMessage(method_name, alt_method_name)
    if alt_method_name == "None" then
        F.highsLogUser(self.options_.log_options, HighsLogType.kWarning,
            "Method %s is deprecated: no alternative method\n", method_name)
    else
        F.highsLogUser(self.options_.log_options, HighsLogType.kWarning,
            "Method %s is deprecated: alternative method is %s\n", method_name, alt_method_name)
    end
end

-- HighsPresolveStatus runPresolve(const bool force_lp_presolve, const bool force_presolve = false)
function Highs:runPresolve(force_lp_presolve, force_presolve)
    if force_presolve == nil then force_presolve = false end
    local options_ = self.options_
    local presolve_ = member(self, "presolve_", "PresolveComponent")
    presolve_:clear()
    -- Exit if presolve is set to off (unless presolve is forced)
    if options_.presolve == kHighsOffString and not force_presolve then return HighsPresolveStatus.kNotPresolved end

    if self.model_:isEmpty() then
        -- Empty models shouldn't reach here, but this status would cause
        -- no harm if one did
        return HighsPresolveStatus.kNotReduced
    end

    -- Ensure that the LP is column-wise
    local original_lp = self.model_.lp_
    original_lp:ensureColwise()

    if original_lp.num_col_ == 0 and original_lp.num_row_ == 0 then return HighsPresolveStatus.kNullError end

    -- Ensure that the timer is running
    local timer_ = self.timer_
    if not timerRunning(timer_) then timerStart(timer_) end
    local start_presolve = timerRead(timer_)

    -- Set time limit.
    if options_.time_limit > 0 and options_.time_limit < kHighsInf then
        local left = options_.time_limit - start_presolve
        if left <= 0 then return HighsPresolveStatus.kTimeout end
    end

    -- Presolve.
    local presolve_return_status = HighsPresolveStatus.kNotPresolved
    if self.model_:isMip() and not force_lp_presolve then
        -- Use presolve for MIP
        --
        -- Presolved model is extracted now since it's part of solver,
        -- which is lost on return
        local solver = class("HighsMipSolver").new(self.callback_, options_, original_lp, self.solution_)
        solver:setProfiling(self.profiling_)
        -- Start the MIP solver's timer so that timeout in presolve can be
        -- identified
        timerStart(solver.timer_)
        -- Only place that HighsMipSolver::runMipPresolve is called
        solver:runMipPresolve(options_.presolve_reduction_limit)
        presolve_return_status = solver:getPresolveStatus()
        -- Assign values to data members of presolve_
        presolve_.data_.reduced_lp_:assign(solver:getPresolvedModel())
        presolve_.data_.postSolveStack = solver:getPostsolveStack()
        presolve_.presolve_status_ = presolve_return_status
        --    presolve_.data_.presolve_log_ =
    else
        -- Use presolve for LP (the timer is not passed: PORTING.md, but set
        -- as a field, for the log lines of presolve)
        presolve_:init(original_lp)
        presolve_.timer = timer_
        presolve_.options_ = options_
        if options_.time_limit > 0 and options_.time_limit < kHighsInf then
            local current = timerRead(timer_)
            local time_init = current - start_presolve
            local left = presolve_.options_.time_limit - time_init
            if left <= 0 then return HighsPresolveStatus.kTimeout end
        end

        presolve_return_status = presolve_:run()
    end

    -- Update reduction counts.
    self.presolve_log_.rule = vecCopy(presolve_:getPresolveLog().rule)
    local presolve_status_ = presolve_.presolve_status_
    if presolve_status_ == HighsPresolveStatus.kReduced then
        local reduced_lp = presolve_:getReducedProblem()
        presolve_.info_.n_cols_removed = original_lp.num_col_ - reduced_lp.num_col_
        presolve_.info_.n_rows_removed = original_lp.num_row_ - reduced_lp.num_row_
        presolve_.info_.n_nnz_removed = original_lp:numNz() - reduced_lp:numNz()
        -- Clear any scaling information inherited by the reduced LP
        reduced_lp:clearScale()
    elseif presolve_status_ == HighsPresolveStatus.kReducedToEmpty then
        presolve_.info_.n_cols_removed = original_lp.num_col_
        presolve_.info_.n_rows_removed = original_lp.num_row_
        presolve_.info_.n_nnz_removed = original_lp:numNz()
    end
    -- Presolve creates integrality vector for an LP, so clear it
    if not self.model_:isMip() then vecClear(presolve_.data_.reduced_lp_.integrality_) end

    return presolve_return_status
end

function Highs:runPostsolve()
    local presolve_ = member(self, "presolve_", "PresolveComponent")
    local options_ = self.options_
    local data_ = presolve_.data_
    -- assert(presolve_.has_run_);
    local have_primal_solution = data_.recovered_solution_.value_valid
    -- Need at least a primal solution
    if not have_primal_solution then return HighsPostsolveStatus.kNoPrimalSolutionError end
    local have_dual_solution = data_.recovered_solution_.dual_valid
    local report_3040_col = -578
    local have_basis = data_.recovered_basis_.valid
    data_.postSolveStack:undo(options_, data_.recovered_solution_, data_.recovered_basis_, 0, report_3040_col)
    if have_basis and not F.isBasisConsistent(self.model_.lp_, data_.recovered_basis_) then
        -- Recovered basis was assumed to be consistent, but #3323
        -- exposes that in exceptional circumstances it may not be,
        -- so check here and return solver error if it is
        -- inconsistent
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Highs::runPostsolve: Error in basis after postsolve\n")
        return HighsPostsolveStatus.kBasisError
    end
    -- Compute the row activities
    F.calculateRowValuesQuad(self.model_.lp_, data_.recovered_solution_)

    if have_dual_solution and self.model_.lp_.sense_ == ObjSense.kMaximize then
        -- Negate the dual values since the incumbent LP is a maximization
        for iCol = 0, self.model_.lp_.num_col_ - 1 do
            data_.recovered_solution_.col_dual[iCol] = -data_.recovered_solution_.col_dual[iCol]
        end
        for iRow = 0, self.model_.lp_.num_row_ - 1 do
            data_.recovered_solution_.row_dual[iRow] = -data_.recovered_solution_.row_dual[iRow]
        end
    end

    -- Ensure that the postsolve status is used to set
    -- presolve_.postsolve_status_, as well as being returned
    local postsolve_status = HighsPostsolveStatus.kSolutionRecovered
    presolve_.postsolve_status_ = postsolve_status
    return postsolve_status
end

function Highs:exactResizeModel()
    self.model_.lp_:exactResize()
    self.model_.hessian_:exactResize()
end

function Highs:clearDerivedModelProperties()
    self:clearPresolve()
    self:clearStandardFormLp()
    self:clearRayRecords()
end

function Highs:clearPresolve()
    self.model_presolve_status_ = HighsPresolveStatus.kNotPresolved
    self.presolved_model_:clear()
    if self.presolve_ then self.presolve_:clear() end
end

function Highs:clearStandardFormLp()
    self.standard_form_valid_ = false
    self.standard_form_offset_ = 0
    vecClear(self.standard_form_cost_)
    vecClear(self.standard_form_rhs_)
    self.standard_form_matrix_:clear()
end

function Highs:clearRayRecords() self.ekk_instance_:clearRayRecords() end

function Highs:invalidateSolverData()
    self:invalidateSolverDualData()
    self:invalidateSolution()
    self:invalidateBasis()
    self:invalidateEkk()
    self:clearIis()
end

function Highs:invalidateSolverDualData()
    self:invalidateModelStatus()
    self:invalidateRanging()
    self:invalidateInfo()
    self:invalidateRunData()
end

function Highs:invalidateModelStatusSolutionAndInfo()
    self:invalidateModelStatusAndInfo()
    self:invalidateSolution()
end

function Highs:invalidateModelStatusAndInfo()
    self:invalidateModelStatus()
    self:invalidateRanging()
    self:invalidateInfo()
    self:invalidateRunData()
    self:clearIis()
end

function Highs:invalidateModelStatus()
    self.model_status_ = HighsModelStatus.kNotset
end

function Highs:invalidateSolution()
    local info_ = self.info_
    info_.primal_solution_status = H.kSolutionStatusNone
    info_.dual_solution_status = H.kSolutionStatusNone
    info_.num_primal_infeasibilities = H.kHighsIllegalInfeasibilityCount
    info_.max_primal_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    info_.sum_primal_infeasibilities = H.kHighsIllegalInfeasibilityMeasure
    info_.num_dual_infeasibilities = H.kHighsIllegalInfeasibilityCount
    info_.max_dual_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    info_.sum_dual_infeasibilities = H.kHighsIllegalInfeasibilityMeasure
    self.solution_:invalidate()
end

function Highs:invalidateBasis()
    self.info_.basis_validity = H.kBasisValidityInvalid
    self.basis_:invalidate()
end

function Highs:invalidateInfo() self.info_:invalidate() end

function Highs:invalidateRunData() self.run_data_:invalidate() end

function Highs:invalidateRanging()
    if self.ranging_ then self.ranging_:invalidate() end
end

function Highs:invalidateEkk() self.ekk_instance_:invalidate() end

function Highs:clearIis()
    if self.iis_ then self.iis_:clear() end
end

function Highs:completeSolutionFromDiscreteAssignment()
    -- Determine whether the current solution of a MIP is feasible and,
    -- if not, try to assign values to continuous variables and discrete
    -- variables not at integer values to achieve a feasible
    -- solution. Valuable in the case where users make a heuristic
    -- (partial) assignment of discrete variables
    local options_ = self.options_
    local solution_ = self.solution_
    local lp = self.model_.lp_
    -- Determine whether the solution contains undefined values, in
    -- order to decide whether to check its feasibility
    local contains_undefined_values = solution_:hasUndefined()
    if not contains_undefined_values then
        -- Determine whether this solution is integer feasible
        local return_status, valid, integral, feasible = F.assessLpPrimalSolution("", options_, lp, solution_)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        -- If the current solution is integer feasible, then it can be
        -- used by MIP solver to get a primal bound
        if feasible then return HighsStatus.kOk end
    end
    -- Save the column bounds and integrality in preparation for fixing
    -- the discrete variables when user-supplied values are
    -- integer
    local save_col_lower = vecCopy(lp.col_lower_)
    local save_col_upper = vecCopy(lp.col_upper_)
    local save_integrality = vecCopy(lp.integrality_)
    -- Count the number of fixed and unfixed discrete variables
    local num_fixed_discrete_variable = 0
    local num_unfixed_discrete_variable = 0
    local assess_as_mip = true
    for iCol = 0, lp.num_col_ - 1 do
        local primal = solution_.col_value[iCol]
        -- Default value is lower bound, unless primal is integer for a
        -- discrete variable
        solution_.col_value[iCol] = lp.col_lower_[iCol]
        if lp.integrality_[iCol] ~= HighsVarType.kContinuous then
            -- Fix discrete variable if its value is defined and integer
            if primal == kHighsUndefined then
                num_unfixed_discrete_variable = num_unfixed_discrete_variable + 1
            else
                local lower = lp.col_lower_[iCol]
                local upper = lp.col_upper_[iCol]
                local col_type = lp.integrality_[iCol]
                local bound_infeasibility, integer_infeasibility =
                    F.assessColPrimalSolution(assess_as_mip, options_, primal, lower, upper, col_type)
                if integer_infeasibility > options_.mip_feasibility_tolerance or
                    bound_infeasibility > options_.mip_feasibility_tolerance then
                    num_unfixed_discrete_variable = num_unfixed_discrete_variable + 1
                else
                    -- Variable is integer and bound feasible, so fix it at this
                    -- value and remove its integrality
                    num_fixed_discrete_variable = num_fixed_discrete_variable + 1
                    lp.col_lower_[iCol] = primal
                    lp.col_upper_[iCol] = primal
                    lp.integrality_[iCol] = HighsVarType.kContinuous
                end
            end
        end
    end
    local num_discrete_variable = num_unfixed_discrete_variable + num_fixed_discrete_variable
    local num_continuous_variable = lp.num_col_ - num_discrete_variable
    local call_run = true
    local few_fixed_discrete_variables = 10 * num_fixed_discrete_variable < num_discrete_variable
    if num_unfixed_discrete_variable == 0 then
        -- Solution is integer valued
        if num_continuous_variable == 0 then
            -- There are no continuous variables, so no feasible solution can be
            -- deduced
            F.highsLogUser(options_.log_options, HighsLogType.kInfo,
                "No continuous variables, so user-supplied values of discrete variables cannot yield " ..
                "feasible solution\n")
            call_run = false
        else
            -- Solve an LP, so clear all integrality
            vecClear(lp.integrality_)
            F.highsLogUser(options_.log_options, HighsLogType.kInfo,
                "Attempting to find feasible solution " ..
                "by solving LP for user-supplied values of discrete variables\n")
        end
    else
        -- There are unfixed discrete variables
        if few_fixed_discrete_variables then
            -- Too few discrete variables are fixed so warn, but still
            -- attempt to complete a feasible solution
            F.highsLogUser(options_.log_options, HighsLogType.kWarning,
                "User-supplied values fix only %d / %d discrete variables, " ..
                "so attempt to complete a feasible solution may be expensive\n",
                num_fixed_discrete_variable, num_discrete_variable)
        else
            F.highsLogUser(options_.log_options, HighsLogType.kInfo,
                "Attempting to find feasible solution " ..
                "by solving MIP for user-supplied values of %d / %d discrete variables\n",
                num_fixed_discrete_variable, num_discrete_variable)
        end
    end
    local return_status = HighsStatus.kOk
    -- Clear the current solution since either the user solution has
    -- been used to fix (a subset of) discrete variables - so a valid
    -- solution will be obtained from optimizeModel() if the local model is
    -- feasible - or it's not worth using the user solution
    solution_:clear()
    if call_run then
        -- Solve the model, using mip_max_start_nodes for
        -- mip_max_nodes...
        local mip_max_nodes = options_.mip_max_nodes
        options_.mip_max_nodes = options_.mip_max_start_nodes
        -- Solve the model
        self.basis_:clear()
        return_status = self:optimizeModel()
        -- Reset any profiling data
        if self.profiling_ then self:resetProfiling() end
        -- ... remembering to recover the original value of mip_max_nodes
        options_.mip_max_nodes = mip_max_nodes
    end
    -- Recover the column bounds and integrality
    vecSet(lp.col_lower_, save_col_lower)
    vecSet(lp.col_upper_, save_col_upper)
    vecSet(lp.integrality_, save_integrality)
    -- Handle the error return
    if return_status == HighsStatus.kError then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Highs::optimizeModel() error trying to find feasible solution\n")
        return HighsStatus.kError
    end
    return HighsStatus.kOk
end

-- The method below runs calls solveLp for the given LP
function Highs:callSolveLp(lp, message)
    local return_status = HighsStatus.kOk

    -- Check that the model is column-wise
    local solver_object = class("HighsLpSolverObject").new(lp, self.basis_, self.solution_, self.info_,
        self.ekk_instance_, self.callback_, self.options_, self.timer_)
    solver_object:setProfiling(self.profiling_)

    -- Solve the LP
    return_status = F.solveLp(solver_object, message)
    -- Extract the model status
    self.model_status_ = solver_object.model_status_

    return return_status
end

-- The method below runs calls solveMip for the given MIP
function Highs:callSolveMip(lp, message)
    -- Need to call invalidateSolverData() - why? - so save any valid
    -- previous solution
    local solution_ = self.solution_
    local previous_solution = H.HighsSolution.new()
    if solution_.value_valid then
        previous_solution.value_valid = true
        previous_solution.col_value = vecCopy(solution_.col_value)
        previous_solution.row_value = vecCopy(solution_.row_value)
    end
    self:invalidateSolverData()
    -- Recover any valid previous solution
    if previous_solution.value_valid then
        solution_.value_valid = true
        vecSet(solution_.col_value, previous_solution.col_value)
        vecSet(solution_.row_value, previous_solution.row_value)
    end

    local return_status = HighsStatus.kOk

    -- Check that the model is column-wise
    local solver_object = class("HighsMipSolverObject").new(lp, solution_, self.saved_objective_and_solution_,
        self.info_, self.callback_, self.options_, self.timer_)
    solver_object:setProfiling(self.profiling_)

    -- Solve the MIP
    return_status = F.solveMip(solver_object, message)
    -- Extract the model status
    self.model_status_ = solver_object.model_status_

    return return_status
end

-- The method below runs calls solveQp for the given QP
function Highs:callSolveQp(model, message)
    local return_status = HighsStatus.kOk

    -- Check that the model is column-wise
    local solver_object = class("HighsQpSolverObject").new(model, self.basis_, self.solution_, self.info_,
        self.callback_, self.options_, self.timer_)
    solver_object:setProfiling(self.profiling_)

    -- Solve the QP
    return_status = F.solveQp(solver_object, message)
    -- Extract the model status
    self.model_status_ = solver_object.model_status_
    return return_status
end

-- Only called from Highs::postsolve
function Highs:callRunPostsolve(solution, basis)
    local return_status = HighsStatus.kOk
    local call_status
    local options_ = self.options_
    local presolve_ = member(self, "presolve_", "PresolveComponent")
    local data_ = presolve_.data_
    local presolved_lp = presolve_:getReducedProblem()

    -- Must at least have a primal column solution of the right size
    if solution.col_value.n ~= presolved_lp.num_col_ then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "Primal solution provided to postsolve is of size %d rather than %d\n", solution.col_value.n,
            presolved_lp.num_col_)
        return HighsStatus.kError
    end
    -- Check any basis that is supplied
    local basis_supplied = basis.col_status.n > 0 or basis.row_status.n > 0 or basis.valid
    if basis_supplied then
        if not F.isBasisConsistent(presolved_lp, basis) then
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "Basis provided to postsolve is incorrect size or inconsistent\n")
            return HighsStatus.kError
        end
    end
    -- Copy in the solution provided
    data_.recovered_solution_:assign(solution)
    -- Ignore any row values
    vecAssign(data_.recovered_solution_.row_value, presolved_lp.num_row_, 0)
    data_.recovered_solution_.value_valid = true

    if self.model_:isMip() and not basis.valid then
        -- Postsolving a MIP without a valid basis - which, if valid,
        -- would imply that the relaxation had been solved, a case handled
        -- below
        --
        -- Ignore any dual values
        data_.recovered_solution_.dual_valid = false
        vecClear(data_.recovered_solution_.col_dual)
        vecClear(data_.recovered_solution_.row_dual)
        -- Ignore any basis
        data_.recovered_basis_.valid = false

        local postsolve_status = self:runPostsolve()

        if postsolve_status == HighsPostsolveStatus.kSolutionRecovered then
            self.solution_:assign(data_.recovered_solution_)
            self.model_status_ = HighsModelStatus.kUnknown
            self:invalidateInfo()
            local lp = self.model_.lp_
            self.info_.objective_function_value = F.computeObjectiveValue(lp, self.solution_)
            local is_qp = self.model_:isQp()
            local get_residuals = true
            F.getKktFailures(options_, is_qp, self.model_.lp_, self.model_.lp_.col_cost_, self.solution_, self.info_,
                get_residuals)
            local max_integrality_violation = 0
            for iCol = 0, lp.num_col_ - 1 do
                if lp.integrality_[iCol] == HighsVarType.kInteger then
                    max_integrality_violation = stdmax(fractionality(self.solution_.col_value[iCol]),
                        max_integrality_violation)
                end
            end
            self.info_.max_integrality_violation = max_integrality_violation
            F.highsLogUser(options_.log_options, HighsLogType.kWarning,
                "Postsolve performed for MIP, but model status cannot be known\n")
        else
            F.highsLogUser(options_.log_options, HighsLogType.kError, "Postsolve return status: %s\n",
                F.utilPostsolveStatusToString(postsolve_status))
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kPostsolveError)
        end
    else
        -- Postsolving an LP, or a MIP after solving the relaxation
        -- (identified by passing a valid basis).
        --
        -- If there are dual values, make sure that both vectors are the
        -- right size
        local dual_supplied = data_.recovered_solution_.col_dual.n > 0 or
            data_.recovered_solution_.row_dual.n > 0 or data_.recovered_solution_.dual_valid
        if dual_supplied then
            if not F.isRowDualSolutionRightSize(presolved_lp, data_.recovered_solution_) then
                F.highsLogUser(options_.log_options, HighsLogType.kError,
                    "Row dual solution provided to postsolve is of size %d rather than %d\n", solution.row_dual.n,
                    presolved_lp.num_row_)
                return HighsStatus.kError
            end
            if not F.isColDualSolutionRightSize(presolved_lp, data_.recovered_solution_) then
                F.highsLogUser(options_.log_options, HighsLogType.kError,
                    "Column dual solution provided to postsolve is of size %d rather than %d\n", solution.col_dual.n,
                    presolved_lp.num_col_)
                return HighsStatus.kError
            end
            data_.recovered_solution_.dual_valid = true
        else
            data_.recovered_solution_.dual_valid = false
        end
        -- Copy in the basis provided. It's already been checked for
        -- consistency, so the basis is valid iff it was supplied
        data_.recovered_basis_:assign(basis)
        data_.recovered_basis_.valid = basis_supplied

        local postsolve_status = self:runPostsolve()

        if postsolve_status == HighsPostsolveStatus.kSolutionRecovered then
            -- Set solution and its status
            local solution_ = self.solution_
            local basis_ = self.basis_
            solution_:clear()
            solution_:assign(data_.recovered_solution_)
            if not solution_.dual_valid then
                vecAssign(solution_.col_dual, self.model_.lp_.num_col_, 0)
                vecAssign(solution_.row_dual, self.model_.lp_.num_row_, 0)
            end
            basis_:assign(data_.recovered_basis_)
            -- Validity of the solution and basis should be inherited
            --
            -- solution_.value_valid = true;
            -- solution_.dual_valid = true;
            --
            -- Set basis and its status
            --
            -- basis_.valid = true;
            -- basis_.useful = true;
            -- basis_.col_status = presolve_.data_.recovered_basis_.col_status;
            -- basis_.row_status = presolve_.data_.recovered_basis_.row_status;
            basis_.debug_origin_name = basis_.debug_origin_name .. ": after postsolve"
            if basis_.valid then
                -- Save the options to allow the best simplex strategy to be
                -- used
                local save_options = options_:copy()
                options_.simplex_strategy = H.kSimplexStrategyChoose
                -- Ensure that the parallel solver isn't used
                options_.simplex_min_concurrency = 1
                options_.simplex_max_concurrency = 1
                -- Use any pivot threshold resulting from solving the presolved LP
                -- if (factor_pivot_threshold > 0)
                --    options_.factor_pivot_threshold = factor_pivot_threshold;
                -- The basis returned from postsolve is just basic/nonbasic
                -- and EKK expects a refined basis, so set it up now
                local incumbent_lp = self.model_.lp_
                F.refineBasis(incumbent_lp, solution_, basis_)
                -- Scrap the EKK data from solving the presolved LP
                self.ekk_instance_:invalidate()
                self.ekk_instance_.lp_name_ = "Postsolve LP"
                local solve_clock = self.timer_ and self.timer_.solve_clock
                timerStart(self.timer_, solve_clock)
                call_status = self:callSolveLp(incumbent_lp,
                    "Solving the original LP from the solution after postsolve")
                -- Determine the timing record
                timerStop(self.timer_, solve_clock)
                return_status = interpretCallStatus(options_.log_options, call_status, return_status, "callSolveLp")
                -- Recover the options
                options_:assign(save_options)
                local is_qp = self.model_:isQp()
                local get_residuals = true
                F.getKktFailures(options_, is_qp, self.model_.lp_, self.model_.lp_.col_cost_, self.solution_,
                    self.info_, get_residuals)
                if return_status == HighsStatus.kError then
                    -- Set undo_mods = false, since passing models requiring
                    -- modification to Highs::presolve is illegal
                    local undo_mods = false
                    return self:returnFromOptimizeModel(return_status, undo_mods)
                end
            else
                basis_:clear()
                -- callLpKktCheck will set LPs with model status
                -- HighsModelStatus::kUnknown; to HighsModelStatus::kOptimal
                -- if relative primal and dual infeasibilities, and the
                -- relative primal-dual objective error, are acceptable
                --
                -- If there are no dual values, then dual infeasibility
                -- measures and the primal-dual objective error are undefined
                -- so set to infinity
                --
                -- To prevent this from being done with MIPs - if spurious
                -- dual values have been set by a user! - set their model
                -- status to HighsModelStatus::kNotset
                self.model_status_ = self.model_.lp_:isMip() and HighsModelStatus.kNotset or HighsModelStatus.kUnknown
                self:callLpKktCheck(self.model_.lp_)
                self.info_.valid = true
                F.highsLogUser(options_.log_options, HighsLogType.kInfo,
                    "\nPure postsolve yields primal %s basis: model status is %s\n",
                    solution_.dual_valid and "and dual solution, but no" or "but no dual solution or",
                    self:modelStatusToString(self.model_status_))
            end
        else
            F.highsLogUser(options_.log_options, HighsLogType.kError, "Postsolve return status: %s\n",
                F.utilPostsolveStatusToString(postsolve_status))
            self:setHighsModelStatusAndClearSolutionAndBasis(HighsModelStatus.kPostsolveError)
            -- Set undo_mods = false, since passing models requiring
            -- modification to Highs::presolve is illegal
            local undo_mods = false
            return self:returnFromOptimizeModel(HighsStatus.kError, undo_mods)
        end
    end
    call_status = F.highsStatusFromHighsModelStatus(self.model_status_)
    return_status = interpretCallStatus(options_.log_options, call_status, return_status,
        "highsStatusFromHighsModelStatus")
    return return_status
end

-- End of public methods
function Highs:logHeader()
    local options_ = self.options_
    if not options_.output_flag then return end
    --  if (!*options_.log_options.output_flag) return;
    -- (static std::once_flag flag; std::call_once(flag, ...))
    if log_header_flag then return end
    log_header_flag = true
    F.highsLogHeader(options_.log_options, options_.log_githash)
end

function Highs:reportModel(model)
    local options_ = self.options_
    F.reportLp(options_.log_options, model.lp_, HighsLogType.kVerbose)
    if model.hessian_.dim_ ~= 0 then
        local dim = model.hessian_.dim_
        F.reportHessian(options_.log_options, dim, model.hessian_.start_[dim], model.hessian_.start_,
            model.hessian_.index_, model.hessian_.value_)
    elseif model.hessian_:isOracle() then
        F.highsLogUser(options_.log_options, HighsLogType.kInfo, "Hessian is represented via an oracle\n")
    end
end

-- Actions to take if there is a new Highs basis
function Highs:newHighsBasis()
    -- Clear any simplex basis
    self.ekk_instance_:updateStatus(H.LpAction.kNewBasis)
end

-- Ensure that the HiGHS solution and basis have the same size as the
-- model, and that the HiGHS basis is kept up-to-date with any solved
-- basis
function Highs:forceHighsSolutionBasisSize()
    -- Ensure that the HiGHS solution and basis vectors are the right size
    --
    -- If the column or row, values or duals, are increased in size,
    -- ensure that values are assigned to the new entries, and that
    -- validity and status values are over-written in HighsSolution,
    -- HighsBasis and HighsInfo
    local num_col = self.model_.lp_.num_col_
    local num_row = self.model_.lp_.num_row_
    local solution_, basis_, info_ = self.solution_, self.basis_, self.info_
    -- Values
    if solution_.col_value.n < num_col or solution_.row_value.n < num_row then
        solution_.value_valid = false
        info_.primal_solution_status = H.kSolutionStatusNone
    end
    vecResize(solution_.col_value, num_col, 0)
    vecResize(solution_.row_value, num_row, 0)
    -- Duals
    if solution_.col_dual.n < num_col or solution_.row_dual.n < num_row then
        solution_.dual_valid = false
        info_.dual_solution_status = H.kSolutionStatusNone
    end
    vecResize(solution_.col_dual, num_col, 0)
    vecResize(solution_.row_dual, num_row, 0)
    -- Basis
    if basis_.col_status.n ~= num_col or basis_.row_status.n ~= num_row then
        basis_.valid = false
        basis_.useful = false
        info_.basis_validity = H.kBasisValidityInvalid
    end
    vecResize(basis_.col_status, num_col, HighsBasisStatus.kNonbasic)
    vecResize(basis_.row_status, num_row, HighsBasisStatus.kBasic)
end

function Highs:setHighsModelStatusAndClearSolutionAndBasis(model_status)
    self.model_status_ = model_status
    self:invalidateSolution()
    self:invalidateBasis()
    self.info_.valid = true
end

-- HighsStatus openWriteFile(const std::string& filename, const std::string& method_name, FILE*& file,
--                           HighsFileType& file_type) const: returns status, file, file_type
function Highs:openWriteFile(filename, method_name)
    local file
    local file_type = H.HighsFileType.kFull
    if filename == "" then
        -- Empty file name: use stdout
        file = H.stdout
    else
        file = F.fopen(filename, "w")
        if file == nil then
            F.highsLogUser(self.options_.log_options, HighsLogType.kError, "Cannot open writable file \"%s\" in %s\n",
                filename, method_name)
            return HighsStatus.kError, file, file_type
        end
        -- strrchr(filename, '.'), and a dot that is not the first character
        local dot = filename:match("^.*()%.")
        if dot and dot ~= 1 then
            local extension = string_sub(filename, dot + 1)
            if extension == "mps" then
                file_type = H.HighsFileType.kMps
            elseif extension == "lp" then
                file_type = H.HighsFileType.kLp
            elseif extension == "md" then
                file_type = H.HighsFileType.kMd
            end
        end
    end
    return HighsStatus.kOk, file, file_type
end

-- Always called when returning from Highs::writeSolution
function Highs:returnFromWriteSolution(file, return_status)
    if file ~= H.stdout then file:close() end
    return return_status
end

-- Applies checks before returning from optimizeModel()
function Highs:returnFromOptimizeModel(run_return_status, undo_mods)
    local options_ = self.options_
    local model_status_ = self.model_status_
    local return_status = F.highsStatusFromHighsModelStatus(model_status_)
    --  return_status = run_return_status;
    if model_status_ == HighsModelStatus.kNotset or model_status_ == HighsModelStatus.kLoadError or
        model_status_ == HighsModelStatus.kModelError or model_status_ == HighsModelStatus.kPresolveError or
        model_status_ == HighsModelStatus.kSolveError or model_status_ == HighsModelStatus.kPostsolveError or
        model_status_ == HighsModelStatus.kMemoryLimit then
        -- First consider the error returns
        -- Don't clear the model status!
        --      invalidateSolverData();
        self:invalidateInfo()
        self:invalidateRunData()
        self:invalidateSolution()
        self:invalidateBasis()
    elseif model_status_ == HighsModelStatus.kModelEmpty then
        -- Then consider the OK returns
        self:invalidateInfo()
        self:invalidateRunData()
        self:invalidateSolution()
        self:invalidateBasis()
    elseif model_status_ == HighsModelStatus.kUnboundedOrInfeasible then
        if options_.allow_unbounded_or_infeasible or
            (F.useIpm(options_.solver) and options_.run_crossover == kHighsOnString) or
            options_.solver == H.kPdlpString or self.model_:isMip() then
            -- OK
        else
            -- This model status is not permitted unless IPM is run
            -- without crossover, if PDLP is used, or if the problem is a
            -- MIP. This latter qualification was introduced in the case
            -- where MIP presolve identifies kUnboundedOrInfeasible and
            -- the problem is not then solved to resolve the model
            -- status. However, as exposed by #3383, it's possible that a
            -- LP relaxation yields kUnboundedOrInfeasible because the
            -- simplex iteration limit is zero.
            F.highsLogUser(options_.log_options, HighsLogType.kError,
                "returnFromHighs: HighsModelStatus::kUnboundedOrInfeasible is not permitted\n")
            return_status = HighsStatus.kError
        end
    end
    -- (kOptimal, kInfeasible, kUnbounded, kObjectiveBound, kObjectiveTarget, and the warning
    -- returns, only have asserts, which are dropped)
    --
    -- Now to check what's available with each model status
    --
    -- (the checks of have_info, have_primal_solution, have_dual_solution and have_basis against
    -- the model status are asserts, which are dropped)
    local have_primal_solution = self.solution_.value_valid
    local have_dual_solution = self.solution_.dual_valid
    local have_basis = self.basis_.valid
    if have_primal_solution then
        if debugCall("debugPrimalSolutionRightSize", options_, options_, self.model_.lp_, self.solution_) ==
            HighsDebugStatus.kLogicalError then
            return_status = HighsStatus.kError
        end
    end
    if have_dual_solution then
        if debugCall("debugDualSolutionRightSize", options_, options_, self.model_.lp_, self.solution_) ==
            HighsDebugStatus.kLogicalError then
            return_status = HighsStatus.kError
        end
    end
    if have_basis then
        if debugCall("debugBasisRightSize", options_, options_, self.model_.lp_, self.basis_) ==
            HighsDebugStatus.kLogicalError then
            return_status = HighsStatus.kError
        end
    end
    if have_primal_solution then
        -- Debug the Highs solution - needs primal values at least
        if debugCall("debugHighsSolution", options_, "Return from optimizeModel()", options_, self.model_,
                self.solution_, self.basis_, self.model_status_, self.info_) == HighsDebugStatus.kLogicalError then
            return_status = HighsStatus.kError
        end
    end
    if debugCall("debugInfo", options_, options_, self.model_.lp_, self.basis_, self.solution_, self.info_,
            self.model_status_) == HighsDebugStatus.kLogicalError then
        return_status = HighsStatus.kError
    end

    -- Record that returnFromOptimizeModel() has been called
    self.called_return_from_optimize_model = true

    if undo_mods then
        -- Restore any infinite costs
        return_status = self:restoreInfCost(return_status)

        -- Unapply any modifications that have not yet been unapplied
        self.model_.lp_:unapplyMods()
        --    undo_mods = false;
    end

    -- Unless solved as a MIP, report on the solution
    local solved_as_mip = self.model_:isMip() and not options_.solve_relaxation
    if not solved_as_mip then self:reportSolvedLpQpStats() end
    return self:returnFromHighs(return_status)
end

function Highs:returnFromHighs(highs_return_status)
    -- Applies checks before returning from HiGHS
    local options_ = self.options_
    local return_status = highs_return_status

    self:forceHighsSolutionBasisSize()

    local consistent = debugCall("debugHighsBasisConsistent", options_, options_, self.model_.lp_, self.basis_) ~=
        HighsDebugStatus.kLogicalError
    if not consistent then
        F.highsLogUser(options_.log_options, HighsLogType.kError,
            "returnFromHighs: Supposed to be a HiGHS basis, but not consistent\n")
        return_status = HighsStatus.kError
    end
    -- Check that any retained Ekk data - basis and NLA - are OK
    local retained_ekk_data_ok = self.ekk_instance_:debugRetainedDataOk(self.model_.lp_) ~=
        HighsDebugStatus.kLogicalError
    if not retained_ekk_data_ok then
        F.highsLogUser(options_.log_options, HighsLogType.kError, "returnFromHighs: Retained Ekk data not OK\n")
        return_status = HighsStatus.kError
    end
    -- Check that returnFromOptimizeModel() has been called
    -- (only a highsLogDev message and an assert when it has not)
    -- Stop the HiGHS run clock if it is running
    if timerRunning(self.timer_) then timerStop(self.timer_) end
    local dimensions_ok = self.model_.lp_:legalDimensions("returnFromHighs", options_.log_options)
    if not dimensions_ok then return_status = HighsStatus.kError end
    if self.ekk_instance_.status_.has_nla then
        local lp_factor_row_compatible = self.ekk_instance_:lpFactorRowCompatible(self.model_.lp_.num_row_)
        if not lp_factor_row_compatible then
            -- Clear Ekk entirely
            self.ekk_instance_:clear()
        end
    end
    return return_status
end

function Highs:reportSolvedLpQpStats()
    local options_ = self.options_
    if not options_.output_flag then return end
    local log_options = options_.log_options
    local info_ = self.info_
    if #self.model_.lp_.model_name_ ~= 0 then
        F.highsLogUser(log_options, HighsLogType.kInfo, "Model name          : %s\n", self.model_.lp_.model_name_)
    end
    F.highsLogUser(log_options, HighsLogType.kInfo, "Model status        : %s\n",
        self:modelStatusToString(self.model_status_))
    if info_.valid then
        if info_.simplex_iteration_count ~= 0 then
            F.highsLogUser(log_options, HighsLogType.kInfo, "Simplex   iterations: %d\n", info_.simplex_iteration_count)
        end
        if info_.ipm_iteration_count ~= 0 then
            F.highsLogUser(log_options, HighsLogType.kInfo, "IPM       iterations: %d\n", info_.ipm_iteration_count)
        end
        if info_.crossover_iteration_count ~= 0 then
            F.highsLogUser(log_options, HighsLogType.kInfo, "Crossover iterations: %d\n",
                info_.crossover_iteration_count)
        end
        if info_.pdlp_iteration_count ~= 0 then
            F.highsLogUser(log_options, HighsLogType.kInfo, "PDLP      iterations: %d\n", info_.pdlp_iteration_count)
        end
        if info_.qp_iteration_count ~= 0 then
            F.highsLogUser(log_options, HighsLogType.kInfo, "QP ASM    iterations: %d\n", info_.qp_iteration_count)
        end
        F.highsLogUser(log_options, HighsLogType.kInfo, "Objective value     : %17.10e\n",
            info_.objective_function_value)
    end
    if self.solution_.dual_valid and info_.primal_dual_objective_error < kHighsInf then
        F.highsLogUser(log_options, HighsLogType.kInfo, "P-D objective error : %17.10e\n",
            info_.primal_dual_objective_error)
    end
    if not options_.timeless_log then
        local run_time = timerRead(self.timer_)
        F.highsLogUser(log_options, HighsLogType.kInfo, "HiGHS run time      : %13.2f\n", run_time)
    end
end

function Highs:crossover(user_solution)
    local return_status = HighsStatus.kOk
    local options_ = self.options_
    local log_options = options_.log_options
    local lp = self.model_.lp_
    if lp:isMip() then
        F.highsLogUser(log_options, HighsLogType.kError, "Cannot apply crossover to solve MIP\n")
        return_status = HighsStatus.kError
    elseif self.model_:isQp() then
        F.highsLogUser(log_options, HighsLogType.kError, "Cannot apply crossover to solve QP\n")
        return_status = HighsStatus.kError
    else
        self:clearSolver()
        self.solution_:assign(user_solution)
        -- Use IPX crossover to try to form a basic solution
        return_status, self.model_status_ = F.callCrossover(options_, self.model_.lp_, self.basis_, self.solution_,
            self.model_status_, self.info_, self.callback_)
        if return_status == HighsStatus.kError then return return_status end
        -- Get the objective and any KKT failures
        self.info_.objective_function_value = self.model_.lp_:objectiveValue(self.solution_.col_value)
        F.getLpKktFailures(options_, self.model_.lp_, self.solution_, self.basis_, self.info_)
    end
    return self:returnFromHighs(return_status)
end

-- HighsStatus openLogFile(const std::string& log_file = "")
function Highs:openLogFile(log_file)
    if log_file == nil then log_file = "" end
    F.highsOpenLogFile(self.options_.log_options, self.options_.records, log_file)
    return HighsStatus.kOk
end

function Highs:closeLogFile()
    -- Work with a copy of the pointer for brevity
    local log_stream = self.options_.log_options.log_stream
    if log_stream ~= nil then
        if log_stream.flush then log_stream:flush() end
        if log_stream.close then log_stream:close() end
        -- Set the true log_stream to nullptr to give a test whether it
        -- has been closed (and avoid trying to close it again which
        -- causes an error)
        self.options_.log_options.log_stream = nil
    end
    return HighsStatus.kOk
end

-- One thread (PORTING.md): highs::parallel::initialize_scheduler(threads) and num_threads() have no
-- counterpart, the scheduler has one thread whatever the option threads says
function Highs:initializeMultiThreading()
    self.max_threads_ = 1
    return HighsStatus.kOk
end

-- static void resetThreadScheduler(bool blocking = false)
function Highs.resetThreadScheduler(blocking)
    if blocking == nil then blocking = false end
    local HighsTaskExecutor = H.HighsTaskExecutor
    if HighsTaskExecutor then HighsTaskExecutor.shutdown(blocking) end
end

-- static void resetGlobalScheduler(bool blocking = false)
function Highs.resetGlobalScheduler(blocking)
    -- Deprecated in favour of resetThreadScheduler().
    -- Cannot call deprecationMessage here.
    Highs.resetThreadScheduler(blocking)
end

-- static HighsStatus initializeExtras(const std::string& directory, bool search_if_empty = true)
function Highs.initializeExtras(directory, search_if_empty)
    if search_if_empty == nil then search_if_empty = true end
    return class("HighsExtras").initialize(directory, search_if_empty)
end

function Highs:initializeSingleThreadedProfiling(profiling)
    if not profiling then return end
    profiling.multi_threaded = false
    self:initializeProfiling(profiling)
end

function Highs:initializeProfiling(profiling)
    if not profiling then return end
    if self.profiling_ then return end
    -- Only initialize profiling if this->profiling_ is nullptr
    local options_ = self.options_
    local sub_solver = options_.log_dev_level > 0 -- true; //
    -- Cannot perform MIP profiling without sub-solver profiling
    local mip = sub_solver and band(H.kHighsAnalysisLevelMipTime, options_.highs_analysis_level) ~= 0
    method(profiling, "initialize", "HighsProfiling::initialize")(profiling, self.timer_, sub_solver, mip)
    profiling.model_name_ = self.model_.lp_.model_name_
    self:setProfiling(profiling)
end

function Highs:resetProfiling()
    if not self.profiling_ then return end
    local profiling = self.profiling_
    self:clearProfiling()
    self:initializeProfiling(profiling)
end

function Highs:clearProfiling()
    if not self.profiling_ then return end
    local profiling_ = self.profiling_
    method(profiling_, "clear", "HighsProfiling::clear")(profiling_)
    self.profiling_ = nil
end

function Highs:setProfiling(profiling)
    self.profiling_ = profiling
end

-- The inline methods of Highs.h that have no neighbour in Highs.cpp

function Highs:getSimplexStats() return self.ekk_instance_:getSimplexStats() end

function Highs:reportSimplexStats(file) self.ekk_instance_:reportSimplexStats(file) end

-- const double* getDualEdgeWeights() const: the vector, or nil
function Highs:getDualEdgeWeights()
    local ekk_instance_ = self.ekk_instance_
    if ekk_instance_.status_.has_dual_steepest_edge_weights then return ekk_instance_.dual_edge_weight_ end
    return nil
end

-- const HighsInt* getBasicVariablesArray() const: the vector
function Highs:getBasicVariablesArray() return self.ekk_instance_.basis_.basicIndex_ end

function Highs:getPrimalPhase1Dual() return self.ekk_instance_.primal_phase1_dual_ end

function Highs:defineClock(name) return member(self, "timer_", "HighsTimer"):clock_def(name) end

function Highs:writeAllClocks() member(self, "timer_", "HighsTimer"):writeAllClocks() end

function Highs:clearModelNames()
    vecClear(self.model_.lp_.col_names_)
    vecClear(self.model_.lp_.row_names_)
    return HighsStatus.kOk
end

function Highs:compilationDate() return "deprecated" end

function Highs:getNumCols()
    self:deprecationMessage("getNumCols", "getNumCol")
    return self:getNumCol()
end

function Highs:getNumRows()
    self:deprecationMessage("getNumRows", "getNumRow")
    return self:getNumRow()
end

function Highs:getNumEntries()
    self:deprecationMessage("getNumEntries", "getNumNz")
    return self:getNumNz()
end

function Highs:getSimplexIterationCount()
    self:deprecationMessage("getSimplexIterationCount", "None")
    return self.info_.simplex_iteration_count
end

function Highs:getHotStart() return self.ekk_instance_.hot_start_ end

function Highs:setHotStart(hot_start)
    self:deprecationMessage("setHotStart", "None")
    return HighsStatus.kError
end

-- HighsStatus freezeBasis(HighsInt& frozen_basis_id): returns status (frozen_basis_id is not set)
function Highs:freezeBasis()
    self:deprecationMessage("freezeBasis", "None")
    return HighsStatus.kError
end

function Highs:unfreezeBasis(frozen_basis_id)
    self:deprecationMessage("unfreezeBasis", "None")
    return HighsStatus.kError
end

function Highs:frozenBasisAllDataClear()
    self:deprecationMessage("frozenBasisAllDataClear", "None")
    return HighsStatus.kError
end

-- The methods that are not ported yet raise "not ported: Highs::<name>". Every method of
-- Highs.cpp is defined above (and the deprecated ones in lp_data/HighsDeprecated.lua); what is left
-- are the private methods that HighsInterface.cpp defines: lp_data/HighsInterface.lua, which loads
-- after this file, replaces them one by one. (changeObjectiveSenseInterface and
-- changeObjectiveOffsetInterface are declared in Highs.h but defined nowhere in HiGHS.)
local notPorted = {
    "reportModelStats", "formStandardFormLp", "basisForSolution",
    "addColsInterface", "addRowsInterface", "deleteColsInterface", "deleteRowsInterface",
    "getColsInterface", "getRowsInterface", "getCoeffInterface",
    "changeIntegralityInterface", "changeCostsInterface", "feasibleWrtBounds",
    "changeColBoundsInterface", "changeRowBoundsInterface", "changeCoeffInterface",
    "scaleColInterface", "scaleRowInterface",
    "setNonbasicStatusInterface", "appendNonbasicColsToBasisInterface", "appendBasicRowsToBasisInterface",
    "getBasicVariablesInterface", "basisSolveInterface", "zeroIterationCounts",
    "getDualRayInterface", "getPrimalRayInterface", "getRangingInterface",
    "getIisInterface", "getIisInterfaceReturn", "elasticityFilterReturn", "elasticityFilter", "extractIis",
    "returnFromLexicographicOptimization", "multiobjectiveSolve",
    "aFormatOk", "qFormatOk", "clearZeroHessian", "callLpKktCheck", "invertRequirementError",
    "handleInfCost", "restoreInfCost", "optionChangeAction",
    "userScale", "userUnscale", "userScaleModel", "userScaleSolution",
    "computeIllConditioning", "formIllConditioningLp0", "formIllConditioningLp1",
    "processedBoundsFindsInfeasibility", "validLinearObjective", "hasRepeatedLinearObjectivePriorities",
    "tryPdlpCleanup", "reportProfiling",
}
for index = 1, #notPorted do
    local name = notPorted[index]
    Highs[name] = Highs[name] or function() H.notPorted("Highs::" .. name) end
end
