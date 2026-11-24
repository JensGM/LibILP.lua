-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsInfo.cpp and HighsInfo.h, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--
--   A value is a field of the HighsInfo table (info.objective_function_value), as in HiGHS. A record points to
--   it: where the C++ record holds a pointer `value`, the Lua record holds the table the value is in
--   (`owner`) and the name of the field (`value`); record:get() is `*record.value`.
--
--   info:copy()             HighsInfo(const HighsInfo&)
--   info:assign(other)      operator=
--   info:equal(other)
--
--   status, index = getInfoIndex(report_log_options, name, info_records)
--   status, value = getLocalInfoValue(report_log_options, name, valid, info_records [, type])
--       One function for the three overloads (int64_t&, HighsInt&, double&): the value comes back in
--       its own type. `type` (a HighsInfoType) names the overload the C++ caller would have chosen
--       by the type of its variable: if the value is of another type, the status is kIllegalValue.
--   status, type = getLocalInfoType(report_log_options, name, info_records)
--   writeInfoToFile(file, valid, info or info_records, file_type): `file` is a FILE* as
--       io/HighsIO.lua describes it
--   reportInfo(file, info_records or one record, file_type)
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsInfoType = H.HighsInfoType
local kHighsInf = H.kHighsInf
local vec, vecPush = H.vec, H.vecPush
local setmetatable, string_format = setmetatable, string.format

H.InfoStatus = { kOk = 0, kUnknownInfo = 1, kIllegalValue = 2, kUnavailable = 3 }
local InfoStatus = H.InfoStatus

local InfoRecord = {}
InfoRecord.__index = InfoRecord
H.InfoRecord = InfoRecord

function InfoRecord.new(Xtype, Xname, Xdescription, Xadvanced)
    return setmetatable({ type = Xtype, name = Xname, description = Xdescription, advanced = Xadvanced }, InfoRecord)
end

-- `*record.value`
function InfoRecord:get() return self.owner[self.value] end

-- The three record classes: Xvalue_pointer is the pair (Xowner, Xfield)
local function recordClass(name, record_type)
    local class = setmetatable({}, { __index = InfoRecord })
    class.__index = class
    H[name] = class
    function class.new(Xname, Xdescription, Xadvanced, Xowner, Xfield, Xdefault_value)
        local self = setmetatable(InfoRecord.new(record_type, Xname, Xdescription, Xadvanced), class)
        self.owner = Xowner
        self.value = Xfield
        self.default_value = Xdefault_value
        self.owner[self.value] = self.default_value
        return self
    end
    return class
end

local InfoRecordInt64 = recordClass("InfoRecordInt64", HighsInfoType.kInt64)
local InfoRecordInt = recordClass("InfoRecordInt", HighsInfoType.kInt)
local InfoRecordDouble = recordClass("InfoRecordDouble", HighsInfoType.kDouble)

-- For now, but later change so HiGHS properties are string based so that new
-- info (for debug and testing too) can be added easily.
local HighsInfo = {}
HighsInfo.__index = HighsInfo
H.HighsInfo = HighsInfo

local function initRecords(self)
    local records = self.records
    local record_int64
    local record_int
    local record_double
    local advanced = false -- Not used

    record_int = InfoRecordInt.new("simplex_iteration_count", "Iteration count for simplex solver", advanced,
        self, "simplex_iteration_count", 0)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("ipm_iteration_count", "Iteration count for IPM solver", advanced,
        self, "ipm_iteration_count", 0)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("crossover_iteration_count", "Iteration count for crossover", advanced,
        self, "crossover_iteration_count", 0)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("pdlp_iteration_count", "Iteration count for PDLP solver", advanced,
        self, "pdlp_iteration_count", 0)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("qp_iteration_count", "Iteration count for QP solver", advanced,
        self, "qp_iteration_count", 0)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("primal_solution_status",
        "Model primal solution status: 0 => No solution; 1 => Infeasible point; 2 => Feasible point", advanced,
        self, "primal_solution_status", H.kSolutionStatusNone)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("dual_solution_status",
        "Model dual solution status: 0 => No solution; 1 => Infeasible point; 2 => Feasible point", advanced,
        self, "dual_solution_status", H.kSolutionStatusNone)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("basis_validity", "Model basis validity: 0 => Invalid; 1 => Valid", advanced,
        self, "basis_validity", H.kBasisValidityInvalid)
    vecPush(records, record_int)

    record_int = InfoRecordInt.new("centring_status", "IPM centring status: 0 => None; 1 => Failed; 2 => Success",
        advanced, self, "centring_status", H.kCentringStatusNone)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("objective_function_value", "Objective function value", advanced,
        self, "objective_function_value", 0)
    vecPush(records, record_double)

    record_int64 = InfoRecordInt64.new("mip_node_count", "MIP solver node count", advanced, self, "mip_node_count",
        0)
    vecPush(records, record_int64)

    record_double = InfoRecordDouble.new("mip_dual_bound", "MIP solver dual bound", advanced,
        self, "mip_dual_bound", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("mip_gap", "MIP solver gap (%)", advanced, self, "mip_gap", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("max_integrality_violation", "Max integrality violation", advanced,
        self, "max_integrality_violation", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_primal_infeasibilities", "Number of primal infeasibilities", advanced,
        self, "num_primal_infeasibilities", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_primal_infeasibility", "Maximum primal infeasibility", advanced,
        self, "max_primal_infeasibility", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("sum_primal_infeasibilities", "Sum of primal infeasibilities", advanced,
        self, "sum_primal_infeasibilities", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_semi_infeasibilities", "Number of semi infeasibilities", advanced,
        self, "num_semi_infeasibilities", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_semi_infeasibility", "Maximum semi infeasibility", advanced,
        self, "max_semi_infeasibility", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("sum_semi_infeasibilities", "Sum of semi infeasibilities", advanced,
        self, "sum_semi_infeasibilities", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_dual_infeasibilities", "Number of dual infeasibilities", advanced,
        self, "num_dual_infeasibilities", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_dual_infeasibility", "Maximum dual infeasibility", advanced,
        self, "max_dual_infeasibility", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("sum_dual_infeasibilities", "Sum of dual infeasibilities", advanced,
        self, "sum_dual_infeasibilities", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_relative_primal_infeasibilities",
        "Number of relative primal infeasibilities", advanced, self, "num_relative_primal_infeasibilities", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_relative_primal_infeasibility",
        "Maximum relative primal infeasibility", advanced, self, "max_relative_primal_infeasibility", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_relative_dual_infeasibilities", "Number of relative dual infeasibilities",
        advanced, self, "num_relative_dual_infeasibilities", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_relative_dual_infeasibility", "Maximum relative dual infeasibility",
        advanced, self, "max_relative_dual_infeasibility", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_primal_residual_errors", "Number of primal residual errors", advanced,
        self, "num_primal_residual_errors", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_primal_residual_error", "Maximum primal residual error", advanced,
        self, "max_primal_residual_error", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_dual_residual_errors", "Number of dual residual errors", advanced,
        self, "num_dual_residual_errors", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_dual_residual_error", "Maximum dual residual error", advanced,
        self, "max_dual_residual_error", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_relative_primal_residual_errors",
        "Number of relative primal residual errors", advanced, self, "num_relative_primal_residual_errors", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_relative_primal_residual_error",
        "Maximum relative primal residual error", advanced, self, "max_relative_primal_residual_error", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_relative_dual_residual_errors", "Number of relative dual residual errors",
        advanced, self, "num_relative_dual_residual_errors", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_relative_dual_residual_error", "Maximum relative dual residual error",
        advanced, self, "max_relative_dual_residual_error", 0)
    vecPush(records, record_double)

    record_int = InfoRecordInt.new("num_complementarity_violations", "Number of complementarity violations",
        advanced, self, "num_complementarity_violations", -1)
    vecPush(records, record_int)

    record_double = InfoRecordDouble.new("max_complementarity_violation", "Max complementarity violation", advanced,
        self, "max_complementarity_violation", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("primal_dual_objective_error", "Primal-dual objective error", advanced,
        self, "primal_dual_objective_error", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("primal_dual_integral", "Primal-dual integral", advanced,
        self, "primal_dual_integral", 0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("active_cost_norm", "Active cost norm", advanced, self, "active_cost_norm",
        0)
    vecPush(records, record_double)

    record_double = InfoRecordDouble.new("active_bound_norm", "Active bound norm", advanced,
        self, "active_bound_norm", 0)
    vecPush(records, record_double)
end

function HighsInfo.new()
    local self = setmetatable({ valid = false, records = vec() }, HighsInfo)
    initRecords(self)
    return self
end

-- HighsInfoStruct::operator=
local function assignStruct(self, other)
    self.valid = other.valid
    local records = self.records
    for index = 0, records.n - 1 do
        local field = records[index].value
        self[field] = other[field]
    end
end

-- HighsInfo(const HighsInfo&)
function HighsInfo:copy()
    local other = setmetatable({ valid = false, records = vec() }, HighsInfo)
    initRecords(other)
    assignStruct(other, self)
    return other
end

-- const HighsInfo& operator=(const HighsInfo& other)
function HighsInfo:assign(other)
    if other ~= self then
        if self.records.n == 0 then initRecords(self) end
        assignStruct(self, other)
    end
    return self
end

function HighsInfo:invalidate()
    self.valid = false
    self.mip_node_count = -1
    self.simplex_iteration_count = -1
    self.ipm_iteration_count = -1
    self.crossover_iteration_count = -1
    self.pdlp_iteration_count = -1
    self.qp_iteration_count = -1
    self.basis_validity = H.kBasisValidityInvalid
    self.centring_status = H.kCentringStatusNone
    self.objective_function_value = 0
    self.mip_dual_bound = 0
    self.mip_gap = kHighsInf
    self.max_integrality_violation = H.kHighsIllegalInfeasibilityMeasure
    self:invalidateKkt()
    self.primal_dual_integral = -kHighsInf
end

function HighsInfo:invalidateKkt()
    self:invalidatePrimalKkt()
    self:invalidateDualKkt()
end

function HighsInfo:invalidatePrimalKkt()
    self.primal_solution_status = H.kSolutionStatusNone
    self.num_primal_infeasibilities = H.kHighsIllegalInfeasibilityCount
    self.max_primal_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    self.sum_primal_infeasibilities = H.kHighsIllegalInfeasibilityMeasure
    self.num_semi_infeasibilities = H.kHighsIllegalInfeasibilityCount
    self.max_semi_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    self.sum_semi_infeasibilities = H.kHighsIllegalInfeasibilityMeasure
    self.num_relative_primal_infeasibilities = H.kHighsIllegalInfeasibilityCount
    self.max_relative_primal_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    self.num_primal_residual_errors = H.kHighsIllegalResidualCount
    self.max_primal_residual_error = H.kHighsIllegalResidualMeasure
    self.num_relative_primal_residual_errors = H.kHighsIllegalResidualCount
    self.max_relative_primal_residual_error = H.kHighsIllegalResidualMeasure
    self.num_complementarity_violations = H.kHighsIllegalComplementarityCount
    self.max_complementarity_violation = H.kHighsIllegalComplementarityViolation
    self.primal_dual_objective_error = H.kHighsIllegalComplementarityViolation
    self.active_bound_norm = H.kHighsIllegalDoubleMeasure
end

function HighsInfo:invalidateDualKkt()
    self.dual_solution_status = H.kSolutionStatusNone
    self.num_dual_infeasibilities = H.kHighsIllegalInfeasibilityCount
    self.max_dual_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    self.sum_dual_infeasibilities = H.kHighsIllegalInfeasibilityMeasure
    self.num_relative_dual_infeasibilities = H.kHighsIllegalInfeasibilityCount
    self.max_relative_dual_infeasibility = H.kHighsIllegalInfeasibilityMeasure
    self.num_dual_residual_errors = H.kHighsIllegalResidualCount
    self.max_dual_residual_error = H.kHighsIllegalResidualMeasure
    self.num_relative_dual_residual_errors = H.kHighsIllegalResidualCount
    self.max_relative_dual_residual_error = H.kHighsIllegalResidualMeasure
    self.num_complementarity_violations = H.kHighsIllegalComplementarityCount
    self.max_complementarity_violation = H.kHighsIllegalComplementarityViolation
    self.primal_dual_objective_error = H.kHighsIllegalComplementarityViolation
    self.active_cost_norm = H.kHighsIllegalDoubleMeasure
end

function HighsInfo:equal(info_)
    if info_.valid ~= self.valid then return false end
    if info_.mip_node_count ~= self.mip_node_count then return false end
    if info_.simplex_iteration_count ~= self.simplex_iteration_count then return false end
    if info_.ipm_iteration_count ~= self.ipm_iteration_count then return false end
    if info_.crossover_iteration_count ~= self.crossover_iteration_count then return false end
    if info_.pdlp_iteration_count ~= self.pdlp_iteration_count then return false end
    if info_.qp_iteration_count ~= self.qp_iteration_count then return false end
    if info_.primal_solution_status ~= self.primal_solution_status then return false end
    if info_.dual_solution_status ~= self.dual_solution_status then return false end
    if info_.basis_validity ~= self.basis_validity then return false end
    if info_.centring_status ~= self.centring_status then return false end
    if info_.objective_function_value ~= self.objective_function_value then return false end
    if info_.mip_dual_bound ~= self.mip_dual_bound then return false end
    if info_.mip_gap ~= self.mip_gap then return false end
    if info_.max_integrality_violation ~= self.max_integrality_violation then return false end
    if info_.num_primal_infeasibilities ~= self.num_primal_infeasibilities then return false end
    if info_.max_primal_infeasibility ~= self.max_primal_infeasibility then return false end
    if info_.sum_primal_infeasibilities ~= self.sum_primal_infeasibilities then return false end
    if info_.num_dual_infeasibilities ~= self.num_dual_infeasibilities then return false end
    if info_.max_dual_infeasibility ~= self.max_dual_infeasibility then return false end
    if info_.sum_dual_infeasibilities ~= self.sum_dual_infeasibilities then return false end
    if info_.num_semi_infeasibilities ~= self.num_semi_infeasibilities then return false end
    if info_.max_semi_infeasibility ~= self.max_semi_infeasibility then return false end
    if info_.sum_semi_infeasibilities ~= self.sum_semi_infeasibilities then return false end
    if info_.num_relative_primal_infeasibilities ~= self.num_relative_primal_infeasibilities then return false end
    if info_.max_relative_primal_infeasibility ~= self.max_relative_primal_infeasibility then return false end
    if info_.num_relative_dual_infeasibilities ~= self.num_relative_dual_infeasibilities then return false end
    if info_.max_relative_dual_infeasibility ~= self.max_relative_dual_infeasibility then return false end
    if info_.num_primal_residual_errors ~= self.num_primal_residual_errors then return false end
    if info_.max_primal_residual_error ~= self.max_primal_residual_error then return false end
    if info_.num_dual_residual_errors ~= self.num_dual_residual_errors then return false end
    if info_.max_dual_residual_error ~= self.max_dual_residual_error then return false end
    if info_.num_relative_primal_residual_errors ~= self.num_relative_primal_residual_errors then return false end
    if info_.max_relative_primal_residual_error ~= self.max_relative_primal_residual_error then return false end
    if info_.num_relative_dual_residual_errors ~= self.num_relative_dual_residual_errors then return false end
    if info_.max_relative_dual_residual_error ~= self.max_relative_dual_residual_error then return false end
    if info_.num_complementarity_violations ~= self.num_complementarity_violations then return false end
    if info_.max_complementarity_violation ~= self.max_complementarity_violation then return false end
    if info_.primal_dual_objective_error ~= self.primal_dual_objective_error then return false end
    if info_.active_cost_norm ~= self.active_cost_norm then return false end
    if info_.active_bound_norm ~= self.active_bound_norm then return false end
    return true
end

local function infoEntryTypeToString(type)
    if type == HighsInfoType.kInt64 then
        return "int64_t"
    elseif type == HighsInfoType.kInt then
        return "HighsInt"
    else
        return "double"
    end
end

-- returns status, index
function H.getInfoIndex(report_log_options, name, info_records)
    local num_info = info_records.n
    for index = 0, num_info - 1 do
        if info_records[index].name == name then return InfoStatus.kOk, index end
    end
    return InfoStatus.kUnknownInfo, num_info
end
local getInfoIndex = H.getInfoIndex

function H.checkInfo(report_log_options, info_records)
    local error_found = false
    local num_info = info_records.n
    for index = 0, num_info - 1 do
        local name = info_records[index].name
        local type = info_records[index].type
        -- Check that there are no other info with the same name
        for check_index = 0, num_info - 1 do
            if check_index ~= index then
                local check_name = info_records[check_index].name
                if check_name == name then error_found = true end
            end
        end
        -- Check that there are no other info of the same type with the same
        -- value pointer (the three branches of the original, one for each type)
        local info = info_records[index]
        for check_index = 0, num_info - 1 do
            if check_index ~= index then
                local check_info = info_records[check_index]
                if check_info.type == type then
                    if check_info.value == info.value and check_info.owner == info.owner then error_found = true end
                end
            end
        end
    end
    if error_found then return InfoStatus.kIllegalValue end
    return InfoStatus.kOk
end
-- (InfoStatus checkInfo(const InfoRecordInt&) and checkInfo(const InfoRecordDouble&) are declared in
-- HighsInfo.h and defined nowhere in HiGHS)

-- InfoStatus getLocalInfoValue(report_log_options, name, valid, info_records, int64_t& value), and the
-- overloads for HighsInt& and double&: returns status, value
function H.getLocalInfoValue(report_log_options, name, valid, info_records, wanted_type)
    local status, index = getInfoIndex(report_log_options, name, info_records)
    if status ~= InfoStatus.kOk then return status end
    if not valid then return InfoStatus.kUnavailable end
    local type = info_records[index].type
    if wanted_type ~= nil and type ~= wanted_type then return InfoStatus.kIllegalValue end
    local info = info_records[index]
    return InfoStatus.kOk, info:get()
end

-- returns status, type
function H.getLocalInfoType(report_log_options, name, info_records)
    local status, index = getInfoIndex(report_log_options, name, info_records)
    if status ~= InfoStatus.kOk then return status end
    return InfoStatus.kOk, info_records[index].type
end

-- HighsStatus writeInfoToFile(FILE* file, const bool valid, const HighsInfo& info, file_type);
-- HighsStatus writeInfoToFile(FILE* file, const bool valid, const std::vector<InfoRecord*>& info_records,
--                             file_type);
function H.writeInfoToFile(file, valid, info_records, file_type)
    if file_type == nil then file_type = H.HighsFileType.kFull end
    if info_records.records ~= nil then
        return H.writeInfoToFile(file, valid, info_records.records, file_type)
    end
    local documentation_file = file_type == H.HighsFileType.kMd
    if not documentation_file and not valid then return HighsStatus.kWarning end
    if documentation_file or valid then H.reportInfo(file, info_records, file_type) end
    return HighsStatus.kOk
end

-- void reportInfo(FILE* file, const std::vector<InfoRecord*>& info_records, file_type);
-- void reportInfo(FILE* file, const InfoRecordInt64& info, file_type), and the overloads for
-- InfoRecordInt and InfoRecordDouble
function H.reportInfo(file, info_records, file_type)
    if file_type == nil then file_type = H.HighsFileType.kFull end
    if info_records.type == nil then
        local num_info = info_records.n
        for index = 0, num_info - 1 do H.reportInfo(file, info_records[index], file_type) end
        return
    end
    local info = info_records
    local type = info.type
    local highsInsertMdEscapes = H.highsInsertMdEscapes
    if type == HighsInfoType.kInt64 then
        if file_type == H.HighsFileType.kMd then
            file:write(string_format("## %s\n- %s\n- Type: long integer\n\n", highsInsertMdEscapes(info.name),
                highsInsertMdEscapes(info.description)))
        elseif file_type == H.HighsFileType.kFull then
            file:write(string_format("\n# %s\n# [type: int64_t]\n%s = %d\n", info.description, info.name,
                info:get()))
        else
            file:write(string_format("%-30s = %d\n", info.name, info:get()))
        end
    elseif type == HighsInfoType.kInt then
        if file_type == H.HighsFileType.kMd then
            file:write(string_format("## %s\n- %s\n- Type: integer\n\n", highsInsertMdEscapes(info.name),
                highsInsertMdEscapes(info.description)))
        elseif file_type == H.HighsFileType.kFull then
            file:write(string_format("\n# %s\n# [type: HighsInt]\n%s = %d\n", info.description, info.name,
                info:get()))
        else
            file:write(string_format("%-30s = %d\n", info.name, info:get()))
        end
    else
        if file_type == H.HighsFileType.kMd then
            file:write(string_format("## %s\n- %s\n- Type: double\n\n", highsInsertMdEscapes(info.name),
                highsInsertMdEscapes(info.description)))
        elseif file_type == H.HighsFileType.kFull then
            file:write(string_format("\n# %s\n# [type: double]\n%s = %g\n", info.description, info.name,
                info:get()))
        else
            file:write(string_format("%-30s = %g\n", info.name, info:get()))
        end
    end
end
