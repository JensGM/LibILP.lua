-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsRunData.cpp and HighsRunData.h, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--
--   A value is a field of the HighsRunData table (run_data.presolve_time), as in HiGHS. A record points to
--   it: where the C++ record holds a pointer `value`, the Lua record holds the table the value is in
--   (`owner`) and the name of the field (`value`); record:get() is `*record.value`.
--
--   run_data:copy()             HighsRunData(const HighsRunData&)
--   run_data:assign(other)      operator=
--   run_data:equal(other)
--
--   status, index = getRunDataIndex(report_log_options, name, run_data_records)
--   status, value = getLocalRunDataValue(report_log_options, name, valid, run_data_records [, type])
--       One function for the three overloads (int64_t&, HighsInt&, double&): the value comes back in
--       its own type. `type` (a HighsRunDataType) names the overload the C++ caller would have chosen
--       by the type of its variable: if the value is of another type, the status is kIllegalValue.
--   status, type = getLocalRunDataType(report_log_options, name, run_data_records)
--   writeRunDataToFile(file, valid, run_data or run_data_records, file_type): `file` is a FILE* as
--       io/HighsIO.lua describes it
--   reportRunData(file, run_data_records or one record, file_type)
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsRunDataType = H.HighsRunDataType
local kHighsInf = H.kHighsInf
local vec, vecPush = H.vec, H.vecPush
local setmetatable, string_format = setmetatable, string.format

H.RunDataStatus = { kOk = 0, kUnknownRunData = 1, kIllegalValue = 2, kUnavailable = 3 }
local RunDataStatus = H.RunDataStatus

local RunDataRecord = {}
RunDataRecord.__index = RunDataRecord
H.RunDataRecord = RunDataRecord

function RunDataRecord.new(Xtype, Xname, Xdescription, Xadvanced)
    return setmetatable({ type = Xtype, name = Xname, description = Xdescription, advanced = Xadvanced }, RunDataRecord)
end

-- `*record.value`
function RunDataRecord:get() return self.owner[self.value] end

-- The three record classes: Xvalue_pointer is the pair (Xowner, Xfield)
local function recordClass(name, record_type)
    local class = setmetatable({}, { __index = RunDataRecord })
    class.__index = class
    H[name] = class
    function class.new(Xname, Xdescription, Xadvanced, Xowner, Xfield, Xdefault_value)
        local self = setmetatable(RunDataRecord.new(record_type, Xname, Xdescription, Xadvanced), class)
        self.owner = Xowner
        self.value = Xfield
        self.default_value = Xdefault_value
        self.owner[self.value] = self.default_value
        return self
    end
    return class
end

local RunDataRecordInt64 = recordClass("RunDataRecordInt64", HighsRunDataType.kInt64)
local RunDataRecordInt = recordClass("RunDataRecordInt", HighsRunDataType.kInt)
local RunDataRecordDouble = recordClass("RunDataRecordDouble", HighsRunDataType.kDouble)

-- For now, but later change so HiGHS properties are string based so that new
-- run_data (for debug and testing too) can be added easily.
local HighsRunData = {}
HighsRunData.__index = HighsRunData
H.HighsRunData = HighsRunData

local function initRecords(self)
    local records = self.records
    local record_int64
    local record_int
    local record_double
    local advanced = false -- Not used

    record_int = RunDataRecordInt.new("presolved_model_num_col", "Number of columns in presolved model", advanced,
        self, "presolved_model_num_col", 0)
    vecPush(records, record_int)

    record_int = RunDataRecordInt.new("presolved_model_num_row", "Number of rows in presolved model", advanced,
        self, "presolved_model_num_row", 0)
    vecPush(records, record_int)

    record_int = RunDataRecordInt.new("presolved_model_num_nz", "Number of nonzeros in presolved model", advanced,
        self, "presolved_model_num_nz", 0)
    vecPush(records, record_int)

    record_int = RunDataRecordInt.new("num_simplex_iterations_after_postsolve",
        "Number of simplex iterations after postsolve", advanced, self, "num_simplex_iterations_after_postsolve", 0)
    vecPush(records, record_int)

    record_double = RunDataRecordDouble.new("presolve_time", "Presolve time", advanced, self, "presolve_time", 0)
    vecPush(records, record_double)

    record_double = RunDataRecordDouble.new("solve_time", "Solve time", advanced, self, "solve_time", 0)
    vecPush(records, record_double)

    record_double = RunDataRecordDouble.new("postsolve_time", "Postsolve time", advanced, self, "postsolve_time", 0)
    vecPush(records, record_double)
end

function HighsRunData.new()
    local self = setmetatable({ valid = false, records = vec() }, HighsRunData)
    initRecords(self)
    return self
end

-- HighsRunDataStruct::operator=
local function assignStruct(self, other)
    self.valid = other.valid
    local records = self.records
    for index = 0, records.n - 1 do
        local field = records[index].value
        self[field] = other[field]
    end
end

-- HighsRunData(const HighsRunData&)
function HighsRunData:copy()
    local other = setmetatable({ valid = false, records = vec() }, HighsRunData)
    initRecords(other)
    assignStruct(other, self)
    return other
end

-- const HighsRunData& operator=(const HighsRunData& other)
function HighsRunData:assign(other)
    if other ~= self then
        if self.records.n == 0 then initRecords(self) end
        assignStruct(self, other)
    end
    return self
end

function HighsRunData:invalidate()
    self.valid = false
    self.presolved_model_num_col = H.kHighsIllegalIntMeasure
    self.presolved_model_num_row = H.kHighsIllegalIntMeasure
    self.presolved_model_num_nz = H.kHighsIllegalIntMeasure
    self.num_simplex_iterations_after_postsolve = H.kHighsIllegalIntMeasure
    self.presolve_time = H.kHighsIllegalDoubleMeasure
    self.solve_time = H.kHighsIllegalDoubleMeasure
    self.postsolve_time = H.kHighsIllegalDoubleMeasure
end

function HighsRunData:equal(run_data_)
    if run_data_.valid ~= self.valid then return false end
    if run_data_.presolved_model_num_col ~= self.presolved_model_num_col then return false end
    if run_data_.presolved_model_num_row ~= self.presolved_model_num_row then return false end
    if run_data_.presolved_model_num_nz ~= self.presolved_model_num_nz then return false end
    if run_data_.num_simplex_iterations_after_postsolve ~= self.num_simplex_iterations_after_postsolve then
        return false
    end
    if run_data_.presolve_time ~= self.presolve_time then return false end
    if run_data_.solve_time ~= self.solve_time then return false end
    if run_data_.postsolve_time ~= self.postsolve_time then return false end
    return true
end

local function run_dataEntryTypeToString(type)
    if type == HighsRunDataType.kInt64 then
        return "int64_t"
    elseif type == HighsRunDataType.kInt then
        return "HighsInt"
    else
        return "double"
    end
end

-- returns status, index
function H.getRunDataIndex(report_log_options, name, run_data_records)
    local num_run_data = run_data_records.n
    for index = 0, num_run_data - 1 do
        if run_data_records[index].name == name then return RunDataStatus.kOk, index end
    end
    return RunDataStatus.kUnknownRunData, num_run_data
end
local getRunDataIndex = H.getRunDataIndex

-- InfoStatus getLocalRunDataValue(report_log_options, name, valid, run_data_records, int64_t& value), and the
-- overloads for HighsInt& and double&: returns status, value
function H.getLocalRunDataValue(report_log_options, name, valid, run_data_records, wanted_type)
    local status, index = getRunDataIndex(report_log_options, name, run_data_records)
    if status ~= RunDataStatus.kOk then return status end
    if not valid then return RunDataStatus.kUnavailable end
    local type = run_data_records[index].type
    if wanted_type ~= nil and type ~= wanted_type then return RunDataStatus.kIllegalValue end
    local run_data = run_data_records[index]
    return RunDataStatus.kOk, run_data:get()
end

-- returns status, type
function H.getLocalRunDataType(report_log_options, name, run_data_records)
    local status, index = getRunDataIndex(report_log_options, name, run_data_records)
    if status ~= RunDataStatus.kOk then return status end
    return RunDataStatus.kOk, run_data_records[index].type
end

-- HighsStatus writeRunDataToFile(FILE* file, const bool valid, const HighsRunData& run_data, file_type);
-- HighsStatus writeRunDataToFile(FILE* file, const bool valid, const std::vector<RunDataRecord*>& run_data_records,
--                             file_type);
function H.writeRunDataToFile(file, valid, run_data_records, file_type)
    if file_type == nil then file_type = H.HighsFileType.kFull end
    if run_data_records.records ~= nil then
        return H.writeRunDataToFile(file, valid, run_data_records.records, file_type)
    end
    local documentation_file = file_type == H.HighsFileType.kMd
    if not documentation_file and not valid then return HighsStatus.kWarning end
    if documentation_file or valid then H.reportRunData(file, run_data_records, file_type) end
    return HighsStatus.kOk
end

-- void reportRunData(FILE* file, const std::vector<RunDataRecord*>& run_data_records, file_type);
-- void reportRunData(FILE* file, const RunDataRecordInt64& run_data, file_type), and the overloads for
-- RunDataRecordInt and RunDataRecordDouble
function H.reportRunData(file, run_data_records, file_type)
    if file_type == nil then file_type = H.HighsFileType.kFull end
    if run_data_records.type == nil then
        local num_run_data = run_data_records.n
        for index = 0, num_run_data - 1 do H.reportRunData(file, run_data_records[index], file_type) end
        return
    end
    local run_data = run_data_records
    local type = run_data.type
    local highsInsertMdEscapes = H.highsInsertMdEscapes
    if type == HighsRunDataType.kInt64 then
        if file_type == H.HighsFileType.kMd then
            file:write(string_format("## %s\n- %s\n- Type: long integer\n\n", highsInsertMdEscapes(run_data.name),
                highsInsertMdEscapes(run_data.description)))
        elseif file_type == H.HighsFileType.kFull then
            file:write(string_format("\n# %s\n# [type: int64_t]\n%s = %d\n", run_data.description, run_data.name,
                run_data:get()))
        else
            file:write(string_format("%-30s = %d\n", run_data.name, run_data:get()))
        end
    elseif type == HighsRunDataType.kInt then
        if file_type == H.HighsFileType.kMd then
            file:write(string_format("## %s\n- %s\n- Type: integer\n\n", highsInsertMdEscapes(run_data.name),
                highsInsertMdEscapes(run_data.description)))
        elseif file_type == H.HighsFileType.kFull then
            file:write(string_format("\n# %s\n# [type: HighsInt]\n%s = %d\n", run_data.description, run_data.name,
                run_data:get()))
        else
            file:write(string_format("%-30s = %d\n", run_data.name, run_data:get()))
        end
    else
        if file_type == H.HighsFileType.kMd then
            file:write(string_format("## %s\n- %s\n- Type: double\n\n", highsInsertMdEscapes(run_data.name),
                highsInsertMdEscapes(run_data.description)))
        elseif file_type == H.HighsFileType.kFull then
            file:write(string_format("\n# %s\n# [type: double]\n%s = %g\n", run_data.description, run_data.name,
                run_data:get()))
        else
            file:write(string_format("%-30s = %g\n", run_data.name, run_data:get()))
        end
    end
end
