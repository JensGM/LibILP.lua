-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/FilereaderMps.cpp and FilereaderMps.h, HiGHS 1.16.0. MIT licence.
--
--   local reader = H.FilereaderMps.new()
--   code = reader:readModelFromFile(options, filename, model)       FilereaderRetcode
--   code = reader:readModelFromString(options, text, model)         the same, on the text of the file
--   status = reader:writeModelToFile(options, filename, model)      HighsStatus
--   status, text = reader:writeModelToString(options, model)        the same, without the file
--
-- Read of `options` (lp_data/HighsOptions, package 5): mps_parser_type_free,
-- time_limit, keep_n_rows and log_options.
--
-- hasNamesWithSpaces (lp_data/HighsModelUtils), which readModelFromFile calls after the fixed
-- format reader, only logs for development: the call is dropped (PORTING.md, "No output").
local H = LibILP.highs

local HighsLogType = H.HighsLogType
local FilereaderRetcode = H.FilereaderRetcode
local FreeFormatParserReturnCode = H.FreeFormatParserReturnCode
local HMpsFF = H.HMpsFF
local kHighsInf = H.kHighsInf
local setmetatable = setmetatable

local FilereaderMps = setmetatable({}, { __index = H.Filereader })
FilereaderMps.__index = FilereaderMps
H.FilereaderMps = FilereaderMps

function FilereaderMps.new() return setmetatable({}, FilereaderMps) end

-- readModelFromFile: with `text` the file is not opened
local function readModel(options, filename, text, model)
    local lp = model.lp_
    local hessian = model.hessian_
    -- if free format parser
    -- Parse file and return status.
    if options.mps_parser_type_free then
        local parser = HMpsFF.new()
        if options.time_limit < kHighsInf and options.time_limit > 0 then parser.time_limit_ = options.time_limit end

        local result
        if text ~= nil then
            result = parser:loadProblemFromString(options.log_options, text, model)
        else
            result = parser:loadProblem(options.log_options, filename, model)
        end
        if result == FreeFormatParserReturnCode.kSuccess then
            lp:ensureColwise()
            return parser.warning_issued_ and FilereaderRetcode.kWarning or FilereaderRetcode.kOk
        elseif result == FreeFormatParserReturnCode.kParserError then
            return FilereaderRetcode.kParserError
        elseif result == FreeFormatParserReturnCode.kFileNotFound then
            return FilereaderRetcode.kFileNotFound
        elseif result == FreeFormatParserReturnCode.kFixedFormat then
            H.highsLogUser(options.log_options, HighsLogType.kWarning,
                "Free format reader has detected row/col names with spaces: switching to fixed format parser\n")
        elseif result == FreeFormatParserReturnCode.kTimeout then
            H.highsLogUser(options.log_options, HighsLogType.kWarning,
                "Free format reader reached time_limit while parsing the input file\n")
            return FilereaderRetcode.kTimeout
        end
    end

    -- else use fixed format parser
    --
    -- If the fixed format parser has had to be used, then a warning was
    -- issued, otherwise no warning has yet been issued
    local warning_issued = options.mps_parser_type_free
    local return_code, fixed_warning_issued
    local readMps = text ~= nil and H.readMpsFromString or H.readMps
    return_code, lp.num_row_, lp.num_col_, lp.sense_, lp.offset_, lp.objective_name_, hessian.dim_,
    lp.cost_row_location_, fixed_warning_issued = readMps(options.log_options, text ~= nil and text or filename, -1,
        -1, lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_, lp.col_cost_, lp.col_lower_, lp.col_upper_,
        lp.row_lower_, lp.row_upper_, lp.integrality_, lp.col_names_, lp.row_names_, hessian.start_, hessian.index_,
        hessian.value_, options.keep_n_rows)
    -- (bool& warning_issued: readMps sets it, to false first)
    warning_issued = fixed_warning_issued
    if return_code == FilereaderRetcode.kOk then lp:ensureColwise() end
    -- Comment on existence of names with spaces
    -- hasNamesWithSpaces(options.log_options, lp);
    if return_code == FilereaderRetcode.kOk and warning_issued then return_code = FilereaderRetcode.kWarning end
    return return_code
end

function FilereaderMps:readModelFromFile(options, filename, model) return readModel(options, filename, nil, model) end

function FilereaderMps:readModelFromString(options, text, model, filename)
    return readModel(options, filename or "", text or "", model)
end

function FilereaderMps:writeModelToFile(options, filename, model)
    return H.writeModelAsMps(options, filename, model, options.mps_parser_type_free)
end

function FilereaderMps:writeModelToString(options, model)
    return H.writeModelAsMpsToString(options, model, options.mps_parser_type_free)
end
