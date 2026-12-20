-- Ported from check/TestOptions.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsOptions = H.HighsOptions
local HighsOptionType = H.HighsOptionType
local OptionStatus = H.OptionStatus
local kHighsInf = H.kHighsInf

local dev_run = false

-- A C++ copy of a struct (`HighsLp lp = highs.getLp();`): a deep copy, metatables kept.
local function copy(value, seen)
    if type(value) ~= "table" then return value end
    seen = seen or {}
    if seen[value] then return seen[value] end
    local result = {}
    seen[value] = result
    for k, v in pairs(value) do result[k] = copy(v, seen) end
    return setmetatable(result, getmetatable(value))
end

TEST_CASE("definitions-md", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Use this name so that it can be copied to docs and provides code
    -- coverage
    os.execute("mkdir -p tests/tmp")
    local definitions_file = "tests/tmp/definitions.md"
    REQUIRE(h:writeOptions(definitions_file) == HighsStatus.kOk)
    os.remove(definitions_file)
end)

TEST_CASE("external-options", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local num_options = highs:getNumOptions()
    local status
    local option
    local option_type -- `type` in the original
    local current_bool_value, default_bool_value
    local min_int_value, max_int_value, current_int_value, default_int_value
    local min_double_value, max_double_value, current_double_value, default_double_value
    local current_string_value, default_string_value
    for index = 0, num_options - 1 do
        status, option = highs:getOptionName(index)
        REQUIRE(status == HighsStatus.kOk)
        status, option_type = highs:getOptionType(option)
        REQUIRE(status == HighsStatus.kOk)
        if option_type == HighsOptionType.kBool then
            status, current_bool_value, default_bool_value = highs:getBoolOptionValues(option)
            REQUIRE(status == HighsStatus.kOk)
        elseif option_type == HighsOptionType.kInt then
            status, current_int_value, min_int_value, max_int_value, default_int_value =
                highs:getIntOptionValues(option)
            REQUIRE(status == HighsStatus.kOk)
        elseif option_type == HighsOptionType.kDouble then
            status, current_double_value, min_double_value, max_double_value, default_double_value =
                highs:getDoubleOptionValues(option)
            REQUIRE(status == HighsStatus.kOk)
            status, current_double_value = highs:getDoubleOptionValues(option)
            REQUIRE(status == HighsStatus.kOk)
        else
            status, current_string_value, default_string_value = highs:getStringOptionValues(option)
            REQUIRE(status == HighsStatus.kOk)
        end
    end
    local num_string_option = 0
    for index = 0, num_options - 1 do
        status, option = highs:getOptionName(index)
        status, option_type = highs:getOptionType(option)
        -- Called for every option, as in the original: for one that is not a
        -- string the call fails and the value stays what it was
        local string_status, string_value = highs:getStringOptionValues(option)
        if string_status == HighsStatus.kOk then current_string_value = string_value end
        if option_type == HighsOptionType.kString then
            num_string_option = num_string_option + 1
        end
    end
end)

TEST_CASE("internal-options", "[highs_options]", function()
    if not H.HighsOptions then SKIP("pending: HighsOptions (package 5)") end
    local test_name = "internal-options"
    -- Never written: only used as an (illegal) option value
    local model_file = test_name .. ".mps"
    local options = HighsOptions.new()
    local report_log_options = copy(options.log_options)
    if not dev_run then options.output_flag = false end
    local return_status = H.checkOptions(report_log_options, options.records)
    REQUIRE(return_status == OptionStatus.kOk)

    local filename = "tests/instances/sample_options_file"

    local success = H.loadOptionsFromFile(report_log_options, options, filename) ==
        H.HighsLoadOptionsStatus.kOk
    REQUIRE(success == true)
    REQUIRE(options.presolve == H.kHighsOnString)
    REQUIRE(options.small_matrix_value == 0.001)
    REQUIRE(options.mps_parser_type_free)

    if dev_run then H.reportOptions(io.stdout, report_log_options, options.records, true) end

    return_status = H.checkOptions(report_log_options, options.records)
    REQUIRE(return_status == OptionStatus.kOk)

    -- Check setting boolean options
    local setting_string = "fixed"
    return_status = H.setLocalOptionValue(report_log_options, "mps_parser_type_free",
        options.log_options, options.records, setting_string)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(options.log_options, "mps_parser_type_free",
        options.log_options, options.records, "fixed")
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(options.log_options, "mps_parser_type_free",
        options.log_options, options.records, "False")
    REQUIRE(return_status == OptionStatus.kOk)

    return_status = H.setLocalOptionValue(options.log_options, "mps_parser_type_free",
        options.log_options, options.records, "F")
    REQUIRE(return_status == OptionStatus.kOk)

    local mps_parser_type_free = false
    return_status = H.setLocalOptionValue(report_log_options, "mps_parser_type_free",
        options.records, mps_parser_type_free)
    REQUIRE(return_status == OptionStatus.kOk)

    return_status = H.setLocalOptionValue(report_log_options, "mps_parser_type",
        options.records, true)
    REQUIRE(return_status == OptionStatus.kUnknownOption)

    -- Check setting HighsInt options

    return_status = H.setLocalOptionValue(
        options.log_options, "allowed_matrix_scale_factor", options.records, -1)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(options.log_options, "allowed_matrix_scale_factor",
        options.records, H.kMaxAllowedMatrixPow2Scale + 5)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    local allowed_matrix_scale_factor_string = "1e-7"
    return_status = H.setLocalOptionValue(
        report_log_options, "allowed_matrix_scale_factor", options.log_options,
        options.records, allowed_matrix_scale_factor_string)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(report_log_options, "allowed_matrix_scale_factor",
        options.log_options, options.records, "3.14159")

    REQUIRE(return_status == OptionStatus.kIllegalValue)

    if dev_run then
        H.reportOptions(io.stdout, report_log_options, options.records)
    end

    local allowed_matrix_scale_factor_double = 1e-7
    return_status = H.setLocalOptionValue(report_log_options, "allowed_matrix_scale_factor",
        options.records, allowed_matrix_scale_factor_double)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    local allowed_matrix_scale_factor = 12
    return_status = H.setLocalOptionValue(report_log_options, "allowed_matrix_scale_factor",
        options.records, allowed_matrix_scale_factor)
    REQUIRE(return_status == OptionStatus.kOk)

    if dev_run then
        H.reportOptions(io.stdout, report_log_options, options.records)
    end

    -- Check setting double options

    return_status = H.setLocalOptionValue(report_log_options, "large_matrix_value",
        options.records, -1)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(report_log_options, "large_matrix_value",
        options.log_options, options.records, "1")
    REQUIRE(return_status == OptionStatus.kOk)

    return_status = H.setLocalOptionValue(report_log_options, "small_matrix_value",
        options.records, -1)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(report_log_options, "small_matrix_value",
        options.log_options, options.records, "1e-6")
    REQUIRE(return_status == OptionStatus.kOk)

    local small_matrix_value = 1e-7
    return_status = H.setLocalOptionValue(report_log_options, "small_matrix_value",
        options.records, small_matrix_value)
    REQUIRE(return_status == OptionStatus.kOk)

    -- Check setting string options

    return_status = H.setLocalOptionValue(report_log_options, H.kPresolveString,
        options.log_options, options.records, "ml.mps")
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(report_log_options, H.kPresolveString,
        options.log_options, options.records, model_file)
    REQUIRE(return_status == OptionStatus.kIllegalValue)

    return_status = H.setLocalOptionValue(report_log_options, H.kPresolveString,
        options.log_options, options.records, "off")
    REQUIRE(return_status == OptionStatus.kOk)

    local presolve = "choose"
    return_status = H.setLocalOptionValue(report_log_options, H.kPresolveString,
        options.log_options, options.records, presolve)
    REQUIRE(return_status == OptionStatus.kOk)

    return_status = H.setLocalOptionValue(report_log_options, H.kModelFileString,
        options.log_options, options.records, model_file)
    REQUIRE(return_status == OptionStatus.kUnknownOption)

    if dev_run then H.reportOptions(io.stdout, report_log_options, options.records) end

    local get_mps_parser_type_free
    return_status, get_mps_parser_type_free = H.getLocalOptionValues(report_log_options,
        "mps_parser_type_free", options.records)
    REQUIRE(return_status == OptionStatus.kOk)
    REQUIRE(get_mps_parser_type_free == false)

    local get_allowed_matrix_scale_factor
    return_status, get_allowed_matrix_scale_factor = H.getLocalOptionValues(report_log_options,
        "allowed_matrix_scale_factor", options.records)
    REQUIRE(return_status == OptionStatus.kOk)
    REQUIRE(get_allowed_matrix_scale_factor == allowed_matrix_scale_factor)

    local get_small_matrix_value
    return_status, get_small_matrix_value = H.getLocalOptionValues(report_log_options,
        "small_matrix_value", options.records)
    REQUIRE(return_status == OptionStatus.kOk)
    REQUIRE(get_small_matrix_value == small_matrix_value)

    return_status = H.checkOptions(report_log_options, options.records)
    REQUIRE(return_status == OptionStatus.kOk)
    os.remove(model_file)
end)

TEST_CASE("highs-options", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "highs-options"
    os.execute("mkdir -p tests/tmp")
    local options_file = "tests/tmp/" .. test_name .. ".set"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local return_status = highs:writeOptions(options_file)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Check mixed-string value
    --
    -- For bool, values from a precise set can be expected
    return_status = highs:setOptionValue("mps_parser_type_free", "10true")
    REQUIRE(return_status == HighsStatus.kError)

    -- For int, the number of digits scanned in the (trimmed) string to
    -- get an integer must match the number of characters in the
    -- (trimmed) string
    local set_int_option_value = 10
    local get_int_option_value
    local _ -- a status the original does not look at
    return_status = highs:setOptionValue("simplex_iteration_limit", " 10")
    REQUIRE(return_status == HighsStatus.kOk)
    _, get_int_option_value = highs:getOptionValue("simplex_iteration_limit")
    REQUIRE(get_int_option_value == set_int_option_value)

    return_status = highs:setOptionValue("simplex_iteration_limit", "10 ")
    REQUIRE(return_status == HighsStatus.kOk)
    _, get_int_option_value = highs:getOptionValue("simplex_iteration_limit")
    REQUIRE(get_int_option_value == set_int_option_value)

    return_status = highs:setOptionValue("simplex_iteration_limit", "1 0")
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("simplex_iteration_limit", "10.")
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("simplex_iteration_limit", "10hi")
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("simplex_iteration_limit", "10.2hi")
    REQUIRE(return_status == HighsStatus.kError)

    -- For double, make sure that the string contains a numerical
    -- character, otherwise anything goes!
    return_status = highs:setOptionValue("objective_bound", "1E2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1.1E2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1E+2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1.1E+2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1E-2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1.1E-2")
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:setOptionValue("objective_bound", "-1E2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "-1.1E2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "-1E+2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "-1.1E+2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "-1E-2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "-1.1E-2")
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:setOptionValue("objective_bound", "e12")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1e2")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "12e")
    REQUIRE(return_status == HighsStatus.kOk)
    return_status = highs:setOptionValue("objective_bound", "1.1e2")
    REQUIRE(return_status == HighsStatus.kOk)
    -- Illegal
    return_status = highs:setOptionValue("objective_bound", "10hi")
    REQUIRE(return_status == HighsStatus.kError)
    return_status = highs:setOptionValue("objective_bound", "1d2")
    REQUIRE(return_status == HighsStatus.kError)
    return_status = highs:setOptionValue("objective_bound", "1.1d2")
    REQUIRE(return_status == HighsStatus.kError)
    return_status = highs:setOptionValue("objective_bound", "1D2")
    REQUIRE(return_status == HighsStatus.kError)
    return_status = highs:setOptionValue("objective_bound", "1.1D2")
    REQUIRE(return_status == HighsStatus.kError)

    -- And the original motivation in #1250!
    return_status = highs:setOptionValue("time_limit", "hi")
    REQUIRE(return_status == HighsStatus.kError)

    -- Check setting boolean options
    local setting_string = "fixed"
    return_status = highs:setOptionValue("mps_parser_type_free", setting_string)
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("mps_parser_type_free", "fixed")
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("mps_parser_type_free", "False")
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:setOptionValue("mps_parser_type_free", "F")
    REQUIRE(return_status == HighsStatus.kOk)

    local mps_parser_type_free = false
    return_status = highs:setOptionValue("mps_parser_type_free", mps_parser_type_free)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:setOptionValue("mps_parser_type", true)
    REQUIRE(return_status == HighsStatus.kError)

    -- Check setting HighsInt options

    return_status = highs:setOptionValue("allowed_matrix_scale_factor", -1)
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("allowed_matrix_scale_factor",
        H.kMaxAllowedMatrixPow2Scale + 5)
    REQUIRE(return_status == HighsStatus.kError)

    local allowed_matrix_scale_factor_string = "1e-7"
    return_status = highs:setOptionValue("allowed_matrix_scale_factor",
        allowed_matrix_scale_factor_string)
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("allowed_matrix_scale_factor", "3.14159")
    REQUIRE(return_status == HighsStatus.kError)

    if dev_run then
        return_status = highs:writeOptions(options_file)
    end

    local allowed_matrix_scale_factor_double = 1e-7
    return_status = highs:setOptionValue("allowed_matrix_scale_factor",
        allowed_matrix_scale_factor_double)
    REQUIRE(return_status == HighsStatus.kError)

    local allowed_matrix_scale_factor = 12
    return_status = highs:setOptionValue("allowed_matrix_scale_factor",
        allowed_matrix_scale_factor)
    REQUIRE(return_status == HighsStatus.kOk)

    if dev_run then
        return_status = highs:writeOptions(options_file)
    end

    -- Check setting double options

    return_status = highs:setOptionValue("large_matrix_value", -1)
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("large_matrix_value", "1")
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:setOptionValue("small_matrix_value", -1)
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue("small_matrix_value", "1e-6")
    REQUIRE(return_status == HighsStatus.kOk)

    local small_matrix_value = 1e-7
    return_status = highs:setOptionValue("small_matrix_value", small_matrix_value)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Check setting string options

    return_status = highs:setOptionValue(H.kPresolveString, "ml.mps")
    REQUIRE(return_status == HighsStatus.kError)

    local model_file = "ml.mps"
    return_status = highs:setOptionValue(H.kPresolveString, model_file)
    REQUIRE(return_status == HighsStatus.kError)

    return_status = highs:setOptionValue(H.kPresolveString, "off")
    REQUIRE(return_status == HighsStatus.kOk)

    local presolve = "choose"
    return_status = highs:setOptionValue(H.kPresolveString, presolve)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:setOptionValue(H.kModelFileString, model_file)
    REQUIRE(return_status == HighsStatus.kError)

    if dev_run then return_status = highs:writeOptions(options_file) end

    local highs_option_type

    local get_mps_parser_type_free
    return_status, get_mps_parser_type_free = highs:getOptionValue("mps_parser_type_free")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(get_mps_parser_type_free == false)

    return_status, highs_option_type = highs:getOptionType("mps_parser_type_free")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_option_type == HighsOptionType.kBool)

    local get_allowed_matrix_scale_factor
    return_status, get_allowed_matrix_scale_factor =
        highs:getOptionValue("allowed_matrix_scale_factor")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(get_allowed_matrix_scale_factor == allowed_matrix_scale_factor)

    return_status, highs_option_type = highs:getOptionType("allowed_matrix_scale_factor")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_option_type == HighsOptionType.kInt)

    local get_small_matrix_value
    return_status, get_small_matrix_value = highs:getOptionValue("small_matrix_value")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(get_small_matrix_value == small_matrix_value)

    return_status, highs_option_type = highs:getOptionType("small_matrix_value")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_option_type == HighsOptionType.kDouble)

    return_status, highs_option_type = highs:getOptionType("log_file")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_option_type == HighsOptionType.kString)

    local options = copy(highs:getOptions())
    REQUIRE(options.small_matrix_value == small_matrix_value)
    REQUIRE(options.allowed_matrix_scale_factor == allowed_matrix_scale_factor)
    REQUIRE(options.mps_parser_type_free == mps_parser_type_free)
    os.remove(options_file)

    return_status = highs:setOptionValue("time_limit", 1)
    REQUIRE(return_status == HighsStatus.kOk)
end)

TEST_CASE("inf-value-options", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local options_file = "tests/instances/WithInf.set"
    REQUIRE(highs:readOptions(options_file) == HighsStatus.kOk)
    local value
    local _ -- a status the original does not look at
    _, value = highs:getOptionValue("time_limit")
    REQUIRE(value == kHighsInf)
    _, value = highs:getOptionValue("objective_bound")
    REQUIRE(value == -kHighsInf)
    _, value = highs:getOptionValue("objective_target")
    REQUIRE(value == kHighsInf)
end)

TEST_CASE("default-options", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Makes sure that the default values of options are legal!
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local illegal_solver_value = "fred"
    local options = HighsOptions.new()
    options.solver = illegal_solver_value
    REQUIRE(h:passOptions(options) == HighsStatus.kError)
    options = copy(h:getOptions())
    REQUIRE(options.solver ~= illegal_solver_value)
    options.solver = illegal_solver_value
    REQUIRE(h:passOptions(options) == HighsStatus.kError)
    options.solver = H.kSimplexString
    REQUIRE(h:passOptions(options) == HighsStatus.kOk)
end)

TEST_CASE("options-copy-move", "[highs_options]", function()
    if not H.HighsOptions then SKIP("pending: HighsOptions (package 5)") end
    -- the option records of a copied or moved HighsOptions object must refer
    -- to its own members, not to those of the source
    local function setSource(source)
        source.output_flag = dev_run
        source.simplex_strategy = H.kSimplexStrategyDual
    end
    local function checkRecords(options, source)
        REQUIRE(options.simplex_strategy == H.kSimplexStrategyDual)
        local source_strategy = source.simplex_strategy
        REQUIRE(H.setLocalOptionValue(
            options.log_options, "simplex_strategy", options.records,
            H.kSimplexStrategyPrimal) == OptionStatus.kOk)
        REQUIRE(options.simplex_strategy == H.kSimplexStrategyPrimal)
        REQUIRE(source.simplex_strategy == source_strategy)
    end
    do
        -- copy constructor
        local source = HighsOptions.new()
        setSource(source)
        local options = copy(source)
        checkRecords(options, source)
    end
    do
        -- move constructor (Lua has no move: a move is the copy)
        local source = HighsOptions.new()
        setSource(source)
        local options = copy(source)
        checkRecords(options, source)
    end
    do
        -- copy assignment
        local source = HighsOptions.new()
        setSource(source)
        local options = HighsOptions.new()
        options = copy(source)
        checkRecords(options, source)
    end
    do
        -- move assignment (Lua has no move: a move is the copy)
        local source = HighsOptions.new()
        setSource(source)
        local options = HighsOptions.new()
        options = copy(source)
        checkRecords(options, source)
    end
end)

TEST_CASE("incomplete-options-file-line", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "incomplete-options-file-line"
    os.execute("mkdir -p tests/tmp")
    local incomplete_options_file = "tests/tmp/" .. test_name .. ".set"
    local f = io.open(incomplete_options_file, "w")
    f:write("presolve = off\n")
    f:write(" \n")
    f:close()

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    REQUIRE(h:readOptions(incomplete_options_file) == HighsStatus.kOk)

    os.remove(incomplete_options_file)
end)

TEST_CASE("string-option-case-insensitivity", "[highs_options]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    REQUIRE(highs:setOptionValue("output_flag", "FaLsE") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("output_flag", " false") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("output_flag", "True") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("output_flag", "TRUE ") == HighsStatus.kOk)
    -- Now ensure that output_flag setting corresponds to dev_run
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:setOptionValue(H.kParallelString, "On") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kParallelString, "OFF ") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kSolverString, " Choose") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kSolverString, "Simplex") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kSolverString, " IPM") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kSolverString, "PDLP ") == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kHipoOrderingString, "Metis") ==
        HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kHipoParallelString, "Tree") ==
        HighsStatus.kOk)
    REQUIRE(highs:setOptionValue(H.kHipoSystemString, "NormalEQ") ==
        HighsStatus.kOk)
    -- Still doesn't mean that "anything goes"
    REQUIRE(highs:setOptionValue(H.kSolverString, "ASM") == HighsStatus.kError)
    REQUIRE(highs:setOptionValue(H.kMipLpSolverString, "ASM") ==
        HighsStatus.kError)
    REQUIRE(highs:setOptionValue(H.kMipIpmSolverString, "ASM") ==
        HighsStatus.kError)
end)
