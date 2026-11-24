-- Ported from check/TestInfo.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsInfoType = H.HighsInfoType

local dev_run = false

TEST_CASE("info-md", "[highs_info]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Use this name so that it can be copied to docs and provides code
    -- coverage
    os.execute("mkdir -p tests/tmp")
    local info_file = "tests/tmp/HighsInfo.md"
    REQUIRE(h:writeInfo(info_file) == HighsStatus.kOk)
    os.remove(info_file)
end)

TEST_CASE("highs-info", "[highs_info]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "highs-info"
    os.execute("mkdir -p tests/tmp")
    local highs_info_file = "tests/tmp/" .. test_name .. ".info"
    local filename
    filename = "tests/instances/avgas.mps"
    filename = "tests/instances/adlittle.mps"
    --  filename = "tests/instances/25fv47.mps"

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local highs_info = highs:getInfo()

    local return_status = highs:readModel(filename)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Cannot write info since not valid before run()
    return_status = highs:writeInfo("")
    REQUIRE(return_status == HighsStatus.kWarning)

    return_status = highs:setOptionValue("solver", "ipm")
    REQUIRE(return_status == HighsStatus.kOk)

    local highs_info_type
    return_status, highs_info_type = highs:getInfoType("objective_value")
    REQUIRE(return_status == HighsStatus.kError)
    return_status, highs_info_type = highs:getInfoType("objective_function_value")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_info_type == HighsInfoType.kDouble)

    return_status, highs_info_type = highs:getInfoType("iteration_count")
    REQUIRE(return_status == HighsStatus.kError)
    return_status, highs_info_type = highs:getInfoType("simplex_iteration_count")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_info_type == HighsInfoType.kInt)

    return_status, highs_info_type = highs:getInfoType("mip_count")
    REQUIRE(return_status == HighsStatus.kError)
    return_status, highs_info_type = highs:getInfoType("mip_node_count")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs_info_type == HighsInfoType.kInt64)

    -- Info not valid before run()
    local objective_function_value
    return_status, objective_function_value = highs:getInfoValue("objective_function_value")
    REQUIRE(return_status == HighsStatus.kWarning)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    if dev_run then
        return_status = highs:writeInfo("")
        REQUIRE(return_status == HighsStatus.kOk)
    end

    return_status = highs:writeInfo(highs_info_file)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Wrong name for objective
    return_status, objective_function_value = highs:getInfoValue("objective_value")
    REQUIRE(return_status == HighsStatus.kError)

    -- Right name for objective
    return_status, objective_function_value = highs:getInfoValue("objective_function_value")
    REQUIRE(return_status == HighsStatus.kOk)

    local simplex_iteration_count
    -- Wrong name for simplex iteration count
    return_status, simplex_iteration_count = highs:getInfoValue("iteration_count")
    REQUIRE(return_status == HighsStatus.kError)

    -- Right name for simplex iteration count
    return_status, simplex_iteration_count = highs:getInfoValue("simplex_iteration_count")
    REQUIRE(return_status == HighsStatus.kOk)

    local model_status = highs:getModelStatus()
    os.remove(highs_info_file)

    Highs.resetThreadScheduler(true)
end)
