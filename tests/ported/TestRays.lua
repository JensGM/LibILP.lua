-- Ported from check/TestRays.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
local kHighsInf = H.kHighsInf

local inf = math.huge -- const double inf = kHighsInf; (SpecialLps.h)

local dev_run = false -- true;  --
local zero_ray_value_tolerance = 1e-14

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

-- The original prints the computed ray (and the expected one, unless it is
-- nil); the printing is dropped.
local function reportRay(message, dim, computed, expected) end

local function checkRayDirection(dim, ray_value, expected_ray_value)
    local ray_ok = true
    local from_ix = -1
    for ix = 0, dim - 1 do
        if math.abs(expected_ray_value[ix]) > zero_ray_value_tolerance then
            -- Found a nonzero in the expected ray values
            from_ix = ix
            break
        else
            -- Found a zero in the expected ray values, so make sure that
            -- the ray value is also zero
            if math.abs(ray_value[ix]) > zero_ray_value_tolerance then
                ray_ok = false
                break
            end
        end
    end
    if not ray_ok then return ray_ok end
    if from_ix < 0 then return ray_ok end
    local scale = ray_value[from_ix] / expected_ray_value[from_ix]
    for ix = from_ix + 1, dim - 1 do
        local scaled_expected_ray_value = expected_ray_value[ix] * scale
        if math.abs(ray_value[ix] - scaled_expected_ray_value) > zero_ray_value_tolerance then
            ray_ok = false
            break
        end
    end
    return ray_ok
end

local function checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value)
    local lp = highs:getLp()
    local numCol = lp.num_col_
    local dual_unboundedness_direction_error_norm = 0
    local colLower = lp.col_lower_
    local colUpper = lp.col_upper_
    local col_status = highs:getBasis().col_status
    for iCol = 0, numCol - 1 do
        -- Nothing to check if basic or fixed (so value can be anything)
        -- (the original leaves the pass of the loop with `continue`)
        if not (col_status[iCol] == HighsBasisStatus.kBasic or colLower[iCol] == colUpper[iCol]) then
            if col_status[iCol] == HighsBasisStatus.kLower then
                -- At lower bound so value should be non-positive
                if dual_unboundedness_direction_value[iCol] > 0 then
                    dual_unboundedness_direction_error_norm = dual_unboundedness_direction_error_norm +
                        math.abs(dual_unboundedness_direction_value[iCol])
                end
            elseif col_status[iCol] == HighsBasisStatus.kUpper then
                -- At upper bound so value should be non-negative
                if dual_unboundedness_direction_value[iCol] < 0 then
                    dual_unboundedness_direction_error_norm = dual_unboundedness_direction_error_norm +
                        math.abs(dual_unboundedness_direction_value[iCol])
                end
            else
                -- Free so value should be zero
                assert(col_status[iCol] == HighsBasisStatus.kZero)
                if math.abs(dual_unboundedness_direction_value[iCol]) > 0 then
                    dual_unboundedness_direction_error_norm = dual_unboundedness_direction_error_norm +
                        math.abs(dual_unboundedness_direction_value[iCol])
                end
            end
        end
    end
    return dual_unboundedness_direction_error_norm < 1e-6
end

local function checkDualRayValue(highs, dual_ray_value)
    local lp = highs:getLp()
    local numCol = lp.num_col_
    local numRow = lp.num_row_
    local ray_error_norm = 0
    local rowLower = lp.row_lower_
    local rowUpper = lp.row_upper_
    local col_status = highs:getBasis().col_status
    local row_status = highs:getBasis().row_status
    local dual_unboundedness_direction_value = H.vec()
    H.vecAssign(dual_unboundedness_direction_value, numCol, 0.0)
    for iCol = 0, numCol - 1 do
        -- (the original skips a basic column with `continue`)
        if not (col_status[iCol] == HighsBasisStatus.kBasic) then
            -- Get the tableau row entry for this nonbasic column
            for iEl = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
                dual_unboundedness_direction_value[iCol] = dual_unboundedness_direction_value[iCol] +
                    dual_ray_value[lp.a_matrix_.index_[iEl]] * lp.a_matrix_.value_[iEl]
            end
        end
    end
    local check_ok = checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value)
    if not check_ok then return check_ok end
    for iRow = 0, numRow - 1 do
        -- (the original leaves the pass of the loop with `continue` if basic or fixed)
        if not (row_status[iRow] == HighsBasisStatus.kBasic or rowLower[iRow] == rowUpper[iRow]) then
            if row_status[iRow] == HighsBasisStatus.kLower then
                -- At lower bound so value should be non-negative
                if dual_ray_value[iRow] < 0 then
                    ray_error_norm = ray_error_norm + math.abs(dual_ray_value[iRow])
                end
            elseif row_status[iRow] == HighsBasisStatus.kUpper then
                -- At upper bound so value should be non-positive
                if dual_ray_value[iRow] > 0 then
                    ray_error_norm = ray_error_norm + math.abs(dual_ray_value[iRow])
                end
            else
                -- Free so value should be zero
                assert(row_status[iRow] == HighsBasisStatus.kZero)
                if math.abs(dual_ray_value[iRow]) > 0 then
                    ray_error_norm = ray_error_norm + math.abs(dual_ray_value[iRow])
                end
            end
        end
    end
    return ray_error_norm < 1e-6
end

local function checkPrimalRayValue(highs, primal_ray_value)
    local lp = highs:getLp()
    local numCol = lp.num_col_
    local numRow = lp.num_row_
    local ray_error_norm = 0
    local colLower = lp.col_lower_
    local colUpper = lp.col_upper_
    local rowLower = lp.row_lower_
    local rowUpper = lp.row_upper_
    local option_status, dual_feasibility_tolerance = highs:getOptionValue("dual_feasibility_tolerance")
    local row_ray_value = H.vec()
    H.vecAssign(row_ray_value, numRow, 0.0)
    for iCol = 0, numCol - 1 do
        for iEl = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
            row_ray_value[lp.a_matrix_.index_[iEl]] = row_ray_value[lp.a_matrix_.index_[iEl]] +
                primal_ray_value[iCol] * lp.a_matrix_.value_[iEl]
        end
    end
    for iCol = 0, numCol - 1 do
        if primal_ray_value[iCol] > 0 then
            -- Upper bound must be infinite
            if colUpper[iCol] < kHighsInf then
                ray_error_norm = ray_error_norm + math.abs(primal_ray_value[iCol])
            end
        elseif primal_ray_value[iCol] < 0 then
            -- Lower bound must be infinite
            if colLower[iCol] > -kHighsInf then
                ray_error_norm = ray_error_norm + math.abs(primal_ray_value[iCol])
            end
        end
    end
    for iRow = 0, numRow - 1 do
        if row_ray_value[iRow] > 0 then
            -- Upper bound must be infinite
            if rowUpper[iRow] > kHighsInf then
                ray_error_norm = ray_error_norm + math.abs(row_ray_value[iRow])
            end
        elseif row_ray_value[iRow] < -0 then
            -- Lower bound must be infinite
            if rowLower[iRow] > -kHighsInf then
                ray_error_norm = ray_error_norm + math.abs(row_ray_value[iRow])
            end
        end
    end
    return ray_error_norm < 1e-6
end

local function testInfeasibleMpsLp(model, has_dual_ray_)
    if has_dual_ray_ == nil then has_dual_ray_ = true end -- const bool has_dual_ray_ = true
    local model_file
    local lp = H.HighsLp.new()
    local require_model_status
    local status
    local has_dual_ray
    local has_primal_ray
    local dual_ray_value = H.vec()
    local primal_ray_value = H.vec()
    local dual_unboundedness_direction_value = H.vec()

    local highs = Highs.new()
    if not dev_run then
        highs:setOptionValue("output_flag", false)
    else
        highs:setOptionValue("log_dev_level", 2)
    end

    REQUIRE(highs:setOptionValue("presolve", "off") == HighsStatus.kOk)

    -- Test dual ray for infeasible LP
    model_file = "tests/instances/" .. model .. ".mps"
    require_model_status = HighsModelStatus.kInfeasible
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    lp = copy(highs:getLp())
    REQUIRE(highs:setBasis() == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == require_model_status)

    -- Check that there is a dual ray
    H.vecResize(dual_ray_value, lp.num_row_)
    status, has_dual_ray = highs:getDualRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_ray == has_dual_ray_)
    status, has_dual_ray = highs:getDualRay(dual_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_ray == has_dual_ray_)
    REQUIRE(checkDualRayValue(highs, dual_ray_value))
    -- Now check dual unboundedness direction
    H.vecResize(dual_unboundedness_direction_value, lp.num_col_)
    local has_dual_unboundedness_direction
    status, has_dual_unboundedness_direction =
        highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_unboundedness_direction)
    REQUIRE(checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value))

    -- Check that there is no primal ray
    status, has_primal_ray = highs:getPrimalRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_primal_ray)
    -- ... even if forcing
    H.vecResize(primal_ray_value, lp.num_col_)
    status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_primal_ray)

    -- Now test with presolve on, and forcing ray calculation if possible

    Highs.resetThreadScheduler(true)
end

local function testInfeasibleMpsMip(model)
    local model_file
    local lp = H.HighsLp.new()
    local require_model_status
    local status
    local has_dual_ray
    local has_primal_ray
    local dual_ray_value = H.vec()
    local primal_ray_value = H.vec()
    local dual_unboundedness_direction_value = H.vec()

    local highs = Highs.new()
    if not dev_run then
        highs:setOptionValue("output_flag", false)
    else
        highs:setOptionValue("log_dev_level", 2)
    end

    REQUIRE(highs:setOptionValue("presolve", "off") == HighsStatus.kOk)

    -- Test dual ray for MIP of infeasible LP
    --
    -- No dual ray from solve, since the problem is a MIP
    model_file = "tests/instances/" .. model .. ".mps"
    require_model_status = HighsModelStatus.kInfeasible
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    lp = copy(highs:getLp())
    H.vecClear(lp.integrality_)
    for iCol = 0, lp.num_col_ - 1 do
        H.vecPush(lp.integrality_, H.HighsVarType.kInteger)
    end
    highs:passModel(lp)
    REQUIRE(highs:setBasis() == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == require_model_status)

    -- Check that there is no dual ray
    status, has_dual_ray = highs:getDualRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_dual_ray)
    -- ... but there is if forcing
    H.vecResize(dual_ray_value, lp.num_row_)
    status, has_dual_ray = highs:getDualRay(dual_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_ray)
    REQUIRE(checkDualRayValue(highs, dual_ray_value))
    -- Now check dual unboundedness direction
    H.vecResize(dual_unboundedness_direction_value, lp.num_col_)
    local has_dual_unboundedness_direction
    status, has_dual_unboundedness_direction =
        highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_unboundedness_direction)
    REQUIRE(checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value))

    -- Check that there is no primal ray
    status, has_primal_ray = highs:getPrimalRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_primal_ray)
    -- ... even if forcing
    H.vecResize(primal_ray_value, lp.num_col_)
    status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_primal_ray)

    Highs.resetThreadScheduler(true)
end

local function testUnboundedMpsLp(model, sense)
    if sense == nil then sense = H.ObjSense.kMinimize end -- const ObjSense sense = ObjSense::kMinimize
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    if dev_run then highs:setOptionValue("log_dev_level", 1) end

    local model_file
    local lp = H.HighsLp.new()
    local require_model_status
    local require_status
    local status
    local has_dual_ray
    local has_primal_ray
    local dual_ray_value = H.vec()
    local primal_ray_value = H.vec()
    REQUIRE(highs:setOptionValue("presolve", "off") == HighsStatus.kOk)

    -- Test dual ray for unbounded LP
    model_file = "tests/instances/" .. model .. ".mps"
    require_model_status = HighsModelStatus.kUnbounded
    -- gas11 contains small nonzero matrix entries, so readModel yield
    -- HighsStatus::kWarning
    if model == "gas11" then
        require_status = HighsStatus.kWarning
    else
        require_status = HighsStatus.kOk
    end
    REQUIRE(highs:readModel(model_file) == require_status)
    REQUIRE(highs:changeObjectiveSense(sense) == HighsStatus.kOk)
    lp = copy(highs:getLp())
    lp.model_name_ = model
    REQUIRE(highs:setBasis() == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)

    REQUIRE(highs:getModelStatus() == require_model_status)

    -- Check that there is no dual ray
    status, has_dual_ray = highs:getDualRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_dual_ray)
    -- ... even if forcing
    H.vecResize(dual_ray_value, lp.num_row_)
    status, has_dual_ray = highs:getDualRay(dual_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not has_dual_ray)

    -- Check that there is a primal ray
    H.vecResize(primal_ray_value, lp.num_col_)
    status, has_primal_ray = highs:getPrimalRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_primal_ray)
    status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_primal_ray)
    REQUIRE(checkPrimalRayValue(highs, primal_ray_value))

    Highs.resetThreadScheduler(true)
end

TEST_CASE("Rays", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local model_file
    local lp = H.HighsLp.new()
    local require_model_status
    local optimal_objective
    local special_lps = SpecialLps.new()
    local status
    local has_dual_ray
    local has_primal_ray
    local dual_ray_value = H.vec()
    local dual_unboundedness_direction_value = H.vec()
    local primal_ray_value = H.vec()
    local test_scipLpi3Lp = true
    local test_other = true
    local test_scipLpi2Lp = test_other
    local test_issue272Lp = test_other
    local test_primalDualInfeasible1Lp = test_other
    local num_pass = 2

    REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) == HighsStatus.kOk)
    local presolve_status = "off"
    local presolve_off = true

    if test_scipLpi3Lp then
        -- Test dual ray for infeasible LP
        require_model_status = special_lps:scipLpi3Lp(lp)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        for k = 0, num_pass - 1 do
            -- Loop twice, without and with presolve

            REQUIRE(highs:setBasis() == HighsStatus.kOk)
            REQUIRE(highs:run() == HighsStatus.kOk)

            REQUIRE(highs:getModelStatus() == require_model_status)

            -- Get the dual ray twice, to check that, second time, it's
            -- copied from ekk_instance_.dual_ray_
            for p = 0, num_pass - 1 do
                -- Check that there is a dual ray
                H.vecResize(dual_ray_value, lp.num_row_)
                status, has_dual_ray = highs:getDualRay()
                REQUIRE(status == HighsStatus.kOk)
                -- There is a dual ray iff this is the second pass or presolve is off
                local require_dual_ray = p == 1 or presolve_off
                REQUIRE(has_dual_ray == require_dual_ray)

                -- Get the dual ray
                status, has_dual_ray = highs:getDualRay(dual_ray_value)
                REQUIRE(status == HighsStatus.kOk)
                REQUIRE(has_dual_ray)
                local expected_dual_ray = H.vec(0.5, -1) -- From SCIP
                if dev_run then
                    reportRay("Dual ray:\nRow", lp.num_row_, dual_ray_value, expected_dual_ray)
                end
                REQUIRE(checkRayDirection(lp.num_row_, dual_ray_value, expected_dual_ray))
                REQUIRE(checkDualRayValue(highs, dual_ray_value))
                -- Now check dual unboundedness direction
                H.vecResize(dual_unboundedness_direction_value, lp.num_col_)
                local has_dual_unboundedness_direction
                status, has_dual_unboundedness_direction =
                    highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
                REQUIRE(status == HighsStatus.kOk)
                REQUIRE(has_dual_unboundedness_direction)
                REQUIRE(checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value))
            end

            -- Check that there is no primal ray
            status, has_primal_ray = highs:getPrimalRay()
            REQUIRE(status == HighsStatus.kOk)
            REQUIRE(not has_primal_ray)
            -- ... even if forcing
            H.vecResize(primal_ray_value, lp.num_col_)
            status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
            REQUIRE(status == HighsStatus.kOk)
            REQUIRE(not has_primal_ray)

            highs:clearSolver()

            -- Now check dual unboundedness direction
            H.vecResize(dual_unboundedness_direction_value, lp.num_col_)
            local has_dual_unboundedness_direction
            status, has_dual_unboundedness_direction =
                highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
            REQUIRE(status == HighsStatus.kOk)
            REQUIRE(has_dual_unboundedness_direction)
            REQUIRE(checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value))

            presolve_status = "on"
            presolve_off = false
            REQUIRE(highs:setOptionValue("presolve", H.kHighsOnString) == HighsStatus.kOk)
            highs:clearSolver()
        end
    end

    if test_issue272Lp then
        -- Check that there are no rays for this LP
        REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) == HighsStatus.kOk)
        require_model_status, optimal_objective = special_lps:issue272Lp(lp)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        REQUIRE(highs:setBasis() == HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == require_model_status)

        -- Check that there is no dual ray
        status, has_dual_ray = highs:getDualRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)
        -- ... even if forcing
        H.vecResize(dual_ray_value, lp.num_row_)
        status, has_dual_ray = highs:getDualRay(dual_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)

        -- Check that there is no primal ray
        status, has_primal_ray = highs:getPrimalRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_primal_ray)
        -- ... even if forcing
        H.vecResize(primal_ray_value, lp.num_col_)
        status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_primal_ray)
    end

    if test_scipLpi2Lp then
        -- Test primal ray for unbounded LP
        REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) == HighsStatus.kOk)
        require_model_status = special_lps:scipLpi2Lp(lp)
        local expected_dual_ray = H.vec(0.5, -1) -- From SCIP
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        REQUIRE(highs:setBasis() == HighsStatus.kOk)
        if dev_run then highs:setOptionValue("log_dev_level", 1) end
        REQUIRE(highs:run() == HighsStatus.kOk)

        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
        REQUIRE(highs:getModelStatus() == require_model_status)

        -- Check that there is no dual ray
        status, has_dual_ray = highs:getDualRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)
        -- ... even if forcing
        H.vecResize(dual_ray_value, lp.num_row_)
        status, has_dual_ray = highs:getDualRay(dual_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)

        -- Check that a primal ray can be obtained
        H.vecResize(primal_ray_value, lp.num_col_)
        status, has_primal_ray = highs:getPrimalRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(has_primal_ray)
        status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(has_primal_ray)
        local expected_primal_ray = H.vec(0.5, -1)
        if dev_run then
            reportRay("Primal ray:\nCol", lp.num_col_, primal_ray_value, expected_primal_ray)
        end
        REQUIRE(checkRayDirection(lp.num_row_, dual_ray_value, expected_dual_ray))
        REQUIRE(checkPrimalRayValue(highs, primal_ray_value))
    end
    if test_primalDualInfeasible1Lp then
        -- Test that there's no primal or (immediate) dual ray for this LP
        -- that is both primal and dual infeasible
        REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) == HighsStatus.kOk)
        require_model_status = special_lps:primalDualInfeasible1Lp(lp)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        REQUIRE(highs:setBasis() == HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == require_model_status)

        -- Check that there is no immediate dual ray
        status, has_dual_ray = highs:getDualRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)
        -- ... but there is if forcing
        H.vecResize(dual_ray_value, lp.num_row_)
        status, has_dual_ray = highs:getDualRay(dual_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(has_dual_ray)
        REQUIRE(checkDualRayValue(highs, dual_ray_value))
        -- Now check dual unboundedness direction
        H.vecResize(dual_unboundedness_direction_value, lp.num_col_)
        local has_dual_unboundedness_direction
        status, has_dual_unboundedness_direction =
            highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(has_dual_unboundedness_direction)
        REQUIRE(checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value))

        -- Check that there is no primal ray
        status, has_primal_ray = highs:getPrimalRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_primal_ray)
        -- ... even if forcing
        H.vecResize(primal_ray_value, lp.num_col_)
        status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_primal_ray)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Rays-gas11", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testUnboundedMpsLp("gas11")
end)
TEST_CASE("Rays-adlittlemax", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testUnboundedMpsLp("adlittle", H.ObjSense.kMaximize)
end)

TEST_CASE("Rays-galenet", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("galenet")
end)

TEST_CASE("Rays-woodinfe", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("woodinfe")
end)

TEST_CASE("Rays-klein1", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("klein1")
end)

TEST_CASE("Rays-gams10am", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("gams10am")
    testInfeasibleMpsMip("gams10am")
end)

TEST_CASE("Rays-ex72a", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("ex72a")
end)

TEST_CASE("Rays-forest6", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("forest6")
end)

TEST_CASE("Rays-box1", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("box1")
end)

TEST_CASE("Rays-bgetam", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    testInfeasibleMpsLp("bgetam")
end)

TEST_CASE("Rays-464a", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    -- The model is:
    --    min -x - y
    --         x - y == 0
    --
    -- which has a primal ray: [d, d], for all d > 0.
    local status
    local has_dual_ray
    local has_primal_ray
    local dual_ray_value = H.vec()
    local primal_ray_value = H.vec()
    local primal_unboundedness_direction_value = H.vec()
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:addCol(-1.0, -kHighsInf, kHighsInf, 0, nil, nil)
    highs:addCol(-1.0, -kHighsInf, kHighsInf, 0, nil, nil)
    local aindex = H.vec(0, 1)
    local avalue = H.vec(1.0, -1.0)
    highs:addRow(0.0, 0.0, 2, aindex, avalue)
    highs:passModelName("464a")
    local lp = highs:getLp()

    local num_pass = 2

    local allow_unbounded_or_infeasible = true
    REQUIRE(highs:setOptionValue("allow_unbounded_or_infeasible", allow_unbounded_or_infeasible) ==
        HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) == HighsStatus.kOk)
    local presolve_status = "off"

    for k = 0, num_pass - 1 do
        -- Loop twice, without and with presolve

        REQUIRE(highs:setBasis() == HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)

        local require_model_status
        if k == 0 or not allow_unbounded_or_infeasible then
            require_model_status = HighsModelStatus.kUnbounded
        else
            require_model_status = HighsModelStatus.kUnboundedOrInfeasible
        end
        REQUIRE(highs:getModelStatus() == require_model_status)
        -- Get the primal ray twice, to check that, second time, it's
        -- copied from ekk_instance_.primal_ray_
        for p = 0, num_pass - 1 do
            -- Check that there is a primal ray
            H.vecResize(primal_ray_value, lp.num_col_)
            status, has_primal_ray = highs:getPrimalRay()
            REQUIRE(status == HighsStatus.kOk)
            -- There should be a known primal ray if this is the second pass
            -- - not on first pass with allow_unbounded_or_infeasible true,
            -- since presolve/simplex yield model status
            -- HighsModelStatus::kUnboundedOrInfeasible
            local require_primal_ray = p == 1
            REQUIRE(has_primal_ray == require_primal_ray)

            -- Get the primal ray
            status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
            REQUIRE(status == HighsStatus.kOk)
            status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
            REQUIRE(has_primal_ray)
            if dev_run then
                reportRay("Primal ray:\nCol", lp.num_col_, primal_ray_value, nil)
            end
            REQUIRE(primal_ray_value[0] == primal_ray_value[1])
            REQUIRE(primal_ray_value[0] > 0)
            REQUIRE(checkPrimalRayValue(highs, primal_ray_value))
        end

        -- Check that there is no dual ray
        status, has_dual_ray = highs:getDualRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)
        -- ... even if forcing
        H.vecResize(dual_ray_value, lp.num_row_)
        status, has_dual_ray = highs:getDualRay(dual_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)

        highs:clearSolver()

        presolve_status = "on"
        REQUIRE(highs:setOptionValue("presolve", H.kHighsOnString) == HighsStatus.kOk)
        highs:clearSolver()
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Rays-464b", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    -- The model is:
    --    min -x - y
    --         x - y == 0
    --         x,  y >= 0
    --
    -- which has a primal ray: [d, d], for all d > 0.
    local status
    local has_dual_ray
    local has_primal_ray
    local dual_ray_value = H.vec()
    local primal_ray_value = H.vec()
    local primal_unboundedness_direction_value = H.vec()
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:addCol(-1.0, 0.0, kHighsInf, 0, nil, nil)
    highs:addCol(-1.0, 0.0, kHighsInf, 0, nil, nil)
    local aindex = H.vec(0, 1)
    local avalue = H.vec(1.0, -1.0)
    highs:addRow(0.0, 0.0, 2, aindex, avalue)
    highs:passModelName("464b")
    local lp = highs:getLp()

    local num_pass = 2

    local allow_unbounded_or_infeasible = false
    REQUIRE(highs:setOptionValue("allow_unbounded_or_infeasible", allow_unbounded_or_infeasible) ==
        HighsStatus.kOk)

    REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) == HighsStatus.kOk)
    local presolve_status = "off"
    local require_model_status
    if allow_unbounded_or_infeasible then
        require_model_status = HighsModelStatus.kUnboundedOrInfeasible
    else
        require_model_status = HighsModelStatus.kUnbounded
    end

    for k = 0, num_pass - 1 do
        -- Loop twice, without and with presolve

        REQUIRE(highs:setBasis() == HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)

        REQUIRE(highs:getModelStatus() == require_model_status)
        -- Get the primal ray twice, to check that, second time, it's
        -- copied from ekk_instance_.primal_ray_
        for p = 0, num_pass - 1 do
            -- Check that there is a primal ray
            H.vecResize(primal_ray_value, lp.num_col_)
            status, has_primal_ray = highs:getPrimalRay()
            REQUIRE(status == HighsStatus.kOk)
            -- There should be a known primal ray if this is the second pass
            -- - but also on first pass with allow_unbounded_or_infeasible
            -- false, since presolve/simplex yield model status
            -- HighsModelStatus::kUnbounded
            local require_primal_ray = p == 1 or not allow_unbounded_or_infeasible
            REQUIRE(has_primal_ray == require_primal_ray)

            -- Get the primal ray
            status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
            REQUIRE(status == HighsStatus.kOk)
            status, has_primal_ray = highs:getPrimalRay(primal_ray_value)
            REQUIRE(has_primal_ray)
            if dev_run then
                reportRay("Primal ray:\nCol", lp.num_col_, primal_ray_value, nil)
            end
            REQUIRE(primal_ray_value[0] == primal_ray_value[1])
            REQUIRE(primal_ray_value[0] > 0)
            REQUIRE(checkPrimalRayValue(highs, primal_ray_value))
        end

        -- Check that there is no dual ray
        status, has_dual_ray = highs:getDualRay()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)
        -- ... even if forcing
        H.vecResize(dual_ray_value, lp.num_row_)
        status, has_dual_ray = highs:getDualRay(dual_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(not has_dual_ray)

        highs:clearSolver()

        presolve_status = "on"
        REQUIRE(highs:setOptionValue("presolve", H.kHighsOnString) == HighsStatus.kOk)
        highs:clearSolver()
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Rays-infeasible-qp", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    local model = H.HighsModel.new()
    local lp = model.lp_
    local hessian = model.hessian_
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-1)
    lp.row_upper_ = H.vec(-1)
    lp.a_matrix_.format_ = H.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)
    hessian.dim_ = 2
    hessian.start_ = H.vec(0, 1, 2)
    hessian.index_ = H.vec(0, 1)
    hessian.value_ = H.vec(1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(model) == HighsStatus.kOk)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    local status
    local has_dual_ray = false
    status, has_dual_ray = highs:getDualRay()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_ray == false)
    local dual_ray_value = H.vecNew(2)
    local dual_unboundedness_direction_value = H.vec()
    status, has_dual_ray = highs:getDualRay(dual_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_ray)
    REQUIRE(checkDualRayValue(highs, dual_ray_value))
    -- Now check dual unboundedness direction
    H.vecResize(dual_unboundedness_direction_value, lp.num_col_)
    local has_dual_unboundedness_direction
    status, has_dual_unboundedness_direction =
        highs:getDualUnboundednessDirection(dual_unboundedness_direction_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(has_dual_unboundedness_direction)
    REQUIRE(checkDualUnboundednessDirection(highs, dual_unboundedness_direction_value))

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Rays-2415", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    local lp = H.HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0)
    lp.col_lower_ = H.vec(0)
    lp.col_upper_ = H.vec(1)
    lp.integrality_ = H.vec(H.HighsVarType.kInteger)
    lp.row_lower_ = H.vec(0.5)
    lp.row_upper_ = H.vec(0.5)
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getInfo().primal_solution_status ~= H.kSolutionStatusFeasible)
    REQUIRE(h:getInfo().primal_solution_status == H.kSolutionStatusNone)

    local status
    local has_dual_ray
    local dual_ray_value = H.vecNew(lp.num_col_)
    status, has_dual_ray = h:getDualRay(dual_ray_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(h:getInfo().primal_solution_status ~= H.kSolutionStatusFeasible)
    REQUIRE(h:getInfo().primal_solution_status == H.kSolutionStatusNone)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Rays-2415-primal", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    local lp = H.HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1)
    lp.col_lower_ = H.vec(0)
    lp.col_upper_ = H.vec(kHighsInf)
    lp.row_lower_ = H.vec(0)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    for k = 0, 1 do
        local is_mip = k == 1
        local require_dual_solution_status = H.kSolutionStatusInfeasible
        if is_mip then require_dual_solution_status = H.kSolutionStatusNone end
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getInfo().dual_solution_status ~= H.kSolutionStatusFeasible)
        REQUIRE(h:getInfo().dual_solution_status == require_dual_solution_status)

        local status
        local has_primal_ray
        local primal_ray_value = H.vecNew(lp.num_col_)
        status, has_primal_ray = h:getPrimalRay(primal_ray_value)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(h:getInfo().dual_solution_status ~= H.kSolutionStatusFeasible)
        REQUIRE(h:getInfo().dual_solution_status == require_dual_solution_status)
        if k == 1 then break end
        lp.integrality_ = H.vec(H.HighsVarType.kInteger)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3413", "[highs_test_rays]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    if not H.Highs.getDualRay then SKIP("pending: Highs:getDualRay (package 9)") end
    local NAN = 0 / 0
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- An infeasible LP
    local index = H.vec(0)
    local value = H.vec(1)
    h:addCol(0.0, 0.0, kHighsInf, 0, nil, nil)
    h:addRow(-kHighsInf, -1, 1, index, value)
    h:setOptionValue(H.kSolverString, H.kIpmString)
    h:run()
    local status
    local has_dual_ray = false
    local dual_ray_value = H.vec(NAN)
    status, has_dual_ray = h:getDualRay(dual_ray_value)
    REQUIRE(dual_ray_value[0] == -1)
    h:clear()

    -- An unbounded LP
    h:setOptionValue("output_flag", dev_run)
    h:addCol(-1.0, 0.0, kHighsInf, 0, nil, nil)
    h:addRow(1, kHighsInf, 1, index, value)
    h:setOptionValue(H.kSolverString, H.kIpmString)
    h:run()
    local has_primal_ray = false
    local primal_ray_value = H.vec(NAN)
    status, has_primal_ray = h:getPrimalRay(primal_ray_value)
    REQUIRE(primal_ray_value[0] == 1)
    h:clear()

    -- An infeasible problem with a semi-integer variable
    h:setOptionValue("output_flag", dev_run)
    index = H.vec(0, 1)
    value = H.vec(1, -1)
    h:addVar(2.0, 3.0)
    h:addVar(4.0, 4.0)
    h:changeColIntegrality(0, H.HighsVarType.kSemiInteger)
    h:addRow(0.0, kHighsInf, 2, index, value)
    h:run()

    has_dual_ray = false
    dual_ray_value = H.vec(NAN, NAN)
    status, has_dual_ray = h:getDualRay(dual_ray_value)
    REQUIRE(dual_ray_value[0] == 1)
    h:clear()

    -- An unbounded problem with a semi-integer variable
    h:setOptionValue("output_flag", dev_run)
    index = H.vec(1)
    value = H.vec(1)
    h:addCol(-1.0, 2.0, 3.0, 0, nil, nil)
    h:addCol(-1.0, 0.0, kHighsInf, 0, nil, nil)
    h:changeColIntegrality(0, H.HighsVarType.kSemiInteger)
    h:addRow(1, kHighsInf, 1, index, value)
    h:run()

    has_primal_ray = false
    primal_ray_value = H.vec(NAN, NAN)
    h:writeModel("")
    h:writeSolution("", 1)
    status, has_primal_ray = h:getPrimalRay(primal_ray_value)
    REQUIRE(primal_ray_value[0] == 0)
    REQUIRE(primal_ray_value[1] == 1)
    Highs.resetThreadScheduler(true)
end)
