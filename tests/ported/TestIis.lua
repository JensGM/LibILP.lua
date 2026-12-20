-- Ported from check/TestIis.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf
local kIisStrategyLight = H.kIisStrategyLight
local kIisStrategyFromRay = H.kIisStrategyFromRay
local kIisStrategyFromLp = H.kIisStrategyFromLp
local kIisStrategyIrreducible = H.kIisStrategyIrreducible
local kIisStrategyColPriority = H.kIisStrategyColPriority
local kIisStatusNotInConflict = H.kIisStatusNotInConflict
local kIisStatusMaybeInConflict = H.kIisStatusMaybeInConflict
local kIisStatusInConflict = H.kIisStatusInConflict
local kIisBoundStatusLower = H.kIisBoundStatusLower
local kIisBoundStatusUpper = H.kIisBoundStatusUpper
local kIisBoundStatusBoxed = H.kIisBoundStatusBoxed
local kIisModelStatusFeasible = H.kIisModelStatusFeasible
local kIisModelStatusTimeLimit = H.kIisModelStatusTimeLimit
local kIisModelStatusIrreducible = H.kIisModelStatusIrreducible

local dev_run = false -- true;  //
local write_model = false

local inf = kHighsInf

-- Sums at file level in the original: nil here for as long as the constants
-- are not there
local kIisStrategyFromRayColPriority = kIisStrategyFromRay and (kIisStrategyFromRay + kIisStrategyColPriority)
local kIisStrategyFromLpColPriority = kIisStrategyFromLp and (kIisStrategyFromLp + kIisStrategyColPriority)

local function reportIisInfo(log_options, iis_info)
    H.highsLogUser(log_options, H.HighsLogType.kInfo, "IIS Info:\n")
    H.highsLogUser(log_options, H.HighsLogType.kInfo, "Solved %d LPs\n", iis_info.num_lp_solved)
    H.highsLogUser(log_options, H.HighsLogType.kInfo,
        "   Simplex iteration count (min / sum / max) = %d / %d / %d\n",
        iis_info.min_simplex_iteration_count,
        iis_info.sum_simplex_iteration_counts,
        iis_info.max_simplex_iteration_count)
    H.highsLogUser(log_options, H.HighsLogType.kInfo,
        "   Simplex time (min / sum / max) = %g / %g / %g\n",
        iis_info.min_simplex_time, iis_info.sum_simplex_times,
        iis_info.max_simplex_time)
end

-- The original declares testMps and testFeasibilityRelaxation here and defines
-- them after the case "lp-feasibility-relaxation"; require_model_status has
-- the default HighsModelStatus::kInfeasible
local function testMps(model, iis_strategy, require_model_status)
    if require_model_status == nil then require_model_status = HighsModelStatus.kInfeasible end
    local model_file = "tests/instances/" .. model .. ".mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    highs:setOptionValue("iis_strategy", iis_strategy)
    local iis = H.HighsIis.new()
    local status
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    if dev_run and write_model then
        highs:writeModel("")
        highs:writeIisModel("")
    end
    local num_iis_col = iis.col_index_.n
    local num_iis_row = iis.row_index_.n
    local model_status = highs:getModelStatus()
    REQUIRE(model_status == require_model_status)
    if model_status == HighsModelStatus.kInfeasible then
        REQUIRE(num_iis_col > 0)
        REQUIRE(num_iis_row > 0)
        REQUIRE(iis.valid_ == true)
        local find_irreducible = bit.band(kIisStrategyIrreducible, iis_strategy) ~= 0
        if find_irreducible then REQUIRE(iis.status_ == kIisModelStatusIrreducible) end
        local in_iis_status = iis.status_ == kIisModelStatusIrreducible
            and kIisStatusInConflict
            or kIisStatusMaybeInConflict
        for iX = 0, num_iis_col - 1 do
            REQUIRE(iis.col_status_[iis.col_index_[iX]] == in_iis_status)
        end
        for iX = 0, num_iis_row - 1 do
            REQUIRE(iis.row_status_[iis.row_index_[iX]] == in_iis_status)
        end
    else
        REQUIRE(num_iis_col == 0)
        REQUIRE(num_iis_row == 0)
    end
end

local function testFeasibilityRelaxation(model, lower_penalty, upper_penalty, rhs_penalty,
                                         require_feasibility_objective_function_value)
    local model_file = "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:readModel(model_file)
    REQUIRE(h:feasibilityRelaxation(lower_penalty, upper_penalty, rhs_penalty) ==
        HighsStatus.kOk)
    REQUIRE(h:getInfo().objective_function_value ==
        require_feasibility_objective_function_value)
end

TEST_CASE("lp-incompatible-bounds", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- LP has row0 and col2 with inconsistent bounds.
    --
    -- When prioritising rows, row0 and its constituent columns (1, 2) should be
    -- found
    --
    -- When prioritising columns, col2 and its constituent rows (0, 1) should be
    -- found
    local lp = H.HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 0, 0)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(1, 1, -1)
    lp.row_lower_ = H.vec(1, 0)
    lp.row_upper_ = H.vec(0, 1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(1, 2, 0, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)
    -- Perform the default (light) IIS check
    local iis = H.HighsIis.new()
    local status
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)

    -- Perform full IIS
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    highs:setOptionValue("iis_strategy", kIisStrategyFromLp)
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 1)
    REQUIRE(iis.row_index_[0] == 0)
    REQUIRE(iis.row_bound_[0] == kIisBoundStatusBoxed)
    for iCol = 0, lp.num_col_ - 1 do
        REQUIRE(iis.col_status_[iCol] == kIisStatusNotInConflict)
    end
    for iRow = 0, lp.num_row_ - 1 do
        if iRow == iis.row_index_[0] then
            REQUIRE(iis.row_status_[iRow] == kIisStatusInConflict)
        else
            REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
        end
    end

    highs:setOptionValue("iis_strategy", kIisStrategyFromLpColPriority)
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)
    REQUIRE(iis.col_index_.n == 1)
    REQUIRE(iis.row_index_.n == 0)
    REQUIRE(iis.col_index_[0] == 2)
    REQUIRE(iis.col_bound_[0] == kIisBoundStatusBoxed)
    for iCol = 0, lp.num_col_ - 1 do
        if iCol == iis.col_index_[0] then
            REQUIRE(iis.col_status_[iCol] == kIisStatusInConflict)
        else
            REQUIRE(iis.col_status_[iCol] == kIisStatusNotInConflict)
        end
    end
    for iRow = 0, lp.num_row_ - 1 do
        REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
    end

    -- Now give two columns and two rows incompatible bounds, and ensure
    -- that just one of each (the first encountered) is found
    lp.col_upper_[0] = -1
    lp.row_upper_[1] = -1
    local two_inconsistent_rows = lp.row_upper_[0] < lp.row_lower_[0] and
        lp.row_upper_[1] < lp.row_lower_[1]
    local two_inconsistent_cols = lp.col_upper_[0] < lp.col_lower_[0] and
        lp.col_upper_[2] < lp.col_lower_[2]
    REQUIRE(two_inconsistent_cols)
    REQUIRE(two_inconsistent_rows)

    highs:passModel(lp)
    highs:setOptionValue("iis_strategy", kIisStrategyFromLp)
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 1)
    REQUIRE(iis.row_index_[0] == 0)
    REQUIRE(iis.row_bound_[0] == kIisBoundStatusBoxed)
    for iCol = 0, lp.num_col_ - 1 do
        REQUIRE(iis.col_status_[iCol] == kIisStatusNotInConflict)
    end
    for iRow = 0, lp.num_row_ - 1 do
        if iRow == iis.row_index_[0] then
            REQUIRE(iis.row_status_[iRow] == kIisStatusInConflict)
        else
            REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
        end
    end

    highs:setOptionValue("iis_strategy", kIisStrategyFromLpColPriority)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)
    REQUIRE(iis.col_index_.n == 1)
    REQUIRE(iis.row_index_.n == 0)
    REQUIRE(iis.col_index_[0] == 0)
    REQUIRE(iis.col_bound_[0] == kIisBoundStatusBoxed)
    for iCol = 0, lp.num_col_ - 1 do
        if iCol == iis.col_index_[0] then
            REQUIRE(iis.col_status_[iCol] == kIisStatusInConflict)
        else
            REQUIRE(iis.col_status_[iCol] == kIisStatusNotInConflict)
        end
    end
    for iRow = 0, lp.num_row_ - 1 do
        REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-empty-infeasible-row", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Second row is empty, with bounds of [1, 2]
    local empty_row = 1
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, 1, -inf)
    lp.row_upper_ = H.vec(8, 2, 9)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(2, 1, 1, 3)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local iis = H.HighsIis.new()
    local status
    -- Get IIS for empty row with positive lower bound
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)
    if dev_run and write_model then
        highs:writeModel("")
        highs:writeIisModel("")
    end
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 1)
    REQUIRE(iis.row_index_[0] == empty_row)
    REQUIRE(iis.row_bound_[0] == kIisBoundStatusLower)
    for iCol = 0, lp.num_col_ - 1 do
        REQUIRE(iis.col_status_[iCol] == kIisStatusNotInConflict)
    end
    for iRow = 0, lp.num_row_ - 1 do
        if iRow == iis.row_index_[0] then
            REQUIRE(iis.row_status_[iRow] == kIisStatusInConflict)
        else
            REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
        end
    end

    -- Get IIS for empty row with negative upper bound
    local new_lower = -2
    local new_upper = -1
    assert(new_upper < 0)
    REQUIRE(highs:changeRowBounds(empty_row, new_lower, new_upper) ==
        HighsStatus.kOk)
    lp.row_lower_[empty_row] = new_lower
    lp.row_upper_[empty_row] = new_upper
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(iis.valid_ == true)
    REQUIRE(iis.status_ == kIisModelStatusIrreducible)
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 1)
    REQUIRE(iis.row_index_[0] == empty_row)
    REQUIRE(iis.row_bound_[0] == kIisBoundStatusUpper)
    for iCol = 0, lp.num_col_ - 1 do
        REQUIRE(iis.col_status_[iCol] == kIisStatusNotInConflict)
    end
    for iRow = 0, lp.num_row_ - 1 do
        if iRow == iis.row_index_[0] then
            REQUIRE(iis.row_status_[iRow] == kIisStatusInConflict)
        else
            REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
        end
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis-light", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local lp = H.HighsLp.new()
    lp.model_name_ = "lp-get-iis-light"
    lp.num_col_ = 4
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 0, 0, 0)
    lp.col_lower_ = H.vec(10, 10, 10, 10)
    lp.col_upper_ = H.vec(20, 20, 20, 20)
    lp.row_lower_ = H.vec(-inf, -10, -34)
    lp.row_upper_ = H.vec(30, 15, inf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 3, 7, 10)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2, 3, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(1.5, 2, 1, 4, -2, 1, 2, -2, -1.5, -1)
    --
    -- Each of the three constraints constitutes an IIS. Find each by
    -- freeing the upper bounds in turn.
    --
    --      1.5w + 2x +   y      <= 30
    --
    -- -10 <= 4w - 2x +   y + 2z <= 15
    --
    -- -34 <=    - 2x -1.5y -  z
    --
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)
    local iis = H.HighsIis.new()
    local status

    for l = 0, 2 do
        for k = 0, 1 do
            status, iis = highs:getIis()
            REQUIRE(status == HighsStatus.kOk)
            REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
            REQUIRE(iis.valid_ == true)
            REQUIRE(iis.status_ == kIisModelStatusIrreducible)
            REQUIRE(iis.row_index_.n == 1)
            local iis_row = iis.row_index_[0]
            if lp.a_matrix_:isColwise() then
                for iCol = 0, lp.num_col_ - 1 do
                    for iEl = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
                        if lp.a_matrix_.index_[iEl] == iis_row then
                            REQUIRE(iis.col_status_[iCol] == kIisStatusInConflict)
                            break
                        end
                    end
                end
            else
                for iEl = lp.a_matrix_.start_[iis_row], lp.a_matrix_.start_[iis_row + 1] - 1 do
                    local iCol = lp.a_matrix_.index_[iEl]
                    REQUIRE(iis.col_status_[iCol] == kIisStatusInConflict)
                end
            end
            for iRow = 0, lp.num_row_ - 1 do
                if iRow == iis.row_index_[0] then
                    REQUIRE(iis.row_status_[iRow] == kIisStatusInConflict)
                else
                    REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
                end
            end
            if dev_run and write_model then
                highs:writeModel("")
                highs:writeIisModel("")
                os.execute("mkdir -p tests/tmp")
                highs:writeIisModel("tests/tmp/" .. lp.model_name_ .. ".lp")
            end
            if k == 0 then
                -- Now flip to column-wise for code coverage
                lp.a_matrix_:ensureColwise()
                highs:passModel(lp)
            end
        end
        -- Prevent the first and then the second constraints from being an
        -- IIS
        if l == 0 then
            lp.row_upper_[0] = inf
        elseif l == 1 then
            lp.row_upper_[1] = inf
        end
        highs:passModel(lp)
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local lp = H.HighsLp.new()
    lp.model_name_ = "lp-get-iis"
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(8, 9, -2)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(2, 1, 1, 3, 1, 1)
    --
    -- 2x + y <= 8
    --
    -- x + 3y <= 9
    --
    -- x +  y <= -2
    --
    -- x, y \in [0, inf)
    --
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)
    local iis = H.HighsIis.new()
    local status
    local highs_lp = highs:getLp()
    -- First pass with incumbent matrix colwise; second with it
    -- rowwise
    highs:ensureColwise()
    REQUIRE(highs_lp.a_matrix_:isColwise())
    for k = 0, 1 do
        status, iis = highs:getIis()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
        REQUIRE(iis.valid_ == true)
        REQUIRE(iis.status_ == kIisModelStatusIrreducible)
        REQUIRE(iis.col_index_.n == 2)
        REQUIRE(iis.row_index_.n == 1)
        REQUIRE(iis.col_index_[0] == 0)
        REQUIRE(iis.col_index_[1] == 1)
        REQUIRE(iis.row_index_[0] == 2)

        local iis_row = iis.row_index_[0]
        if lp.a_matrix_:isColwise() then
            for iCol = 0, lp.num_col_ - 1 do
                for iEl = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
                    if lp.a_matrix_.index_[iEl] == iis_row then
                        REQUIRE(iis.col_status_[iCol] == kIisStatusInConflict)
                        break
                    end
                end
            end
        else
            for iEl = lp.a_matrix_.start_[iis_row], lp.a_matrix_.start_[iis_row + 1] - 1 do
                local iCol = lp.a_matrix_.index_[iEl]
                REQUIRE(iis.col_status_[iCol] == kIisStatusInConflict)
            end
        end
        for iRow = 0, lp.num_row_ - 1 do
            if iRow == iis.row_index_[0] then
                REQUIRE(iis.row_status_[iRow] == kIisStatusInConflict)
            else
                REQUIRE(iis.row_status_[iRow] == kIisStatusNotInConflict)
            end
        end
        highs:clearSolver()
        highs:ensureRowwise()
        REQUIRE(highs_lp.a_matrix_:isRowwise())
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis-woodinfe", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local model = "woodinfe"
    testMps(model, kIisStrategyLight)
    testMps(model, kIisStrategyFromLp)
    --  testMps(model, kIisStrategyFromRay)
    --
    -- No need for a +kIisStrategyIrreducible test, since kIisStrategyFromLp
    -- yields IIS
end)

TEST_CASE("lp-get-iis-galenet", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Dual ray corresponds to constraints
    --
    -- r0: 0  <= c0 + c1      - c3 - c4 <=0
    --
    -- r1: 20 <=           c2 + c3
    --
    -- r2: 30 <=                     c4
    --
    -- Where
    --
    -- 0 <= c0 <= 10
    --
    -- 0 <= c1 <= 10
    --
    -- 0 <= c2 <=  2
    --
    -- 0 <= c3 <= 20
    --
    -- 0 <= c4 <= 30
    --
    -- This is infeasible since c4 >= 30 and c4 <= 30 fixes c4 = 30,
    -- then c0 + c1 >= c3 + c4 >= 30 cannot be satisfied due to the
    -- upper bounds of 10 on these variables
    --
    -- r1 can be removed and infeasibility is retained, but not r0 or r2
    --
    -- The upper bound on r0 can be removed
    --
    -- The lower bounds on c0 and c1 can be removed, but not their upper
    -- bounds
    --
    -- c2 can be removed, as it is empty once r1 is removed
    --
    -- c3 can be removed, as the value of c4 is sufficient to make r0
    -- infeasible
    --
    -- The bounds on c4 can be removed, since it's the lower bound from
    -- r2 that makes r0 infeasible
    --
    -- Hence only empty columns can be removed
    --
    -- If the elasticity filter is used, then it identifies the
    -- following infeasibility system
    --
    -- r4:  0 <= c2 + c3      - c6 - c7
    --
    -- r6: 20 <=           c5 + c6
    --
    -- r7: 30 <=                     c7
    --
    -- This is infeasible since c7 >= 30 gives 30 <= c2 + c3, but c2 and
    -- c3 have upper bounds of 10
    --
    -- Hence the IIS does not require r6 or c5, and consists of r4 and r7
    -- (>=0) with c2 <= 10; c3 <= 10; c6 free; c7 free

    local model = "galenet"
    testMps(model, kIisStrategyLight, HighsModelStatus.kNotset)
    testMps(model, kIisStrategyFromLp)
    testMps(model, kIisStrategyFromLp + kIisStrategyIrreducible)
end)

TEST_CASE("lp-get-iis-avgas", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local model = "avgas"
    -- For the whole LP calculation feasibility is established prior to elasticity
    -- filter so the model status will be optimal
    testMps(model, kIisStrategyFromLp, HighsModelStatus.kOptimal)
    -- For the ray calculation the model is solved, so its status is
    -- known
    --  testMps(model, kIisStrategyFromRay,
    --  HighsModelStatus.kOptimal)
end)

TEST_CASE("lp-get-iis-time-limit-feasible", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local model_file = "tests/instances/avgas.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    -- Run first, so that non-infeasibility can be established
    REQUIRE(highs:run() == HighsStatus.kOk)

    -- Set iis time limit to zero to force immediate timeout
    highs:setOptionValue("iis_time_limit", 0.0)

    -- Use kIisStrategyFromLp strategy - this would require solving the
    -- LP, but it's not necessary so time limit isn't tested
    highs:setOptionValue("iis_strategy", kIisStrategyFromLp)

    local iis = H.HighsIis.new()
    local status
    -- Should return OK since the LP is known to be non-infeasibile
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)

    -- IIS should be valid since feasibility status is set
    REQUIRE(iis.valid_ == true)

    -- IIS status should be kIisModelStatusFeasible
    REQUIRE(iis.status_ == kIisModelStatusFeasible)

    -- IIS should be empty - no rows or columns identified
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 0)

    -- Model status should be kOptimal
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    -- no LPs solved: min/sum/max simplex iteration counts and min/sum/max
    -- simplex times are all zero
    reportIisInfo(highs:getOptions().log_options, iis.info_)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis-time-limit-infeasible", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local model_file = "tests/instances/forest6.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    -- Run first, so that infeasibility can be established
    REQUIRE(highs:run() == HighsStatus.kOk)

    -- Set iis time limit to zero to force immediate timeout
    highs:setOptionValue("iis_time_limit", 0.0)

    -- Use kIisStrategyFromLp strategy - this requires solving the LP
    -- which should fail due to time limit
    highs:setOptionValue("iis_strategy", kIisStrategyFromLp)

    local iis = H.HighsIis.new()
    local status
    -- Should return error due to time limit being reached
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kError)

    -- IIS should be invalid since computation could not complete
    REQUIRE(iis.valid_ == false)

    -- IIS status should be kIisModelStatusTimeLimit
    REQUIRE(iis.status_ == kIisModelStatusTimeLimit)

    -- IIS should be empty - no rows or columns identified
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 0)

    -- Model status should be kInfeasible, since this is known from HiGHS::run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    -- 1 LP solved during elastic filtering: see min/sum/max
    -- simplex iteration counts and min/sum/max simplex times
    reportIisInfo(highs:getOptions().log_options, iis.info_)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis-time-limit", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Test that setting time limit to zero causes getIis() to return
    -- an error with an invalid and empty IIS
    --
    -- Using forest6 model which is known to be infeasible, but with
    -- time_limit = 0, the IIS computation should fail immediately
    --
    -- Expected behavior:
    -- - getIis() returns HighsStatus::kError
    -- - IIS is marked as invalid (valid_ = false)
    -- - IIS contains no rows or columns

    local model_file = "tests/instances/forest6.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    -- Set iis time limit to zero to force immediate timeout
    highs:setOptionValue("iis_time_limit", 0.0)

    -- Use kIisStrategyFromLp strategy - this requires solving the LP
    -- which should fail due to time limit
    highs:setOptionValue("iis_strategy", kIisStrategyFromLp)

    local iis = H.HighsIis.new()
    local status
    -- Should return error due to time limit being reached
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kError)

    -- IIS should be invalid since computation could not complete
    REQUIRE(iis.valid_ == false)

    -- IIS status should be kIisModelStatusTimeLimit
    REQUIRE(iis.status_ == kIisModelStatusTimeLimit)

    -- IIS should be empty - no rows or columns identified
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis-partial", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Test that IIS computation with irreducible strategy on vol1.mps
    -- returns a warning status and a candidate IS
    --
    -- The vol1.mps model is known to be infeasible but the result found
    -- is not irreducible due to encountering kUnknown model statuses during
    -- deletion filtering
    --
    -- Expected behavior:
    -- - getIis() returns HighsStatus::kWarning
    -- - IIS contains both columns and rows

    local model_file = "tests/instances/vol1.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    -- Use kIisStrategyIrreducible strategy
    highs:setOptionValue("iis_strategy", kIisStrategyIrreducible)

    local iis = H.HighsIis.new()
    local status
    -- Should return warning since the IIS found is not irreducible
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kWarning)

    -- Should have identified some potentially conflicting columns and rows
    REQUIRE(iis.col_index_.n > 0)
    REQUIRE(iis.row_index_.n > 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-get-iis-time-limit-deletion", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Test that IIS computation with deletion strategy respects time limits
    -- and returns partial results when time limit is reached
    --
    -- Using cplex1.mps model with a short time limit (1 seconds) to force
    -- the deletion strategy to terminate before completing the irreducibility
    -- check
    --
    -- Expected behavior:
    -- - getIis() returns HighsStatus::kWarning
    -- - IS is valid but incomplete due to time limit
    -- - IIS status indicates time limit was reached
    -- - Partial IS contains some columns and rows identified before timeout

    local model_file = "tests/instances/cplex1.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    -- Run the model
    REQUIRE(highs:run() == HighsStatus.kOk)

    -- Use deletion strategy to find irreducible IIS
    highs:setOptionValue("iis_strategy", kIisStrategyIrreducible)

    -- Set a short time limit to force early termination
    highs:setOptionValue("iis_time_limit", 1)

    local iis = H.HighsIis.new()
    local status
    -- Should return warning (not error) since partial results are available
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kWarning)

    -- IIS should be valid even though computation didn't complete
    REQUIRE(iis.valid_ == true)

    -- Status should indicate time limit was reached during deletion
    REQUIRE(iis.status_ == kIisModelStatusTimeLimit)

    -- Should have identified some conflicting columns and rows before timeout
    REQUIRE(iis.col_index_.n > 0)
    REQUIRE(iis.row_index_.n > 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lp-feasibility-relaxation", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Using infeasible MIP from AMPL documentation
    --
    -- https://mp.ampl.com/features-guide.html#feasibility-relaxation
    --
    -- min x-2y
    --
    -- 2 <= -x + 21y
    --
    --     -3x +  2y <= 1
    --
    --     20x +   y <= 20
    --
    --  5 <= x;    y free
    --
    --  Vanilla feasibility relaxation
    --
    -- min e0 + e1 + e2 + e3
    --
    -- 2 <= e1 - x + 21y
    --
    --     -3x +  2y - e2 <= 1
    --
    --     20x +   y - e3 <= 20
    --
    --  5 <= e0 + x
    --
    --  x, y free
    --
    local lp = H.HighsLp.new()
    lp.model_name_ = "ampl_infeas"
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(1, -2)
    lp.col_lower_ = H.vec(5, -inf)
    lp.col_upper_ = H.vec(inf, inf)
    lp.col_names_ = H.vec("X", "Y")
    lp.row_lower_ = H.vec(2, -inf, -inf)
    lp.row_upper_ = H.vec(inf, 1, 20)
    lp.row_names_ = H.vec("R0", "R1", "R2")
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-1, -3, 20, 21, 2, 1)
    lp.integrality_ = H.vec(H.HighsVarType.kInteger, H.HighsVarType.kInteger)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local solution = h:getSolution()
    h:passModel(lp)

    local all_tests = true
    local test0 = true or all_tests
    local test1 = true or all_tests
    local test2 = true or all_tests
    local test3 = true or all_tests
    if test0 then
        -- Vanilla feasibility relaxation
        REQUIRE(h:feasibilityRelaxation(1, 1, 1) == HighsStatus.kOk)
        -- Should get solution (1, 1)
        h:writeSolution("", 1)
        REQUIRE(solution.col_value[0] == 1)
        REQUIRE(solution.col_value[1] == 1)
    end

    if test1 then
        -- Now we want to force all variable lower bounds to be respected
        h:feasibilityRelaxation(-1, 1, 1)
        -- Should get solution (5, 1)
        h:writeSolution("", 1)
        REQUIRE(solution.col_value[0] == 5)
        REQUIRE(solution.col_value[1] == 1)
    end

    if test2 then
        -- Now test local penalties, allowing lower bounds to be violated,
        -- but not upper bounds
        --
        -- constraint 0: normal weight
        --
        -- constraint 1: cannot be violated
        --
        -- constraint 2: rather not violate
        --
        local local_rhs_penalty = H.vec(1, -1, 10)
        h:feasibilityRelaxation(1, 1, 0, nil, nil, local_rhs_penalty)
        -- AMPL says: Should get slacks (-3, 4, 0) corresponding to (x, y)
        -- = (1, 0), giving objective = 4 + 3 = 7
        --
        -- However, (x, y) = (0, 0) gives slacks (-2, 1, 20) and also
        -- objective = 5 + 2 = 7
        --
        -- The 64-bit integer build (11/11/25) gives (x, y) = (1, 0), and
        -- the 32-bit integer build gives (x, y) = (0, 0). Since this may
        -- vary randomly in future, the test below is dependent on whether
        -- x = 0 or x = 1
        local solution0 = solution.col_value[0] == 0
        local r0_slack = solution0 and -2 or -3
        local r1_slack = solution0 and 1 or 4
        local r2_slack = solution0 and 20 or 0
        h:writeSolution("", 1)
        REQUIRE(solution.row_value[0] == lp.row_lower_[0] + r0_slack)
        REQUIRE(solution.row_value[1] == lp.row_upper_[1] - r1_slack)
        REQUIRE(solution.row_value[2] == lp.row_upper_[2] - r2_slack)
    end

    if test3 then
        --
        -- constraint 0: rather not violate
        --
        -- constraint 1: normal weight
        --
        -- constraint 2: normal weight
        --
        local local_rhs_penalty = H.vec(10, 1, 1)
        h:feasibilityRelaxation(1, 1, 0, nil, nil, local_rhs_penalty)
        -- Should get slacks (18, 2, -1)
        h:writeSolution("", 1)
        REQUIRE(solution.row_value[0] == lp.row_lower_[0] + 18)
        REQUIRE(solution.row_value[1] == lp.row_upper_[1] - 2)
        REQUIRE(solution.row_value[2] == lp.row_upper_[2] + 1)
    end
    local model = "galenet"
    testFeasibilityRelaxation(model, 1, 1, 1, 28.0)
    model = "woodinfe"
    testFeasibilityRelaxation(model, 1, 1, 1, 15.0)
    model = "avgas"
    testFeasibilityRelaxation(model, 1, 1, 1, 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("feasible-lp-iis", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local lp = H.HighsLp.new()
    lp.model_name_ = "chip"
    lp.sense_ = H.ObjSense.kMaximize
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(10, 25)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.col_names_ = H.vec("Tables", "SetsOfChairs")
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(80, 120)
    lp.row_names_ = H.vec("Assembly", "Finishng")
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 2, 4)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:passModel(lp)
    local iis = H.HighsIis.new()
    -- For the status that getIis returns, which the original ignores in this case
    local _
    -- With kIisStrategyLight, feasibility of the LP is not determined
    -- until it's been solved
    _, iis = h:getIis()
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 0)
    REQUIRE(iis.col_status_[0] == kIisStatusMaybeInConflict)
    REQUIRE(iis.col_status_[1] == kIisStatusMaybeInConflict)
    REQUIRE(iis.row_status_[0] == kIisStatusMaybeInConflict)
    REQUIRE(iis.row_status_[1] == kIisStatusMaybeInConflict)

    h:run()

    _, iis = h:getIis()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 0)
    REQUIRE(iis.col_status_[0] == kIisStatusNotInConflict)
    REQUIRE(iis.col_status_[1] == kIisStatusNotInConflict)
    REQUIRE(iis.row_status_[0] == kIisStatusNotInConflict)
    REQUIRE(iis.row_status_[1] == kIisStatusNotInConflict)

    h:passModel(lp)
    -- With kIisStrategyFromLp, feasibility of the LP is determined
    h:setOptionValue("iis_strategy", kIisStrategyFromLp)

    _, iis = h:getIis()
    REQUIRE(iis.col_index_.n == 0)
    REQUIRE(iis.row_index_.n == 0)
    REQUIRE(iis.col_status_[0] == kIisStatusNotInConflict)
    REQUIRE(iis.col_status_[1] == kIisStatusNotInConflict)
    REQUIRE(iis.row_status_[0] == kIisStatusNotInConflict)
    REQUIRE(iis.row_status_[1] == kIisStatusNotInConflict)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("write-iis_model-file", "[iis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Reproduces #2635, and adds code coverage for writing IIS model
    -- and solution at runtime
    local test_name = "write-iis_model-file"
    os.execute("mkdir -p tests/tmp")
    local test_mps = "tests/tmp/" .. test_name .. ".mps"
    local test_sol = "tests/tmp/" .. test_name .. ".sol"
    local lp = H.HighsLp.new()
    lp.model_name_ = "2635"
    lp.num_col_ = 5
    lp.num_row_ = 4
    lp.col_cost_ = H.vec(-1, -1, 0, 0, 0)
    lp.col_lower_ = H.vec(0, 0, 10, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, 10, kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(0, 0, 0, 20)
    lp.row_upper_ = H.vec(0, 0, 0, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 5, 7, 10)
    lp.a_matrix_.index_ = H.vec(1, 3, 2, 3, 1, 0, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-1, 1, -1, 1, 1, 1, 1, -0.5, -1, 1)
    lp.col_names_ = H.vec("x0", "x1", "x2", "x3", "x4")
    lp.row_names_ = H.vec("x3-.5x4=0", "x2-x4-x0=0", "x3+x4-x1=0", "x0+x1>=20")
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- "highs.log" in the original, which does not remove it
    h:setOptionValue("log_file", "tests/tmp/highs.log")
    h:setOptionValue("write_iis_model_file", test_mps)
    h:setOptionValue("solution_file", test_sol)
    local to_k = 2
    for k = 0, to_k do
        if k == 0 then
            h:setOptionValue("iis_strategy", kIisStrategyLight)
        elseif k == 1 then
            h:setOptionValue("iis_strategy", kIisStrategyFromLp)
        else
            assert(k == 2)
            h:setOptionValue("iis_strategy",
                kIisStrategyFromLp + kIisStrategyIrreducible)
        end
        h:passModel(lp)
        h:run()
        h:readModel(test_mps)
        if k == 0 then
            REQUIRE(h:getLp().num_col_ == 0)
            REQUIRE(h:getLp().num_row_ == 0)
        else
            -- Use h.optimizeModel(); to avoid unnecessary MPS and solution
            -- file
            h:optimizeModel()
            REQUIRE(h:getModelStatus() == HighsModelStatus.kInfeasible)
        end
    end
    os.remove(test_mps)
    os.remove(test_sol)
    Highs.resetThreadScheduler(true)
end)

-- char iis_printed_log[kIoBufferSize] in the original, which never uses it
local iis_printed_log = ""

-- The original's body only prints, and only if dev_run
local iisLogCallback1 = function(callback_type, message, data_out, data_in, user_callback_data)
end

TEST_CASE("iis-callback", "[highs-callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    local model = "galenet"
    local model_file = "tests/instances/" .. model .. ".mps"
    local highs = Highs.new()
    highs:setOptionValue("log_to_console", dev_run)
    local iis_strategy = kIisStrategyFromLp + kIisStrategyIrreducible
    highs:setOptionValue("iis_strategy", iis_strategy)
    -- Set both the deprecated and current logging callbacks
    REQUIRE(highs:setCallback(iisLogCallback1) == HighsStatus.kOk)

    REQUIRE(highs:startCallback(H.kCallbackLogging) == HighsStatus.kOk)
    REQUIRE(highs:startCallback(H.kCallbackSimplexInterrupt) == HighsStatus.kOk)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    local iis = H.HighsIis.new()
    local status
    status, iis = highs:getIis()
    REQUIRE(status == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3368", "[highs-callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getIis then SKIP("pending: Highs:getIis (package 9)") end
    -- Checks that elasticity problem is solved as minimizer when
    -- HighsLp sense is ObjSense::kMaximize
    local x = 0
    local y = 1
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 1)
    lp.col_lower_ = H.vec(0, -kHighsInf)
    lp.col_upper_ = H.vec(1, kHighsInf)
    lp.row_lower_ = H.vec(0, 2)
    lp.row_upper_ = H.vec(0, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 3)
    lp.a_matrix_.index_ = H.vec(x, y, y)
    lp.a_matrix_.value_ = H.vec(-1, 1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    local senses = H.vec(H.ObjSense.kMinimize, H.ObjSense.kMaximize)
    for i = 0, senses.n - 1 do
        local sense = senses[i]
        h:changeObjectiveSense(sense)
        h:feasibilityRelaxation(1.0, 1.0, 1.0)
        REQUIRE(h:getObjectiveValue() == 1.0)
        REQUIRE(h:getSolution().col_value[x] == 2.0)
        REQUIRE(h:getSolution().col_value[y] == 2.0)
    end
    Highs.resetThreadScheduler(true)
end)
