-- Ported from check/TestHighsModel.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsModel = H.HighsModel
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense

local dev_run = false
local inf = math.huge -- from SpecialLps.h: const double inf = kHighsInf;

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

-- No commas in test case name.
TEST_CASE("highs-model", "[highs_model]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    filename = "tests/instances/adlittle.mps"
    local status
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    local lp = highs:getLp()
    local model = HighsModel.new()
    model.lp_ = copy(lp)
    -- Add an identity Hessian
    -- (a reference in the original: the same table, also after model:clear() below)
    local hessian = model.hessian_
    local dim = lp.num_col_
    hessian.dim_ = dim
    H.vecResize(hessian.start_, dim + 1)
    H.vecResize(hessian.index_, dim)
    H.vecResize(hessian.value_, dim)
    for iCol = 0, dim - 1 do
        hessian.start_[iCol] = iCol
        hessian.index_[iCol] = iCol
        hessian.value_[iCol] = 1.0
    end
    hessian.start_[dim] = dim
    status = highs:passModel(model)
    REQUIRE(status == HighsStatus.kOk)
    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    highs:clear()
    model:clear()

    local special_lps = SpecialLps.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:distillationLp(model.lp_)
    dim = model.lp_.num_col_
    -- A Hessian with dimesion but no nonzeros (ie identically zero)
    -- should be ignored OK
    hessian.dim_ = dim
    H.vecResize(hessian.start_, dim + 1)
    hessian.start_[0] = 0
    hessian.start_[dim] = 0
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then highs:setOptionValue("log_dev_level", 1) end
    status = highs:passModel(model)
    REQUIRE(status == HighsStatus.kOk)

    -- A Hessian with small diagonal entries should cause an error. The
    -- first is eliminated when normalising the Hessian - due to being
    -- too small - and the second when checking the diagonal entries -
    -- for being less than small_matrix_value.
    local illegal_small_hessian_diagonal_entry = 1e-12
    local illegal_negative_hessian_diagonal_entry = -1
    assert(dim == 2)
    hessian.start_[1] = 1
    hessian.start_[2] = 2
    H.vecResize(hessian.index_, dim)
    hessian.index_[0] = 0
    hessian.index_[1] = 1
    H.vecResize(hessian.value_, dim)
    hessian.value_[0] = illegal_small_hessian_diagonal_entry
    hessian.value_[1] = illegal_negative_hessian_diagonal_entry
    status = highs:passModel(model)
    REQUIRE(status == HighsStatus.kWarning)
    status = highs:run()
    REQUIRE(status == HighsStatus.kError)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-integrality", "[highs_model]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    lp.model_name_ = "distillation"
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(8, 10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(7, 12, 6)
    lp.row_upper_ = H.vec(inf, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(2, 3, 2, 2, 4, 1)
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    require_model_status = HighsModelStatus.kOptimal
    optimal_objective = 31.2
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    -- (getColIntegrality returns status, integrality: where the call fails the
    -- value is dropped, as the C++ leaves `integrality` untouched)
    local integrality
    local status
    REQUIRE(highs:getColIntegrality(-1) == HighsStatus.kError)
    status, integrality = highs:getColIntegrality(0)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(integrality == HighsVarType.kContinuous)
    REQUIRE(highs:getColIntegrality(lp.num_col_) == HighsStatus.kError)

    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous)
    highs:passModel(lp)

    REQUIRE(highs:getColIntegrality(-1) == HighsStatus.kError)
    status, integrality = highs:getColIntegrality(0)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(integrality == HighsVarType.kContinuous)
    REQUIRE(highs:getColIntegrality(lp.num_col_) == HighsStatus.kError)

    highs:run()
    REQUIRE(highs:getModelStatus() == require_model_status)
    REQUIRE(math.abs(highs:getInfo().objective_function_value - optimal_objective) < 1e-5)

    REQUIRE(highs:changeColIntegrality(0, HighsVarType.kInteger) == HighsStatus.kOk)

    status, integrality = highs:getColIntegrality(0)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(integrality == HighsVarType.kInteger)

    Highs.resetThreadScheduler(true)
end)
