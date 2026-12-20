-- Ported from check/TestModelProperties.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsBasisStatus = H.HighsBasisStatus
local HighsVarType = H.HighsVarType

local dev_run = false
local inf = H.kHighsInf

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

TEST_CASE("simplest-ill-conditioning", "[highs_model_properties]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    local epsilon = 1e-4
    local ill_conditioning_bound = 1
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(2, 2 + epsilon)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(2, 2 + epsilon)
    lp.row_upper_ = H.vec(inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1 + epsilon)
    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    -- (HighsIllConditioning is only filled by getIllConditioning: it is returned after the status)
    local ill_conditioning
    local status

    local constraint = true
    status, ill_conditioning = highs:getIllConditioning(constraint)
    REQUIRE(ill_conditioning.record.n == 2)
    -- Both multipliers should be large
    for iX = 0, 1 do
        REQUIRE(math.abs(ill_conditioning.record[iX].multiplier) > 0.45)
        REQUIRE(math.abs(ill_conditioning.record[iX].multiplier) < 0.55)
    end
    status, ill_conditioning = highs:getIllConditioning(not constraint)

    status, ill_conditioning = highs:getIllConditioning(constraint, 1, 0.1)
    REQUIRE(status == HighsStatus.kOk)
    status, ill_conditioning = highs:getIllConditioning(constraint, 1, ill_conditioning_bound)
    REQUIRE(status == HighsStatus.kOk)
    status, ill_conditioning = highs:getIllConditioning(constraint, 1, 10)
    REQUIRE(status == HighsStatus.kOk)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("simple-ill-conditioning", "[highs_model_properties]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    local epsilon = 1e-4
    lp.num_col_ = 3
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(3, 2, 3 + epsilon)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, inf)
    lp.row_lower_ = H.vec(3, 2, 3 + epsilon)
    lp.row_upper_ = H.vec(inf, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 3, 5, 8)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1, 1, 1, 1 + epsilon)

    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    local ill_conditioning
    local status
    local constraint = true
    status, ill_conditioning = highs:getIllConditioning(constraint)
    REQUIRE(ill_conditioning.record.n == 3)
    -- First two multipliers should be the large ones
    for iX = 0, 1 do
        REQUIRE(math.abs(ill_conditioning.record[iX].multiplier) > 0.45)
        REQUIRE(math.abs(ill_conditioning.record[iX].multiplier) < 0.55)
    end
    status, ill_conditioning = highs:getIllConditioning(not constraint)
end)

TEST_CASE("afiro-ill-conditioning", "[highs_model_properties]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/afiro.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    local lp = highs:getLp()
    local num_nz
    local index = H.vecNew(lp.num_col_, 0)
    local value = H.vecNew(lp.num_col_, 0)
    highs:run()
    local highs_basis = highs:getBasis()
    num_nz = lp.a_matrix_:getRow(0, index, value)
    value[0] = value[0] + 1e-4

    local negate_bad_row = false
    if negate_bad_row then
        for iEl = 0, num_nz - 1 do value[iEl] = value[iEl] * -1 end
    end

    highs:addRow(0, 0, num_nz, index, value)
    local bad_row = lp.num_row_ - 1
    highs:passRowName(bad_row, "R09bad")
    -- Find a nonbasic row to replace bad row in the basis
    local nonbasic_row = -1
    for iRow = 1, lp.num_row_ - 1 do
        if highs_basis.row_status[iRow] ~= HighsBasisStatus.kBasic then
            nonbasic_row = iRow
            break
        end
    end
    -- Bad row should be basic - since it's been added
    REQUIRE(highs_basis.row_status[bad_row] == HighsBasisStatus.kBasic)
    REQUIRE(nonbasic_row >= 0)
    local basis = copy(highs_basis)
    -- Make the bad row nonbasic at lower bound - it's FX - and make the
    -- nonbasic_row basic
    basis.row_status[bad_row] = HighsBasisStatus.kLower
    basis.row_status[nonbasic_row] = HighsBasisStatus.kBasic
    highs:setBasis(basis)
    local ill_conditioning
    local status
    local constraint = true
    status, ill_conditioning = highs:getIllConditioning(constraint)
    status, ill_conditioning = highs:getIllConditioning(not constraint)
end)

TEST_CASE("infinite-bounds", "[highs_model_properties]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.col_lower_ = H.vec(-1e25,     0, -1e12,     0, -1e25, -1e12, -1e25,     0, -1e12,     0, -1e25, -1e12)
    lp.col_upper_ = H.vec(    0,  1e25,     0,  1e12,  1e25,  1e12,     0,  1e25,     0,  1e12,  1e25,  1e12)
    lp.num_col_ = lp.col_lower_.n
    lp.num_row_ = 0
    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kSemiContinuous, HighsVarType.kSemiContinuous,
        HighsVarType.kSemiInteger, HighsVarType.kSemiInteger,
        HighsVarType.kSemiContinuous, HighsVarType.kSemiInteger)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
end)
