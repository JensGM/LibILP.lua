-- Ported from check/TestHighsHessian.cpp, HiGHS 1.16.0.
--
-- Both cases test assessHessian, okHessianDiagonal and extractTriangularHessian, which are in
-- model/HighsHessianUtils.{h,cpp} (not part of package 1), and take a HighsOptions (package 5).
-- They are skipped as pending until both are there. What model/HighsHessian itself does is
-- checked in TestPackage1.lua.
local H = dofile("tests/load.lua")("lp_data/HConst", "lp_data/HighsStatus", "lp_data/HStruct", "util/HighsCDouble",
    "util/HighsHash", "util/HighsRandom", "util/HighsSort", "util/HighsUtils", "util/HighsMatrixUtils",
    "model/HighsHessian")

local HighsHessian = H.HighsHessian
local HessianFormat = H.HessianFormat
local HighsStatus = H.HighsStatus
local ObjSense = H.ObjSense

local dev_run = false

local function pending()
    if not H.HighsOptions then SKIP("pending: HighsOptions (package 5)") end
    if not (H.assessHessian and H.okHessianDiagonal and H.extractTriangularHessian) then
        SKIP("pending: model/HighsHessianUtils (assessHessian, okHessianDiagonal, extractTriangularHessian), in no package yet")
    end
end

-- No commas in test case name.
TEST_CASE("HighsHessian", "[highs_hessian]", function()
    pending()
    local assessHessian, okHessianDiagonal, extractTriangularHessian =
        H.assessHessian, H.okHessianDiagonal, H.extractTriangularHessian
    local options = H.HighsOptions.new()
    options.output_flag = dev_run

    local square_hessian = HighsHessian.new()
    -- .  0  1  2  3  4
    -- 0  5  1    -1  2
    -- 1  1  4        1
    -- 2        3 -1
    -- 3 -1    -1  4
    -- 4  2  1        5
    square_hessian.dim_ = 5
    square_hessian.format_ = HessianFormat.kSquare
    square_hessian.start_ = H.vec(0, 4, 7, 9, 12, 15)
    square_hessian.index_ = H.vec(0, 1, 3, 4, 0, 1, 4, 2, 3, 0, 2, 3, 0, 1, 4)
    square_hessian.value_ = H.vec(5, 1, -1, 2, 1, 4, 1, 3, -1, -1, -1, 4, 2, 1, 5)
    local square_hessian0 = square_hessian:copy()

    local triangular_hessian = HighsHessian.new()
    -- .  0  1  2  3  4
    -- 0  5
    -- 1  1  4
    -- 2        3
    -- 3 -1    -1  4
    -- 4  2  1        5
    triangular_hessian.dim_ = 5
    triangular_hessian.format_ = HessianFormat.kTriangular
    triangular_hessian.start_ = H.vec(0, 4, 6, 8, 9, 10)
    triangular_hessian.index_ = H.vec(0, 1, 3, 4, 1, 4, 2, 3, 3, 4)
    triangular_hessian.value_ = H.vec(5, 1, -1, 2, 4, 1, 3, -1, 4, 5)
    local triangular_hessian0 = triangular_hessian:copy()

    -- Check that the positive diagonal entries are recognised as being
    -- OK for default assessHessian (minimization) but not for
    -- maximization.
    REQUIRE(assessHessian(square_hessian, options) == HighsStatus.kOk)
    REQUIRE(okHessianDiagonal(options, square_hessian, ObjSense.kMinimize))
    REQUIRE(not okHessianDiagonal(options, square_hessian, ObjSense.kMaximize))

    -- Check that the positive diagonal entries are recognised as being
    -- OK for default assessHessian (minimization) but not for
    -- maximization.
    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kOk)
    REQUIRE(okHessianDiagonal(options, square_hessian, ObjSense.kMinimize))
    REQUIRE(not okHessianDiagonal(options, square_hessian, ObjSense.kMaximize))

    REQUIRE(triangular_hessian:equal(triangular_hessian0))

    -- Extract the triangluar Hessian from the square Hessian
    REQUIRE(extractTriangularHessian(options, square_hessian) == HighsStatus.kOk)

    -- Extract the triangluar Hessian from the triangular Hessian
    REQUIRE(extractTriangularHessian(options, triangular_hessian) == HighsStatus.kOk)

    local negative_diagonal_hessian = triangular_hessian:copy()
    negative_diagonal_hessian.value_[0] = -negative_diagonal_hessian.value_[0]
    negative_diagonal_hessian.value_[4] = -negative_diagonal_hessian.value_[4]
    negative_diagonal_hessian.value_[6] = -negative_diagonal_hessian.value_[6]
    negative_diagonal_hessian.value_[8] = -negative_diagonal_hessian.value_[8]
    negative_diagonal_hessian.value_[9] = -negative_diagonal_hessian.value_[9]
    REQUIRE(assessHessian(negative_diagonal_hessian, options) == HighsStatus.kOk)
    REQUIRE(not okHessianDiagonal(options, negative_diagonal_hessian, ObjSense.kMinimize))
    REQUIRE(okHessianDiagonal(options, negative_diagonal_hessian, ObjSense.kMaximize))

    -- Square Hessian with only triangular entries - doubled strictly triangular
    -- entries.
    local hessian0 = HighsHessian.new()
    hessian0.dim_ = 5
    hessian0.format_ = HessianFormat.kSquare
    hessian0.start_ = H.vec(0, 1, 3, 4, 7, 10)
    hessian0.index_ = H.vec(0, 0, 1, 2, 0, 2, 3, 0, 1, 4)
    hessian0.value_ = H.vec(5, 2, 4, 3, -2, -2, 4, 4, 2, 5)

    REQUIRE(assessHessian(hessian0, options) == HighsStatus.kError)

    -- Nonsymmetric Hessian - with entries resulting in cancellation
    local hessian1 = HighsHessian.new()
    hessian1.format_ = HessianFormat.kSquare
    hessian1.dim_ = 5
    hessian1.start_ = H.vec(0, 3, 5, 7, 10, 14)
    hessian1.index_ = H.vec(0, 3, 4, 0, 1, 2, 4, 0, 2, 3, 0, 1, 2, 4)
    hessian1.value_ = H.vec(5, -5, 1, 2, 4, 3, 1, 3, -2, 4, 3, 2, -1, 5)
    REQUIRE(assessHessian(hessian1, options) == HighsStatus.kError)

    local indefinite = HighsHessian.new()
    indefinite.dim_ = 3
    indefinite.format_ = HessianFormat.kTriangular
    indefinite.start_ = H.vec(0, 2, 2, 3)
    indefinite.index_ = H.vec(0, 2, 2)
    indefinite.value_ = H.vec(2, 1, 4)
    local indefinite_num_nz0 = indefinite:numNz()
    REQUIRE(assessHessian(indefinite, options) == HighsStatus.kOk)
    -- Check that there is one more entry due to the explicit zero
    REQUIRE(indefinite:numNz() == indefinite_num_nz0 + 1)
    -- Check that all first indices are for the diagonal
    for iCol = 0, indefinite.dim_ - 1 do
        local iEl = indefinite.start_[iCol]
        REQUIRE(indefinite.index_[iEl] == iCol)
    end
    -- Negate the diagonal entries
    for iCol = 0, indefinite.dim_ - 1 do
        local iEl = indefinite.start_[iCol]
        indefinite.value_[iEl] = -indefinite.value_[iEl]
    end
    REQUIRE(assessHessian(indefinite, options) == HighsStatus.kOk)
    -- Can tell that the indefinite Hessian is not OK for minimization
    REQUIRE(not okHessianDiagonal(options, indefinite, ObjSense.kMinimize))
    -- Cannot tell that the indefinite Hessian is not OK for
    -- maximization since its diagonal entries are in [-4 0)
    REQUIRE(okHessianDiagonal(options, indefinite, ObjSense.kMaximize))

    -- Now add tests for the new normaliseHessian method for Hessians
    -- supplied by users or read from MPS files

    local square_hessian_04_el = 12
    square_hessian = square_hessian0:copy()
    assert(square_hessian.index_[square_hessian_04_el] == 0)
    assert(square_hessian.value_[square_hessian_04_el] == 2)

    -- As defined, the triangular-format matrix is equivalent to
    -- triangular_hessian0 (above), but it has three explicit zeros
    -- which together with the upper triangular nonzero, can be accessed
    -- directly
    --
    -- .  0  1  2  3  4
    -- 0  5
    -- 1  1  4  0     1
    -- 2        3
    -- 3 -1    -1  4  0
    -- 4  2  0        5
    triangular_hessian.dim_ = 5
    triangular_hessian.format_ = HessianFormat.kTriangular
    triangular_hessian.start_ = H.vec(0, 4, 6, 9, 10, 13)
    triangular_hessian.index_ = H.vec(0, 1, 3, 4, 1, 4, 1, 2, 3, 3, 1, 3, 4)
    triangular_hessian.value_ = H.vec(5, 1, -1, 2, 4, 0, 0, 3, -1, 4, 1, 0, 5)
    local triangular_hessian_41_el = 5
    local triangular_hessian_12_el = 6
    local triangular_hessian_14_el = 10
    local triangular_hessian_34_el = 11
    assert(triangular_hessian.index_[triangular_hessian_41_el] == 4)
    assert(triangular_hessian.value_[triangular_hessian_41_el] == 0)

    assert(triangular_hessian.index_[triangular_hessian_12_el] == 1)
    assert(triangular_hessian.value_[triangular_hessian_12_el] == 0)

    assert(triangular_hessian.index_[triangular_hessian_14_el] == 1)
    assert(triangular_hessian.value_[triangular_hessian_14_el] == 1)

    assert(triangular_hessian.index_[triangular_hessian_34_el] == 3)
    assert(triangular_hessian.value_[triangular_hessian_34_el] == 0)

    local triangular_hessian1 = triangular_hessian:copy()

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)
    REQUIRE(triangular_hessian:equal(triangular_hessian0))

    -- Now replace the explicit zero in (4, 1) by -1 and the 1 in (1, 4)
    -- by 2 so they are summed to give the original 1 in (1, 4)
    triangular_hessian = triangular_hessian1:copy()
    triangular_hessian.value_[triangular_hessian_41_el] = -1
    triangular_hessian.value_[triangular_hessian_14_el] = 2

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)
    REQUIRE(triangular_hessian:equal(triangular_hessian0))

    -- Now replace the explicit zeros in (1, 2) and (3, 4) by 1
    triangular_hessian = triangular_hessian1:copy()
    triangular_hessian.value_[triangular_hessian_12_el] = -1
    triangular_hessian.value_[triangular_hessian_34_el] = -2

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)

    triangular_hessian = square_hessian0:copy()
    triangular_hessian.format_ = HessianFormat.kTriangular

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)

    -- Define the triangular matrix as its transpose
    --
    -- .  0  1  2  3  4
    -- 0  5
    -- 1  1  4  0     1
    -- 2        3
    -- 3 -1    -1  4  0
    -- 4  2  0        5
    triangular_hessian.dim_ = 5
    triangular_hessian.format_ = HessianFormat.kTriangular
    triangular_hessian.start_ = H.vec(0, 1, 5, 6, 10, 13)
    triangular_hessian.index_ = H.vec(0, 0, 1, 2, 4, 2, 0, 2, 3, 4, 0, 1, 4)
    triangular_hessian.value_ = H.vec(5, 1, 4, 0, 1, 3, -1, -1, 4, 0, 2, 0, 5)
    triangular_hessian_41_el = 11
    triangular_hessian_12_el = 3
    triangular_hessian_14_el = 4
    triangular_hessian_34_el = 9
    assert(triangular_hessian.index_[triangular_hessian_41_el] == 1)
    assert(triangular_hessian.value_[triangular_hessian_41_el] == 0)

    assert(triangular_hessian.index_[triangular_hessian_12_el] == 2)
    assert(triangular_hessian.value_[triangular_hessian_12_el] == 0)

    assert(triangular_hessian.index_[triangular_hessian_14_el] == 4)
    assert(triangular_hessian.value_[triangular_hessian_14_el] == 1)

    assert(triangular_hessian.index_[triangular_hessian_34_el] == 4)
    assert(triangular_hessian.value_[triangular_hessian_34_el] == 0)

    local triangular_hessian2 = triangular_hessian:copy()

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)
    REQUIRE(triangular_hessian:equal(triangular_hessian0))

    -- Now replace the explicit zero in (4, 1) by -1 and the 1 in (1, 4)
    -- by 2 so they are summed to give the original 1 in (1, 4)
    triangular_hessian = triangular_hessian2:copy()
    triangular_hessian.value_[triangular_hessian_41_el] = -1
    triangular_hessian.value_[triangular_hessian_14_el] = 2

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)
    REQUIRE(triangular_hessian:equal(triangular_hessian0))

    -- Now replace the explicit zeros in (1, 2) and (3, 4) by 1
    triangular_hessian = triangular_hessian2:copy()
    triangular_hessian.value_[triangular_hessian_12_el] = -1
    triangular_hessian.value_[triangular_hessian_34_el] = -2

    REQUIRE(assessHessian(triangular_hessian, options) == HighsStatus.kWarning)
end)

TEST_CASE("square-near-symmetric-hessian", "[highs_hessian]", function()
    pending()
    local assessHessian = H.assessHessian
    local epsilon = 1e-15
    local options = H.HighsOptions.new()
    options.output_flag = dev_run

    local square_hessian = HighsHessian.new()
    -- .  0  1  2
    -- 0  5  1   1+eps
    -- 1  1  4  0
    -- 2  1  0  3

    square_hessian.dim_ = 3
    square_hessian.format_ = HessianFormat.kSquare
    square_hessian.start_ = H.vec(0, 4, 6, 8)
    square_hessian.index_ = H.vec(0, 1, 2, 1, 0, 1, 0, 2)
    square_hessian.value_ = H.vec(5, 1, 1, 0.1, 1.1, 4, 1 + epsilon, 3)
    REQUIRE(assessHessian(square_hessian, options) == HighsStatus.kOk)
end)
