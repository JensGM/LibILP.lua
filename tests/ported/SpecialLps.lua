-- Ported from check/SpecialLps.h, HiGHS 1.16.0. MIT licence.
-- Utilities for tests with special LPs. A helper module, loaded by the tests with
--
--   local SpecialLps = dofile("tests/ported/SpecialLps.lua")
--   local special_lps = SpecialLps.new()
--   local require_model_status, optimal_objective = special_lps:issue272Lp(lp)
--
-- Each method fills `lp` (a HighsLp, changed in place) and returns what the
-- original hands back through its reference parameters, in their order:
-- require_model_status and, where the original has it, optimal_objective.
local H = dofile("tests/load.lua")()

local inf = math.huge -- const double inf = kHighsInf;

local SpecialLps = {}
SpecialLps.__index = SpecialLps

function SpecialLps.new() return setmetatable({}, SpecialLps) end

function SpecialLps:issue272Lp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "issue272"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(3, 2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(23, 10)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(3, 5, 6, 2)
    lp.sense_ = H.ObjSense.kMaximize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = 8.83333333333333
    return require_model_status, optimal_objective
end

function SpecialLps:issue280Lp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "issue280"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-1, 1)
    lp.col_lower_ = H.vec(1, 2)
    lp.col_upper_ = H.vec(1, 2)
    lp.row_lower_ = H.vec(-inf, 2)
    lp.row_upper_ = H.vec(1, 2)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = 1
    return require_model_status, optimal_objective
end

function SpecialLps:issue282Lp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "issue282"
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(-3, -2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(10, 8, 4)
    lp.a_matrix_.start_ = H.vec(0, 3, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1)
    lp.a_matrix_.value_ = H.vec(2, 1, 1, 1, 1)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = -18
    return require_model_status, optimal_objective
end

function SpecialLps:issue285Lp(lp)
    local require_model_status
    lp.model_name_ = "issue285"
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(-4, 1)
    lp.col_lower_ = H.vec(2, 0)
    lp.col_upper_ = H.vec(2, inf)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(14, 0, 3)
    lp.a_matrix_.start_ = H.vec(0, 2, 5)
    lp.a_matrix_.index_ = H.vec(0, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(7, 2, -2, 1, -2)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kInfeasible
    return require_model_status
end

function SpecialLps:issue295Lp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "issue295"
    lp.num_col_ = 5
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 0, 0, 1, -1)
    lp.col_lower_ = H.vec(-inf, -inf, -inf, -1, -1)
    lp.col_upper_ = H.vec(inf, inf, inf, 1, 1)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(2, -2)
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 2, 2, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = -2
    return require_model_status, optimal_objective
end

function SpecialLps:issue306Lp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "issue30"
    lp.num_col_ = 10
    lp.num_row_ = 6
    lp.col_cost_ = H.vec(-1.64, 0.7, 1.8, -1.06, -1.16, 0.26, 2.13, 1.53, 0.66, 0.28)
    lp.col_lower_ = H.vec(-0.84, -0.97, 0.34, 0.4, -0.33, -0.74, 0.47, 0.09, -1.45, -0.73)
    lp.col_upper_ = H.vec(0.37, 0.02, 2.86, 0.86, 1.18, 0.5, 1.76, 0.17, 0.32, -0.15)
    lp.row_lower_ = H.vec(0.9626, -1e+200, -1e+200, -1e+200, -1e+200, -1e+200)
    lp.row_upper_ = H.vec(0.9626, 0.615, 0, 0.172, -0.869, -0.022)
    lp.a_matrix_.start_ = H.vec(0, 0, 1, 2, 5, 5, 6, 7, 9, 10, 12)
    lp.a_matrix_.index_ = H.vec(4, 4, 0, 1, 3, 0, 4, 1, 5, 0, 1, 4)
    lp.a_matrix_.value_ = H.vec(-1.22, -0.25, 0.93, 1.18, 0.43, 0.65, -2.06, -0.2, -0.25, 0.83, -0.22, 1.37)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = -1.191
    return require_model_status, optimal_objective
end

function SpecialLps:issue425Lp(lp)
    local require_model_status
    lp.model_name_ = "issue425"
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.col_cost_ = H.vec(1, 1, 1, 2)
    lp.col_lower_ = H.vec(0, 0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, inf, inf)
    lp.row_lower_ = H.vec(1, 2, 2, 4)
    lp.row_upper_ = H.vec(1, 2, 2, 4)
    lp.a_matrix_.start_ = H.vec(0, 3, 5, 6, 7)
    lp.a_matrix_.index_ = H.vec(0, 2, 3, 1, 3, 3, 3)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 2, 1, 1, 1)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kInfeasible
    return require_model_status
end

function SpecialLps:issue669Lp(lp)
    local require_model_status
    lp.model_name_ = "issue669"
    lp.num_col_ = 27
    lp.num_row_ = 9
    local zero_vector_col = H.vec()
    local zero_vector_row = H.vec()
    for iCol = 0, lp.num_col_ - 1 do H.vecPush(zero_vector_col, 0) end
    for iRow = 0, lp.num_row_ - 1 do H.vecPush(zero_vector_row, 0) end
    -- The original assigns the vectors, which copies them
    lp.col_cost_ = H.vecCopy(zero_vector_col)
    lp.col_lower_ = H.vecCopy(zero_vector_col)
    lp.col_upper_ = H.vecCopy(zero_vector_col)
    lp.row_lower_ = H.vecCopy(zero_vector_row)
    lp.row_upper_ = H.vecCopy(zero_vector_row)
    for iCol = 0, lp.num_col_ - 1 do H.vecPush(lp.a_matrix_.start_, 0) end
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    return require_model_status
end

function SpecialLps:primalDualInfeasible1Lp(lp)
    local require_model_status
    lp.model_name_ = "primalDualInfeasible1"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(2, -1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(1, -2)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, -1, -1, 1)
    lp.sense_ = H.ObjSense.kMaximize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kInfeasible
    return require_model_status
end

function SpecialLps:primalDualInfeasible2Lp(lp)
    local require_model_status
    lp.model_name_ = "primalDualInfeasible2"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(-inf, -inf)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(0, -1)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, -1, -1, 1)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kInfeasible
    return require_model_status
end

function SpecialLps:primalDualInfeasible3Lp(lp)
    local require_model_status
    lp.model_name_ = "primalDualInfeasible3"
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-1, 0, 0)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(1, -2)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(1, 2, 1, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -1)
    lp.a_matrix_.format_ = H.MatrixFormat.kRowwise
    require_model_status = H.HighsModelStatus.kInfeasible
    return require_model_status
end

function SpecialLps:scipLpi2Lp(lp)
    local require_model_status
    lp.model_name_ = "scipLpi2"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(3, 1)
    lp.col_lower_ = H.vec(-inf, -inf)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(10, 15)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(2, 1, 1, 3)
    lp.sense_ = H.ObjSense.kMaximize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kUnbounded
    return require_model_status
end

function SpecialLps:scipLpi3Lp(lp)
    local require_model_status
    lp.model_name_ = "scipLpi3"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(10, 15)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(3, 1)
    lp.row_upper_ = H.vec(3, 1)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(2, 1, 1, 3)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kInfeasible
    return require_model_status
end

function SpecialLps:distillationLp(lp)
    local require_model_status, optimal_objective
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
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = 31.2
    return require_model_status, optimal_objective
end

function SpecialLps:distillationMip(lp)
    local require_model_status, optimal_objective
    require_model_status, optimal_objective = self:distillationLp(lp)
    lp.integrality_ = H.vec(H.HighsVarType.kInteger, H.HighsVarType.kInteger)
    optimal_objective = 32.0
    return require_model_status, optimal_objective
end

function SpecialLps:blendingLp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "blending"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-8, -10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(120, 210)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(0.3, 0.7, 0.5, 0.5)
    lp.sense_ = H.ObjSense.kMinimize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = -2850
    return require_model_status, optimal_objective
end

function SpecialLps:blendingMaxLp(lp)
    local require_model_status, optimal_objective
    require_model_status, optimal_objective = self:blendingLp(lp)
    lp.model_name_ = "blendingMax"
    for iCol = 0, lp.num_col_ - 1 do lp.col_cost_[iCol] = -lp.col_cost_[iCol] end
    lp.sense_ = H.ObjSense.kMaximize
    optimal_objective = -optimal_objective
    return require_model_status, optimal_objective
end

function SpecialLps:ThreeDLp(lp)
    local require_model_status, optimal_objective
    lp.model_name_ = "3-d LP"
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 2, 3)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(3, 2)
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 2, 2)
    lp.sense_ = H.ObjSense.kMaximize
    lp.offset_ = 0
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    require_model_status = H.HighsModelStatus.kOptimal
    optimal_objective = 7
    return require_model_status, optimal_objective
end

-- The original prints a banner if dev_run; the printing is dropped.
function SpecialLps:reportIssue(issue, dev_run) end

-- The original prints a banner if dev_run; the printing is dropped.
function SpecialLps:reportLpName(lp_name, dev_run) end

function SpecialLps:objectiveOk(optimal_objective, require_optimal_objective, dev_run)
    local error = math.abs(optimal_objective - require_optimal_objective) /
        math.max(1.0, math.abs(require_optimal_objective))
    local error_ok = error < 1e-10
    return error_ok
end

-- The original prints the solution if dev_run; the printing is dropped.
function SpecialLps:reportSolution(highs, dev_run) end

return SpecialLps
