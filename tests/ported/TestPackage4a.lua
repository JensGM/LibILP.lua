-- NOT FROM HiGHS. Checks written for the port of the core of package 4 (the simplex solver without its
-- two iteration engines): simplex/SimplexConst, SimplexStruct, HighsSimplexAnalysis, HSimplexNla,
-- HSimplex, HEkk (with HEkkControl, HEkkInterface and HEkkDebug) and HApp.
--
-- HiGHS's own tests of the simplex solver (TestEkk, TestBasis, TestBasisSolves, TestAlienBasis,
-- TestLpSolvers, TestSpecialLps) drive it through the Highs class and need the dual and primal
-- simplex engines, so they are pending. Until then, what HEkk does by itself is checked here:
--
--   * the constants and the structs;
--   * HSimplex: appending to a basis, the scaling of the costs, the unscaled infeasibilities;
--   * HSimplexNla: FTRAN / BTRAN against dense solves, with the scaling of the basis matrix applied
--     and removed, the Forrest-Tomlin update through the NLA in the scaled space, the stored iterate
--     (putInvert / getInvert), the product form update, and its debug checks;
--   * HEkk: passing an LP, the logical basis and a given basis, the work arrays for every kind of
--     bound with and without the perturbation of costs and bounds, the factor, the basic primal
--     values, the duals, the numbers and sums of infeasibilities and the objective values (each
--     against a dense calculation: the basis matrix is inverted by Gaussian elimination here), a
--     singular basis and its repair, basis changes, backtracking, the dual steepest edge weights,
--     PRICE, the proof of primal infeasibility, dualising and undualising, the checks of HEkkDebug
--     that return a status, and the handling of the status flags;
--   * the objective, the infeasibilities, the solution and the basis that HiGHS itself (highspy
--     1.16.0) reports at given bases of generated LPs, which the port has to reproduce.
--
-- Random data comes from the generator below, so every run sees the same problems.
local H = dofile("tests/load.lua")("lp_data/HConst", "lp_data/HighsStatus", "lp_data/HStruct", "util/HighsCDouble",
    "util/HighsHash", "util/HighsRandom", "util/HighsSort", "util/HSet", "util/HighsUtils", "util/HighsMatrixUtils",
    "util/HighsSparseMatrix", "lp_data/HighsLp", "util/HVector", "util/HFactor", "simplex/SimplexConst",
    "simplex/SimplexStruct", "simplex/HighsSimplexAnalysis", "simplex/HSimplexNla", "simplex/HSimplex",
    "simplex/HEkk", "simplex/HEkkControl", "simplex/HEkkInterface", "simplex/HEkkDebug", "simplex/HApp")

local SpecialLps = dofile("tests/ported/SpecialLps.lua")

local vec, vecNew, vecCopy, vecEqual, vecFrom = H.vec, H.vecNew, H.vecCopy, H.vecEqual, H.vecFrom
local HVector = H.HVector
local HighsStatus, HighsDebugStatus, HighsModelStatus = H.HighsStatus, H.HighsDebugStatus, H.HighsModelStatus
local HighsBasisStatus, SimplexAlgorithm = H.HighsBasisStatus, H.SimplexAlgorithm
local abs, max, min, floor, sqrt = math.abs, math.max, math.min, math.floor, math.sqrt
local inf = math.huge

-- ---------------------------------------------------------------------------------------------
-- Support
-- ---------------------------------------------------------------------------------------------

-- The minimal standard generator of Park and Miller: exact in doubles.
local function Random(seed)
    local state = seed % 2147483647
    if state == 0 then state = 1 end
    local random = {}
    function random.fraction() -- in (0, 1)
        state = (state * 16807) % 2147483647
        return state / 2147483647
    end
    function random.integer(sup) -- 0 .. sup - 1
        return floor(random.fraction() * sup)
    end
    return random
end

-- The options HEkk reads, at HiGHS's defaults (lp_data/HighsOptions.h). If the port of HighsOptions
-- is there, its table is used, and only what it lacks is filled in.
local kOptionDefaults = {
    simplex_strategy = 1, -- kSimplexStrategyDual
    simplex_scale_strategy = 2, -- kSimplexScaleStrategyEquilibration
    simplex_crash_strategy = 0,
    simplex_dual_edge_weight_strategy = -1, -- kSimplexEdgeWeightStrategyChoose
    simplex_primal_edge_weight_strategy = -1,
    simplex_iteration_limit = 2147483647,
    simplex_update_limit = 5000,
    simplex_min_concurrency = 1,
    simplex_max_concurrency = 8,
    simplex_dualize_strategy = -1,
    simplex_permute_strategy = -1,
    max_dual_simplex_cleanup_level = 1,
    max_dual_simplex_phase1_cleanup_level = 2,
    simplex_price_strategy = 3, -- kSimplexPriceStrategyRowSwitchColSwitch
    simplex_unscaled_solution_strategy = 1, -- kSimplexUnscaledSolutionStrategyRefine
    no_unnecessary_rebuild_refactor = true,
    rebuild_refactor_solution_error_tolerance = 1e-8,
    dual_steepest_edge_weight_error_tolerance = inf,
    dual_steepest_edge_weight_log_error_threshold = 10,
    dual_simplex_cost_perturbation_multiplier = 1,
    primal_simplex_bound_perturbation_multiplier = 1,
    dual_simplex_pivot_growth_tolerance = 1e-9,
    factor_pivot_threshold = 0.1,
    factor_pivot_tolerance = 1e-10,
    primal_feasibility_tolerance = 1e-7,
    dual_feasibility_tolerance = 1e-7,
    small_matrix_value = 1e-9,
    large_matrix_value = 1e15,
    objective_bound = inf,
    objective_target = -inf,
    random_seed = 0,
    highs_debug_level = 0,
    highs_analysis_level = 0,
    cost_scale_factor = 0,
    allowed_cost_scale_factor = 0,
    allowed_matrix_scale_factor = 20,
    time_limit = inf,
    allow_unbounded_or_infeasible = false,
    log_dev_level = 0,
    output_flag = true,
    parallel = "choose",
    timeless_log = false,
    less_infeasible_DSE_check = true,
    less_infeasible_DSE_choose_row = true,
    use_original_HFactor_logic = true,
}

local function makeOptions()
    local options
    if H.HighsOptions and H.HighsOptions.new then
        -- (while the port of HighsOptions is being written it may be there and not yet work)
        local ok, made = pcall(H.HighsOptions.new)
        if ok and type(made) == "table" then options = made end
    end
    options = options or {}
    for name, value in pairs(kOptionDefaults) do
        if options[name] == nil then options[name] = value end
    end
    if options.log_options == nil then options.log_options = {} end
    return options
end

-- An LP from a dense matrix d[i][j] (zero-based) and plain Lua lists (one-based) for the vectors.
local function lpFromDense(d, num_row, num_col, cost, col_lower, col_upper, row_lower, row_upper, sense, offset)
    local lp = H.HighsLp.new()
    lp.num_col_ = num_col
    lp.num_row_ = num_row
    lp.col_cost_ = vecFrom(cost)
    lp.col_lower_ = vecFrom(col_lower)
    lp.col_upper_ = vecFrom(col_upper)
    lp.row_lower_ = vecFrom(row_lower)
    lp.row_upper_ = vecFrom(row_upper)
    local start, index, value = vec(0), vec(), vec()
    for j = 0, num_col - 1 do
        for i = 0, num_row - 1 do
            if d[i][j] ~= 0 then
                H.vecPush(index, i)
                H.vecPush(value, d[i][j])
            end
        end
        H.vecPush(start, index.n)
    end
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = num_col
    lp.a_matrix_.num_row_ = num_row
    lp.a_matrix_.start_ = start
    lp.a_matrix_.index_ = index
    lp.a_matrix_.value_ = value
    lp.sense_ = sense or H.ObjSense.kMinimize
    lp.offset_ = offset or 0
    lp.model_name_ = "test"
    return lp
end

-- The dense constraint matrix a[i][j] of an LP held column-wise.
local function denseOf(lp)
    local a = {}
    for i = 0, lp.num_row_ - 1 do
        a[i] = {}
        for j = 0, lp.num_col_ - 1 do a[i][j] = 0 end
    end
    local matrix = lp.a_matrix_
    for j = 0, lp.num_col_ - 1 do
        for k = matrix.start_[j], matrix.start_[j + 1] - 1 do a[matrix.index_[k]][j] = matrix.value_[k] end
    end
    return a
end

-- Column iVar of [A I] as a zero-based array.
local function columnOf(lp, a, iVar)
    local column = {}
    for i = 0, lp.num_row_ - 1 do
        if iVar < lp.num_col_ then
            column[i] = a[i][iVar]
        else
            column[i] = (iVar - lp.num_col_ == i) and 1 or 0
        end
    end
    return column
end

-- The basis matrix B[i][k]: its column k is the column of the variable basic_index[k].
local function basisMatrix(lp, a, basic_index)
    local m = lp.num_row_
    local B = {}
    for i = 0, m - 1 do B[i] = {} end
    for k = 0, m - 1 do
        local column = columnOf(lp, a, basic_index[k])
        for i = 0, m - 1 do B[i][k] = column[i] end
    end
    return B
end

local function transposeOf(M, m)
    local T = {}
    for i = 0, m - 1 do
        T[i] = {}
        for k = 0, m - 1 do T[i][k] = M[k][i] end
    end
    return T
end

-- Solves M x = b by Gaussian elimination with partial pivoting. Returns x and the smallest pivot,
-- or nil if a pivot is below 1e-9.
local function gauss(M, m, b)
    local A, x = {}, {}
    for i = 0, m - 1 do
        A[i] = {}
        for k = 0, m - 1 do A[i][k] = M[i][k] end
        x[i] = b[i]
    end
    local smallest = inf
    for k = 0, m - 1 do
        local p, best = k, abs(A[k][k])
        for i = k + 1, m - 1 do
            if abs(A[i][k]) > best then p, best = i, abs(A[i][k]) end
        end
        if best < 1e-9 then return nil, 0 end
        smallest = min(smallest, best)
        A[k], A[p] = A[p], A[k]
        x[k], x[p] = x[p], x[k]
        for i = k + 1, m - 1 do
            local multiplier = A[i][k] / A[k][k]
            if multiplier ~= 0 then
                for c = k, m - 1 do A[i][c] = A[i][c] - multiplier * A[k][c] end
                x[i] = x[i] - multiplier * x[k]
            end
        end
    end
    for k = m - 1, 0, -1 do
        local sum = x[k]
        for c = k + 1, m - 1 do sum = sum - A[k][c] * x[c] end
        x[k] = sum / A[k][k]
    end
    return x, smallest
end

-- max_i |(M x - b)_i|
local function residual(M, m, x, b)
    local worst = 0
    for i = 0, m - 1 do
        local sum = -b[i]
        for k = 0, m - 1 do sum = sum + M[i][k] * x[k] end
        worst = max(worst, abs(sum))
    end
    return worst
end

local function maxDifference(x, y, n)
    local worst = 0
    for i = 0, n - 1 do worst = max(worst, abs(x[i] - y[i])) end
    return worst
end

-- A random LP whose columns and rows go through the five kinds of bounds:
--   column j: j % 5 = 0 lower only, 1 upper only, 2 boxed, 3 fixed, 4 free
--   row i:    i % 5 = 0 upper only, 1 lower only, 2 boxed, 3 equality, 4 free
local function randomLp(random, num_col, num_row, density, sense)
    local d = {}
    for i = 0, num_row - 1 do
        d[i] = {}
        for j = 0, num_col - 1 do
            d[i][j] = 0
            if random.fraction() < density then d[i][j] = (random.integer(19) - 9) / 2 end
        end
    end
    -- no empty row or column
    for i = 0, num_row - 1 do
        local j = random.integer(num_col)
        if d[i][j] == 0 then d[i][j] = 1 + random.integer(4) end
    end
    for j = 0, num_col - 1 do
        local i = random.integer(num_row)
        if d[i][j] == 0 then d[i][j] = -1 - random.integer(4) end
    end
    local cost, col_lower, col_upper, row_lower, row_upper = {}, {}, {}, {}, {}
    for j = 0, num_col - 1 do
        cost[j + 1] = (random.integer(21) - 10) / 4
        local low = (random.integer(13) - 6) / 2
        local width = (1 + random.integer(8)) / 2
        local kind = j % 5
        if kind == 0 then
            col_lower[j + 1], col_upper[j + 1] = low, inf
        elseif kind == 1 then
            col_lower[j + 1], col_upper[j + 1] = -inf, low
        elseif kind == 2 then
            col_lower[j + 1], col_upper[j + 1] = low, low + width
        elseif kind == 3 then
            col_lower[j + 1], col_upper[j + 1] = low, low
        else
            col_lower[j + 1], col_upper[j + 1] = -inf, inf
        end
    end
    for i = 0, num_row - 1 do
        local low = (random.integer(21) - 10) / 2
        local width = (1 + random.integer(12)) / 2
        local kind = i % 5
        if kind == 0 then
            row_lower[i + 1], row_upper[i + 1] = -inf, low
        elseif kind == 1 then
            row_lower[i + 1], row_upper[i + 1] = low, inf
        elseif kind == 2 then
            row_lower[i + 1], row_upper[i + 1] = low, low + width
        elseif kind == 3 then
            row_lower[i + 1], row_upper[i + 1] = low, low
        else
            row_lower[i + 1], row_upper[i + 1] = -inf, inf
        end
    end
    return lpFromDense(d, num_row, num_col, cost, col_lower, col_upper, row_lower, row_upper, sense,
        (random.integer(9) - 4) / 2)
end

-- A set of basic variables of a nonsingular basis with about num_structural structural columns:
-- is_basic[iVar] is true for the basic variables.
local function chooseBasis(random, lp, num_structural)
    local a = denseOf(lp)
    local m, n = lp.num_row_, lp.num_col_
    local basic_index = {}
    for i = 0, m - 1 do basic_index[i] = n + i end
    local used = {}
    local placed = 0
    for _ = 1, 20 * (num_structural + 1) do
        if placed >= num_structural then break end
        local j = random.integer(n)
        local k = random.integer(m)
        if not used[j] and basic_index[k] >= n then
            local keep = basic_index[k]
            basic_index[k] = j
            local unit = {}
            for i = 0, m - 1 do unit[i] = 1 end
            local _, smallest = gauss(basisMatrix(lp, a, basic_index), m, unit)
            if smallest > 1e-2 then
                used[j] = true
                placed = placed + 1
            else
                basic_index[k] = keep
            end
        end
    end
    local is_basic = {}
    for i = 0, m - 1 do is_basic[basic_index[i]] = true end
    return is_basic
end

-- A HighsBasis with the given basic variables. A nonbasic variable is at a bound that it has;
-- with two finite bounds, `random` chooses (the lower bound without it).
local function highsBasisFor(lp, is_basic, random)
    local basis = H.HighsBasis.new()
    basis.valid = true
    basis.alien = false
    basis.useful = true
    basis.was_alien = false
    basis.debug_origin_name = "TestPackage4a"
    local function nonbasicStatus(lower, upper)
        if lower > -inf and upper < inf then
            if random and lower ~= upper and random.fraction() < 0.5 then return HighsBasisStatus.kUpper end
            return HighsBasisStatus.kLower
        elseif lower > -inf then
            return HighsBasisStatus.kLower
        elseif upper < inf then
            return HighsBasisStatus.kUpper
        end
        return HighsBasisStatus.kZero
    end
    basis.col_status = vecNew(lp.num_col_, HighsBasisStatus.kBasic)
    basis.row_status = vecNew(lp.num_row_, HighsBasisStatus.kBasic)
    for j = 0, lp.num_col_ - 1 do
        if not is_basic[j] then basis.col_status[j] = nonbasicStatus(lp.col_lower_[j], lp.col_upper_[j]) end
    end
    for i = 0, lp.num_row_ - 1 do
        if not is_basic[lp.num_col_ + i] then
            basis.row_status[i] = nonbasicStatus(lp.row_lower_[i], lp.row_upper_[i])
        end
    end
    return basis
end

-- An HEkk that has been given the LP, as solveLpSimplex gives it: through a HighsLpSolverObject.
local function newEkk(lp, options)
    local ekk = H.HEkk.new()
    local solver_object = { lp_ = lp, options_ = options or makeOptions(), callback_ = nil, timer_ = nil }
    ekk:moveLp(solver_object)
    return ekk, solver_object
end

-- What the simplex data of an HEkk must be, from a dense calculation with its LP, its basis and the
-- values and costs of its work arrays:
--   value[k]   of the basic variable of row k:   B x_B = -sum of (column j) * workValue[j], j nonbasic
--   dual[iVar] = c - (column iVar)' y            with B' y = c_B, c = workCost + workShift
local function denseSimplex(ekk)
    local lp, basis, info = ekk.lp_, ekk.basis_, ekk.info_
    local m, n = lp.num_row_, lp.num_col_
    local a = denseOf(lp)
    local B = basisMatrix(lp, a, basis.basicIndex_)
    local rhs = {}
    for i = 0, m - 1 do rhs[i] = 0 end
    for iVar = 0, n + m - 1 do
        if basis.nonbasicFlag_[iVar] ~= 0 and info.workValue_[iVar] ~= 0 then
            local column = columnOf(lp, a, iVar)
            for i = 0, m - 1 do rhs[i] = rhs[i] - column[i] * info.workValue_[iVar] end
        end
    end
    local value = gauss(B, m, rhs)
    local cB = {}
    for k = 0, m - 1 do
        local iVar = basis.basicIndex_[k]
        cB[k] = info.workCost_[iVar] + info.workShift_[iVar]
    end
    local y = gauss(transposeOf(B, m), m, cB)
    local dual = {}
    for iVar = 0, n + m - 1 do
        local column = columnOf(lp, a, iVar)
        local sum = info.workCost_[iVar] + info.workShift_[iVar]
        for i = 0, m - 1 do sum = sum - column[i] * y[i] end
        dual[iVar] = sum
    end
    return value, dual, y, B
end

-- The numbers, maxima and sums of the primal and dual infeasibilities of an HEkk, from its values.
local function denseInfeasibilities(ekk, primal_tolerance, dual_tolerance)
    local lp, basis, info = ekk.lp_, ekk.basis_, ekk.info_
    local m, n = lp.num_row_, lp.num_col_
    local primal = { num = 0, max = 0, sum = 0 }
    local dual = { num = 0, max = 0, sum = 0 }
    local function primalOne(value, lower, upper)
        local infeasibility = 0
        if value < lower - primal_tolerance then
            infeasibility = lower - value
        elseif value > upper + primal_tolerance then
            infeasibility = value - upper
        end
        if infeasibility > 0 then
            if infeasibility > primal_tolerance then primal.num = primal.num + 1 end
            primal.max = max(primal.max, infeasibility)
            primal.sum = primal.sum + infeasibility
        end
    end
    for iVar = 0, n + m - 1 do
        if basis.nonbasicFlag_[iVar] ~= 0 then
            primalOne(info.workValue_[iVar], info.workLower_[iVar], info.workUpper_[iVar])
            local infeasibility
            if info.workLower_[iVar] == -inf and info.workUpper_[iVar] == inf then
                infeasibility = abs(info.workDual_[iVar])
            else
                infeasibility = -basis.nonbasicMove_[iVar] * info.workDual_[iVar]
            end
            if infeasibility > 0 then
                if infeasibility >= dual_tolerance then dual.num = dual.num + 1 end
                dual.max = max(dual.max, infeasibility)
                dual.sum = dual.sum + infeasibility
            end
        end
    end
    for k = 0, m - 1 do primalOne(info.baseValue_[k], info.baseLower_[k], info.baseUpper_[k]) end
    return primal, dual
end

-- An HVector of the given size holding the values of a zero-based array, with its indices.
local function hvectorOf(values, m)
    local v = HVector.new()
    v:setup(m)
    for i = 0, m - 1 do
        if values[i] ~= 0 then
            v.array[i] = values[i]
            v.index[v.count] = i
            v.count = v.count + 1
        end
    end
    return v
end

local function randomRhs(random, m)
    local b = {}
    for i = 0, m - 1 do b[i] = (random.integer(41) - 20) / 4 end
    return b
end

-- Scale factors as HiGHS makes them: powers of two.
local function setRandomScale(random, lp)
    local scale = lp.scale_
    scale.strategy = H.kSimplexScaleStrategyEquilibration
    scale.has_scaling = true
    scale.num_col = lp.num_col_
    scale.num_row = lp.num_row_
    scale.cost = 1
    scale.col = vecNew(lp.num_col_, 1)
    scale.row = vecNew(lp.num_row_, 1)
    for j = 0, lp.num_col_ - 1 do scale.col[j] = 2 ^ (random.integer(7) - 3) end
    for i = 0, lp.num_row_ - 1 do scale.row[i] = 2 ^ (random.integer(7) - 3) end
end

-- The work that HEkk::initialiseForSolve does, which every check of the simplex data starts from.
local function prepare(lp, basis, options)
    local ekk, solver_object = newEkk(lp, options)
    if basis then REQUIRE(ekk:setBasis(basis) == HighsStatus.kOk) end
    ekk:initialiseForSolve()
    return ekk, solver_object
end

-- ---------------------------------------------------------------------------------------------
-- SimplexConst and SimplexStruct
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-SimplexConst", "[highs_test_package4a]", function()
    -- enum class: only reachable through the enum
    REQUIRE(H.SimplexAlgorithm.kNone == 0)
    REQUIRE(H.SimplexAlgorithm.kPrimal == 1)
    REQUIRE(H.SimplexAlgorithm.kDual == 2)
    REQUIRE(H.EdgeWeightMode.kDantzig == 0)
    REQUIRE(H.EdgeWeightMode.kDevex == 1)
    REQUIRE(H.EdgeWeightMode.kSteepestEdge == 2)
    REQUIRE(H.EdgeWeightMode.kCount == 3)
    REQUIRE(H.LpAction.kScale == 0)
    REQUIRE(H.LpAction.kNewBasis == 3)
    REQUIRE(H.LpAction.kBacktracking == 12)
    REQUIRE(H.BadBasisChangeReason.kAll == 0)
    REQUIRE(H.BadBasisChangeReason.kFailedInfeasibilityProof == 3)
    -- plain enums: bare, and through the enum
    REQUIRE(H.kSimplexStrategyChoose == 0)
    REQUIRE(H.kSimplexStrategyDual == 1)
    REQUIRE(H.kSimplexStrategyDualPlain == 1)
    REQUIRE(H.kSimplexStrategyDualTasks == 2)
    REQUIRE(H.kSimplexStrategyDualMulti == 3)
    REQUIRE(H.kSimplexStrategyPrimal == 4)
    REQUIRE(H.kSimplexStrategyNum == 5)
    REQUIRE(H.SimplexStrategy.kSimplexStrategyPrimal == 4)
    REQUIRE(H.kSimplexUnscaledSolutionStrategyRefine == 1)
    REQUIRE(H.kSimplexUnscaledSolutionStrategyDirect == 2)
    REQUIRE(H.kSolvePhaseError == -3)
    REQUIRE(H.kSolvePhaseExit == -2)
    REQUIRE(H.kSolvePhaseUnknown == -1)
    REQUIRE(H.kSolvePhaseOptimal == 0)
    REQUIRE(H.kSolvePhase1 == 1)
    REQUIRE(H.kSolvePhase2 == 2)
    REQUIRE(H.kSolvePhasePrimalInfeasibleCleanup == 3)
    REQUIRE(H.kSolvePhaseOptimalCleanup == 4)
    REQUIRE(H.kSolvePhaseTabooBasis == 5)
    REQUIRE(H.kSimplexCrashStrategyOff == 0)
    REQUIRE(H.kSimplexCrashStrategyBixby == 2)
    REQUIRE(H.kSimplexCrashStrategyTestSing == 9)
    REQUIRE(H.kSimplexEdgeWeightStrategyChoose == -1)
    REQUIRE(H.kSimplexEdgeWeightStrategyDantzig == 0)
    REQUIRE(H.kSimplexEdgeWeightStrategyDevex == 1)
    REQUIRE(H.kSimplexEdgeWeightStrategySteepestEdge == 2)
    REQUIRE(H.kSimplexPriceStrategyCol == 0)
    REQUIRE(H.kSimplexPriceStrategyRow == 1)
    REQUIRE(H.kSimplexPriceStrategyRowSwitch == 2)
    REQUIRE(H.kSimplexPriceStrategyRowSwitchColSwitch == 3)
    REQUIRE(H.kSimplexInfeasibilityProofRefinementAlsoScaledLp == 2)
    REQUIRE(H.kSimplexPrimalCorrectionStrategyAlways == 2)
    REQUIRE(H.kRebuildReasonCleanup == -1)
    REQUIRE(H.kRebuildReasonNo == 0)
    REQUIRE(H.kRebuildReasonUpdateLimitReached == 1)
    REQUIRE(H.kRebuildReasonSyntheticClockSaysInvert == 2)
    REQUIRE(H.kRebuildReasonPossiblyOptimal == 3)
    REQUIRE(H.kRebuildReasonPossiblySingularBasis == 7)
    REQUIRE(H.kRebuildReasonExcessivePrimalValue == 11)
    REQUIRE(H.kRebuildReasonCount == 12)
    REQUIRE(H.kSimplexNlaNull == -1)
    REQUIRE(H.kSimplexNlaBtranFull == 0)
    REQUIRE(H.kSimplexNlaFtran == 6)
    REQUIRE(H.kSimplexNlaBtranPse == 9)
    REQUIRE(H.kNumSimplexNlaOperation == 10)
    -- constants
    REQUIRE(H.kNonbasicFlagTrue == 1)
    REQUIRE(H.kNonbasicFlagFalse == 0)
    REQUIRE(H.kIllegalFlagValue == -99)
    REQUIRE(H.kNonbasicMoveUp == 1)
    REQUIRE(H.kNonbasicMoveDn == -1)
    REQUIRE(H.kNonbasicMoveZe == 0)
    REQUIRE(H.kIllegalMoveValue == -99)
    REQUIRE(H.kAcceptDseWeightThreshold == 0.25)
    REQUIRE(H.kMinDualSteepestEdgeWeight == 1e-4)
    REQUIRE(H.kNoRowSought == -2)
    REQUIRE(H.kNoRowChosen == -1)
    REQUIRE(H.kNoRayIndex == -1)
    REQUIRE(H.kNoRaySign == 0)
    REQUIRE(H.kDualTasksMinConcurrency == 3)
    REQUIRE(H.kDualMultiMinConcurrency == 1)
    REQUIRE(H.kAllowedNumBadDevexWeight == 3)
    REQUIRE(H.kBadDevexWeightFactor == 3)
    REQUIRE(H.kDebugMipNodeDualFeasible == false)
end)

TEST_CASE("Package4a-SimplexStruct", "[highs_test_package4a]", function()
    local basis = H.SimplexBasis.new()
    REQUIRE(basis.basicIndex_.n == 0)
    REQUIRE(basis.nonbasicFlag_.n == 0)
    REQUIRE(basis.nonbasicMove_.n == 0)
    REQUIRE(basis.debug_id == -1)
    REQUIRE(basis.debug_update_count == -1)
    basis:setup(3, 2)
    REQUIRE(basis.basicIndex_.n == 2)
    REQUIRE(basis.nonbasicFlag_.n == 5)
    REQUIRE(basis.nonbasicMove_.n == 5)
    REQUIRE(basis.debug_origin_name == "None")
    -- a copy is deep, and an assignment keeps the vectors of the target (the factor holds basicIndex_)
    basis.basicIndex_[0], basis.basicIndex_[1] = 4, 1
    basis.nonbasicFlag_[0] = 1
    local copy = basis:copy()
    REQUIRE(vecEqual(copy.basicIndex_, basis.basicIndex_))
    REQUIRE(copy.basicIndex_ ~= basis.basicIndex_)
    copy.basicIndex_[0] = 0
    REQUIRE(basis.basicIndex_[0] == 4)
    local held = basis.basicIndex_
    basis:assign(copy)
    REQUIRE(basis.basicIndex_ == held)
    REQUIRE(basis.basicIndex_[0] == 0)
    basis:clear()
    REQUIRE(basis.basicIndex_ == held)
    REQUIRE(basis.basicIndex_.n == 0)
    REQUIRE(basis.nonbasicFlag_.n == 0)

    local status = H.HighsSimplexStatus.new()
    for _, name in ipairs({ "initialised_for_new_lp", "is_dualized", "is_permuted", "initialised_for_solve",
        "has_basis", "has_ar_matrix", "has_nla", "has_dual_steepest_edge_weights", "has_invert", "has_fresh_invert",
        "has_fresh_rebuild", "has_dual_objective_value", "has_primal_objective_value" }) do
        REQUIRE(status[name] == false, name)
    end

    local info = H.HighsSimplexInfo.new()
    for _, name in ipairs({ "workCost_", "workDual_", "workShift_", "workLower_", "workUpper_", "workRange_",
        "workValue_", "workLowerShift_", "workUpperShift_", "baseLower_", "baseUpper_", "baseValue_",
        "numTotRandomValue_", "numTotPermutation_", "numColPermutation_", "devex_index_", "index_chosen_", "pivot_",
        "backtracking_basis_workShift_", "backtracking_basis_workLowerShift_", "backtracking_basis_workUpperShift_",
        "backtracking_basis_edge_weight_" }) do
        REQUIRE(type(info[name]) == "table" and info[name].n == 0, name)
    end
    REQUIRE(info.backtracking_ == false)
    REQUIRE(info.valid_backtracking_basis_ == false)
    REQUIRE(info.backtracking_basis_.basicIndex_.n == 0)
    REQUIRE(info.primal_simplex_phase1_cost_perturbation_multiplier == 1)
    REQUIRE(info.allow_cost_shifting == true)
    REQUIRE(info.allow_cost_perturbation == true)
    REQUIRE(info.allow_bound_perturbation == true)
    REQUIRE(info.costs_shifted == false)
    REQUIRE(info.costs_perturbed == false)
    REQUIRE(info.bounds_shifted == false)
    REQUIRE(info.bounds_perturbed == false)
    REQUIRE(info.num_primal_infeasibilities == -1)
    REQUIRE(info.num_dual_infeasibilities == -1)
    REQUIRE(info.dual_phase1_iteration_count == 0)
    REQUIRE(info.primal_bound_swap == 0)
    REQUIRE(info.min_concurrency == 1)
    REQUIRE(info.num_concurrency == 1)
    REQUIRE(info.max_concurrency == H.kSimplexConcurrencyLimit)
    REQUIRE(info.multi_iteration == 0)
    REQUIRE(info.run_quiet == false)
    REQUIRE(info.store_squared_primal_infeasibility == false)
    for _, name in ipairs({ "simplex_strategy", "dual_edge_weight_strategy", "primal_edge_weight_strategy",
        "price_strategy", "dual_simplex_cost_perturbation_multiplier", "factor_pivot_threshold", "update_limit",
        "col_aq_density", "row_ep_density", "row_ap_density", "row_DSE_density", "update_count",
        "dual_objective_value", "primal_objective_value", "updated_dual_objective_value",
        "updated_primal_objective_value", "num_basic_logicals", "max_primal_infeasibility",
        "sum_primal_infeasibilities", "max_dual_infeasibility", "sum_dual_infeasibilities" }) do
        REQUIRE(type(info[name]) == "number", name)
    end

    local record = H.HighsSimplexBadBasisChangeRecord.new()
    REQUIRE(record.save_value == 0)

    local ray = H.HighsRayRecord.new()
    ray.index = 3
    ray.sign = -1
    ray.value = vec(1, 2, 3)
    local other = ray:getRayRecord()
    REQUIRE(other.index == 3)
    REQUIRE(other.sign == -1)
    REQUIRE(vecEqual(other.value, ray.value))
    REQUIRE(other.value ~= ray.value)
    local third = H.HighsRayRecord.new()
    third:setRayRecord(ray)
    REQUIRE(third.index == 3)
    REQUIRE(vecEqual(third.value, ray.value))
    ray:clear()
    REQUIRE(ray.index == H.kNoRayIndex)
    REQUIRE(ray.sign == H.kNoRaySign)
    REQUIRE(ray.value.n == 0)
    REQUIRE(third.value.n == 3)

    local stats = H.HighsSimplexStats.new()
    stats.num_invert = 4
    stats.valid = true
    stats:initialise(7)
    REQUIRE(stats.valid == false)
    REQUIRE(stats.iteration_count == -7)
    REQUIRE(stats.num_invert == 0)
    stats:initialise()
    REQUIRE(stats.iteration_count == 0)
end)

-- ---------------------------------------------------------------------------------------------
-- HSimplex
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-HSimplex-append", "[highs_test_package4a]", function()
    local random = Random(11)
    local lp = randomLp(random, 5, 3, 0.6)
    -- a simplex basis for the first two columns and the three rows, with row 1 nonbasic
    local basis = H.SimplexBasis.new()
    lp.num_col_ = 2
    basis:setup(2, 3)
    basis.nonbasicFlag_ = vec(1, 0, 0, 1, 0)
    basis.nonbasicMove_ = vec(1, 0, 0, -1, 0)
    basis.basicIndex_ = vec(2, 1, 4)
    -- isBasisRightSize is two overloads in HiGHS, for a SimplexBasis (HSimplex.cpp) and for a HighsBasis
    -- (HighsSolution.cpp), and one name in the port: the function of HSimplex takes both, and is in
    -- place when the files are loaded in the order of the library, HighsSolution first. A test run
    -- may have loaded them the other way round: then HSimplex is loaded once more, over the other.
    if not pcall(H.isBasisRightSize, lp, basis) then dofile("src/simplex/HSimplex.lua") end
    REQUIRE(H.isBasisRightSize(lp, basis))
    -- columns 2, 3 and 4 (boxed, fixed and free) are added
    H.appendNonbasicColsToBasis(lp, basis, 3)
    lp.num_col_ = 5
    REQUIRE(H.isBasisRightSize(lp, basis))
    REQUIRE(basis.nonbasicFlag_.n == 8)
    REQUIRE(vecEqual(basis.basicIndex_, vec(5, 1, 7)))
    REQUIRE(vecEqual(basis.nonbasicFlag_, vec(1, 0, 1, 1, 1, 0, 1, 0)))
    local boxed_move = (abs(lp.col_lower_[2]) < abs(lp.col_upper_[2])) and 1 or -1
    REQUIRE(vecEqual(basis.nonbasicMove_, vec(1, 0, boxed_move, 0, 0, 0, -1, 0)))
    H.appendNonbasicColsToBasis(lp, basis, 0)
    REQUIRE(basis.nonbasicFlag_.n == 8)
    -- two rows are added
    lp.num_row_ = 3
    H.appendBasicRowsToBasis(lp, basis, 2)
    lp.num_row_ = 5
    REQUIRE(H.isBasisRightSize(lp, basis))
    REQUIRE(vecEqual(basis.basicIndex_, vec(5, 1, 7, 8, 9)))
    REQUIRE(vecEqual(basis.nonbasicFlag_, vec(1, 0, 1, 1, 1, 0, 1, 0, 0, 0)))
    REQUIRE(basis.nonbasicMove_[8] == 0)
    REQUIRE(basis.nonbasicMove_[9] == 0)
    lp.num_row_ = 4
    REQUIRE_FALSE(H.isBasisRightSize(lp, basis))

    -- the same for a HiGHS basis
    local lp2 = randomLp(random, 5, 3, 0.6)
    local highs_basis = H.HighsBasis.new()
    highs_basis.valid = true
    highs_basis.col_status = vec(HighsBasisStatus.kLower, HighsBasisStatus.kBasic)
    highs_basis.row_status = vec(HighsBasisStatus.kBasic, HighsBasisStatus.kUpper, HighsBasisStatus.kBasic)
    lp2.num_col_ = 2
    -- columns 2 (boxed), 3 (fixed) and 4 (free); then column 1 (upper only) once more as a new one
    H.appendNonbasicColsToBasis(lp2, highs_basis, 3)
    REQUIRE(highs_basis.col_status.n == 5)
    REQUIRE(highs_basis.col_status[2] == HighsBasisStatus.kLower)
    REQUIRE(highs_basis.col_status[3] == HighsBasisStatus.kLower)
    REQUIRE(highs_basis.col_status[4] == HighsBasisStatus.kZero)
    lp2.num_col_ = 1
    highs_basis.col_status = vec(HighsBasisStatus.kLower)
    H.appendNonbasicColsToBasis(lp2, highs_basis, 1)
    REQUIRE(highs_basis.col_status[1] == HighsBasisStatus.kUpper)
    H.appendBasicRowsToBasis(lp2, highs_basis, 2)
    REQUIRE(highs_basis.row_status.n == 5)
    -- the overload of isBasisRightSize for a HiGHS basis
    lp2.num_col_, lp2.num_row_ = 2, 5
    REQUIRE(H.isBasisRightSize(lp2, highs_basis))
    lp2.num_row_ = 4
    REQUIRE_FALSE(H.isBasisRightSize(lp2, highs_basis))
    REQUIRE(highs_basis.row_status[3] == HighsBasisStatus.kBasic)
    REQUIRE(highs_basis.row_status[4] == HighsBasisStatus.kBasic)
end)

TEST_CASE("Package4a-HSimplex-cost-scaling", "[highs_test_package4a]", function()
    local random = Random(5)
    local options = makeOptions()
    local function maxCost(lp)
        local largest = 0
        for j = 0, lp.num_col_ - 1 do largest = max(largest, abs(lp.col_cost_[j])) end
        return largest
    end
    for trial = 1, 12 do
        local lp = randomLp(random, 6, 4, 0.5)
        -- costs of very different sizes from one trial to the next
        local size = 2 ^ ((trial - 6) * 3) * (1 + random.fraction())
        for j = 0, 5 do lp.col_cost_[j] = lp.col_cost_[j] * size end
        lp.col_cost_[0] = size * 2.5
        local original = vecCopy(lp.col_cost_)
        local before = maxCost(lp)
        options.allowed_cost_scale_factor = 20
        local cost_scale = H.scaleSimplexCost(options, lp)
        -- the scale is a power of two, at most 2^allowed_cost_scale_factor, and 1 if the largest cost is in [1/16, 16]
        local mantissa = math.frexp(cost_scale)
        REQUIRE(mantissa == 0.5)
        REQUIRE(cost_scale <= 2 ^ 20)
        if before >= 1 / 16 and before <= 16 then
            REQUIRE(cost_scale == 1)
        else
            -- the nearest power of two to the largest cost, so that it ends near 1
            local wanted = 2 ^ floor(math.log(before) / math.log(2) + 0.5)
            REQUIRE(cost_scale == min(wanted, 2 ^ 20))
            if wanted <= 2 ^ 20 then
                local after = maxCost(lp)
                REQUIRE(after >= 0.7 and after <= 1.42)
            end
        end
        for j = 0, 5 do REQUIRE(lp.col_cost_[j] == original[j] / cost_scale) end
        -- unscaling returns the original, exactly
        H.unscaleSimplexCost(lp, cost_scale)
        REQUIRE(vecEqual(lp.col_cost_, original))
        -- the default allows no scaling down of large costs
        options.allowed_cost_scale_factor = 0
        cost_scale = H.scaleSimplexCost(options, lp)
        REQUIRE(cost_scale <= 1)
        H.unscaleSimplexCost(lp, cost_scale)
        REQUIRE(vecEqual(lp.col_cost_, original))
    end
    -- no costs: no scaling
    local lp = randomLp(random, 4, 3, 0.5)
    for j = 0, 3 do lp.col_cost_[j] = 0 end
    REQUIRE(H.scaleSimplexCost(options, lp) == 1)
end)

TEST_CASE("Package4a-HSimplex-unscaled-infeasibilities", "[highs_test_package4a]", function()
    local random = Random(77)
    local options = makeOptions()
    for trial = 1, 6 do
        local lp = randomLp(random, 7, 5, 0.5)
        setRandomScale(random, lp)
        lp.scale_.cost = 1
        local unscaled = lp:copy()
        lp:applyScale()
        local is_basic = chooseBasis(random, lp, 3)
        local ekk = prepare(lp, highsBasisFor(lp, is_basic, random), options)
        local scale = ekk.lp_.scale_
        local highs_info = { num_primal_infeasibilities = -1, num_dual_infeasibilities = -1 }
        H.getUnscaledInfeasibilities(options, scale, ekk.basis_, ekk.info_, highs_info)
        -- the same, from the values taken to the unscaled space one by one
        local n, m = 7, 5
        local primal = { num = 0, max = 0, sum = 0 }
        local dual = { num = 0, max = 0, sum = 0 }
        for iVar = 0, n + m - 1 do
            local info = ekk.info_
            if ekk.basis_.nonbasicFlag_[iVar] ~= 0 and info.workLower_[iVar] ~= info.workUpper_[iVar] then
                local unscaled_dual
                if iVar < n then
                    unscaled_dual = info.workDual_[iVar] / scale.col[iVar]
                else
                    unscaled_dual = info.workDual_[iVar] * scale.row[iVar - n]
                end
                local infeasibility
                if info.workLower_[iVar] == -inf and info.workUpper_[iVar] == inf then
                    infeasibility = abs(unscaled_dual)
                else
                    infeasibility = -ekk.basis_.nonbasicMove_[iVar] * unscaled_dual
                end
                if infeasibility > 0 then
                    if infeasibility >= 1e-7 then dual.num = dual.num + 1 end
                    dual.max = max(dual.max, infeasibility)
                    dual.sum = dual.sum + infeasibility
                end
            end
        end
        for k = 0, m - 1 do
            local iVar = ekk.basis_.basicIndex_[k]
            local factor = (iVar < n) and scale.col[iVar] or 1 / scale.row[iVar - n]
            local lower, value, upper = ekk.info_.baseLower_[k] * factor, ekk.info_.baseValue_[k] * factor,
                ekk.info_.baseUpper_[k] * factor
            local infeasibility = 0
            if value < lower - 1e-7 then
                infeasibility = lower - value
            elseif value > upper + 1e-7 then
                infeasibility = value - upper
            end
            if infeasibility > 0 then
                primal.num = primal.num + 1
                primal.max = max(primal.max, infeasibility)
                primal.sum = primal.sum + infeasibility
            end
        end
        REQUIRE(highs_info.num_primal_infeasibilities == primal.num)
        REQUIRE(Approx(highs_info.max_primal_infeasibility, primal.max, 1e-12, 1e-12))
        REQUIRE(Approx(highs_info.sum_primal_infeasibilities, primal.sum, 1e-12, 1e-12))
        REQUIRE(highs_info.num_dual_infeasibilities == dual.num)
        REQUIRE(Approx(highs_info.max_dual_infeasibility, dual.max, 1e-12, 1e-12))
        REQUIRE(Approx(highs_info.sum_dual_infeasibilities, dual.sum, 1e-12, 1e-12))
        REQUIRE(highs_info.primal_solution_status ==
            (primal.num == 0 and H.kSolutionStatusFeasible or H.kSolutionStatusInfeasible))
        REQUIRE(highs_info.dual_solution_status ==
            (dual.num == 0 and H.kSolutionStatusFeasible or H.kSolutionStatusInfeasible))
        -- and they are the infeasibilities of the unscaled LP at the same basis
        local ekk2 = prepare(unscaled, ekk:getHighsBasis(ekk.lp_), makeOptions())
        local primal2, dual2 = denseInfeasibilities(ekk2, 1e-7, 1e-7)
        REQUIRE(Approx(highs_info.sum_primal_infeasibilities, primal2.sum, 1e-9, 1e-9))
        REQUIRE(Approx(highs_info.sum_dual_infeasibilities, dual2.sum, 1e-9, 1e-9))
    end
    local highs_info = { num_primal_infeasibilities = -1, num_dual_infeasibilities = 0 }
    H.setSolutionStatus(highs_info)
    REQUIRE(highs_info.primal_solution_status == H.kSolutionStatusNone)
    REQUIRE(highs_info.dual_solution_status == H.kSolutionStatusFeasible)
    highs_info.num_primal_infeasibilities = 2
    highs_info.num_dual_infeasibilities = -1
    H.setSolutionStatus(highs_info)
    REQUIRE(highs_info.primal_solution_status == H.kSolutionStatusInfeasible)
    REQUIRE(highs_info.dual_solution_status == H.kSolutionStatusNone)
end)

-- ---------------------------------------------------------------------------------------------
-- HSimplexNla
-- ---------------------------------------------------------------------------------------------

-- An NLA for the LP and the basic variables, as HEkk sets it up. With `scaled_matrix` the factor
-- works on that (scaled) copy while the LP itself is unscaled.
local function newNla(lp, basic_index, options, scaled_matrix)
    local nla = H.HSimplexNla.new()
    local analysis = H.HighsSimplexAnalysis.new()
    nla:setup(lp, basic_index, options, nil, analysis, scaled_matrix or lp.a_matrix_, options.factor_pivot_threshold)
    return nla, analysis
end

local function basicIndexOf(lp, is_basic)
    local basic_index = vec()
    for iVar = 0, lp.num_col_ + lp.num_row_ - 1 do
        if is_basic[iVar] then H.vecPush(basic_index, iVar) end
    end
    return basic_index
end

-- FTRAN and BTRAN of the NLA against the dense basis matrix of the LP (in the space of the LP).
local function checkNlaSolves(nla, lp, basic_index, random, tolerance, label)
    local m = lp.num_row_
    local B = basisMatrix(lp, denseOf(lp), basic_index)
    local BT = transposeOf(B, m)
    for trial = 1, 3 do
        local b = randomRhs(random, m)
        if trial == 3 then
            -- a unit vector: the sparse paths
            for i = 0, m - 1 do b[i] = 0 end
            b[random.integer(m)] = 1
        end
        local expected_density = (trial == 2) and 0 or 1
        local x = hvectorOf(b, m)
        nla:ftran(x, expected_density)
        REQUIRE(residual(B, m, x.array, b) <= tolerance, label .. ": FTRAN")
        local y = hvectorOf(b, m)
        nla:btran(y, expected_density)
        REQUIRE(residual(BT, m, y.array, b) <= tolerance, label .. ": BTRAN")
    end
end

TEST_CASE("Package4a-HSimplexNla-solves", "[highs_test_package4a]", function()
    local random = Random(2024)
    local options = makeOptions()
    for trial = 1, 8 do
        local m = 4 + trial
        local lp = randomLp(random, m + 3, m, 0.4)
        local basic_index = basicIndexOf(lp, chooseBasis(random, lp, floor(m / 2) + 1))
        local nla = newNla(lp, basic_index, options)
        REQUIRE(rawequal(nla.lp_, lp))
        REQUIRE(nla.scale_ == nil)
        REQUIRE(nla.basic_index_ == basic_index)
        REQUIRE(nla.options_ == options)
        REQUIRE(nla.factor_.basic_index == basic_index)
        REQUIRE(nla.factor_.num_row == m)
        REQUIRE(nla:invert() == 0)
        REQUIRE(nla.build_synthetic_tick_ == nla.factor_.build_synthetic_tick)
        checkNlaSolves(nla, lp, basic_index, random, 1e-9, "unscaled")
        -- without scaling the solves in the scaled space are the same solves
        local b = randomRhs(random, m)
        local x, x2 = hvectorOf(b, m), hvectorOf(b, m)
        nla:ftran(x, 1)
        nla:ftranInScaledSpace(x2, 1)
        REQUIRE(maxDifference(x.array, x2.array, m) == 0)
        local y, y2 = hvectorOf(b, m), hvectorOf(b, m)
        nla:btran(y, 1)
        nla:btranInScaledSpace(y2, 1)
        REQUIRE(maxDifference(y.array, y2.array, m) == 0)
        REQUIRE(nla:variableScaleFactor(0) == 1)
        REQUIRE(nla:basicColScaleFactor(0) == 1)
        REQUIRE(nla:rowEp2NormInScaledSpace(0, y) == y:norm2())
    end
    -- sparseLoopStyle: the indices are used below 40% density
    local nla = H.HSimplexNla.new()
    local use_indices, to_entry = nla:sparseLoopStyle(3, 10)
    REQUIRE(use_indices == true)
    REQUIRE(to_entry == 3)
    use_indices, to_entry = nla:sparseLoopStyle(4, 10)
    REQUIRE(use_indices == false)
    REQUIRE(to_entry == 10)
    use_indices, to_entry = nla:sparseLoopStyle(-1, 10)
    REQUIRE(use_indices == false)
    REQUIRE(to_entry == 10)
    -- clear
    nla:clear()
    REQUIRE(nla.lp_ == nil)
    REQUIRE(nla.scale_ == nil)
    REQUIRE(nla.basic_index_ == nil)
    REQUIRE(nla.options_ == nil)
    REQUIRE(nla.report_ == false)
    REQUIRE(nla.build_synthetic_tick_ == 0)
end)

TEST_CASE("Package4a-HSimplexNla-scaling", "[highs_test_package4a]", function()
    local random = Random(31)
    local options = makeOptions()
    for trial = 1, 6 do
        local m = 5 + trial
        local n = m + 4
        local lp = randomLp(random, n, m, 0.4)
        setRandomScale(random, lp)
        local scale = lp.scale_
        local is_basic = chooseBasis(random, lp, floor(m / 2) + 1)
        local basic_index = basicIndexOf(lp, is_basic)

        -- Scaling applied: the LP is unscaled, the factor is of the scaled matrix
        local scaled_matrix = lp.a_matrix_:copy()
        scaled_matrix:applyScale(scale)
        local nla = newNla(lp, basic_index, options, scaled_matrix)
        REQUIRE(nla.scale_ == scale)
        REQUIRE(nla:invert() == 0)
        checkNlaSolves(nla, lp, basic_index, random, 1e-8, "scaling applied")
        for iVar = 0, n + m - 1 do
            local factor = (iVar < n) and scale.col[iVar] or 1 / scale.row[iVar - n]
            REQUIRE(nla:variableScaleFactor(iVar) == factor)
        end
        for k = 0, m - 1 do REQUIRE(nla:basicColScaleFactor(k) == nla:variableScaleFactor(basic_index[k])) end

        -- The solves in the scaled space are solves with the scaled basis matrix R B C
        local scaled_lp = lp:copy()
        scaled_lp:applyScale()
        REQUIRE(scaled_lp.is_scaled_)
        local Bbar = basisMatrix(scaled_lp, denseOf(scaled_lp), basic_index)
        local b = randomRhs(random, m)
        local x = hvectorOf(b, m)
        nla:ftranInScaledSpace(x, 1)
        REQUIRE(residual(Bbar, m, x.array, b) <= 1e-8)
        local y = hvectorOf(b, m)
        nla:btranInScaledSpace(y, 1)
        REQUIRE(residual(transposeOf(Bbar, m), m, y.array, b) <= 1e-8)

        -- The norm of a row of the inverse in the scaled space, from the row in the unscaled space
        local p = random.integer(m)
        local unit = {}
        for i = 0, m - 1 do unit[i] = (i == p) and 1 or 0 end
        local row_ep = hvectorOf(unit, m)
        nla:btran(row_ep, 1)
        local scaled_row = gauss(transposeOf(Bbar, m), m, unit)
        local norm2 = 0
        for i = 0, m - 1 do norm2 = norm2 + scaled_row[i] * scaled_row[i] end
        REQUIRE(Approx(nla:rowEp2NormInScaledSpace(p, row_ep), norm2, 1e-9))

        -- applying and unapplying the scalings of the basis matrix
        local v = hvectorOf(b, m)
        nla:applyBasisMatrixRowScale(v)
        for i = 0, m - 1 do REQUIRE(v.array[i] == b[i] * scale.row[i]) end
        nla:unapplyBasisMatrixRowScale(v)
        for i = 0, m - 1 do REQUIRE(v.array[i] == b[i]) end
        nla:applyBasisMatrixColScale(v)
        for k = 0, m - 1 do REQUIRE(v.array[k] == b[k] * nla:basicColScaleFactor(k)) end

        -- Scaling removed: the LP itself is scaled, so the NLA has no scaling to do
        nla:setPointers(scaled_lp, scaled_lp.a_matrix_, basic_index)
        REQUIRE(rawequal(nla.lp_, scaled_lp))
        REQUIRE(nla.scale_ == nil)
        REQUIRE(nla.factor_.a_start == scaled_lp.a_matrix_.start_)
        REQUIRE(nla:invert() == 0)
        checkNlaSolves(nla, scaled_lp, basic_index, random, 1e-8, "LP scaled")
        REQUIRE(nla:variableScaleFactor(1) == 1)

        -- and applied again, for the LP unscaled once more
        scaled_lp:unapplyScale()
        REQUIRE_FALSE(scaled_lp.is_scaled_)
        nla:setPointers(scaled_lp, scaled_matrix)
        REQUIRE(nla.scale_ == scaled_lp.scale_)
        REQUIRE(nla:invert() == 0)
        checkNlaSolves(nla, lp, basic_index, random, 1e-8, "scaling applied again")
    end
end)

-- One basis change through the NLA, as the simplex solvers make it: B^-1 a_q and B^-T e_p with the
-- pack flag set, the transformation to the scaled space, then the update. Returns the row.
local function nlaChange(nla, lp, basic_index, is_basic, random, hint)
    local m, n = lp.num_row_, lp.num_col_
    local col_aq, row_ep = HVector.new(), HVector.new()
    col_aq:setup(m)
    row_ep:setup(m)
    for _ = 1, 1000 do
        local q = random.integer(n + m)
        if not is_basic[q] then
            col_aq:clear()
            col_aq.packFlag = true
            lp.a_matrix_:collectAj(col_aq, q, 1)
            nla:ftran(col_aq, 1)
            local largest, p = 0, -1
            for i = 0, m - 1 do
                if abs(col_aq.array[i]) > largest then largest, p = abs(col_aq.array[i]), i end
            end
            if largest > 0.1 then
                row_ep:clear()
                row_ep.count = 1
                row_ep.index[0] = p
                row_ep.array[p] = 1
                row_ep.packFlag = true
                nla:btran(row_ep, 1)
                -- the pivot both ways
                local alpha_row = lp.a_matrix_:computeDot(row_ep.array, q)
                REQUIRE(abs(alpha_row - col_aq.array[p]) <= 1e-8 * max(1, abs(alpha_row)))
                local pivot_in_scaled_space = nla:pivotInScaledSpace(col_aq, q, p)
                nla:transformForUpdate(col_aq, row_ep, q, p)
                REQUIRE(abs(col_aq.array[p] - pivot_in_scaled_space) <= 1e-12 * abs(pivot_in_scaled_space))
                is_basic[basic_index[p]] = nil
                is_basic[q] = true
                basic_index[p] = q
                hint = nla:update(col_aq, row_ep, p, hint)
                return p, q, hint
            end
        end
    end
    error("no basis change found")
end

TEST_CASE("Package4a-HSimplexNla-update", "[highs_test_package4a]", function()
    local random = Random(99)
    local options = makeOptions()
    for trial = 1, 4 do
        local scaled = trial % 2 == 0
        local m = 8 + trial
        local lp = randomLp(random, m + 6, m, 0.35)
        local is_basic = chooseBasis(random, lp, floor(m / 2))
        local basic_index = basicIndexOf(lp, is_basic)
        local scaled_matrix
        if scaled then
            setRandomScale(random, lp)
            scaled_matrix = lp.a_matrix_:copy()
            scaled_matrix:applyScale(lp.scale_)
        end
        local nla = newNla(lp, basic_index, options, scaled_matrix)
        REQUIRE(nla:invert() == 0)
        local no_hint = -4321
        for change = 1, 12 do
            REQUIRE(nla.factor_.refactor_info_.use == false)
            local _, _, hint = nlaChange(nla, lp, basic_index, is_basic, random, no_hint)
            REQUIRE(hint == no_hint)
            checkNlaSolves(nla, lp, basic_index, random, 1e-7, (scaled and "scaled" or "unscaled") .. " update " .. change)
        end
        -- a fresh factor of the basis reached gives the same solves
        REQUIRE(nla:invert() == 0)
        checkNlaSolves(nla, lp, basic_index, random, 1e-8, "after the updates")
    end
end)

TEST_CASE("Package4a-HSimplexNla-iterate", "[highs_test_package4a]", function()
    -- The stored iterate (HSimplexNlaFreeze.cpp): putInvert keeps a copy of the invertible
    -- representation, getInvert puts it back, whatever was done to the factor in between.
    local random = Random(8)
    local options = makeOptions()
    local m = 9
    local lp = randomLp(random, m + 5, m, 0.4)
    local is_basic = chooseBasis(random, lp, 5)
    local basic_index = basicIndexOf(lp, is_basic)
    local nla = newNla(lp, basic_index, options)
    REQUIRE(nla.simplex_iterate_.valid_ == false)
    REQUIRE(nla:invert() == 0)
    nla:putInvert()
    REQUIRE(nla.simplex_iterate_.valid_ == true)
    local frozen_basic_index = vecCopy(basic_index)
    local frozen_lp_basis = basisMatrix(lp, denseOf(lp), frozen_basic_index)
    -- updates, then a new factor of another basis
    for _ = 1, 3 do nlaChange(nla, lp, basic_index, is_basic, random, 0) end
    checkNlaSolves(nla, lp, basic_index, random, 1e-8, "after updates")
    REQUIRE(nla:invert() == 0)
    checkNlaSolves(nla, lp, basic_index, random, 1e-8, "new factor")
    local b = randomRhs(random, m)
    local x = hvectorOf(b, m)
    nla:ftran(x, 1)
    REQUIRE(residual(frozen_lp_basis, m, x.array, b) > 1e-3)
    -- back to the stored iterate
    for i = 0, m - 1 do basic_index[i] = frozen_basic_index[i] end
    nla:getInvert()
    checkNlaSolves(nla, lp, basic_index, random, 1e-9, "stored iterate")
    -- and once more: the stored copy was not consumed
    REQUIRE(nla:invert() == 0)
    for i = 0, m - 1 do basic_index[i] = frozen_basic_index[i] end
    nla:getInvert()
    checkNlaSolves(nla, lp, basic_index, random, 1e-9, "stored iterate again")
    nla.simplex_iterate_:clear()
    REQUIRE(nla.simplex_iterate_.valid_ == false)
    REQUIRE(nla.simplex_iterate_.basis_.basicIndex_.n == 0)
    REQUIRE(nla.simplex_iterate_.dual_edge_weight_.n == 0)
    REQUIRE(nla.simplex_iterate_.invert_.l_start.n == 0)
end)

TEST_CASE("Package4a-ProductFormUpdate", "[highs_test_package4a]", function()
    -- The product form update on top of a factor: B_k = B_0 E_1 ... E_k, so FTRAN is the factor's
    -- FTRAN followed by the etas, BTRAN the etas (last first) followed by the factor's BTRAN.
    local random = Random(404)
    local options = makeOptions()
    local m = 10
    local lp = randomLp(random, m + 6, m, 0.4)
    local a = denseOf(lp)
    local is_basic = chooseBasis(random, lp, 5)
    local basic_index = basicIndexOf(lp, is_basic)
    local nla = newNla(lp, basic_index, options)
    REQUIRE(nla:invert() == 0)
    local update = nla.update_
    REQUIRE(update.valid_ == false)
    -- not set up: nothing is done
    local probe = hvectorOf(randomRhs(random, m), m)
    local before = vecCopy(probe.array)
    update:ftran(probe)
    update:btran(probe)
    REQUIRE(vecEqual(probe.array, before))
    update:setup(m, 0.5)
    REQUIRE(update.valid_ == true)
    REQUIRE(update.num_row_ == m)
    REQUIRE(update.update_count_ == 0)
    REQUIRE(update.start_.n == 1 and update.start_[0] == 0)

    local current = vecCopy(basic_index) -- the factor keeps basic_index as it was at INVERT
    local function ftran(b)
        local x = hvectorOf(b, m)
        nla:ftran(x, 1)
        update:ftran(x)
        return x
    end
    local function btran(b)
        local y = hvectorOf(b, m)
        update:btran(y)
        nla:btran(y, 1)
        return y
    end
    local function checkSolves(label)
        local B = basisMatrix(lp, a, current)
        for _ = 1, 2 do
            local b = randomRhs(random, m)
            local x = ftran(b)
            REQUIRE(residual(B, m, x.array, b) <= 1e-8, label .. ": FTRAN")
            -- the index list holds every nonzero
            local listed = {}
            for k = 0, x.count - 1 do listed[x.index[k]] = true end
            for i = 0, m - 1 do REQUIRE(x.array[i] == 0 or listed[i], label .. ": index list") end
            for i = 0, m + 6399 do REQUIRE(x.cwork[i] == false) end
            local y = btran(b)
            REQUIRE(residual(transposeOf(B, m), m, y.array, b) <= 1e-8, label .. ": BTRAN")
        end
    end
    checkSolves("no update")
    local num_update = 0
    for _ = 1, 400 do
        if num_update == 8 then break end
        local q = random.integer(lp.num_col_ + m)
        if not is_basic[q] then
            local aq = ftran(columnOf(lp, a, q))
            local largest, p = 0, -1
            for i = 0, m - 1 do
                if abs(aq.array[i]) > largest then largest, p = abs(aq.array[i]), i end
            end
            if largest > 0.1 then
                -- through the NLA: with a valid product form the factor is not updated
                local hint = nla:update(aq, nil, p, -1)
                REQUIRE(hint == H.kRebuildReasonNo)
                num_update = num_update + 1
                REQUIRE(update.update_count_ == num_update)
                REQUIRE(update.pivot_index_[num_update - 1] == p)
                REQUIRE(update.pivot_value_[num_update - 1] == aq.array[p])
                REQUIRE(update.start_.n == num_update + 1)
                is_basic[current[p]] = nil
                is_basic[q] = true
                current[p] = q
                checkSolves("update " .. num_update)
            end
        end
    end
    REQUIRE(num_update == 8)
    -- a tiny pivot is refused, and so is an update beyond the limit of 50
    local aq = hvectorOf(randomRhs(random, m), m)
    aq.array[2] = 1e-9
    REQUIRE(update:update(aq, 2) == H.kRebuildReasonPossiblySingularBasis)
    REQUIRE(update.update_count_ == 8)
    aq.array[2] = 1
    for _ = 9, 50 do REQUIRE(update:update(aq, 2) == H.kRebuildReasonNo) end
    REQUIRE(update:update(aq, 2) == H.kRebuildReasonUpdateLimitReached)
    REQUIRE(update.update_count_ == 50)
    update:clear()
    REQUIRE(update.valid_ == false)
    REQUIRE(update.num_row_ == 0)
    REQUIRE(update.update_count_ == 0)
    REQUIRE(update.pivot_index_.n == 0 and update.pivot_value_.n == 0)
    REQUIRE(update.start_.n == 0 and update.index_.n == 0 and update.value_.n == 0)
end)

TEST_CASE("Package4a-HSimplexNla-debug", "[highs_test_package4a]", function()
    local random = Random(55)
    local options = makeOptions()
    local m = 7
    local lp = randomLp(random, m + 4, m, 0.45)
    local is_basic = chooseBasis(random, lp, 4)
    local basic_index = basicIndexOf(lp, is_basic)
    local nla = newNla(lp, basic_index, options)
    REQUIRE(nla:invert() == 0)
    -- nothing is checked at the default level of debugging
    REQUIRE(nla:debugCheckData("test") == HighsDebugStatus.kOk)
    REQUIRE(nla:debugCheckInvert("test") == HighsDebugStatus.kNotChecked)
    REQUIRE(nla:debugCheckInvert("test", H.kHighsDebugLevelCheap) == HighsDebugStatus.kNotChecked)
    -- a level passed in overrules the option
    REQUIRE(nla:debugCheckInvert("test", H.kHighsDebugLevelCostly) == HighsDebugStatus.kOk)
    REQUIRE(nla:debugCheckInvert("test", H.kHighsDebugLevelExpensive) == HighsDebugStatus.kOk)
    options.highs_debug_level = H.kHighsDebugLevelExpensive
    REQUIRE(nla:debugCheckInvert("test") == HighsDebugStatus.kOk)
    REQUIRE(nla:debugCheckInvert("test", H.kHighsDebugLevelCheap) == HighsDebugStatus.kNotChecked)
    REQUIRE(nla:debugCheckData("test") == HighsDebugStatus.kOk)
    -- the factor of one basis does not invert another
    local keep = basic_index[0]
    for iVar = 0, lp.num_col_ + m - 1 do
        if not is_basic[iVar] then
            basic_index[0] = iVar
            break
        end
    end
    REQUIRE(nla:debugCheckInvert("wrong basis") == HighsDebugStatus.kError)
    REQUIRE(nla:debugCheckInvert("wrong basis", H.kHighsDebugLevelCostly) == HighsDebugStatus.kError)
    basic_index[0] = keep
    REQUIRE(nla:debugCheckInvert("right basis") == HighsDebugStatus.kOk)
    -- the residual of a solve
    local B = basisMatrix(lp, denseOf(lp), basic_index)
    local b = randomRhs(random, m)
    local x = hvectorOf(b, m)
    nla:ftran(x, 1)
    local rhs = hvectorOf(b, m)
    REQUIRE(nla:debugInvertResidualError(false, x, rhs) <= 1e-9)
    local wrong = hvectorOf(b, m)
    rhs = hvectorOf(b, m)
    local expected = residual(B, m, wrong.array, b)
    REQUIRE(Approx(nla:debugInvertResidualError(false, wrong, rhs), expected, 1e-12))
    local y = hvectorOf(b, m)
    nla:btran(y, 1)
    rhs = hvectorOf(b, m)
    REQUIRE(nla:debugInvertResidualError(true, y, rhs) <= 1e-9)
    -- the status for the size of the errors: only the residual decides it
    REQUIRE(nla:debugReportInvertSolutionError("test", false, 0, 0, false) == HighsDebugStatus.kOk)
    REQUIRE(nla:debugReportInvertSolutionError("test", false, 1, 1e-9, false) == HighsDebugStatus.kOk)
    REQUIRE(nla:debugReportInvertSolutionError("test", true, 0, 1e-7, false) == HighsDebugStatus.kWarning)
    REQUIRE(nla:debugReportInvertSolutionError("test", true, 0, 1e-3, false) == HighsDebugStatus.kError)

    -- debugCheckData: the factor must hold the LP's matrix, or the scaled matrix of an LP with scaling
    local other = lp.a_matrix_:copy()
    nla.factor_:setupMatrix(other)
    REQUIRE(nla:debugCheckData("copy of the matrix") == HighsDebugStatus.kLogicalError)
    nla.factor_:setupMatrix(lp.a_matrix_)
    REQUIRE(nla:debugCheckData("the matrix") == HighsDebugStatus.kOk)
    setRandomScale(random, lp)
    local scaled_matrix = lp.a_matrix_:copy()
    scaled_matrix:applyScale(lp.scale_)
    nla:setPointers(lp, scaled_matrix)
    REQUIRE(nla:debugCheckData("scaled matrix") == HighsDebugStatus.kOk)
    scaled_matrix.value_[0] = scaled_matrix.value_[0] * 2
    REQUIRE(nla:debugCheckData("wrong value") == HighsDebugStatus.kLogicalError)
    scaled_matrix.value_[0] = scaled_matrix.value_[0] / 2
    local row = scaled_matrix.index_[1]
    scaled_matrix.index_[1] = (row + 1) % m
    REQUIRE(nla:debugCheckData("wrong index") == HighsDebugStatus.kLogicalError)
    scaled_matrix.index_[1] = row
    scaled_matrix.start_[1] = scaled_matrix.start_[1] + 1
    REQUIRE(nla:debugCheckData("wrong start") == HighsDebugStatus.kLogicalError)
end)

-- ---------------------------------------------------------------------------------------------
-- HEkk: the LP, the basis and the work arrays
-- ---------------------------------------------------------------------------------------------

local function isPermutation(v, n)
    if v.n ~= n then return false end
    local seen = {}
    for i = 0, n - 1 do
        local entry = v[i]
        if entry ~= floor(entry) or entry < 0 or entry >= n or seen[entry] then return false end
        seen[entry] = true
    end
    return true
end

-- The hash of a set of basic variables, as HEkk keeps it for its basis.
local function hashOfBasis(basic_index, m)
    local hi, lo = 0, 0
    for k = 0, m - 1 do hi, lo = H.HighsHashHelpers.sparse_combine(hi, lo, basic_index[k]) end
    return hi, lo
end

local function hashIs(ekk)
    local hi, lo = hashOfBasis(ekk.basis_.basicIndex_, ekk.lp_.num_row_)
    return ekk.basis_.hash.hi == hi and ekk.basis_.hash.lo == lo
end

TEST_CASE("Package4a-HEkk-moveLp", "[highs_test_package4a]", function()
    local random = Random(1)
    local ekk = H.HEkk.new()
    REQUIRE(ekk.callback_ == nil)
    REQUIRE(ekk.options_ == nil)
    REQUIRE(ekk.timer_ == nil)
    REQUIRE(ekk.lp_name_ == "")
    REQUIRE(ekk.model_status_ == HighsModelStatus.kNotset)
    REQUIRE(ekk.simplex_in_scaled_space_ == false)
    REQUIRE(ekk.cost_scale_ == 1)
    REQUIRE(ekk.cost_perturbation_base_ == 0)
    REQUIRE(ekk.cost_perturbation_max_abs_cost_ == 0)
    REQUIRE(ekk.iteration_count_ == 0)
    REQUIRE(ekk.dual_simplex_cleanup_level_ == 0)
    REQUIRE(ekk.dual_simplex_phase1_cleanup_level_ == 0)
    REQUIRE(ekk.previous_iteration_cycling_detected == -H.kHighsIInf)
    REQUIRE(ekk.solve_bailout_ == false)
    REQUIRE(ekk.called_return_from_solve_ == false)
    REQUIRE(ekk.exit_algorithm_ == SimplexAlgorithm.kNone)
    REQUIRE(ekk.return_primal_solution_status_ == 0)
    REQUIRE(ekk.return_dual_solution_status_ == 0)
    REQUIRE(ekk.original_num_col_ == 0)
    REQUIRE(ekk.build_synthetic_tick_ == 0)
    REQUIRE(ekk.total_synthetic_tick_ == 0)
    REQUIRE(ekk.debug_solve_call_num_ == 0)
    REQUIRE(ekk.lp_.num_col_ == 0)
    REQUIRE(ekk.dual_edge_weight_.n == 0)
    REQUIRE(ekk.scattered_dual_edge_weight_.n == 0)
    REQUIRE(ekk.bad_basis_change_.n == 0)
    REQUIRE(ekk.proof_index_.n == 0 and ekk.proof_value_.n == 0)
    REQUIRE(ekk.dual_ray_record_.value.n == 0)
    REQUIRE(ekk.primal_ray_record_.value.n == 0)
    REQUIRE(ekk.status_.has_basis == false)
    REQUIRE(ekk.simplex_stats_.valid == false)
    REQUIRE(ekk.simplex_nla_.factor_ ~= nil)
    REQUIRE(ekk.analysis_ ~= nil)
    REQUIRE(ekk.hot_start_.valid == false)

    local lp = randomLp(random, 6, 4, 0.5)
    local col_cost, matrix = lp.col_cost_, lp.a_matrix_
    local options = makeOptions()
    options.random_seed = 3
    local callback = {}
    local timer = {}
    local solver_object = { lp_ = lp, options_ = options, callback_ = callback, timer_ = timer }
    ekk:moveLp(solver_object)
    -- the LP is in the HEkk, and marked as moved where it came from
    REQUIRE(lp.is_moved_ == true)
    REQUIRE(not rawequal(ekk.lp_, lp)) -- (== on an LP compares its data)
    REQUIRE(ekk.lp_.is_moved_ == false)
    REQUIRE(ekk.lp_.num_col_ == 6)
    REQUIRE(ekk.lp_.num_row_ == 4)
    REQUIRE(ekk.lp_.col_cost_ == col_cost)
    REQUIRE(rawequal(ekk.lp_.a_matrix_, matrix))
    REQUIRE(ekk.simplex_in_scaled_space_ == false)
    REQUIRE(ekk.options_ == options)
    REQUIRE(ekk.callback_ == callback)
    REQUIRE(ekk.timer_ == timer)
    REQUIRE(ekk.analysis_.timer_ == timer)
    REQUIRE(ekk.status_.initialised_for_new_lp == true)
    REQUIRE(ekk.status_.has_ar_matrix == false)
    REQUIRE(ekk.status_.has_basis == false)
    -- the options are copied
    local info = ekk.info_
    REQUIRE(info.dual_edge_weight_strategy == options.simplex_dual_edge_weight_strategy)
    REQUIRE(info.price_strategy == options.simplex_price_strategy)
    REQUIRE(info.dual_simplex_cost_perturbation_multiplier == 1)
    REQUIRE(info.primal_simplex_bound_perturbation_multiplier == 1)
    REQUIRE(info.factor_pivot_threshold == options.factor_pivot_threshold)
    REQUIRE(info.update_limit == 5000)
    REQUIRE(info.store_squared_primal_infeasibility == true)
    REQUIRE(info.dual_col_density == 1)
    REQUIRE(info.col_aq_density == 0)
    REQUIRE(info.allow_dual_steepest_edge_to_devex_switch == true)
    REQUIRE(info.dual_steepest_edge_weight_log_error_threshold == 10)
    -- the random vectors
    REQUIRE(isPermutation(info.numColPermutation_, 6))
    REQUIRE(isPermutation(info.numTotPermutation_, 10))
    REQUIRE(info.numTotRandomValue_.n == 10)
    for i = 0, 9 do REQUIRE(info.numTotRandomValue_[i] > 0 and info.numTotRandomValue_[i] < 1) end
    -- they are those of HighsRandom from the seed of the options, drawn in HiGHS's order
    local generator = H.HighsRandom.new(3)
    local col_permutation = vec(0, 1, 2, 3, 4, 5)
    generator:shuffle(col_permutation, 6)
    local tot_permutation = vec(0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
    generator:shuffle(tot_permutation, 10)
    REQUIRE(vecEqual(info.numColPermutation_, col_permutation))
    REQUIRE(vecEqual(info.numTotPermutation_, tot_permutation))
    for i = 0, 9 do REQUIRE(info.numTotRandomValue_[i] == generator:fraction()) end

    -- back to where it came from
    lp:moveBackLpAndUnapplyScaling(ekk.lp_)
    REQUIRE(lp.is_moved_ == false)
    REQUIRE(lp.col_cost_ == col_cost)
    -- moved in again: HEkk is not initialised a second time
    local values = vecCopy(info.numTotRandomValue_)
    options.random_seed = 4
    ekk:moveLp(solver_object)
    REQUIRE(vecEqual(info.numTotRandomValue_, values))
    REQUIRE(ekk.info_ == info)

    -- a scaled LP: the simplex algorithm works in the scaled space
    local lp2 = randomLp(random, 6, 4, 0.5)
    setRandomScale(random, lp2)
    lp2:applyScale()
    local ekk2 = newEkk(lp2)
    REQUIRE(ekk2.simplex_in_scaled_space_ == true)
    REQUIRE(rawequal(ekk2:getScaledAMatrixPointer(), ekk2.lp_.a_matrix_))
    -- an unscaled LP with scale factors: the factor needs a scaled copy of the matrix
    local lp3 = randomLp(random, 6, 4, 0.5)
    setRandomScale(random, lp3)
    local ekk3 = newEkk(lp3)
    REQUIRE(ekk3.simplex_in_scaled_space_ == false)
    local scaled = ekk3:getScaledAMatrixPointer()
    REQUIRE(rawequal(scaled, ekk3.scaled_a_matrix_))
    local expected = lp3.a_matrix_:copy()
    expected:applyScale(lp3.scale_)
    REQUIRE(scaled:equal(expected))
    -- an LP without scale factors
    local ekk4 = newEkk(randomLp(random, 6, 4, 0.5))
    REQUIRE(rawequal(ekk4:getScaledAMatrixPointer(), ekk4.lp_.a_matrix_))
end)

-- An LP with a column and a row for every case that the rules for nonbasic variables tell apart.
local function boundKindsLp(sense)
    --        lower only, upper only, boxed nearer lower, boxed nearer upper, fixed, free, boxed symmetric
    local col_lower = { 0, -inf, -1, -5, 2, -inf, -3 }
    local col_upper = { inf, 3, 4, 2, 2, inf, 3 }
    local cost = { 1, -2, 3, 0.5, 4, -1, 0 }
    --        upper only, lower only, boxed, equality, free
    local row_lower = { -inf, 2, -4, 3, -inf }
    local row_upper = { 6, inf, 1, 3, inf }
    local d = {
        [0] = { [0] = 1, 2, 0, -1, 0, 3, 1 },
        { [0] = 0, 1, -2, 0, 4, 0, 0 },
        { [0] = 2, 0, 1, 1, 0, -1, 0 },
        { [0] = 0, -3, 0, 2, 1, 0, 5 },
        { [0] = 1, 0, 0, 0, -1, 2, 0 },
    }
    return lpFromDense(d, 5, 7, cost, col_lower, col_upper, row_lower, row_upper, sense, 2.5)
end

-- The checks of the simplex data against the dense calculation.
local function checkAgainstDense(ekk, tolerance, label)
    label = label or ""
    local lp, basis, info = ekk.lp_, ekk.basis_, ekk.info_
    local m, n = lp.num_row_, lp.num_col_
    local value, dual = denseSimplex(ekk)
    for k = 0, m - 1 do
        REQUIRE(abs(info.baseValue_[k] - value[k]) <= tolerance * max(1, abs(value[k])), label .. " basic value")
        REQUIRE(info.baseLower_[k] == info.workLower_[basis.basicIndex_[k]], label .. " baseLower")
        REQUIRE(info.baseUpper_[k] == info.workUpper_[basis.basicIndex_[k]], label .. " baseUpper")
    end
    for iVar = 0, n + m - 1 do
        REQUIRE(abs(info.workDual_[iVar] - dual[iVar]) <= tolerance * max(1, abs(dual[iVar])), label .. " dual")
    end
end

local function checkInfeasibilities(ekk, label)
    label = label or ""
    local info = ekk.info_
    local primal, dual = denseInfeasibilities(ekk, ekk.options_.primal_feasibility_tolerance,
        ekk.options_.dual_feasibility_tolerance)
    REQUIRE(info.num_primal_infeasibilities == primal.num, label .. " num primal")
    REQUIRE(info.max_primal_infeasibility == primal.max, label .. " max primal")
    REQUIRE(Approx(info.sum_primal_infeasibilities, primal.sum, 1e-13, 1e-13), label .. " sum primal")
    REQUIRE(info.num_dual_infeasibilities == dual.num, label .. " num dual")
    REQUIRE(info.max_dual_infeasibility == dual.max, label .. " max dual")
    REQUIRE(Approx(info.sum_dual_infeasibilities, dual.sum, 1e-13, 1e-13), label .. " sum dual")
end

local function checkObjectives(ekk, label)
    label = label or ""
    local lp, basis, info = ekk.lp_, ekk.basis_, ekk.info_
    local m, n = lp.num_row_, lp.num_col_
    local x = {}
    for iVar = 0, n + m - 1 do x[iVar] = info.workValue_[iVar] end
    for k = 0, m - 1 do x[basis.basicIndex_[k]] = info.baseValue_[k] end
    local primal = 0
    for j = 0, n - 1 do primal = primal + lp.col_cost_[j] * x[j] end
    primal = primal * ekk.cost_scale_ + lp.offset_
    local dual = 0
    for iVar = 0, n + m - 1 do
        if basis.nonbasicFlag_[iVar] ~= 0 then dual = dual + info.workValue_[iVar] * info.workDual_[iVar] end
    end
    dual = dual * ekk.cost_scale_ + lp.sense_ * lp.offset_
    REQUIRE(Approx(info.primal_objective_value, primal, 1e-12, 1e-12), label .. " primal objective")
    REQUIRE(Approx(info.dual_objective_value, dual, 1e-12, 1e-12), label .. " dual objective")
    REQUIRE(ekk.status_.has_primal_objective_value)
    REQUIRE(ekk.status_.has_dual_objective_value)
end

-- The work arrays must be the LP's data in simplex form.
local function checkWorkArrays(ekk)
    local lp, basis, info = ekk.lp_, ekk.basis_, ekk.info_
    local m, n = lp.num_row_, lp.num_col_
    for _, name in ipairs({ "workCost_", "workDual_", "workShift_", "workLower_", "workUpper_", "workRange_",
        "workValue_", "workLowerShift_", "workUpperShift_", "devex_index_" }) do
        REQUIRE(info[name].n == n + m, name)
    end
    REQUIRE(info.baseLower_.n == m and info.baseUpper_.n == m and info.baseValue_.n == m)
    for j = 0, n - 1 do
        REQUIRE(info.workCost_[j] == lp.sense_ * lp.col_cost_[j])
        REQUIRE(info.workLower_[j] == lp.col_lower_[j])
        REQUIRE(info.workUpper_[j] == lp.col_upper_[j])
    end
    for i = 0, m - 1 do
        REQUIRE(info.workCost_[n + i] == 0)
        REQUIRE(info.workLower_[n + i] == -lp.row_upper_[i])
        REQUIRE(info.workUpper_[n + i] == -lp.row_lower_[i])
    end
    for iVar = 0, n + m - 1 do
        local lower, upper = info.workLower_[iVar], info.workUpper_[iVar]
        REQUIRE(info.workShift_[iVar] == 0)
        REQUIRE(info.workLowerShift_[iVar] == 0)
        REQUIRE(info.workUpperShift_[iVar] == 0)
        REQUIRE(info.workRange_[iVar] == upper - lower)
        local move = basis.nonbasicMove_[iVar]
        if basis.nonbasicFlag_[iVar] == 0 then
            REQUIRE(move == 0)
        else
            local value = info.workValue_[iVar]
            if lower == upper then
                REQUIRE(move == 0 and value == lower)
            elseif lower > -inf and upper < inf then
                REQUIRE((move == 1 and value == lower) or (move == -1 and value == upper))
            elseif lower > -inf then
                REQUIRE(move == 1 and value == lower)
            elseif upper < inf then
                REQUIRE(move == -1 and value == upper)
            else
                REQUIRE(move == 0 and value == 0)
            end
        end
    end
end

TEST_CASE("Package4a-HEkk-logical-basis", "[highs_test_package4a]", function()
    for _, sense in ipairs({ H.ObjSense.kMinimize, H.ObjSense.kMaximize }) do
        local lp = boundKindsLp(sense)
        local ekk = newEkk(lp)
        REQUIRE(ekk:setBasis() == HighsStatus.kOk)
        local basis = ekk.basis_
        REQUIRE(ekk.status_.has_basis)
        REQUIRE(ekk.info_.num_basic_logicals == 5)
        REQUIRE(basis.debug_origin_name == "HEkk::setBasis - logical")
        REQUIRE(vecEqual(basis.basicIndex_, vec(7, 8, 9, 10, 11)))
        REQUIRE(vecEqual(basis.nonbasicFlag_, vec(1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0)))
        -- lower only: up; upper only: down; boxed: from the bound nearer to zero (the upper one in a tie);
        -- fixed and free: no move
        REQUIRE(vecEqual(basis.nonbasicMove_, vec(1, -1, 1, -1, 0, 0, -1, 0, 0, 0, 0, 0)))
        REQUIRE(hashIs(ekk))
        REQUIRE(ekk:logicalBasis())

        ekk:initialiseForSolve()
        local status, info = ekk.status_, ekk.info_
        REQUIRE(status.has_basis)
        REQUIRE(status.has_nla)
        REQUIRE(status.has_invert)
        REQUIRE(status.has_fresh_invert)
        REQUIRE(status.has_ar_matrix)
        REQUIRE(status.initialised_for_solve)
        REQUIRE(rawequal(ekk.simplex_nla_.lp_, ekk.lp_))
        REQUIRE(ekk.simplex_nla_.basic_index_ == basis.basicIndex_)
        REQUIRE(ekk.simplex_nla_.factor_.basic_index == basis.basicIndex_)
        REQUIRE(ekk.simplex_nla_.factor_.a_start == ekk.lp_.a_matrix_.start_)
        REQUIRE(info.update_count == 0)
        REQUIRE(ekk.simplex_stats_.num_invert == 1)
        REQUIRE(ekk.hot_start_.valid)
        REQUIRE(vecEqual(ekk.hot_start_.nonbasicMove, basis.nonbasicMove_))
        REQUIRE(ekk.build_synthetic_tick_ == ekk.simplex_nla_.build_synthetic_tick_)
        REQUIRE(ekk.total_synthetic_tick_ == 0)
        checkWorkArrays(ekk)
        REQUIRE(info.costs_perturbed == false and info.costs_shifted == false)
        REQUIRE(info.bounds_perturbed == false and info.bounds_shifted == false)
        -- the nonbasic columns are where the logical basis put them
        REQUIRE(info.workValue_[0] == 0)
        REQUIRE(info.workValue_[1] == 3)
        REQUIRE(info.workValue_[2] == -1)
        REQUIRE(info.workValue_[3] == 2)
        REQUIRE(info.workValue_[4] == 2)
        REQUIRE(info.workValue_[5] == 0)
        REQUIRE(info.workValue_[6] == 3)
        -- with the logical basis the basic variables are minus the row activities and the duals the costs
        local x = { [0] = 0, 3, -1, 2, 2, 0, 3 }
        local a = denseOf(ekk.lp_)
        for i = 0, 4 do
            local activity = 0
            for j = 0, 6 do activity = activity + a[i][j] * x[j] end
            REQUIRE(info.baseValue_[i] == -activity)
        end
        for j = 0, 6 do REQUIRE(info.workDual_[j] == sense * lp.col_cost_[j]) end
        checkAgainstDense(ekk, 1e-12)
        checkInfeasibilities(ekk)
        checkObjectives(ekk)
        REQUIRE(info.num_primal_infeasibilities > 0)
        REQUIRE(ekk.model_status_ == HighsModelStatus.kNotset)
        -- the basis is recorded as visited
        REQUIRE(ekk.visited_basis_:size() == 1)
        REQUIRE(ekk.visited_basis_:find(basis.hash) ~= nil)
        -- the partitioned row-wise matrix has the nonbasic columns first in each row
        REQUIRE(ekk.ar_matrix_.format_ == H.MatrixFormat.kRowwisePartitioned)
        REQUIRE(ekk.ar_matrix_:debugPartitionOk(basis.nonbasicFlag_))
        -- the solution and the basis in HiGHS's form
        local solution = ekk:getSolution()
        REQUIRE(solution.value_valid and solution.dual_valid)
        for j = 0, 6 do
            REQUIRE(solution.col_value[j] == x[j])
            REQUIRE(solution.col_dual[j] == lp.col_cost_[j])
        end
        for i = 0, 4 do
            REQUIRE(solution.row_value[i] == -info.baseValue_[i])
            REQUIRE(solution.row_dual[i] == 0)
        end
        local highs_basis = ekk:getHighsBasis(ekk.lp_)
        REQUIRE(highs_basis.valid == true)
        REQUIRE(highs_basis.alien == false)
        REQUIRE(highs_basis.useful == true)
        REQUIRE(highs_basis.was_alien == false)
        REQUIRE(highs_basis.debug_origin_name == "HEkk::setBasis - logical")
        local kLower, kUpper, kZero, kBasic = HighsBasisStatus.kLower, HighsBasisStatus.kUpper,
            HighsBasisStatus.kZero, HighsBasisStatus.kBasic
        -- the fixed column is "at lower" if its dual is not negative, else "at upper"
        local fixed_status = (lp.col_cost_[4] >= 0) and kLower or kUpper
        REQUIRE(vecEqual(highs_basis.col_status, vec(kLower, kUpper, kLower, kUpper, fixed_status, kZero, kUpper)))
        REQUIRE(vecEqual(highs_basis.row_status, vec(kBasic, kBasic, kBasic, kBasic, kBasic)))
    end
end)

TEST_CASE("Package4a-HEkk-given-basis", "[highs_test_package4a]", function()
    local random = Random(4242)
    for trial = 1, 12 do
        local m = 4 + (trial % 5) * 2
        local n = m + 3 + (trial % 3)
        local sense = (trial % 2 == 0) and H.ObjSense.kMaximize or H.ObjSense.kMinimize
        local lp = randomLp(random, n, m, 0.4, sense)
        local is_basic = chooseBasis(random, lp, floor(m / 2) + (trial % 2))
        local highs_basis = highsBasisFor(lp, is_basic, random)
        highs_basis.debug_id = 17
        highs_basis.debug_update_count = 5
        local ekk = newEkk(lp)
        REQUIRE(ekk:setBasis(highs_basis) == HighsStatus.kOk)
        local basis = ekk.basis_
        REQUIRE(ekk.status_.has_basis)
        REQUIRE(basis.debug_id == 17)
        REQUIRE(basis.debug_update_count == 5)
        REQUIRE(basis.debug_origin_name == "TestPackage4a")
        -- the basic variables in order: columns, then rows
        REQUIRE(vecEqual(basis.basicIndex_, basicIndexOf(lp, is_basic)))
        REQUIRE(hashIs(ekk))
        local kLower, kUpper = HighsBasisStatus.kLower, HighsBasisStatus.kUpper
        for j = 0, n - 1 do
            local status = highs_basis.col_status[j]
            if is_basic[j] then
                REQUIRE(basis.nonbasicFlag_[j] == 0 and basis.nonbasicMove_[j] == 0)
            else
                REQUIRE(basis.nonbasicFlag_[j] == 1)
                local move = 0
                if lp.col_lower_[j] == lp.col_upper_[j] then
                    move = 0
                elseif status == kLower then
                    move = 1
                elseif status == kUpper then
                    move = -1
                end
                REQUIRE(basis.nonbasicMove_[j] == move)
            end
        end
        -- a row at its lower bound has its simplex variable at its upper bound: it can only move down
        for i = 0, m - 1 do
            local status = highs_basis.row_status[i]
            if is_basic[n + i] then
                REQUIRE(basis.nonbasicFlag_[n + i] == 0 and basis.nonbasicMove_[n + i] == 0)
            else
                REQUIRE(basis.nonbasicFlag_[n + i] == 1)
                local move = 0
                if lp.row_lower_[i] == lp.row_upper_[i] then
                    move = 0
                elseif status == kLower then
                    move = -1
                elseif status == kUpper then
                    move = 1
                end
                REQUIRE(basis.nonbasicMove_[n + i] == move)
            end
        end

        ekk:initialiseForSolve()
        REQUIRE(ekk.status_.has_invert)
        -- INVERT may reorder the basic variables, not change them
        local found = {}
        for k = 0, m - 1 do found[basis.basicIndex_[k]] = true end
        for iVar = 0, n + m - 1 do REQUIRE((found[iVar] or false) == (is_basic[iVar] or false)) end
        checkWorkArrays(ekk)
        checkAgainstDense(ekk, 1e-9, "trial " .. trial)
        checkInfeasibilities(ekk, "trial " .. trial)
        checkObjectives(ekk, "trial " .. trial)
        local optimal = ekk.info_.num_primal_infeasibilities == 0 and ekk.info_.num_dual_infeasibilities == 0
        REQUIRE(ekk.model_status_ == (optimal and HighsModelStatus.kOptimal or HighsModelStatus.kNotset))
        REQUIRE(ekk:logicalBasis() == false)

        -- the solution: the row values are the row activities of the column values
        local solution = ekk:getSolution()
        local a = denseOf(ekk.lp_)
        for i = 0, m - 1 do
            local activity = 0
            for j = 0, n - 1 do activity = activity + a[i][j] * solution.col_value[j] end
            REQUIRE(abs(solution.row_value[i] - activity) <= 1e-9 * max(1, abs(activity)))
        end
        -- and the duals satisfy  c - A' y = z  with y the row duals, z the column duals
        for j = 0, n - 1 do
            local sum = lp.col_cost_[j]
            for i = 0, m - 1 do sum = sum - a[i][j] * solution.row_dual[i] end
            REQUIRE(abs(sum - solution.col_dual[j]) <= 1e-9 * max(1, abs(sum)))
        end
        for k = 0, m - 1 do REQUIRE(ekk.info_.workDual_[basis.basicIndex_[k]] == 0) end

        -- the basis given comes back
        local back = ekk:getHighsBasis(ekk.lp_)
        REQUIRE(back.valid and not back.alien and back.useful and not back.was_alien)
        REQUIRE(back.debug_origin_name == "TestPackage4a")
        for j = 0, n - 1 do
            if lp.col_lower_[j] == lp.col_upper_[j] and not is_basic[j] then
                local wanted = (sense * ekk.info_.workDual_[j] >= 0) and kLower or kUpper
                REQUIRE(back.col_status[j] == wanted)
            else
                REQUIRE(back.col_status[j] == highs_basis.col_status[j])
            end
        end
        for i = 0, m - 1 do
            if lp.row_lower_[i] == lp.row_upper_[i] and not is_basic[n + i] then
                local wanted = (sense * ekk.info_.workDual_[n + i] >= 0) and kLower or kUpper
                REQUIRE(back.row_status[i] == wanted)
            else
                REQUIRE(back.row_status[i] == highs_basis.row_status[i])
            end
        end
    end

    -- a basis that is not one is refused when the debugging level asks for the check
    local lp = randomLp(random, 6, 4, 0.5)
    local options = makeOptions()
    options.highs_debug_level = H.kHighsDebugLevelCheap
    local ekk = newEkk(lp, options)
    local bad = highsBasisFor(lp, { [6] = true, [7] = true, [8] = true, [9] = true })
    bad.row_status[0] = HighsBasisStatus.kLower -- too few basic variables
    REQUIRE(ekk:setBasis(bad) == HighsStatus.kError)
    bad.row_status[0] = HighsBasisStatus.kBasic
    REQUIRE(ekk:setBasis(bad) == HighsStatus.kOk)
end)

TEST_CASE("Package4a-HEkk-cost-perturbation", "[highs_test_package4a]", function()
    local kDual, kPrimal = SimplexAlgorithm.kDual, SimplexAlgorithm.kPrimal
    -- What HEkk::initialiseCost must make of the costs, from the rule for each kind of bound.
    local function expectedCosts(ekk, multiplier)
        local lp, info = ekk.lp_, ekk.info_
        local m, n = lp.num_row_, lp.num_col_
        local largest, any = 0, false
        for j = 0, n - 1 do
            local c = abs(lp.col_cost_[j])
            if c ~= 0 then any = true end
            largest = max(largest, c)
        end
        if not any then largest = 1 end
        if largest > 100 then largest = sqrt(sqrt(largest)) end
        local boxed = 0
        for iVar = 0, n + m - 1 do
            if info.workRange_[iVar] < 1e30 then boxed = boxed + 1 end
        end
        if boxed / (n + m) < 0.01 then largest = min(largest, 1) end
        local base = multiplier * 5e-7 * largest
        local cost = {}
        for j = 0, n - 1 do
            local c = lp.sense_ * lp.col_cost_[j]
            local lower, upper = lp.col_lower_[j], lp.col_upper_[j]
            local xpert = (1 + info.numTotRandomValue_[j]) * (abs(c) + 1) * base
            if lower == -inf and upper == inf then
                cost[j] = c
            elseif upper == inf then
                cost[j] = c + xpert
            elseif lower == -inf then
                cost[j] = c - xpert
            elseif lower ~= upper then
                cost[j] = c + ((c >= 0) and xpert or -xpert)
            else
                cost[j] = c
            end
        end
        local row_base = multiplier * 1e-12
        for i = 0, m - 1 do cost[n + i] = (0.5 - info.numTotRandomValue_[n + i]) * row_base end
        return cost, base, largest
    end

    for _, sense in ipairs({ H.ObjSense.kMinimize, H.ObjSense.kMaximize }) do
        local lp = boundKindsLp(sense)
        local ekk = prepare(lp)
        local info = ekk.info_
        local n, m = 7, 5
        local plain = vecCopy(info.workCost_)

        -- no perturbation unless it is asked for, and none for the primal simplex
        ekk:initialiseCost(kDual, H.kSolvePhase2)
        REQUIRE(vecEqual(info.workCost_, plain) and not info.costs_perturbed)
        ekk:initialiseCost(kDual, H.kSolvePhase2, false)
        REQUIRE(vecEqual(info.workCost_, plain) and not info.costs_perturbed)
        ekk:initialiseCost(kPrimal, H.kSolvePhase2, true)
        REQUIRE(vecEqual(info.workCost_, plain) and not info.costs_perturbed)
        info.dual_simplex_cost_perturbation_multiplier = 0
        ekk:initialiseCost(kDual, H.kSolvePhase2, true)
        REQUIRE(vecEqual(info.workCost_, plain) and not info.costs_perturbed)

        for _, multiplier in ipairs({ 1, 4 }) do
            info.dual_simplex_cost_perturbation_multiplier = multiplier
            info.costs_shifted = true
            ekk.analysis_.net_num_single_cost_shift = 9
            ekk:initialiseCost(kDual, H.kSolvePhase2, true)
            REQUIRE(info.costs_perturbed == true)
            REQUIRE(info.costs_shifted == false)
            REQUIRE(ekk.analysis_.net_num_single_cost_shift == 0)
            local cost, base, largest = expectedCosts(ekk, multiplier)
            REQUIRE(ekk.cost_perturbation_max_abs_cost_ == largest)
            REQUIRE(ekk.cost_perturbation_base_ == base)
            REQUIRE(base == multiplier * 5e-7 * 4)
            for iVar = 0, n + m - 1 do
                REQUIRE(info.workCost_[iVar] == cost[iVar])
                REQUIRE(info.workShift_[iVar] == 0)
            end
            -- what the rules mean for each kind of column
            local function change(j) return info.workCost_[j] - plain[j] end
            local function size(j) return (abs(plain[j]) + 1) * base end
            REQUIRE(change(0) > 0) -- lower only: the cost goes up
            REQUIRE(change(1) < 0) -- upper only: down
            for _, j in ipairs({ 2, 3, 6 }) do -- boxed: away from zero
                REQUIRE((plain[j] >= 0 and change(j) > 0) or (plain[j] < 0 and change(j) < 0))
            end
            REQUIRE(change(4) == 0) -- fixed: no perturbation
            REQUIRE(change(5) == 0) -- free: no perturbation
            for _, j in ipairs({ 0, 1, 2, 3, 6 }) do
                REQUIRE(abs(change(j)) >= size(j) * (1 - 1e-9) and abs(change(j)) <= 2 * size(j) * (1 + 1e-9))
            end
            for i = 0, m - 1 do REQUIRE(abs(info.workCost_[n + i]) < 0.5 * multiplier * 1e-12) end
        end
        -- and back to the costs of the LP
        ekk:initialiseCost(kDual, H.kSolvePhase2)
        REQUIRE(vecEqual(info.workCost_, plain) and not info.costs_perturbed)
    end

    -- large costs: the base is from the fourth root of the largest
    local lp = boundKindsLp()
    lp.col_cost_[2] = 10000
    local ekk = prepare(lp)
    ekk:initialiseCost(kDual, H.kSolvePhase2, true)
    REQUIRE(ekk.cost_perturbation_max_abs_cost_ == 10)
    REQUIRE(ekk.cost_perturbation_base_ == 5e-7 * 10)
    local cost = expectedCosts(ekk, 1)
    for iVar = 0, 11 do REQUIRE(ekk.info_.workCost_[iVar] == cost[iVar]) end
    -- no costs: as if the largest cost was 1
    lp = boundKindsLp()
    for j = 0, 6 do lp.col_cost_[j] = 0 end
    ekk = prepare(lp)
    ekk:initialiseCost(kDual, H.kSolvePhase2, true)
    REQUIRE(ekk.cost_perturbation_max_abs_cost_ == 1)
    REQUIRE(ekk.info_.workCost_[0] > 0 and ekk.info_.workCost_[0] <= 2 * 5e-7)
    -- hardly any boxed variable: the largest cost counts as 1 at most
    local d, costs, lower, upper = {}, {}, {}, {}
    for i = 0, 3 do
        d[i] = {}
        for j = 0, 119 do d[i][j] = ((i + j) % 7 == 0) and 1 or 0 end
    end
    for j = 1, 120 do costs[j], lower[j], upper[j] = 8, 0, inf end
    lp = lpFromDense(d, 4, 120, costs, lower, upper, { -inf, -inf, -inf, -inf }, { 9, 9, 9, 9 })
    ekk = prepare(lp)
    ekk:initialiseCost(kDual, H.kSolvePhase2, true)
    REQUIRE(ekk.cost_perturbation_max_abs_cost_ == 1)
    REQUIRE(ekk.cost_perturbation_base_ == 5e-7)
    cost = expectedCosts(ekk, 1)
    for iVar = 0, 123 do REQUIRE(ekk.info_.workCost_[iVar] == cost[iVar]) end
end)

TEST_CASE("Package4a-HEkk-bound-perturbation", "[highs_test_package4a]", function()
    local kDual, kPrimal = SimplexAlgorithm.kDual, SimplexAlgorithm.kPrimal
    local random = Random(606)
    for trial = 1, 4 do
        local lp, is_basic
        if trial == 1 then
            lp = boundKindsLp()
            is_basic = { [7] = true, [8] = true, [9] = true, [10] = true, [11] = true }
        else
            lp = randomLp(random, 11, 7, 0.4)
            is_basic = chooseBasis(random, lp, 4)
        end
        local ekk = prepare(lp, highsBasisFor(lp, is_basic, random))
        local info, basis = ekk.info_, ekk.basis_
        local total = lp.num_col_ + lp.num_row_
        local lower, upper, value = vecCopy(info.workLower_), vecCopy(info.workUpper_), vecCopy(info.workValue_)

        -- no perturbation unless it is asked for
        ekk:initialiseBound(kPrimal, H.kSolvePhase2)
        REQUIRE(vecEqual(info.workLower_, lower) and vecEqual(info.workUpper_, upper))
        REQUIRE(info.bounds_perturbed == false)
        info.primal_simplex_bound_perturbation_multiplier = 0
        ekk:initialiseBound(kPrimal, H.kSolvePhase2, true)
        REQUIRE(vecEqual(info.workLower_, lower) and vecEqual(info.workUpper_, upper))
        REQUIRE(info.bounds_perturbed == false)

        for _, multiplier in ipairs({ 1, 3 }) do
            info.primal_simplex_bound_perturbation_multiplier = multiplier
            info.bounds_shifted = true
            ekk:initialiseBound(kPrimal, H.kSolvePhase2, true)
            REQUIRE(info.bounds_perturbed == true)
            REQUIRE(info.bounds_shifted == false)
            local base = multiplier * 5e-7
            for iVar = 0, total - 1 do
                local nonbasic = basis.nonbasicFlag_[iVar] == 1
                local r = info.numTotRandomValue_[iVar]
                local l, u = lower[iVar], upper[iVar]
                if not (nonbasic and l == u) then
                    -- each finite bound is relaxed by a random part of the base, relative beyond 1
                    if l > -inf then
                        if l < -1 then
                            l = l - r * base * (-l)
                        elseif l < 1 then
                            l = l - r * base
                        else
                            l = l - r * base * l
                        end
                    end
                    if u < inf then
                        if u < -1 then
                            u = u + r * base * (-u)
                        elseif u < 1 then
                            u = u + r * base
                        else
                            u = u + r * base * u
                        end
                    end
                end
                REQUIRE(info.workLower_[iVar] == l)
                REQUIRE(info.workUpper_[iVar] == u)
                REQUIRE(info.workRange_[iVar] == u - l)
                REQUIRE(l <= lower[iVar] and u >= upper[iVar])
                if lower[iVar] > -inf then REQUIRE(lower[iVar] - l <= base * max(1, abs(lower[iVar]))) end
                if upper[iVar] < inf then REQUIRE(u - upper[iVar] <= base * max(1, abs(upper[iVar]))) end
                if nonbasic then
                    -- a nonbasic variable follows its bound
                    if basis.nonbasicMove_[iVar] > 0 then
                        REQUIRE(info.workValue_[iVar] == l)
                    elseif basis.nonbasicMove_[iVar] < 0 then
                        REQUIRE(info.workValue_[iVar] == u)
                    else
                        REQUIRE(info.workValue_[iVar] == value[iVar])
                    end
                    if lower[iVar] == upper[iVar] then REQUIRE(l == lower[iVar] and u == upper[iVar]) end
                end
            end
            for k = 0, lp.num_row_ - 1 do
                REQUIRE(info.baseLower_[k] == info.workLower_[basis.basicIndex_[k]])
                REQUIRE(info.baseUpper_[k] == info.workUpper_[basis.basicIndex_[k]])
            end
        end
        -- back to the bounds of the LP: the dual simplex in phase 2 has them as they are
        ekk:initialiseBound(kDual, H.kSolvePhase2)
        REQUIRE(vecEqual(info.workLower_, lower) and vecEqual(info.workUpper_, upper))
        REQUIRE(info.bounds_perturbed == false)

        -- the bounds of phase 1 of the dual simplex, for each kind of variable
        ekk:initialiseBound(kDual, H.kSolvePhase1)
        for iVar = 0, total - 1 do
            local l, u = lower[iVar], upper[iVar]
            local wanted_lower, wanted_upper
            if l == -inf and u == inf then
                wanted_lower, wanted_upper = -1000, 1000
            elseif l == -inf then
                wanted_lower, wanted_upper = -1, 0
            elseif u == inf then
                wanted_lower, wanted_upper = 0, 1
            else
                wanted_lower, wanted_upper = 0, 0
            end
            REQUIRE(info.workLower_[iVar] == wanted_lower)
            REQUIRE(info.workUpper_[iVar] == wanted_upper)
            REQUIRE(info.workRange_[iVar] == wanted_upper - wanted_lower)
        end
        REQUIRE(info.bounds_perturbed == false)
        -- with them, the values of the nonbasic variables
        ekk:initialiseNonbasicValueAndMove()
        for iVar = 0, total - 1 do
            if basis.nonbasicFlag_[iVar] == 1 then
                local l, u = lower[iVar], upper[iVar]
                if l == -inf and u == inf then
                    -- free: boxed in phase 1, at the bound its move says (the lower one if it had none)
                    REQUIRE(info.workValue_[iVar] == -1000 and basis.nonbasicMove_[iVar] == 1)
                elseif l == -inf then
                    REQUIRE(info.workValue_[iVar] == 0 and basis.nonbasicMove_[iVar] == -1)
                elseif u == inf then
                    REQUIRE(info.workValue_[iVar] == 0 and basis.nonbasicMove_[iVar] == 1)
                else
                    REQUIRE(info.workValue_[iVar] == 0 and basis.nonbasicMove_[iVar] == 0)
                end
            end
        end
    end
end)

TEST_CASE("Package4a-HEkk-scaled-lp", "[highs_test_package4a]", function()
    local random = Random(1717)
    for trial = 1, 6 do
        local m = 5 + trial
        local n = m + 4
        local lp = randomLp(random, n, m, 0.4)
        setRandomScale(random, lp)
        local unscaled = lp:copy()
        local is_basic = chooseBasis(random, lp, floor(m / 2) + 1)
        local highs_basis = highsBasisFor(lp, is_basic, random)

        -- The LP moved in scaled: everything is in the scaled space, and the NLA has no scaling to do
        lp:applyScale()
        local ekk, solver_object = prepare(lp, highs_basis)
        REQUIRE(ekk.simplex_in_scaled_space_ == true)
        REQUIRE(ekk.simplex_nla_.scale_ == nil)
        REQUIRE(ekk.simplex_nla_.factor_.a_start == ekk.lp_.a_matrix_.start_)
        REQUIRE(ekk:debugNlaScalingOk(ekk.lp_) == false) -- the LP has scaling, the NLA none: it is scaled itself
        checkWorkArrays(ekk)
        checkAgainstDense(ekk, 1e-8, "scaled")
        checkInfeasibilities(ekk, "scaled")
        checkObjectives(ekk, "scaled")

        -- The same LP unscaled, with its scale factors: the simplex data are in the unscaled space,
        -- the factor is of a scaled copy of the matrix
        local ekk2 = prepare(unscaled, highs_basis)
        REQUIRE(ekk2.simplex_in_scaled_space_ == false)
        REQUIRE(ekk2.simplex_nla_.scale_ == ekk2.lp_.scale_)
        REQUIRE(ekk2.simplex_nla_.factor_.a_start == ekk2.scaled_a_matrix_.start_)
        REQUIRE(ekk2:debugNlaScalingOk(ekk2.lp_) == true)
        checkWorkArrays(ekk2)
        checkAgainstDense(ekk2, 1e-8, "unscaled")
        checkInfeasibilities(ekk2, "unscaled")
        checkObjectives(ekk2, "unscaled")
        -- the objective does not depend on the scaling
        REQUIRE(Approx(ekk.info_.primal_objective_value, ekk2.info_.primal_objective_value, 1e-9, 1e-9))
        REQUIRE(Approx(ekk.info_.dual_objective_value, ekk2.info_.dual_objective_value, 1e-9, 1e-9))

        -- The scaled LP moved back and unscaled: the NLA must now scale, and the simplex data are
        -- taken to the unscaled space by unscaleSimplex
        lp:moveBackLpAndUnapplyScaling(ekk.lp_)
        REQUIRE(lp.is_scaled_ == false)
        ekk:setNlaPointersForLpAndScale(lp)
        REQUIRE(rawequal(ekk.simplex_nla_.lp_, lp))
        REQUIRE(ekk.simplex_nla_.scale_ == lp.scale_)
        REQUIRE(ekk:debugNlaScalingOk(lp) == true)
        ekk:unscaleSimplex(lp)
        REQUIRE(ekk.simplex_in_scaled_space_ == false)
        local info, info2 = ekk.info_, ekk2.info_
        -- (INVERT ordered the basic variables in the same way for both: the scaled matrices are the same)
        REQUIRE(vecEqual(ekk.basis_.basicIndex_, ekk2.basis_.basicIndex_))
        for iVar = 0, n + m - 1 do
            for _, name in ipairs({ "workCost_", "workDual_", "workLower_", "workUpper_", "workRange_", "workValue_" }) do
                local x, y = info[name][iVar], info2[name][iVar]
                REQUIRE(x == y or abs(x - y) <= 1e-8 * max(1, abs(y)), name)
            end
        end
        for k = 0, m - 1 do
            for _, name in ipairs({ "baseLower_", "baseUpper_", "baseValue_" }) do
                local x, y = info[name][k], info2[name][k]
                REQUIRE(x == y or abs(x - y) <= 1e-8 * max(1, abs(y)), name)
            end
        end
        -- a second call does nothing
        local value = vecCopy(info.baseValue_)
        ekk:unscaleSimplex(lp)
        REQUIRE(vecEqual(info.baseValue_, value))
        -- and the solves are those of the unscaled basis matrix
        local B = basisMatrix(lp, denseOf(lp), ekk.basis_.basicIndex_)
        local b = randomRhs(random, m)
        local x = hvectorOf(b, m)
        ekk:ftran(x, 1)
        REQUIRE(residual(B, m, x.array, b) <= 1e-8)
        local y = hvectorOf(b, m)
        ekk:btran(y, 1)
        REQUIRE(residual(transposeOf(B, m), m, y.array, b) <= 1e-8)
        REQUIRE(rawequal(solver_object.lp_, lp))
    end
end)

-- ---------------------------------------------------------------------------------------------
-- HEkk: singular bases, basis changes, backtracking
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-HEkk-rank-deficiency", "[highs_test_package4a]", function()
    -- 4 rows, 6 columns: column 1 is twice column 0, and column 5 is empty
    local d = {
        [0] = { [0] = 1, 2, 0, 1, 0, 0 },
        { [0] = 2, 4, 1, 0, 0, 0 },
        { [0] = 0, 0, 3, 1, 1, 0 },
        { [0] = 1, 2, 0, 0, 2, 0 },
    }
    local function newLp()
        return lpFromDense(d, 4, 6, { 1, 2, 3, 4, 5, 6 }, { 0, 0, 0, 0, 0, 0 }, { inf, 4, inf, inf, 5, inf },
            { -inf, 1, 0, 2 }, { 8, inf, 6, 2 })
    end
    local n, m = 6, 4

    local function checkRepaired(ekk, dependent, label)
        local basis, status = ekk.basis_, ekk.status_
        local factor = ekk.simplex_nla_.factor_
        REQUIRE(factor.rank_deficiency == 1, label)
        REQUIRE(status.has_basis and status.has_invert and status.has_fresh_invert and status.has_nla, label)
        REQUIRE(status.has_ar_matrix == false, label)
        -- the variable that was not pivoted on has left the basis for the logical of the row without pivot
        local variable_out = factor.var_with_no_pivot[0]
        local row = factor.row_with_no_pivot[0]
        local variable_in = n + row
        REQUIRE(dependent[variable_out] == true, label)
        REQUIRE(basis.nonbasicFlag_[variable_out] == 1, label)
        REQUIRE(basis.nonbasicFlag_[variable_in] == 0, label)
        REQUIRE(basis.basicIndex_[row] == variable_in, label)
        -- the basis is consistent
        local num_basic, listed = 0, {}
        for iVar = 0, n + m - 1 do
            if basis.nonbasicFlag_[iVar] == 0 then num_basic = num_basic + 1 end
        end
        REQUIRE(num_basic == m, label)
        for k = 0, m - 1 do
            REQUIRE(basis.nonbasicFlag_[basis.basicIndex_[k]] == 0 and not listed[basis.basicIndex_[k]], label)
            listed[basis.basicIndex_[k]] = true
        end
        -- the moves are set from the bounds: column 1 is boxed [0, 4] (up), column 5 lower only (up)
        REQUIRE(basis.nonbasicMove_[variable_out] == 1, label)
        for iVar = 0, n + m - 1 do
            if basis.nonbasicFlag_[iVar] == 0 then REQUIRE(basis.nonbasicMove_[iVar] == 0, label) end
        end
        -- the basis change that would undo the repair is recorded as bad, and taboo
        REQUIRE(ekk.bad_basis_change_.n == 1, label)
        local record = ekk.bad_basis_change_[0]
        REQUIRE(record.row_out == row and record.variable_out == variable_in and record.variable_in == variable_out, label)
        REQUIRE(record.reason == H.BadBasisChangeReason.kSingular and record.taboo == true, label)
        REQUIRE(ekk:tabooBadBasisChange(), label)
        -- the repaired basis is not singular, and the factor is its factor
        local lp = ekk.lp_
        local B = basisMatrix(lp, denseOf(lp), basis.basicIndex_)
        local b = { [0] = 1, -2, 3, 0.5 }
        local _, smallest = gauss(B, m, b)
        REQUIRE(smallest > 1e-6, label)
        local x = hvectorOf(b, m)
        ekk:ftran(x, 1)
        REQUIRE(residual(B, m, x.array, b) <= 1e-10, label)
        local y = hvectorOf(b, m)
        ekk:btran(y, 1)
        REQUIRE(residual(transposeOf(B, m), m, y.array, b) <= 1e-10, label)
    end

    -- two dependent columns in the basis
    local lp = newLp()
    local basis = highsBasisFor(lp, { [0] = true, [1] = true, [2] = true, [9] = true })
    local ekk = newEkk(lp)
    REQUIRE(ekk:setBasis(basis) == HighsStatus.kOk)
    REQUIRE(ekk:initialiseSimplexLpBasisAndFactor() == HighsStatus.kOk)
    checkRepaired(ekk, { [0] = true, [1] = true }, "dependent columns")
    -- the simplex data of the repaired basis
    ekk:initialiseForSolve()
    REQUIRE(ekk.status_.has_ar_matrix)
    checkWorkArrays(ekk)
    checkAgainstDense(ekk, 1e-10, "dependent columns")
    checkInfeasibilities(ekk, "dependent columns")

    -- an empty column in the basis
    lp = newLp()
    basis = highsBasisFor(lp, { [0] = true, [5] = true, [2] = true, [9] = true })
    ekk = newEkk(lp)
    REQUIRE(ekk:setBasis(basis) == HighsStatus.kOk)
    REQUIRE(ekk:initialiseSimplexLpBasisAndFactor() == HighsStatus.kOk)
    checkRepaired(ekk, { [5] = true }, "empty column")

    -- when only the known basis may be used, a singular one is an error
    lp = newLp()
    ekk = newEkk(lp)
    REQUIRE(ekk:setBasis(highsBasisFor(lp, { [0] = true, [1] = true, [2] = true, [9] = true })) == HighsStatus.kOk)
    REQUIRE(ekk:initialiseSimplexLpBasisAndFactor(true) == HighsStatus.kError)
    REQUIRE(ekk.status_.has_invert == false)
    -- and a regular one is not
    lp = newLp()
    ekk = newEkk(lp)
    REQUIRE(ekk:setBasis(highsBasisFor(lp, { [0] = true, [3] = true, [2] = true, [9] = true })) == HighsStatus.kOk)
    REQUIRE(ekk:initialiseSimplexLpBasisAndFactor(true) == HighsStatus.kOk)
    REQUIRE(ekk.status_.has_invert and ekk.status_.has_fresh_invert)
    REQUIRE(ekk.simplex_nla_.factor_.rank_deficiency == 0)
    REQUIRE(ekk.bad_basis_change_.n == 0)
    -- without a basis, the logical basis is set up
    lp = newLp()
    ekk = newEkk(lp)
    REQUIRE(ekk:initialiseSimplexLpBasisAndFactor() == HighsStatus.kOk)
    REQUIRE(ekk:logicalBasis())
    REQUIRE(ekk.status_.has_basis and ekk.status_.has_invert)
end)

-- One basis change made with HEkk's own methods, in the order of the simplex solvers. The entering
-- variable is random, the leaving one the basic variable with the largest entry in the pivotal
-- column among those that have a finite bound to leave at. Returns row_out, variable_in,
-- variable_out, the hint, and the vectors of the change.
local function ekkChange(ekk, random, hint)
    local lp, basis, info = ekk.lp_, ekk.basis_, ekk.info_
    local m, n = lp.num_row_, lp.num_col_
    local col_aq, row_ep = HVector.new(), HVector.new()
    col_aq:setup(m)
    row_ep:setup(m)
    for _ = 1, 1000 do
        local variable_in = random.integer(n + m)
        if basis.nonbasicFlag_[variable_in] == 1 then
            ekk:pivotColumnFtran(variable_in, col_aq)
            local largest, row_out = 0.1, -1
            for i = 0, m - 1 do
                local iVar = basis.basicIndex_[i]
                local bounded = info.workLower_[iVar] > -inf or info.workUpper_[iVar] < inf
                if bounded and abs(col_aq.array[i]) > largest then largest, row_out = abs(col_aq.array[i]), i end
            end
            if row_out >= 0 then
                local variable_out = basis.basicIndex_[row_out]
                local move_out = (info.workLower_[variable_out] > -inf) and -1 or 1
                ekk:unitBtran(row_out, row_ep)
                ekk:transformForUpdate(col_aq, row_ep, variable_in, row_out)
                ekk:updatePivots(variable_in, row_out, move_out)
                hint = ekk:updateFactor(col_aq, row_ep, row_out, hint)
                ekk:updateMatrix(variable_in, variable_out)
                ekk.iteration_count_ = ekk.iteration_count_ + 1
                return row_out, variable_in, variable_out, hint, col_aq, row_ep
            end
        end
    end
    error("no basis change found")
end

TEST_CASE("Package4a-HEkk-basis-changes", "[highs_test_package4a]", function()
    local random = Random(909)
    for trial = 1, 4 do
        local scaled = trial % 2 == 0
        local m = 8 + trial
        local n = m + 6
        local lp = randomLp(random, n, m, 0.35)
        if scaled then setRandomScale(random, lp) end
        local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 4), random))
        local basis, info, status = ekk.basis_, ekk.info_, ekk.status_
        REQUIRE((ekk.simplex_nla_.scale_ ~= nil) == scaled)
        local no_hint = -77
        local visited = { [basis.hash.hi .. ":" .. basis.hash.lo] = true }
        local num_visited = 1
        for change = 1, 10 do
            local logicals = info.num_basic_logicals
            local updated_objective = info.updated_dual_objective_value
            local row_out, variable_in, variable_out, hint = ekkChange(ekk, random, no_hint)
            REQUIRE(hint == no_hint)
            REQUIRE(basis.basicIndex_[row_out] == variable_in)
            REQUIRE(basis.nonbasicFlag_[variable_in] == 0 and basis.nonbasicMove_[variable_in] == 0)
            REQUIRE(basis.nonbasicFlag_[variable_out] == 1)
            REQUIRE(info.baseLower_[row_out] == info.workLower_[variable_in])
            REQUIRE(info.baseUpper_[row_out] == info.workUpper_[variable_in])
            -- the leaving variable is at the bound it left to
            local lower, upper = info.workLower_[variable_out], info.workUpper_[variable_out]
            if lower == upper then
                REQUIRE(info.workValue_[variable_out] == lower and basis.nonbasicMove_[variable_out] == 0)
            elseif lower > -inf then
                REQUIRE(info.workValue_[variable_out] == lower and basis.nonbasicMove_[variable_out] == 1)
            else
                REQUIRE(info.workValue_[variable_out] == upper and basis.nonbasicMove_[variable_out] == -1)
            end
            REQUIRE(info.updated_dual_objective_value ==
                updated_objective + info.workValue_[variable_out] * info.workDual_[variable_out])
            REQUIRE(info.update_count == change)
            local wanted_logicals = logicals + ((variable_out < n) and 1 or 0) - ((variable_in < n) and 1 or 0)
            REQUIRE(info.num_basic_logicals == wanted_logicals)
            -- there is an invertible representation of the new basis, but not a fresh one
            REQUIRE(status.has_invert == true)
            REQUIRE(status.has_fresh_invert == false)
            REQUIRE(status.has_fresh_rebuild == false)
            -- the hash of the basis, and the record of the bases visited
            REQUIRE(hashIs(ekk))
            if not visited[basis.hash.hi .. ":" .. basis.hash.lo] then
                visited[basis.hash.hi .. ":" .. basis.hash.lo] = true
                num_visited = num_visited + 1
            end
            REQUIRE(ekk.visited_basis_:size() == num_visited)
            REQUIRE(ekk.visited_basis_:find(basis.hash) ~= nil)
            -- the partition of the row-wise matrix follows
            REQUIRE(ekk.ar_matrix_:debugPartitionOk(basis.nonbasicFlag_))
            -- the simplex data computed with the updated factor are those of the new basis
            ekk:computePrimal()
            ekk:computeDual()
            ekk:computeSimplexInfeasible()
            checkAgainstDense(ekk, 1e-7, "change " .. change)
            checkInfeasibilities(ekk, "change " .. change)
            REQUIRE(ekk:factorSolveError() <= 1e-8)
        end
        -- the update limit and the synthetic clock ask for a new factor through the hint
        info.update_limit = info.update_count + 1
        local _, _, _, hint = ekkChange(ekk, random, no_hint)
        REQUIRE(hint == H.kRebuildReasonUpdateLimitReached)
        info.update_limit = 5000
        info.update_count = H.kSyntheticTickReinversionMinUpdateCount
        ekk.total_synthetic_tick_ = ekk.build_synthetic_tick_ + 1
        _, _, _, hint = ekkChange(ekk, random, no_hint)
        REQUIRE(hint == H.kRebuildReasonSyntheticClockSaysInvert)
        info.update_count = 12
        -- a new factor
        REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonUpdateLimitReached) == true)
        REQUIRE(ekk:computeFactor() == 0)
        REQUIRE(status.has_invert and status.has_fresh_invert)
        REQUIRE(info.update_count == 0)
        REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonUpdateLimitReached) == false) -- no updates: no need
        ekk:computePrimal()
        ekk:computeDual()
        checkAgainstDense(ekk, 1e-8, "new factor")
    end
end)

TEST_CASE("Package4a-HEkk-cycling", "[highs_test_package4a]", function()
    local random = Random(321)
    local lp = randomLp(random, 12, 8, 0.4)
    local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 4), random))
    local basis = ekk.basis_
    local kDual, kPrimal = SimplexAlgorithm.kDual, SimplexAlgorithm.kPrimal
    local row_out, variable_in, variable_out = ekkChange(ekk, random, 0)
    -- nothing to say without a change, or when a rebuild is due anyway
    REQUIRE(ekk:isBadBasisChange(kDual, -1, row_out, 0) == false)
    REQUIRE(ekk:isBadBasisChange(kDual, variable_out, -1, 0) == false)
    REQUIRE(ekk:isBadBasisChange(kDual, variable_out, row_out, H.kRebuildReasonPossiblyOptimal) == false)
    REQUIRE(ekk.previous_iteration_cycling_detected == -H.kHighsIInf)
    -- going back to the basis before is a return to a visited basis: noted the first time ...
    local hi, lo = basis.hash.hi, basis.hash.lo
    REQUIRE(ekk:isBadBasisChange(kDual, variable_out, row_out, 0) == false)
    REQUIRE(ekk.previous_iteration_cycling_detected == ekk.iteration_count_)
    REQUIRE(basis.hash.hi == hi and basis.hash.lo == lo) -- the hash of the basis itself is left alone
    REQUIRE(ekk.bad_basis_change_.n == 0)
    -- ... and cycling when it happens again in the next iteration
    ekk.iteration_count_ = ekk.iteration_count_ + 1
    REQUIRE(ekk:isBadBasisChange(kDual, variable_out, row_out, 0) == true)
    REQUIRE(ekk.analysis_.num_dual_cycling_detections == 1)
    REQUIRE(ekk.bad_basis_change_.n == 1)
    local record = ekk.bad_basis_change_[0]
    REQUIRE(record.row_out == row_out and record.variable_out == variable_in and record.variable_in == variable_out)
    REQUIRE(record.reason == H.BadBasisChangeReason.kCycling and record.taboo == true)
    -- a change on the list is bad whenever it is asked about, and made taboo again
    ekk:clearBadBasisChangeTabooFlag()
    REQUIRE(ekk:tabooBadBasisChange() == false)
    ekk.iteration_count_ = ekk.iteration_count_ + 5
    REQUIRE(ekk:isBadBasisChange(kPrimal, variable_out, row_out, 0) == true)
    REQUIRE(ekk:tabooBadBasisChange() == true)
    REQUIRE(ekk.analysis_.num_primal_cycling_detections == 0)
    ekk.iteration_count_ = ekk.iteration_count_ + 1
    REQUIRE(ekk:isBadBasisChange(kPrimal, variable_out, row_out, 0) == true)
    REQUIRE(ekk.analysis_.num_primal_cycling_detections == 1)
    REQUIRE(ekk.bad_basis_change_.n == 1)
    -- a change to a basis not seen before is fine
    for iVar = 0, 19 do
        if basis.nonbasicFlag_[iVar] == 1 and iVar ~= variable_out then
            REQUIRE(ekk:isBadBasisChange(kDual, iVar, row_out, 0) == false)
            break
        end
    end
end)

TEST_CASE("Package4a-HEkk-backtracking", "[highs_test_package4a]", function()
    -- columns 0 and 1 are dependent: a basis with both is singular
    local d = {
        [0] = { [0] = 1, 2, 0, 1, 0 },
        { [0] = 2, 4, 1, 0, 0 },
        { [0] = 0, 0, 3, 1, 1 },
        { [0] = 1, 2, 0, 0, 2 },
    }
    local lp = lpFromDense(d, 4, 5, { 1, 2, 3, 4, 5 }, { 0, 0, 0, 0, 0 }, { inf, 4, inf, inf, 5 },
        { -inf, 1, 0, 2 }, { 8, inf, 6, 2 })
    local n, m = 5, 4
    local options = makeOptions()
    local ekk = prepare(lp, highsBasisFor(lp, { [0] = true, [2] = true, [3] = true, [8] = true }), options)
    local basis, info, status = ekk.basis_, ekk.info_, ekk.status_
    -- the vectors that the simplex solvers size
    H.vecAssign(ekk.dual_edge_weight_, m, 1)
    H.vecResize(ekk.scattered_dual_edge_weight_, n + m)
    H.vecResize(info.backtracking_basis_edge_weight_, n + m)
    -- nothing to go back to yet
    REQUIRE(info.valid_backtracking_basis_ == false)
    REQUIRE(ekk:getBacktrackingBasis() == false)

    -- A regular basis: its factor is made, and it is kept as the basis to go back to. The edge
    -- weights, which go with the rows, follow the order that INVERT gives the basic variables.
    local random = Random(5)
    ekkChange(ekk, random, 0)
    for k = 0, m - 1 do ekk.dual_edge_weight_[k] = 100 + basis.basicIndex_[k] end
    local before = vecCopy(basis.basicIndex_)
    info.update_limit = 40
    REQUIRE(ekk:getNonsingularInverse() == true)
    REQUIRE(status.has_invert and status.has_fresh_invert)
    REQUIRE(info.update_count == 0)
    for k = 0, m - 1 do REQUIRE(ekk.dual_edge_weight_[k] == 100 + basis.basicIndex_[k]) end
    REQUIRE(info.backtracking_ == false)
    REQUIRE(info.valid_backtracking_basis_ == true)
    REQUIRE(info.update_limit == options.simplex_update_limit)
    local kept = info.backtracking_basis_
    REQUIRE(vecEqual(kept.basicIndex_, before))
    REQUIRE(kept.basicIndex_ ~= basis.basicIndex_)
    REQUIRE(vecEqual(kept.nonbasicFlag_, basis.nonbasicFlag_))
    REQUIRE(vecEqual(kept.nonbasicMove_, basis.nonbasicMove_))
    REQUIRE(kept.hash.hi == basis.hash.hi and kept.hash.lo == basis.hash.lo)
    for iVar = 0, n + m - 1 do
        if basis.nonbasicFlag_[iVar] == 0 then REQUIRE(info.backtracking_basis_edge_weight_[iVar] == 100 + iVar) end
    end
    local good_flag = vecCopy(basis.nonbasicFlag_)
    local good_hi, good_lo = basis.hash.hi, basis.hash.lo

    -- A singular basis, as after a bad basis change: both dependent columns basic
    local function makeSingular()
        local held = basis.basicIndex_
        -- column 0 is basic; column 1 takes the place of another basic variable
        REQUIRE(basis.nonbasicFlag_[0] == 0 and basis.nonbasicFlag_[1] == 1)
        local row
        for k = 0, m - 1 do
            if basis.basicIndex_[k] ~= 0 then
                row = k
                break
            end
        end
        local out = basis.basicIndex_[row]
        ekk:updatePivots(1, row, -1)
        REQUIRE(basis.basicIndex_ == held)
        return out
    end
    makeSingular()
    info.update_count = 9
    local singular_hi, singular_lo = basis.hash.hi, basis.hash.lo
    local held = basis.basicIndex_
    REQUIRE(ekk:getNonsingularInverse() == true)
    -- the basis is the one kept, and its factor is there
    REQUIRE(basis.basicIndex_ == held)
    REQUIRE(vecEqual(basis.nonbasicFlag_, good_flag))
    REQUIRE(basis.hash.hi == good_hi and basis.hash.lo == good_lo)
    REQUIRE(info.backtracking_ == true)
    REQUIRE(status.has_invert and status.has_fresh_invert)
    REQUIRE(status.has_ar_matrix == false)
    REQUIRE(ekk.simplex_nla_.factor_.rank_deficiency == 0)
    for k = 0, m - 1 do REQUIRE(ekk.dual_edge_weight_[k] == 100 + basis.basicIndex_[k]) end
    -- the limit on the updates is half the number that led to the singular basis
    REQUIRE(info.update_limit == 4)
    -- both bases count as visited
    REQUIRE(ekk.visited_basis_:size() == 2)
    REQUIRE(ekk.visited_basis_:find({ hi = good_hi, lo = good_lo }) ~= nil)
    REQUIRE(ekk.visited_basis_:find({ hi = singular_hi, lo = singular_lo }) ~= nil)
    local B = basisMatrix(ekk.lp_, denseOf(ekk.lp_), basis.basicIndex_)
    local b = { [0] = 1, 2, -1, 3 }
    local x = hvectorOf(b, m)
    ekk:ftran(x, 1)
    REQUIRE(residual(B, m, x.array, b) <= 1e-10)

    -- with one update or none before the singular basis there is no smaller limit to try
    ekk:initialisePartitionedRowwiseMatrix()
    makeSingular()
    info.update_count = 1
    REQUIRE(ekk:getNonsingularInverse() == false)
    -- and without a basis to go back to there is nothing to do
    ekk:initialisePartitionedRowwiseMatrix()
    makeSingular()
    info.update_count = 9
    info.valid_backtracking_basis_ = false
    REQUIRE(ekk:getNonsingularInverse() == false)

    -- putBacktrackingBasis without arguments keeps the basis as it is, with the weights
    ekk = prepare(lp:copy(), highsBasisFor(lp, { [0] = true, [2] = true, [3] = true, [8] = true }), options)
    basis, info = ekk.basis_, ekk.info_
    H.vecAssign(ekk.dual_edge_weight_, m, 1)
    H.vecResize(ekk.scattered_dual_edge_weight_, n + m)
    H.vecResize(info.backtracking_basis_edge_weight_, n + m)
    for k = 0, m - 1 do ekk.dual_edge_weight_[k] = 7 + k end
    info.costs_perturbed = true
    info.workShift_[2] = 0.25
    ekk:putBacktrackingBasis()
    REQUIRE(info.valid_backtracking_basis_ == true)
    REQUIRE(vecEqual(info.backtracking_basis_.basicIndex_, basis.basicIndex_))
    REQUIRE(info.backtracking_basis_workShift_[2] == 0.25)
    for k = 0, m - 1 do REQUIRE(info.backtracking_basis_edge_weight_[basis.basicIndex_[k]] == 7 + k) end
    info.costs_perturbed = false
    info.workShift_[2] = 0
    local work_shift = info.workShift_
    basis.basicIndex_[0], basis.basicIndex_[1] = basis.basicIndex_[1], basis.basicIndex_[0]
    REQUIRE(ekk:getBacktrackingBasis() == true)
    REQUIRE(vecEqual(info.backtracking_basis_.basicIndex_, basis.basicIndex_))
    REQUIRE(info.costs_perturbed == true and info.costs_shifted == false)
    REQUIRE(info.bounds_perturbed == false and info.bounds_shifted == false)
    REQUIRE(info.workShift_ == work_shift)
    REQUIRE(info.workShift_[2] == 0.25)
    for k = 0, m - 1 do REQUIRE(ekk.scattered_dual_edge_weight_[basis.basicIndex_[k]] == 7 + k) end
end)

TEST_CASE("Package4a-HEkk-iterate", "[highs_test_package4a]", function()
    local random = Random(246)
    local m, n = 9, 14
    local lp = randomLp(random, n, m, 0.4)
    local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 5), random))
    local basis = ekk.basis_
    -- nothing stored yet
    REQUIRE(ekk:getIterate() == HighsStatus.kError)
    H.vecAssign(ekk.dual_edge_weight_, m, 1)
    for k = 0, m - 1 do ekk.dual_edge_weight_[k] = 3 + k end
    ekk.status_.has_dual_steepest_edge_weights = true
    ekk:putIterate()
    local iterate = ekk.simplex_nla_.simplex_iterate_
    REQUIRE(iterate.valid_)
    REQUIRE(vecEqual(iterate.basis_.basicIndex_, basis.basicIndex_))
    REQUIRE(iterate.basis_.basicIndex_ ~= basis.basicIndex_)
    REQUIRE(vecEqual(iterate.dual_edge_weight_, ekk.dual_edge_weight_))
    local stored_index = vecCopy(basis.basicIndex_)
    local stored_flag = vecCopy(basis.nonbasicFlag_)
    local stored_move = vecCopy(basis.nonbasicMove_)
    local stored_hi, stored_lo = basis.hash.hi, basis.hash.lo
    -- basis changes, and other weights
    for _ = 1, 4 do ekkChange(ekk, random, 0) end
    for k = 0, m - 1 do ekk.dual_edge_weight_[k] = -1 end
    REQUIRE_FALSE(vecEqual(basis.nonbasicFlag_, stored_flag))
    local held = basis.basicIndex_
    ekk.status_.has_invert = false
    REQUIRE(ekk:getIterate() == HighsStatus.kOk)
    REQUIRE(ekk.status_.has_invert)
    REQUIRE(basis.basicIndex_ == held)
    REQUIRE(vecEqual(basis.basicIndex_, stored_index))
    REQUIRE(vecEqual(basis.nonbasicFlag_, stored_flag))
    REQUIRE(vecEqual(basis.nonbasicMove_, stored_move))
    REQUIRE(basis.hash.hi == stored_hi and basis.hash.lo == stored_lo)
    for k = 0, m - 1 do REQUIRE(ekk.dual_edge_weight_[k] == 3 + k) end
    REQUIRE(ekk.status_.has_dual_steepest_edge_weights == true)
    -- the factor is that of the stored basis again
    local B = basisMatrix(ekk.lp_, denseOf(ekk.lp_), basis.basicIndex_)
    local b = randomRhs(random, m)
    local x = hvectorOf(b, m)
    ekk:ftran(x, 1)
    REQUIRE(residual(B, m, x.array, b) <= 1e-9)
    local y = hvectorOf(b, m)
    ekk:btran(y, 1)
    REQUIRE(residual(transposeOf(B, m), m, y.array, b) <= 1e-9)
    -- stored without weights: there are none after getting it back
    ekk.status_.has_dual_steepest_edge_weights = false
    ekk:putIterate()
    REQUIRE(iterate.dual_edge_weight_.n == 0)
    ekk.status_.has_dual_steepest_edge_weights = true
    REQUIRE(ekk:getIterate() == HighsStatus.kOk)
    REQUIRE(ekk.status_.has_dual_steepest_edge_weights == false)
end)

-- ---------------------------------------------------------------------------------------------
-- HEkk: the operations of an iteration
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-HEkk-dual-steepest-edge-weights", "[highs_test_package4a]", function()
    local random = Random(135)
    for trial = 1, 4 do
        local scaled = trial % 2 == 0
        local m, n = 8 + trial, 15 + trial
        local lp = randomLp(random, n, m, 0.4)
        if scaled then setRandomScale(random, lp) end
        local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 5), random))
        local basis, info, nla = ekk.basis_, ekk.info_, ekk.simplex_nla_
        H.vecAssign(ekk.dual_edge_weight_, m, 1)
        H.vecResize(ekk.scattered_dual_edge_weight_, n + m)

        -- The weights are the squared norms of the rows of the inverse of the basis matrix in the
        -- scaled space (that of the factor)
        local function denseWeights()
            local scaled_lp = ekk.lp_:copy()
            scaled_lp.is_moved_ = false
            scaled_lp:applyScale()
            local Bbar = basisMatrix(scaled_lp, denseOf(scaled_lp), basis.basicIndex_)
            local BbarT = transposeOf(Bbar, m)
            local weights = {}
            for p = 0, m - 1 do
                local unit = {}
                for i = 0, m - 1 do unit[i] = (i == p) and 1 or 0 end
                local row = gauss(BbarT, m, unit)
                local sum = 0
                for i = 0, m - 1 do sum = sum + row[i] * row[i] end
                weights[p] = sum
            end
            return weights
        end
        local function checkWeights(tolerance, label)
            local weights = denseWeights()
            for p = 0, m - 1 do
                REQUIRE(abs(ekk.dual_edge_weight_[p] - weights[p]) <= tolerance * max(1, weights[p]), label)
            end
        end

        ekk:computeDualSteepestEdgeWeights()
        checkWeights(1e-9, "computed")
        local row_ep = HVector.new()
        row_ep:setup(m)
        local density = info.row_ep_density
        local weight = ekk:computeDualSteepestEdgeWeight(2, row_ep)
        REQUIRE(weight == ekk.dual_edge_weight_[2])
        REQUIRE(info.row_ep_density == (1 - 0.05) * density + 0.05 * (row_ep.count / m))

        -- Updated over basis changes as the dual simplex does it: with the pivotal column, the row
        -- of the inverse and tau = B^-1 (row of the inverse), all in the scaled space
        local col_aq, col_DSE = HVector.new(), HVector.new()
        col_aq:setup(m)
        col_DSE:setup(m)
        for change = 1, 6 do
            local variable_in, row_out
            for _ = 1, 1000 do
                variable_in = random.integer(n + m)
                if basis.nonbasicFlag_[variable_in] == 1 then
                    ekk:pivotColumnFtran(variable_in, col_aq)
                    local largest = 0.1
                    row_out = -1
                    for i = 0, m - 1 do
                        if abs(col_aq.array[i]) > largest then largest, row_out = abs(col_aq.array[i]), i end
                    end
                    if row_out >= 0 then break end
                end
            end
            REQUIRE(row_out >= 0)
            local variable_out = basis.basicIndex_[row_out]
            ekk:unitBtran(row_out, row_ep)
            -- tau: FTRAN of the row of the inverse, in the scaled space
            col_DSE:copy(row_ep)
            nla:unapplyBasisMatrixRowScale(col_DSE)
            nla:ftranInScaledSpace(col_DSE, 1)
            local pivot_in_scaled_space = nla:pivotInScaledSpace(col_aq, variable_in, row_out)
            local new_pivotal_edge_weight = ekk.dual_edge_weight_[row_out] /
                (pivot_in_scaled_space * pivot_in_scaled_space)
            local Kai = -2 / pivot_in_scaled_space
            ekk:updateDualSteepestEdgeWeights(row_out, variable_in, col_aq, new_pivotal_edge_weight, Kai,
                col_DSE.array)
            ekk.dual_edge_weight_[row_out] = new_pivotal_edge_weight
            ekk:transformForUpdate(col_aq, row_ep, variable_in, row_out)
            ekk:updatePivots(variable_in, row_out, 1)
            ekk:updateFactor(col_aq, row_ep, row_out, 0)
            ekk:updateMatrix(variable_in, variable_out)
            checkWeights(1e-6, (scaled and "scaled" or "unscaled") .. " updated " .. change)
        end
        -- the check of the weights finds them right, and wrong when they are
        ekk.status_.has_dual_steepest_edge_weights = true
        REQUIRE(ekk:debugDualSteepestEdgeWeights() == HighsDebugStatus.kNotChecked)
        REQUIRE(ekk:debugDualSteepestEdgeWeights(H.kHighsDebugLevelCostly) == HighsDebugStatus.kOk)
        REQUIRE(ekk:debugDualSteepestEdgeWeights(H.kHighsDebugLevelExpensive) == HighsDebugStatus.kOk)
        REQUIRE(ekk:devDebugDualSteepestEdgeWeights("test") == HighsDebugStatus.kNotChecked)
        checkWeights(1e-6, "after the check")
        for k = 0, m - 1 do ekk.dual_edge_weight_[k] = ekk.dual_edge_weight_[k] * 1.5 end
        REQUIRE(ekk:debugDualSteepestEdgeWeights(H.kHighsDebugLevelExpensive) == HighsDebugStatus.kLargeError)

        -- Devex weights: the weight of a row is at least the pivotal weight times its entry squared
        for k = 0, m - 1 do ekk.dual_edge_weight_[k] = 1 + k % 3 end
        local old = vecCopy(ekk.dual_edge_weight_)
        local nonbasic = 0
        while basis.nonbasicFlag_[nonbasic] == 0 do nonbasic = nonbasic + 1 end
        ekk:pivotColumnFtran(nonbasic, col_aq)
        ekk:updateDualDevexWeights(col_aq, 2.5)
        for k = 0, m - 1 do
            REQUIRE(ekk.dual_edge_weight_[k] == max(old[k], 2.5 * col_aq.array[k] * col_aq.array[k]))
        end
    end
end)

TEST_CASE("Package4a-HEkk-price", "[highs_test_package4a]", function()
    local random = Random(864)
    for trial = 1, 4 do
        local scaled = trial % 2 == 0
        local m, n = 7 + trial, 16 + trial
        local lp = randomLp(random, n, m, 0.4)
        if scaled then setRandomScale(random, lp) end
        local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 5), random))
        local basis, info = ekk.basis_, ekk.info_
        local a = denseOf(ekk.lp_)
        local B = basisMatrix(ekk.lp_, a, basis.basicIndex_)
        local BT = transposeOf(B, m)
        local row_ep, row_ap, col_aq = HVector.new(), HVector.new(), HVector.new()
        row_ep:setup(m)
        row_ap:setup(n)
        col_aq:setup(m)
        for p = 0, m - 1 do
            -- row p of the inverse
            local unit = {}
            for i = 0, m - 1 do unit[i] = (i == p) and 1 or 0 end
            local row = gauss(BT, m, unit)
            local density = info.row_ep_density
            ekk:unitBtran(p, row_ep)
            REQUIRE(maxDifference(row_ep.array, row, m) <= 1e-9)
            REQUIRE(info.row_ep_density == (1 - 0.05) * density + 0.05 * (row_ep.count / m))
            -- row p of the tableau, by each way of pricing and in both precisions
            for strategy = H.kSimplexPriceStrategyMin, H.kSimplexPriceStrategyMax do
                for _, quad_precision in ipairs({ false, true }) do
                    info.price_strategy = strategy
                    ekk:tableauRowPrice(quad_precision, row_ep, row_ap)
                    for j = 0, n - 1 do
                        local wanted = 0
                        if basis.nonbasicFlag_[j] == 1 then
                            for i = 0, m - 1 do wanted = wanted + row[i] * a[i][j] end
                        end
                        REQUIRE(abs(row_ap.array[j] - wanted) <= 1e-9 * max(1, abs(wanted)),
                            "strategy " .. strategy)
                    end
                    -- the index list holds every nonzero
                    local listed = {}
                    for k = 0, row_ap.count - 1 do listed[row_ap.index[k]] = true end
                    for j = 0, n - 1 do REQUIRE(row_ap.array[j] == 0 or listed[j]) end
                end
            end
        end
        -- the pivotal column
        for iVar = 0, n + m - 1 do
            if basis.nonbasicFlag_[iVar] == 1 then
                local column = gauss(B, m, columnOf(ekk.lp_, a, iVar))
                local density = info.col_aq_density
                ekk:pivotColumnFtran(iVar, col_aq)
                REQUIRE(maxDifference(col_aq.array, column, m) <= 1e-9)
                REQUIRE(info.col_aq_density == (1 - 0.05) * density + 0.05 * (col_aq.count / m))
                -- the reduced cost from the column of the tableau
                col_aq:tight()
                local dual = ekk:computeDualForTableauColumn(iVar, col_aq)
                REQUIRE(abs(dual - info.workDual_[iVar]) <= 1e-8 * max(1, abs(dual)))
            end
        end
        -- full BTRAN and PRICE: y = B^-T c and y' A
        local c = randomRhs(random, m)
        local y = gauss(BT, m, c)
        local full_col, full_row = hvectorOf(c, m), HVector.new()
        full_row:setup(n)
        ekk:fullBtran(full_col)
        REQUIRE(maxDifference(full_col.array, y, m) <= 1e-9)
        ekk:fullPrice(full_col, full_row)
        for j = 0, n - 1 do
            local wanted = 0
            for i = 0, m - 1 do wanted = wanted + y[i] * a[i][j] end
            REQUIRE(abs(full_row.array[j] - wanted) <= 1e-9 * max(1, abs(wanted)))
        end
        -- the residual of a row of the inverse, and its refinement
        local p = random.integer(m)
        local unit = {}
        for i = 0, m - 1 do unit[i] = (i == p) and 1 or 0 end
        local row = gauss(BT, m, unit)
        ekk:unitBtran(p, row_ep)
        local residual_vector = HVector.new()
        residual_vector:setup(m)
        REQUIRE(ekk:unitBtranResidual(p, row_ep, residual_vector) <= 1e-12)
        local spoilt = random.integer(m)
        row_ep.array[spoilt] = row_ep.array[spoilt] + 1e-5
        local residual_norm = ekk:unitBtranResidual(p, row_ep, residual_vector)
        local wanted = residual(BT, m, row_ep.array, unit)
        REQUIRE(wanted > 1e-8)
        REQUIRE(abs(residual_norm - wanted) <= 1e-12)
        for i = 0, m - 1 do REQUIRE(abs(residual_vector.array[i]) <= residual_norm) end
        ekk:unitBtranIterativeRefinement(p, row_ep)
        REQUIRE(maxDifference(row_ep.array, row, m) <= 1e-10)
        for k = 0, row_ep.count - 1 do REQUIRE(row_ep.array[row_ep.index[k]] ~= 0) end
    end
    -- which way to price
    local ekk = H.HEkk.new()
    local function technique(strategy, density)
        local use_col_price, use_row_price_w_switch = ekk:choosePriceTechnique(strategy, density)
        return (use_col_price and "col" or "row") .. (use_row_price_w_switch and "+switch" or "")
    end
    REQUIRE(technique(H.kSimplexPriceStrategyCol, 0.1) == "col")
    REQUIRE(technique(H.kSimplexPriceStrategyRow, 0.9) == "row")
    REQUIRE(technique(H.kSimplexPriceStrategyRowSwitch, 0.9) == "row+switch")
    REQUIRE(technique(H.kSimplexPriceStrategyRowSwitchColSwitch, 0.75) == "row+switch")
    REQUIRE(technique(H.kSimplexPriceStrategyRowSwitchColSwitch, 0.76) == "col+switch")
end)

TEST_CASE("Package4a-HEkk-proof-of-primal-infeasibility", "[highs_test_package4a]", function()
    -- x0 + x1 >= 5 with 0 <= x <= 1 is infeasible; the other rows do not matter
    local d = {
        [0] = { [0] = 1, 1, 0 },
        { [0] = 1, -1, 1 },
        { [0] = 0, 2, 1 },
    }
    local function newLp(upper0, upper1)
        return lpFromDense(d, 3, 3, { 1, 1, 1 }, { 0, 0, 0 }, { upper0, upper1, 4 }, { 5, -inf, -2 }, { inf, 3, 7 })
    end
    local function proof(ekk, move_out)
        local row_ep = HVector.new()
        row_ep:setup(3)
        ekk:unitBtran(0, row_ep)
        return ekk:proofOfPrimalInfeasibility(row_ep, move_out, 0), row_ep
    end
    -- the logical basis: row 0 is violated, its basic variable (minus the activity, 0) is above its upper bound -5
    local ekk = prepare(newLp(1, 1))
    REQUIRE(ekk.info_.baseValue_[0] == 0 and ekk.info_.baseUpper_[0] == -5)
    local proved = proof(ekk, 1)
    REQUIRE(proved == true)
    -- the proof constraint is the row: x0 + x1 >= 5, where the bounds allow 2 at most
    REQUIRE(vecEqual(ekk.proof_index_, vec(0, 1)))
    REQUIRE(vecEqual(ekk.proof_value_, vec(1, 1)))
    -- the same from the record of the dual ray
    ekk.dual_ray_record_.index = 0
    ekk.dual_ray_record_.sign = 1
    H.vecClear(ekk.proof_index_)
    REQUIRE(ekk:proofOfPrimalInfeasibility() == true)
    REQUIRE(vecEqual(ekk.proof_index_, vec(0, 1)))
    -- with the sign of the other side the bound of the row is its infinite upper bound: no proof
    local row_ep
    proved, row_ep = proof(ekk, -1)
    REQUIRE(proved == false)
    REQUIRE(row_ep.array[0] == 0)
    REQUIRE(ekk.proof_index_.n == 0)
    -- wider bounds: the row can be satisfied
    ekk = prepare(newLp(3, 3))
    REQUIRE(proof(ekk, 1) == false)
    REQUIRE(vecEqual(ekk.proof_index_, vec(0, 1)))
    -- just not enough room
    ekk = prepare(newLp(3, 1.5))
    REQUIRE(proof(ekk, 1) == true)
    -- an infinite bound on a column in the proof: no proof
    ekk = prepare(newLp(1, inf))
    REQUIRE(proof(ekk, 1) == false)
    -- a row whose multiplier is tiny against its entries is left out of the proof
    ekk = prepare(newLp(1, 1))
    row_ep = HVector.new()
    row_ep:setup(3)
    row_ep.array[0], row_ep.array[2] = 1, 1e-10
    row_ep.index[0], row_ep.index[1] = 0, 2
    row_ep.count = 2
    REQUIRE(ekk:proofOfPrimalInfeasibility(row_ep, 1, 0) == true)
    REQUIRE(row_ep.array[2] == 0)
    REQUIRE(vecEqual(ekk.proof_index_, vec(0, 1)))

    -- the largest entry of a row, and the scale of a list of values
    REQUIRE(ekk:getMaxAbsRowValue(0) == 1)
    REQUIRE(ekk:getMaxAbsRowValue(2) == 2)
    REQUIRE(ekk:getValueScale(0, vec()) == 1)
    REQUIRE(ekk:getValueScale(3, vec(0.1, -3, 2)) == 0.25)
    REQUIRE(ekk:getValueScale(2, vec(0.1, 0.2, 100)) == 4)
end)

TEST_CASE("Package4a-HEkk-bad-basis-changes", "[highs_test_package4a]", function()
    local ekk = prepare(boundKindsLp())
    local Reason = H.BadBasisChangeReason
    REQUIRE(ekk.bad_basis_change_.n == 0)
    REQUIRE(ekk:tabooBadBasisChange() == false)
    REQUIRE(ekk:addBadBasisChange(1, 8, 3, Reason.kSingular, true) == 0)
    REQUIRE(ekk:addBadBasisChange(3, 10, 5, Reason.kCycling) == 1)
    REQUIRE(ekk:addBadBasisChange(1, 9, -1, Reason.kFailedInfeasibilityProof, true) == 2)
    REQUIRE(ekk.bad_basis_change_.n == 3)
    REQUIRE(ekk.bad_basis_change_[1].taboo == false)
    REQUIRE(ekk.bad_basis_change_[2].variable_in == -1)
    -- one that is on the list is not added again: only its taboo flag is set
    REQUIRE(ekk:addBadBasisChange(3, 10, 5, Reason.kCycling, true) == 1)
    REQUIRE(ekk.bad_basis_change_.n == 3)
    REQUIRE(ekk.bad_basis_change_[1].taboo == true)
    REQUIRE(ekk:addBadBasisChange(3, 10, 5, Reason.kSingular) == 3) -- another reason: another record
    REQUIRE(ekk.bad_basis_change_[3].taboo == false)
    REQUIRE(ekk:tabooBadBasisChange() == true)

    -- the taboo rows are masked in a vector over the rows, and restored: row 1 is on the list twice
    local values = vec(10, 11, 12, 13, 14)
    ekk:applyTabooRowOut(values, -1)
    REQUIRE(vecEqual(values, vec(10, -1, 12, -1, 14)))
    ekk:unapplyTabooRowOut(values)
    REQUIRE(vecEqual(values, vec(10, 11, 12, 13, 14)))
    -- and the taboo entering variables in a vector over the variables
    ekk.bad_basis_change_[2].variable_in = 3
    local weights = vec(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)
    ekk:applyTabooVariableIn(weights, 0)
    REQUIRE(vecEqual(weights, vec(0, 1, 2, 0, 4, 0, 6, 7, 8, 9, 10, 11)))
    ekk:unapplyTabooVariableIn(weights)
    REQUIRE(vecEqual(weights, vec(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)))

    ekk:clearBadBasisChangeTabooFlag()
    REQUIRE(ekk:tabooBadBasisChange() == false)
    ekk:applyTabooRowOut(values, -1)
    REQUIRE(vecEqual(values, vec(10, 11, 12, 13, 14)))

    -- a step that moves the basic variable of the row by a tolerance or more makes the record obsolete
    local col_aq = hvectorOf({ [0] = 0, 0.5, 0, 1e-9, 0 }, 5)
    ekk:updateBadBasisChange(col_aq, 1e-8)
    REQUIRE(ekk.bad_basis_change_.n == 4)
    ekk:updateBadBasisChange(col_aq, 1)
    REQUIRE(ekk.bad_basis_change_.n == 2)
    REQUIRE(ekk.bad_basis_change_[0].row_out == 3 and ekk.bad_basis_change_[1].row_out == 3)
    -- clearing by reason, and all of them
    ekk:clearBadBasisChange(Reason.kCycling)
    REQUIRE(ekk.bad_basis_change_.n == 1)
    REQUIRE(ekk.bad_basis_change_[0].reason == Reason.kSingular)
    ekk:addBadBasisChange(0, 7, 2, Reason.kCycling)
    ekk:clearBadBasisChange()
    REQUIRE(ekk.bad_basis_change_.n == 0)
    ekk:addBadBasisChange(0, 7, 2, Reason.kCycling)
    ekk:clearBadBasisChange(Reason.kAll)
    REQUIRE(ekk.bad_basis_change_.n == 0)
end)

-- ---------------------------------------------------------------------------------------------
-- HEkk: control, status, the solve around the engines
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-HEkk-control", "[highs_test_package4a]", function()
    local options = makeOptions()
    local ekk = newEkk(boundKindsLp(), options)
    local info = ekk.info_
    -- the running average of a density
    REQUIRE(ekk:updateOperationResultDensity(1, 0) == 0.05)
    REQUIRE(ekk:updateOperationResultDensity(0.5, 0.2) == (1 - 0.05) * 0.2 + 0.05 * 0.5)
    -- initialiseControl
    info.col_aq_density, info.row_ep_density, info.dual_col_density = 0.3, 0.4, 0.5
    info.num_costly_DSE_iteration = 5
    ekk.iteration_count_ = 12
    options.simplex_dual_edge_weight_strategy = H.kSimplexEdgeWeightStrategySteepestEdge
    options.dual_steepest_edge_weight_log_error_threshold = 20
    ekk:initialiseControl()
    REQUIRE(info.allow_dual_steepest_edge_to_devex_switch == false)
    REQUIRE(info.dual_steepest_edge_weight_log_error_threshold == 20)
    REQUIRE(info.control_iteration_count0 == 12)
    REQUIRE(info.col_aq_density == 0 and info.row_ep_density == 0 and info.row_ap_density == 0)
    REQUIRE(info.row_DSE_density == 0 and info.col_steepest_edge_density == 0)
    REQUIRE(info.col_basic_feasibility_change_density == 0 and info.row_basic_feasibility_change_density == 0)
    REQUIRE(info.col_BFRT_density == 0 and info.primal_col_density == 0)
    REQUIRE(info.dual_col_density == 1)
    REQUIRE(info.costly_DSE_frequency == 0 and info.num_costly_DSE_iteration == 0 and info.costly_DSE_measure == 0)
    REQUIRE(info.average_log_low_DSE_weight_error == 0 and info.average_log_high_DSE_weight_error == 0)
    options.simplex_dual_edge_weight_strategy = H.kSimplexEdgeWeightStrategyChoose
    options.dual_steepest_edge_weight_log_error_threshold = 10
    ekk:initialiseControl()
    REQUIRE(info.allow_dual_steepest_edge_to_devex_switch == true)

    -- the error of an updated weight
    ekk:assessDSEWeightError(4, 1)
    REQUIRE(ekk.edge_weight_error_ == 0.75)
    REQUIRE(info.average_log_low_DSE_weight_error == 0.01 * math.log(4))
    REQUIRE(info.average_log_high_DSE_weight_error == 0)
    ekk:assessDSEWeightError(0.5, 1)
    REQUIRE(ekk.edge_weight_error_ == 0.5)
    REQUIRE(info.average_log_high_DSE_weight_error == 0.01 * math.log(2))
    REQUIRE(info.average_log_low_DSE_weight_error == 0.01 * math.log(4))

    -- the switch to Devex: not for cheap and accurate weights
    ekk:initialiseControl()
    info.row_ep_density, info.col_aq_density, info.row_ap_density, info.row_DSE_density = 0.1, 0.2, 0.1, 0.4
    REQUIRE(ekk:switchToDevex() == false)
    REQUIRE(info.costly_DSE_measure == (0.4 / 0.2) * (0.4 / 0.2))
    REQUIRE(info.num_costly_DSE_iteration == 0)
    REQUIRE(info.costly_DSE_frequency == 0)
    -- costly iterations are counted; the switch needs enough iterations and enough of them costly
    info.row_ep_density, info.col_aq_density, info.row_ap_density, info.row_DSE_density = 0.001, 0.002, 0.001, 0.5
    REQUIRE(ekk:switchToDevex() == false) -- no iteration since the control was initialised
    REQUIRE(info.num_costly_DSE_iteration == 1)
    REQUIRE(info.costly_DSE_frequency == 0.05)
    ekk.iteration_count_ = 12 + 2 -- more than a tenth of the 12 variables, and one costly in two is over 5%
    REQUIRE(ekk:switchToDevex() == true)
    REQUIRE(info.num_costly_DSE_iteration == 2)
    REQUIRE(info.costly_DSE_frequency == (1 - 0.05) * 0.05 + 0.05 * 1.0)
    info.allow_dual_steepest_edge_to_devex_switch = false
    REQUIRE(ekk:switchToDevex() == false)
    -- no densities at all: no measure
    ekk:initialiseControl()
    info.dual_col_density = 0
    REQUIRE(ekk:switchToDevex() == false)
    REQUIRE(info.costly_DSE_measure == 0)
    -- the switch on the accuracy of the weights
    info.average_log_low_DSE_weight_error = 6
    info.average_log_high_DSE_weight_error = 5
    REQUIRE(ekk:switchToDevex() == true)
    info.average_log_high_DSE_weight_error = 4
    REQUIRE(ekk:switchToDevex() == false)
end)

TEST_CASE("Package4a-HEkk-status", "[highs_test_package4a]", function()
    local LpAction = H.LpAction
    local flags = { "initialised_for_new_lp", "initialised_for_solve", "has_basis", "has_ar_matrix", "has_nla",
        "has_dual_steepest_edge_weights", "has_invert", "has_fresh_invert", "has_fresh_rebuild",
        "has_dual_objective_value", "has_primal_objective_value" }
    local function fresh()
        local ekk = prepare(boundKindsLp())
        ekk.status_.has_dual_steepest_edge_weights = true
        ekk.status_.has_fresh_rebuild = true
        ekk.dual_ray_record_.index = 2
        ekk.primal_ray_record_.index = 3
        for _, name in ipairs(flags) do REQUIRE(ekk.status_[name] == true, name) end
        return ekk
    end
    -- which flags an action leaves set
    local function left(ekk)
        local names = {}
        for _, name in ipairs(flags) do
            if ekk.status_[name] then names[#names + 1] = name end
        end
        return table.concat(names, " ")
    end
    local lp_and_solve = "initialised_for_new_lp initialised_for_solve"
    local without_values = lp_and_solve .. " has_basis has_ar_matrix has_nla has_dual_steepest_edge_weights " ..
        "has_invert has_fresh_invert"
    local ekk = fresh()
    ekk:updateStatus(LpAction.kNewCosts)
    REQUIRE(left(ekk) == without_values)
    REQUIRE(ekk.dual_ray_record_.index == 2)
    ekk = fresh()
    ekk:updateStatus(LpAction.kNewBounds)
    REQUIRE(left(ekk) == without_values)
    ekk = fresh()
    ekk:updateStatus(LpAction.kNewBasis)
    REQUIRE(left(ekk) == lp_and_solve .. " has_nla")
    REQUIRE(ekk.dual_ray_record_.index == H.kNoRayIndex and ekk.primal_ray_record_.index == H.kNoRayIndex)
    for _, action in ipairs({ LpAction.kScale, LpAction.kScaledCol, LpAction.kScaledRow }) do
        ekk = fresh()
        ekk:updateStatus(action)
        REQUIRE(left(ekk) == lp_and_solve)
    end
    ekk = fresh()
    ekk:updateStatus(LpAction.kBacktracking)
    REQUIRE(left(ekk) == lp_and_solve .. " has_basis has_nla has_dual_steepest_edge_weights has_invert has_fresh_invert")
    -- a change of the dimensions clears everything
    for _, action in ipairs({ LpAction.kNewCols, LpAction.kNewRows, LpAction.kDelCols, LpAction.kDelNonbasicCols,
        LpAction.kDelRows }) do
        ekk = fresh()
        local lp_table, basis_index = ekk.lp_, ekk.basis_.basicIndex_
        ekk:updateStatus(action)
        REQUIRE(left(ekk) == "")
        REQUIRE(rawequal(ekk.lp_, lp_table))
        REQUIRE(ekk.lp_.num_col_ == 0 and ekk.lp_.num_row_ == 0)
        REQUIRE(ekk.basis_.basicIndex_ == basis_index and basis_index.n == 0)
        REQUIRE(ekk.options_ == nil and ekk.callback_ == nil and ekk.timer_ == nil)
        REQUIRE(ekk.info_.workCost_.n == 0 and ekk.info_.baseValue_.n == 0)
        REQUIRE(ekk.info_.num_primal_infeasibilities == H.kHighsIllegalInfeasibilityCount)
        REQUIRE(ekk.info_.max_primal_infeasibility == H.kHighsIllegalInfeasibilityMeasure)
        REQUIRE(ekk.simplex_nla_.lp_ == nil)
        REQUIRE(ekk.ar_matrix_.num_row_ == 0)
        REQUIRE(ekk.model_status_ == HighsModelStatus.kNotset)
    end
    -- the interface calls for added and deleted columns and rows do the same
    ekk = fresh()
    ekk:deleteCols({})
    REQUIRE(left(ekk) == "")
    ekk = fresh()
    ekk:deleteRows({})
    REQUIRE(left(ekk) == "")
    ekk = fresh()
    ekk:addCols(boundKindsLp(), boundKindsLp().a_matrix_)
    REQUIRE(left(ekk) == "")
    ekk = fresh()
    ekk:addRows(boundKindsLp(), boundKindsLp().a_matrix_)
    REQUIRE(left(ekk) == "")

    -- the invalidations
    ekk = fresh()
    ekk:invalidateBasisArtifacts()
    REQUIRE(left(ekk) == lp_and_solve .. " has_basis has_nla")
    ekk = fresh()
    ekk:invalidateBasis()
    REQUIRE(left(ekk) == lp_and_solve .. " has_nla")
    ekk = fresh()
    ekk:invalidateBasisMatrix()
    REQUIRE(left(ekk) == lp_and_solve)
    ekk = fresh()
    ekk.simplex_stats_.num_invert = 3
    ekk:invalidate()
    REQUIRE(left(ekk) == "")
    REQUIRE(ekk.simplex_stats_.num_invert == 0)
    REQUIRE(ekk.lp_.num_col_ == 7) -- the data stay
    -- the clearing of the status, piece by piece
    ekk = fresh()
    ekk:clearNlaInvertStatus()
    REQUIRE(ekk.status_.has_invert == false and ekk.status_.has_fresh_invert == false and ekk.status_.has_nla)
    ekk:clearNlaStatus()
    REQUIRE(ekk.status_.has_nla == false and ekk.status_.has_basis == false and ekk.status_.has_ar_matrix)
    ekk:clearEkkDataStatus()
    REQUIRE(left(ekk) == lp_and_solve)
    ekk = fresh()
    ekk:clearEkkAllStatus()
    REQUIRE(left(ekk) == "")
    -- the clearing of the data
    ekk = fresh()
    ekk.info_.update_limit = 9
    ekk.info_.col_aq_density = 0.5
    ekk.iteration_count_ = 4
    ekk.cost_scale_ = 2
    ekk:addBadBasisChange(0, 7, 1, H.BadBasisChangeReason.kCycling)
    ekk:clearEkkData()
    REQUIRE(ekk.info_.workCost_.n == 0)
    REQUIRE(ekk.iteration_count_ == 0 and ekk.cost_scale_ == 1)
    REQUIRE(ekk.bad_basis_change_.n == 0)
    REQUIRE(ekk.ar_matrix_.num_row_ == 0 and ekk.scaled_a_matrix_.num_row_ == 0)
    REQUIRE(ekk.dual_ray_record_.index == H.kNoRayIndex)
    REQUIRE(ekk.lp_.num_col_ == 7) -- not the LP, the basis or the NLA
    REQUIRE(ekk.basis_.basicIndex_.n == 5)
    REQUIRE(ekk.info_.update_limit == 9)
    REQUIRE(ekk.info_.col_aq_density == 0.5)
    ekk:clearEkkNlaInfo()
    REQUIRE(ekk.info_.update_limit == 0 and ekk.info_.factor_pivot_threshold == 0)
    ekk:clearEkkControlInfo()
    REQUIRE(ekk.info_.col_aq_density == 0 and ekk.info_.dual_col_density == 0)
    ekk.dual_edge_weight_ = H.vecAssign(ekk.dual_edge_weight_, 5, 1)
    ekk:clearEkkDualEdgeWeightData()
    REQUIRE(ekk.dual_edge_weight_.n == 0 and ekk.scattered_dual_edge_weight_.n == 0)
    ekk:clearEkkLp()
    REQUIRE(ekk.lp_.num_col_ == 0 and ekk.lp_name_ == "")
    ekk:clearEkkPointers()
    REQUIRE(ekk.options_ == nil)
end)

TEST_CASE("Package4a-HEkk-strategy-and-bailout", "[highs_test_package4a]", function()
    local options = makeOptions()
    local ekk = prepare(boundKindsLp(), nil, options)
    local info = ekk.info_
    -- the strategy: the option, or by the feasibility of the basis when HiGHS is left to choose
    options.simplex_strategy = H.kSimplexStrategyChoose
    info.num_primal_infeasibilities = 2
    ekk:chooseSimplexStrategyThreads(options, info)
    REQUIRE(info.simplex_strategy == H.kSimplexStrategyDual)
    REQUIRE(info.min_concurrency == 1 and info.num_concurrency == 1 and info.max_concurrency == 1)
    info.num_primal_infeasibilities = 0
    info.num_dual_infeasibilities = 1
    ekk:chooseSimplexStrategyThreads(options, info)
    REQUIRE(info.simplex_strategy == H.kSimplexStrategyPrimal)
    options.simplex_strategy = H.kSimplexStrategyDual
    ekk:chooseSimplexStrategyThreads(options, info)
    REQUIRE(info.simplex_strategy == H.kSimplexStrategyDual)
    options.simplex_strategy = H.kSimplexStrategyDualTasks
    ekk:chooseSimplexStrategyThreads(options, info)
    REQUIRE(info.simplex_strategy == H.kSimplexStrategyDualTasks)
    REQUIRE(info.min_concurrency == 3 and info.max_concurrency == 8 and info.num_concurrency == 8)
    options.simplex_strategy = H.kSimplexStrategyDualMulti
    options.simplex_max_concurrency = 4
    ekk:chooseSimplexStrategyThreads(options, info)
    REQUIRE(info.min_concurrency == 1 and info.max_concurrency == 4 and info.num_concurrency == 4)
    options.simplex_strategy = H.kSimplexStrategyDual
    options.simplex_max_concurrency = 8

    REQUIRE(ekk:simplexStrategyToString(H.kSimplexStrategyChoose) == "choose simplex solver")
    REQUIRE(ekk:simplexStrategyToString(H.kSimplexStrategyDual) == "dual simplex solver")
    REQUIRE(ekk:simplexStrategyToString(H.kSimplexStrategyDualTasks) == "parallel dual simplex solver - SIP")
    REQUIRE(ekk:simplexStrategyToString(H.kSimplexStrategyDualMulti) == "parallel dual simplex solver - PAMI")
    REQUIRE(ekk:simplexStrategyToString(H.kSimplexStrategyPrimal) == "primal simplex solver")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonCleanup) == "Perturbation cleanup")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonNo) == "No reason")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonUpdateLimitReached) == "Update limit reached")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonSyntheticClockSaysInvert) == "Synthetic clock")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonPossiblyOptimal) == "Possibly optimal")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonPossiblyPhase1Feasible) == "Possibly phase 1 feasible")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonPossiblyPrimalUnbounded) == "Possibly primal unbounded")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonPossiblyDualUnbounded) == "Possibly dual unbounded")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonPossiblySingularBasis) == "Possibly singular basis")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonPrimalInfeasibleInPrimalSimplex) ==
        "Primal infeasible in primal simplex")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonChooseColumnFail) == "Choose column failure")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonExcessivePrimalValue) == "Excessive primal value")
    REQUIRE(ekk:rebuildReason(H.kRebuildReasonForceRefactor) == "Unidentified")

    -- whether to make a new factor at a rebuild
    info.update_count = 0
    REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonSyntheticClockSaysInvert) == false)
    info.update_count = 3
    REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonSyntheticClockSaysInvert) == true)
    REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonPossiblySingularBasis) == true)
    -- for these reasons only if the factor solves badly, which it does not
    for _, reason in ipairs({ H.kRebuildReasonNo, H.kRebuildReasonPossiblyOptimal,
        H.kRebuildReasonPossiblyPhase1Feasible, H.kRebuildReasonPossiblyPrimalUnbounded,
        H.kRebuildReasonPossiblyDualUnbounded, H.kRebuildReasonPrimalInfeasibleInPrimalSimplex }) do
        REQUIRE(ekk:rebuildRefactor(reason) == false)
    end
    options.rebuild_refactor_solution_error_tolerance = 0 -- no test of the solves
    REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonPossiblyOptimal) == false)
    options.rebuild_refactor_solution_error_tolerance = 1e-8
    options.no_unnecessary_rebuild_refactor = false
    REQUIRE(ekk:rebuildRefactor(H.kRebuildReasonPossiblyOptimal) == true)
    options.no_unnecessary_rebuild_refactor = true
    info.update_count = 0

    -- bailing out: the iteration limit, the time limit, the callback, and a cancelled solve
    REQUIRE(ekk:bailout() == false)
    REQUIRE(ekk.solve_bailout_ == false)
    options.simplex_iteration_limit = 5
    ekk.iteration_count_ = 5
    REQUIRE(ekk:bailout() == true)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kIterationLimit)
    REQUIRE(ekk.solve_bailout_ == true)
    REQUIRE(ekk:bailout() == true) -- once decided, it stays
    options.simplex_iteration_limit = H.kHighsIInf
    ekk.solve_bailout_ = false
    ekk.model_status_ = HighsModelStatus.kNotset
    REQUIRE(ekk:bailout() == false)
    ekk.timer_ = { read = function() return 11 end }
    options.time_limit = 10
    REQUIRE(ekk:bailout() == true)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kTimeLimit)
    options.time_limit = inf
    ekk.solve_bailout_ = false
    ekk.model_status_ = HighsModelStatus.kNotset
    REQUIRE(ekk:bailout() == false)
    local asked = {}
    local interrupt = false
    ekk.callback_ = {
        user_callback = function() end,
        active = { [H.kCallbackSimplexInterrupt] = true },
        data_out = {},
        clearHighsCallbackOutput = function(self) asked.cleared = true end,
        callbackAction = function(self, callback_type, message)
            asked.callback_type, asked.message = callback_type, message
            asked.iteration_count = self.data_out.simplex_iteration_count
            return interrupt
        end,
    }
    REQUIRE(ekk:bailout() == false)
    REQUIRE(asked.cleared == true)
    REQUIRE(asked.callback_type == H.kCallbackSimplexInterrupt)
    REQUIRE(asked.message == "Simplex interrupt")
    REQUIRE(asked.iteration_count == 5)
    interrupt = true
    REQUIRE(ekk:bailout() == true)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kInterrupt)
    ekk.callback_.active[H.kCallbackSimplexInterrupt] = false
    ekk.solve_bailout_ = false
    ekk.model_status_ = HighsModelStatus.kNotset
    REQUIRE(ekk:bailout() == false)
    ekk.callback_ = nil
    -- H.tick() is where the game gets the frame back; it says when the solve has been cancelled
    local tick = H.tick
    local ticks = 0
    H.tick = function()
        ticks = ticks + 1
        return ticks > 1
    end
    local ok, first, second = pcall(function() return ekk:bailout(), ekk:bailout() end)
    H.tick = tick
    REQUIRE(ok)
    REQUIRE(first == false and second == true)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kInterrupt)

    -- the condition number of the basis matrix: exactly, and Hager's estimate of it (a lower bound)
    local random = Random(753)
    for trial = 1, 5 do
        local m = 5 + trial
        local lp = randomLp(random, m + 4, m, 0.45)
        local ekk2 = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, floor(m / 2) + 1), random))
        local B = basisMatrix(ekk2.lp_, denseOf(ekk2.lp_), ekk2.basis_.basicIndex_)
        local norm_B, norm_inverse = 0, 0
        for k = 0, m - 1 do
            local unit, column_norm = {}, 0
            for i = 0, m - 1 do
                unit[i] = (i == k) and 1 or 0
                column_norm = column_norm + abs(B[i][k])
            end
            norm_B = max(norm_B, column_norm)
            local inverse_column = gauss(B, m, unit)
            local inverse_norm = 0
            for i = 0, m - 1 do inverse_norm = inverse_norm + abs(inverse_column[i]) end
            norm_inverse = max(norm_inverse, inverse_norm)
        end
        local kappa = norm_B * norm_inverse
        REQUIRE(Approx(ekk2:computeBasisCondition(ekk2.lp_, true), kappa, 1e-9))
        local estimate = ekk2:computeBasisCondition()
        REQUIRE(estimate <= kappa * (1 + 1e-9))
        REQUIRE(estimate > 0)
        REQUIRE(estimate == ekk2:computeBasisCondition(ekk2.lp_, false, false))
        REQUIRE(ekk2:factorSolveError() <= 1e-9)
    end
end)

TEST_CASE("Package4a-HEkk-returnFromSolve", "[highs_test_package4a]", function()
    local random = Random(3030)
    local kDual, kPrimal = SimplexAlgorithm.kDual, SimplexAlgorithm.kPrimal
    local function start(status, algorithm)
        local lp = randomLp(random, 11, 7, 0.4)
        local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 4), random))
        ekk.model_status_ = status
        ekk.exit_algorithm_ = algorithm
        ekk.info_.valid_backtracking_basis_ = true
        return ekk
    end
    local function statusOf(count)
        return (count == 0) and H.kSolutionStatusFeasible or H.kSolutionStatusInfeasible
    end
    local function checkReturned(ekk)
        REQUIRE(ekk.called_return_from_solve_ == true)
        REQUIRE(ekk.info_.valid_backtracking_basis_ == false)
        REQUIRE(ekk.return_primal_solution_status_ == statusOf(ekk.info_.num_primal_infeasibilities))
        REQUIRE(ekk.return_dual_solution_status_ == statusOf(ekk.info_.num_dual_infeasibilities))
        for k = 0, ekk.lp_.num_row_ - 1 do REQUIRE(ekk.info_.workDual_[ekk.basis_.basicIndex_[k]] == 0) end
        REQUIRE(ekk.status_.has_primal_objective_value)
    end

    -- an error: nothing more is known
    local ekk = start(HighsModelStatus.kNotset, kDual)
    REQUIRE(ekk:returnFromSolve(HighsStatus.kError) == HighsStatus.kError)
    REQUIRE(ekk.called_return_from_solve_ == true)
    REQUIRE(ekk.return_primal_solution_status_ == H.kSolutionStatusNone)
    REQUIRE(ekk.return_dual_solution_status_ == H.kSolutionStatusNone)

    -- optimal: the records of the infeasibilities are those of the solver
    ekk = start(HighsModelStatus.kOptimal, kDual)
    ekk.info_.num_primal_infeasibilities = 0
    ekk.info_.num_dual_infeasibilities = 0
    REQUIRE(ekk:returnFromSolve(HighsStatus.kOk) == HighsStatus.kOk)
    checkReturned(ekk)
    REQUIRE(ekk.return_primal_solution_status_ == H.kSolutionStatusFeasible)
    REQUIRE(ekk.return_dual_solution_status_ == H.kSolutionStatusFeasible)
    -- optimal, but not to the tolerances
    ekk = start(HighsModelStatus.kOptimal, kPrimal)
    ekk.info_.num_primal_infeasibilities = 1
    ekk.info_.num_dual_infeasibilities = 0
    REQUIRE(ekk:returnFromSolve(HighsStatus.kOk) == HighsStatus.kOk)
    REQUIRE(ekk.return_primal_solution_status_ == H.kSolutionStatusInfeasible)
    REQUIRE(ekk.return_dual_solution_status_ == H.kSolutionStatusFeasible)

    -- the limits, an interrupt and an unknown status: the perturbations of the costs and the bounds
    -- are taken out, and everything is computed again from the LP
    for _, status in ipairs({ HighsModelStatus.kObjectiveBound, HighsModelStatus.kObjectiveTarget,
        HighsModelStatus.kTimeLimit, HighsModelStatus.kIterationLimit, HighsModelStatus.kInterrupt,
        HighsModelStatus.kUnknown }) do
        ekk = start(status, kDual)
        ekk:initialiseCost(kDual, H.kSolvePhase2, true)
        ekk:initialiseBound(kPrimal, H.kSolvePhase2, true)
        ekk:computePrimal()
        ekk:computeDual()
        REQUIRE(ekk.info_.costs_perturbed and ekk.info_.bounds_perturbed)
        REQUIRE(ekk:returnFromSolve(HighsStatus.kWarning) == HighsStatus.kWarning)
        REQUIRE(ekk.info_.costs_perturbed == false and ekk.info_.bounds_perturbed == false)
        REQUIRE(ekk:debugNoShiftsOrPerturbations())
        checkWorkArrays(ekk)
        local zeroed = {}
        for k = 0, 6 do zeroed[ekk.basis_.basicIndex_[k]] = true end
        local _, dual = denseSimplex(ekk)
        for iVar = 0, 17 do
            if not zeroed[iVar] then REQUIRE(abs(ekk.info_.workDual_[iVar] - dual[iVar]) <= 1e-9 * max(1, abs(dual[iVar]))) end
        end
        checkInfeasibilities(ekk)
        checkReturned(ekk)
    end

    -- primal infeasible, found by the primal simplex in phase 1: the costs of the LP are put back
    ekk = start(HighsModelStatus.kInfeasible, kPrimal)
    for iVar = 0, 17 do ekk.info_.workCost_[iVar] = 0 end -- as phase 1 leaves them
    ekk:computeDual()
    REQUIRE(ekk:returnFromSolve(HighsStatus.kOk) == HighsStatus.kOk)
    checkWorkArrays(ekk)
    checkInfeasibilities(ekk)
    checkReturned(ekk)
    -- dual infeasible, found by the dual simplex in phase 1: the bounds of the LP are put back
    ekk = start(HighsModelStatus.kUnboundedOrInfeasible, kDual)
    ekk:initialiseBound(kDual, H.kSolvePhase1)
    ekk:initialiseNonbasicValueAndMove()
    ekk:computePrimal()
    local move = vecCopy(ekk.basis_.nonbasicMove_)
    REQUIRE(ekk:returnFromSolve(HighsStatus.kOk) == HighsStatus.kOk)
    for iVar = 0, 17 do
        REQUIRE(ekk.info_.workLower_[iVar] == ((iVar < 11) and ekk.lp_.col_lower_[iVar] or -ekk.lp_.row_upper_[iVar - 11]))
    end
    REQUIRE(vecEqual(ekk.basis_.nonbasicMove_, move))
    checkReturned(ekk)
    -- unbounded, found by the primal simplex
    ekk = start(HighsModelStatus.kUnbounded, kPrimal)
    REQUIRE(ekk:returnFromSolve(HighsStatus.kOk) == HighsStatus.kOk)
    checkInfeasibilities(ekk)
    checkReturned(ekk)
    -- a status that the simplex solvers cannot give
    ekk = start(HighsModelStatus.kModelEmpty, kDual)
    REQUIRE(ekk:returnFromSolve(HighsStatus.kOk) == HighsStatus.kError)

    -- returnFromEkkSolve: the statistics of the solve
    ekk = start(HighsModelStatus.kOptimal, kDual)
    ekk:initialiseSimplexStats()
    REQUIRE(ekk:getSimplexStats() == ekk.simplex_stats_)
    ekk.iteration_count_ = 14
    ekk.analysis_.col_aq_density, ekk.analysis_.row_ep_density = 0.25, 0.5
    ekk.analysis_.row_ap_density, ekk.analysis_.row_DSE_density = 0.75, 0.125
    REQUIRE(ekk:returnFromEkkSolve(HighsStatus.kWarning) == HighsStatus.kWarning)
    local stats = ekk.simplex_stats_
    REQUIRE(stats.valid == true)
    REQUIRE(stats.iteration_count == 14)
    REQUIRE(stats.last_invert_num_el == ekk.simplex_nla_.factor_.invert_num_el)
    REQUIRE(stats.last_factored_basis_num_el == ekk.simplex_nla_.factor_.basis_matrix_num_el)
    REQUIRE(stats.col_aq_density == 0.25 and stats.row_ep_density == 0.5)
    REQUIRE(stats.row_ap_density == 0.75 and stats.row_DSE_density == 0.125)
    ekk:reportSimplexStats(nil, "nothing is written")
end)

TEST_CASE("Package4a-HEkk-solve-optimal-basis", "[highs_test_package4a]", function()
    -- min x0 + 2 x1 with x >= 0 and x0 + x1 <= 4, x0 - x1 >= -3: the logical basis is optimal, so
    -- the solve ends before an engine is needed
    local d = { [0] = { [0] = 1, 1 }, { [0] = 1, -1 } }
    local lp = lpFromDense(d, 2, 2, { 1, 2 }, { 0, 0 }, { inf, inf }, { -inf, -3 }, { 4, inf }, nil, 1.5)
    local ekk = newEkk(lp)
    ekk.info_.allow_cost_shifting = false
    ekk:initialiseSimplexStats()
    REQUIRE(ekk:solve() == HighsStatus.kOk)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal)
    REQUIRE(ekk.debug_solve_call_num_ == 1)
    REQUIRE(ekk.status_.has_basis and ekk.status_.has_invert and ekk.status_.initialised_for_solve)
    REQUIRE(ekk.info_.num_primal_infeasibilities == 0 and ekk.info_.num_dual_infeasibilities == 0)
    REQUIRE(ekk.info_.primal_objective_value == 1.5)
    REQUIRE(ekk.info_.dual_objective_value == 1.5)
    REQUIRE(ekk.iteration_count_ == 0)
    REQUIRE(ekk.simplex_stats_.valid == true)
    REQUIRE(ekk.simplex_stats_.iteration_count == 0)
    REQUIRE(ekk.simplex_stats_.num_invert == 1)
    REQUIRE(ekk.analysis_.numRow == 2 and ekk.analysis_.numCol == 2 and ekk.analysis_.numTot == 4)
    REQUIRE(ekk.analysis_.model_name_ == "test")
    local solution = ekk:getSolution()
    REQUIRE(vecEqual(solution.col_value, vec(0, 0)))
    REQUIRE(vecEqual(solution.row_value, vec(0, 0)))
    REQUIRE(vecEqual(solution.col_dual, vec(1, 2)))
    -- solved again: the same answer, from the same factor
    REQUIRE(ekk:solve() == HighsStatus.kOk)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal)
    REQUIRE(ekk.debug_solve_call_num_ == 2)
    REQUIRE(ekk.simplex_stats_.num_invert == 1)
    -- a maximisation that is optimal at the logical basis
    lp = lpFromDense(d, 2, 2, { -1, -2 }, { 0, 0 }, { inf, inf }, { -inf, -3 }, { 4, inf }, H.ObjSense.kMaximize, 1.5)
    ekk = newEkk(lp)
    REQUIRE(ekk:solve() == HighsStatus.kOk)
    REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal)
    REQUIRE(ekk.info_.primal_objective_value == 1.5)
    REQUIRE(ekk.info_.dual_objective_value == -1.5) -- the dual objective is that of the minimisation
end)

TEST_CASE("Package4a-HEkk-solve-needs-an-engine", "[highs_test_package4a]", function()
    if H.HEkkDual and H.HEkkPrimal then
        SKIP("the dual and primal simplex engines are there: a solve does not stop for want of one")
    end
    -- not optimal at the logical basis: primal infeasible, so the dual simplex is wanted; primal
    -- feasible but not dual feasible, so (left to choose) the primal simplex
    local d = { [0] = { [0] = 1, 1 }, { [0] = 1, -1 } }
    local options = makeOptions()
    local lp = lpFromDense(d, 2, 2, { 1, 2 }, { 0, 0 }, { inf, inf }, { 2, -3 }, { 4, inf })
    local ekk = newEkk(lp, options)
    if not H.HEkkDual then
        local ok, message = pcall(ekk.solve, ekk)
        REQUIRE(ok == false)
        REQUIRE(tostring(message):find("not ported: HEkkDual", 1, true) ~= nil, tostring(message))
        REQUIRE(ekk.info_.simplex_strategy == H.kSimplexStrategyDual)
        REQUIRE(ekk.info_.num_primal_infeasibilities == 1)
    end
    if not H.HEkkPrimal then
        options.simplex_strategy = H.kSimplexStrategyChoose
        lp = lpFromDense(d, 2, 2, { -1, 2 }, { 0, 0 }, { inf, inf }, { -inf, -3 }, { 4, inf })
        ekk = newEkk(lp, options)
        local ok, message = pcall(ekk.solve, ekk)
        REQUIRE(ok == false)
        REQUIRE(tostring(message):find("not ported: HEkkPrimal", 1, true) ~= nil, tostring(message))
        REQUIRE(ekk.info_.simplex_strategy == H.kSimplexStrategyPrimal)
        REQUIRE(ekk.info_.num_dual_infeasibilities == 1)
    end
end)

TEST_CASE("Package4a-HEkk-dualize", "[highs_test_package4a]", function()
    -- The dual of  min c'x, L <= Ax <= U, l <= x <= u  that HEkk::dualize sets up has a column for
    -- each row, one more for each boxed column and each boxed row, and a row for each column.
    local lp = boundKindsLp()
    local n, m = 7, 5
    local a = denseOf(lp)
    local original = lp:copy()
    local ekk = newEkk(lp)
    REQUIRE(ekk:dualize() == HighsStatus.kOk)
    local dual = ekk.lp_
    REQUIRE(ekk.status_.is_dualized == true)
    REQUIRE(ekk.status_.has_basis == false and ekk.status_.has_nla == false and ekk.status_.has_ar_matrix == false)
    REQUIRE(ekk.original_num_col_ == n and ekk.original_num_row_ == m)
    REQUIRE(ekk.original_num_nz_ == original:numNz())
    REQUIRE(ekk.original_offset_ == 2.5)
    REQUIRE(vecEqual(ekk.original_col_cost_, original.col_cost_))
    REQUIRE(vecEqual(ekk.original_col_lower_, original.col_lower_))
    REQUIRE(vecEqual(ekk.original_col_upper_, original.col_upper_))
    REQUIRE(vecEqual(ekk.original_row_lower_, original.row_lower_))
    REQUIRE(vecEqual(ekk.original_row_upper_, original.row_upper_))
    -- the boxed columns (2, 3 and 6) and the boxed row (2)
    REQUIRE(vecEqual(ekk.upper_bound_col_, vec(2, 3, 6)))
    REQUIRE(vecEqual(ekk.upper_bound_row_, vec(2)))
    REQUIRE(dual.num_col_ == m + 3 + 1)
    REQUIRE(dual.num_row_ == n)
    REQUIRE(dual.sense_ == H.ObjSense.kMaximize)
    REQUIRE(dual.a_matrix_:isColwise())
    REQUIRE(dual.a_matrix_.num_col_ == 9 and dual.a_matrix_.num_row_ == 7)
    REQUIRE(dual.col_cost_.n == 9 and dual.col_lower_.n == 9 and dual.col_upper_.n == 9)
    REQUIRE(dual.row_lower_.n == 7 and dual.row_upper_.n == 7)
    -- the rows of the dual: A'y (<=, >=, =) c by the bounds of the column
    local c = original.col_cost_
    --                  lower only, upper only, boxed, boxed, fixed, free, boxed
    REQUIRE(vecEqual(dual.row_lower_, vec(-inf, c[1], -inf, -inf, -inf, c[5], -inf)))
    REQUIRE(vecEqual(dual.row_upper_, vec(c[0], inf, c[2], c[3], inf, c[5], c[6])))
    -- the columns of the dual for the rows: the sign of the dual by the kind of row
    --                  upper only, lower only, boxed, equality, free; then the upper bounds
    REQUIRE(vecEqual(dual.col_lower_, vec(-inf, 0, 0, -inf, 0, -inf, -inf, -inf, -inf)))
    REQUIRE(vecEqual(dual.col_upper_, vec(0, inf, inf, inf, 0, 0, 0, 0, 0)))
    -- the matrix: the transpose, a unit column for each boxed column, and the boxed rows once more
    local ad = denseOf(dual)
    for j = 0, n - 1 do
        for i = 0, m - 1 do REQUIRE(ad[j][i] == a[i][j]) end
        REQUIRE(ad[j][5] == ((j == 2) and 1 or 0))
        REQUIRE(ad[j][6] == ((j == 3) and 1 or 0))
        REQUIRE(ad[j][7] == ((j == 6) and 1 or 0))
        REQUIRE(ad[j][8] == a[2][j])
    end
    -- the costs: the bound of the row (or of the column) less the activity at the finite bounds
    -- that the primal variables are shifted to, and the offset is the cost of that shift
    local shift = {}
    for j = 0, n - 1 do
        local lower, upper = original.col_lower_[j], original.col_upper_[j]
        shift[j] = (lower > -inf) and lower or ((upper < inf) and upper or 0)
    end
    local offset = 2.5
    for j = 0, n - 1 do offset = offset + c[j] * shift[j] end
    REQUIRE(dual.offset_ == offset)
    local function activity(i)
        local sum = 0
        for j = 0, n - 1 do sum = sum + a[i][j] * shift[j] end
        return sum
    end
    local side = { [0] = 6, 2, -4, 3, 0 } -- upper, lower, lower (boxed), both, none
    for i = 0, m - 1 do REQUIRE(dual.col_cost_[i] == side[i] - activity(i)) end
    REQUIRE(dual.col_cost_[5] == 4 - shift[2])
    REQUIRE(dual.col_cost_[6] == 2 - shift[3])
    REQUIRE(dual.col_cost_[7] == 3 - shift[6])
    REQUIRE(dual.col_cost_[8] == 1 - activity(2))

    ekk:clearEkkDualize()
    REQUIRE(ekk.original_col_cost_.n == 0 and ekk.upper_bound_col_.n == 0 and ekk.upper_bound_row_.n == 0)

    -- nothing to undo when the LP was not dualised; undoing needs a solve
    local ekk2 = newEkk(boundKindsLp())
    REQUIRE(ekk2:undualize() == HighsStatus.kOk)
    REQUIRE(ekk2:unpermute() == HighsStatus.kOk)
    REQUIRE(ekk2:permute() == HighsStatus.kError)
end)

TEST_CASE("Package4a-HEkk-undualize", "[highs_test_package4a]", function()
    -- A primal LP whose dual is optimal at a basis that can be written down: the primal basis that
    -- undualize derives from it is optimal too, so its solve ends without an engine.
    --   min x0 + 2 x1,  x0 + x1 >= 2,  x0 - x1 <= 1,  x >= 0:  the optimum is x = (1.5, 0.5), which costs 2.5
    local d = { [0] = { [0] = 1, 1 }, { [0] = 1, -1 } }
    local lp = lpFromDense(d, 2, 2, { 1, 2 }, { 0, 0 }, { inf, inf }, { 2, -inf }, { inf, 1 })
    local ekk = newEkk(lp)
    REQUIRE(ekk:dualize() == HighsStatus.kOk)
    REQUIRE(ekk.lp_.num_col_ == 2 and ekk.lp_.num_row_ == 2)
    -- the dual:  max 2 y0 + y1,  y0 + y1 <= 1,  y0 - y1 <= 2,  y0 >= 0, y1 <= 0:  optimum y = (1.5, -0.5),
    -- where both dual columns are basic, so both primal rows are nonbasic and both primal columns basic
    local dual_basis = H.HighsBasis.new()
    dual_basis.valid = true
    dual_basis.debug_origin_name = "dual optimal"
    dual_basis.col_status = vec(HighsBasisStatus.kBasic, HighsBasisStatus.kBasic)
    dual_basis.row_status = vec(HighsBasisStatus.kUpper, HighsBasisStatus.kUpper)
    REQUIRE(ekk:setBasis(dual_basis) == HighsStatus.kOk)
    ekk:initialiseForSolve()
    REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal)
    REQUIRE(Approx(ekk.info_.primal_objective_value, 2.5, 1e-12))
    ekk.iteration_count_ = 3
    -- As after the iterations of a solve: the factor is not fresh. (With a fresh factor of the dual
    -- LP, HEkk::computeFactor returns at once, in HiGHS as here, and the primal LP gets no factor.)
    ekk.status_.has_fresh_invert = false
    REQUIRE(ekk:undualize() == HighsStatus.kOk)
    REQUIRE(ekk.status_.is_dualized == false)
    local primal = ekk.lp_
    REQUIRE(primal.num_col_ == 2 and primal.num_row_ == 2)
    REQUIRE(primal.sense_ == H.ObjSense.kMinimize)
    REQUIRE(primal.offset_ == 0)
    REQUIRE(vecEqual(primal.col_cost_, vec(1, 2)))
    REQUIRE(vecEqual(primal.col_lower_, vec(0, 0)) and vecEqual(primal.col_upper_, vec(inf, inf)))
    REQUIRE(vecEqual(primal.row_lower_, vec(2, -inf)) and vecEqual(primal.row_upper_, vec(inf, 1)))
    REQUIRE(primal.a_matrix_:isColwise())
    local a = denseOf(primal)
    REQUIRE(a[0][0] == 1 and a[0][1] == 1 and a[1][0] == 1 and a[1][1] == -1)
    REQUIRE(ekk.original_col_cost_.n == 0)
    -- the primal basis: the columns basic, the rows at the bounds they have
    REQUIRE(vecEqual(ekk.basis_.nonbasicFlag_, vec(0, 0, 1, 1)))
    REQUIRE(ekk.basis_.nonbasicMove_[2] == -1) -- row 0 at its lower bound
    REQUIRE(ekk.basis_.nonbasicMove_[3] == 1) -- row 1 at its upper bound
    -- and its solve
    REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal)
    REQUIRE(ekk.iteration_count_ == 3)
    REQUIRE(Approx(ekk.info_.primal_objective_value, 2.5, 1e-12))
    local solution = ekk:getSolution()
    REQUIRE(Approx(solution.col_value[0], 1.5, 1e-12) and Approx(solution.col_value[1], 0.5, 1e-12))
    REQUIRE(Approx(solution.row_dual[0], 1.5, 1e-12) and Approx(solution.row_dual[1], -0.5, 1e-12))
end)

-- Every nonsingular basis of the LP of an HEkk that is optimal: calls visit(ekk) for each, with a
-- fresh HEkk made by make(). With no boxed variable a basis fixes where the nonbasic ones are.
local function eachOptimalBasis(make, visit)
    local probe = make()
    local num_col, num_row = probe.lp_.num_col_, probe.lp_.num_row_
    local total = num_col + num_row
    local chosen = {}
    local function choose(first, count)
        if count == num_row then
            local is_basic = {}
            for at = 1, count do is_basic[chosen[at]] = true end
            local ekk = make()
            REQUIRE(ekk:setBasis(highsBasisFor(ekk.lp_, is_basic)) == HighsStatus.kOk)
            ekk:initialiseForSolve()
            if ekk.simplex_nla_.factor_.rank_deficiency == 0 and ekk.model_status_ == HighsModelStatus.kOptimal then
                visit(ekk)
            end
            return
        end
        for iVar = first, total - 1 do
            chosen[count + 1] = iVar
            choose(iVar + 1, count + 1)
        end
    end
    choose(0, 0)
end

TEST_CASE("Package4a-HEkk-dualize-undualize-boxed", "[highs_test_package4a]", function()
    -- LPs with boxed columns and rows, whose upper bounds become extra columns of the dual. The
    -- optimal basis of the dual LP is found by trying every basis; the primal basis that undualize
    -- derives from it has to be optimal, with the objective that strong duality demands, at a
    -- point that is feasible for the primal LP.
    local d = { [0] = { [0] = 1, 1, 1 }, { [0] = 1, -1, 0 }, { [0] = 0, 1, 2 } }
    local lps = {
        -- one boxed column, one boxed row
        function()
            return lpFromDense(d, 3, 3, { -1, -2, 1 }, { 0, 0, 0 }, { 3, inf, inf }, { 1, -2, -inf }, { 4, inf, 5 },
                nil, 0.5)
        end,
        -- every column boxed, with bounds away from zero; a boxed row, a row bounded below and an equation
        function()
            return lpFromDense(d, 3, 3, { -1, -2.5, 1 }, { 0.5, -1, 0 }, { 3, 6, 2 }, { 1, -2.25, 3 }, { 4.5, inf, 3 },
                nil, 0.5)
        end,
    }
    local extra_columns = { 2, 4 }
    for at, newLp in ipairs(lps) do
        local num_optimal = 0
        eachOptimalBasis(function()
            local ekk = newEkk(newLp())
            REQUIRE(ekk:dualize() == HighsStatus.kOk)
            REQUIRE(ekk.lp_.num_col_ == 3 + extra_columns[at] and ekk.lp_.num_row_ == 3)
            return ekk
        end, function(ekk)
            num_optimal = num_optimal + 1
            local dual_objective = ekk.info_.primal_objective_value
            ekk.status_.has_fresh_invert = false -- as after the iterations of a solve
            REQUIRE(ekk:undualize() == HighsStatus.kOk)
            REQUIRE(ekk.status_.is_dualized == false)
            REQUIRE(ekk.lp_:equalButForNames(newLp()))
            -- the primal basis is optimal, so the solve needed no iteration
            REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal)
            REQUIRE(Approx(ekk.info_.primal_objective_value, dual_objective, 1e-12, 1e-12))
            checkWorkArrays(ekk)
            checkAgainstDense(ekk, 1e-10)
            checkInfeasibilities(ekk)
            -- and it is a vertex of the primal LP: feasible, with the objective of the dual
            local solution = ekk:getSolution()
            local lp = ekk.lp_
            local objective = lp.offset_
            for j = 0, 2 do
                objective = objective + lp.col_cost_[j] * solution.col_value[j]
                REQUIRE(solution.col_value[j] >= lp.col_lower_[j] - 1e-9 and solution.col_value[j] <= lp.col_upper_[j] + 1e-9)
            end
            for i = 0, 2 do
                REQUIRE(solution.row_value[i] >= lp.row_lower_[i] - 1e-9 and solution.row_value[i] <= lp.row_upper_[i] + 1e-9)
            end
            REQUIRE(Approx(objective, dual_objective, 1e-12, 1e-12))
        end)
        REQUIRE(num_optimal >= 1)
    end
end)

-- ---------------------------------------------------------------------------------------------
-- HEkkDebug: the checks that return a status
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-HEkk-debug", "[highs_test_package4a]", function()
    local random = Random(7007)
    local kOk, kNotChecked, kLogicalError = HighsDebugStatus.kOk, HighsDebugStatus.kNotChecked,
        HighsDebugStatus.kLogicalError
    local kDual, kPrimal = SimplexAlgorithm.kDual, SimplexAlgorithm.kPrimal
    local options = makeOptions()
    local lp = randomLp(random, 11, 7, 0.4)
    local n, m = 11, 7
    local ekk = prepare(lp, highsBasisFor(lp, chooseBasis(random, lp, 4), random), options)
    local basis, info = ekk.basis_, ekk.info_

    -- At the default level nothing is checked
    REQUIRE(ekk:debugBasisConsistent() == kNotChecked)
    REQUIRE(ekk:debugNonbasicFlagConsistent() == kNotChecked)
    REQUIRE(ekk:debugNonbasicMove(ekk.lp_) == kNotChecked)
    REQUIRE(ekk:debugBasisCorrect(ekk.lp_) == kNotChecked)
    REQUIRE(ekk:debugOkForSolve(kDual, 2) == kNotChecked)
    REQUIRE(ekk:debugSimplex("test", kDual, 2) == kNotChecked)
    REQUIRE(ekk:debugUpdatedDual(1, 2) == kNotChecked)
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kNotChecked)
    REQUIRE(ekk:debugNlaCheckInvert("test") == kNotChecked)
    REQUIRE(ekk:debugNonbasicFreeColumnSet(0, H.HSet.new()) == kNotChecked)
    REQUIRE(ekk:debugRowMatrix() == kOk)
    REQUIRE(ekk:debugNlaScalingOk(ekk.lp_) == true)

    -- At the cheap level the consistency of the basis is
    options.highs_debug_level = H.kHighsDebugLevelCheap
    REQUIRE(ekk:debugBasisConsistent() == kOk)
    REQUIRE(ekk:debugNonbasicFlagConsistent() == kOk)
    REQUIRE(ekk:debugBasisCorrect(ekk.lp_) == kOk)
    REQUIRE(ekk:debugNonbasicMove(ekk.lp_) == kNotChecked)
    REQUIRE(ekk:debugOkForSolve(kDual, 2) == kOk)
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kNotChecked)
    -- a basic variable listed twice
    local keep = basis.basicIndex_[1]
    basis.basicIndex_[1] = basis.basicIndex_[0]
    REQUIRE(ekk:debugBasisConsistent() == kLogicalError)
    REQUIRE(ekk:debugNonbasicFlagConsistent() == kOk)
    REQUIRE(ekk:debugBasisCorrect(ekk.lp_) == kLogicalError)
    basis.basicIndex_[1] = keep
    -- a nonbasic variable in the list of the basic ones
    local nonbasic = 0
    while basis.nonbasicFlag_[nonbasic] == 0 do nonbasic = nonbasic + 1 end
    basis.basicIndex_[1] = nonbasic
    REQUIRE(ekk:debugBasisConsistent() == kLogicalError)
    basis.basicIndex_[1] = keep
    -- the wrong number of basic variables
    basis.nonbasicFlag_[nonbasic] = 0
    REQUIRE(ekk:debugNonbasicFlagConsistent() == kLogicalError)
    REQUIRE(ekk:debugBasisConsistent() == kLogicalError)
    basis.nonbasicFlag_[nonbasic] = 1
    -- vectors of the wrong size
    basis.nonbasicFlag_.n = n + m - 1
    REQUIRE(ekk:debugNonbasicFlagConsistent() == kLogicalError)
    basis.nonbasicFlag_.n = n + m
    basis.basicIndex_.n = m - 1
    REQUIRE(ekk:debugBasisConsistent() == kLogicalError)
    basis.basicIndex_.n = m
    REQUIRE(ekk:debugBasisConsistent() == kOk)

    -- At the costly level also the moves of the nonbasic variables against the bounds
    options.highs_debug_level = H.kHighsDebugLevelCostly
    REQUIRE(ekk:debugNonbasicMove(ekk.lp_) == kOk)
    REQUIRE(ekk:debugBasisCorrect(ekk.lp_) == kOk)
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kOk)
    REQUIRE(ekk:debugNlaCheckInvert("test") == kOk)
    REQUIRE(ekk:debugOkForSolve(kDual, 2) == kOk)
    REQUIRE(ekk:debugOkForSolve(kPrimal, 2) == kOk)
    REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == true)
    for iVar = 0, n + m - 1 do REQUIRE(ekk:debugOneNonbasicMoveVsWorkArraysOk(iVar) == true) end
    -- every kind of nonbasic variable with a wrong move
    local function nonbasicOfKind(lower_finite, upper_finite, fixed)
        for iVar = 0, n + m - 1 do
            local lower, upper = info.workLower_[iVar], info.workUpper_[iVar]
            if basis.nonbasicFlag_[iVar] == 1 and (lower > -inf) == lower_finite and (upper < inf) == upper_finite
                and (lower == upper) == fixed then
                return iVar
            end
        end
    end
    local wrong_moves = { { true, false, false, -1 }, { false, true, false, 1 }, { true, true, false, 0 },
        { true, true, true, 1 }, { false, false, false, 1 } }
    local kinds_seen = 0
    for _, case in ipairs(wrong_moves) do
        local iVar = nonbasicOfKind(case[1], case[2], case[3])
        if iVar then
            kinds_seen = kinds_seen + 1
            local move = basis.nonbasicMove_[iVar]
            basis.nonbasicMove_[iVar] = case[4]
            REQUIRE(ekk:debugNonbasicMove(ekk.lp_) == kLogicalError)
            REQUIRE(ekk:debugBasisCorrect(ekk.lp_) == kLogicalError)
            REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kLogicalError)
            REQUIRE(ekk:debugOneNonbasicMoveVsWorkArraysOk(iVar) == false)
            REQUIRE(ekk:debugOkForSolve(kDual, 2) == kLogicalError)
            basis.nonbasicMove_[iVar] = move
            -- and with the right move, but off its bound
            local value = info.workValue_[iVar]
            info.workValue_[iVar] = value + 0.5
            REQUIRE(ekk:debugOneNonbasicMoveVsWorkArraysOk(iVar) == false)
            REQUIRE(ekk:debugOkForSolve(kDual, 2) == kLogicalError)
            info.workValue_[iVar] = value
        end
    end
    REQUIRE(kinds_seen >= 4)
    REQUIRE(ekk:debugNonbasicMove(ekk.lp_) == kOk)
    basis.nonbasicMove_.n = n + m + 1
    REQUIRE(ekk:debugNonbasicMove(ekk.lp_) == kLogicalError)
    basis.nonbasicMove_.n = n + m

    -- the work arrays against the LP
    local function spoil(vector, iVar, check)
        local value = vector[iVar]
        vector[iVar] = (value == inf or value == -inf) and 0 or value + 1
        check()
        vector[iVar] = value
    end
    local structural, logical = 0, n + 2 -- column 0 is lower only, row 2 boxed
    spoil(info.workLower_, structural, function()
        REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == false)
        REQUIRE(ekk:debugWorkArraysOk(kDual, 1) == true) -- the bounds of dual phase 1 are not the LP's
        REQUIRE(ekk:debugOkForSolve(kDual, 2) == kLogicalError)
        info.bounds_perturbed = true
        REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == true) -- nor are perturbed bounds
        info.bounds_perturbed = false
    end)
    spoil(info.workUpper_, logical, function() REQUIRE(ekk:debugWorkArraysOk(kPrimal, 2) == false) end)
    spoil(info.workLower_, logical, function() REQUIRE(ekk:debugWorkArraysOk(kPrimal, 2) == false) end)
    spoil(info.workUpper_, 2, function() REQUIRE(ekk:debugWorkArraysOk(kPrimal, 2) == false) end)
    spoil(info.workRange_, 2, function() REQUIRE(ekk:debugWorkArraysOk(kPrimal, 2) == false) end)
    spoil(info.workCost_, 1, function()
        REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == false)
        REQUIRE(ekk:debugWorkArraysOk(kPrimal, 1) == true) -- the costs of primal phase 1 are not the LP's
        info.costs_perturbed = true
        REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == true)
        info.costs_perturbed = false
        info.costs_shifted = true
        REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == true)
        info.costs_shifted = false
        ekk.model_status_ = HighsModelStatus.kInfeasible
        REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == true)
        ekk.model_status_ = HighsModelStatus.kNotset
    end)
    spoil(info.workCost_, logical, function() REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == false) end)
    REQUIRE(ekk:debugWorkArraysOk(kDual, 2) == true)
    -- a flag that says the simplex data are not there is only reported
    ekk.status_.has_ar_matrix = false
    REQUIRE(ekk:debugOkForSolve(kDual, 2) == kOk)
    ekk.status_.has_ar_matrix = true

    -- debugSimplex: the whole of the simplex data. The basis is not optimal, so phase 0 (optimal) is
    -- not passed, and after the dual simplex's rebuild the dual infeasibilities are an error
    REQUIRE(info.num_primal_infeasibilities > 0)
    REQUIRE(info.num_dual_infeasibilities > 0)
    REQUIRE(ekk:debugSimplex("test", kDual, 2, true) == kOk) -- initialises its records
    local status = ekk:debugSimplex("test", kDual, 1)
    REQUIRE((status == kOk or status == HighsDebugStatus.kWarning))
    REQUIRE(ekk:debugSimplex("test", kPrimal, 2) == kLogicalError) -- primal phase 2 needs primal feasibility
    REQUIRE(ekk:debugSimplex("test", kDual, 0) == kLogicalError)
    ekk.status_.has_fresh_rebuild = true
    REQUIRE(ekk:debugSimplex("test", kDual, 2) == kLogicalError)
    info.allow_cost_perturbation = false
    status = ekk:debugSimplex("test", kDual, 2)
    REQUIRE((status == kOk or status == HighsDebugStatus.kWarning))
    info.allow_cost_perturbation = true
    ekk.status_.has_fresh_rebuild = false
    -- each inconsistency is a logical error
    local function simplexError()
        return ekk:debugSimplex("test", kDual, 2) == kLogicalError
    end
    basis.nonbasicFlag_[nonbasic] = 2
    REQUIRE(simplexError())
    basis.nonbasicFlag_[nonbasic] = 1
    local bounded = nonbasicOfKind(true, false, false)
    spoil(info.workValue_, bounded, function() REQUIRE(simplexError()) end)
    basis.nonbasicMove_[bounded] = -1
    REQUIRE(simplexError())
    basis.nonbasicMove_[bounded] = 1
    local basic = basis.basicIndex_[3]
    basis.nonbasicMove_[basic] = 1
    REQUIRE(simplexError())
    basis.nonbasicMove_[basic] = 0
    spoil(info.baseLower_, 3, function() REQUIRE(simplexError()) end)
    spoil(info.baseUpper_, 3, function() REQUIRE(simplexError()) end)
    info.num_primal_infeasibilities = info.num_primal_infeasibilities + 1
    REQUIRE(simplexError())
    info.num_primal_infeasibilities = info.num_primal_infeasibilities - 1
    spoil(info, "max_primal_infeasibility", function() REQUIRE(simplexError()) end)
    spoil(info, "sum_primal_infeasibilities", function() REQUIRE(simplexError()) end)
    info.num_dual_infeasibilities = info.num_dual_infeasibilities + 1
    REQUIRE(simplexError())
    info.num_dual_infeasibilities = info.num_dual_infeasibilities - 1
    spoil(info, "max_dual_infeasibility", function() REQUIRE(simplexError()) end)
    spoil(info, "sum_dual_infeasibilities", function() REQUIRE(simplexError()) end)
    -- records that are not known are not compared
    ekk:invalidatePrimalInfeasibilityRecord()
    ekk:invalidateDualInfeasibilityRecord()
    REQUIRE(info.num_primal_infeasibilities == H.kHighsIllegalInfeasibilityCount)
    REQUIRE(info.max_primal_infeasibility == H.kHighsIllegalInfeasibilityMeasure)
    REQUIRE(info.sum_primal_infeasibilities == H.kHighsIllegalInfeasibilityMeasure)
    REQUIRE(info.num_dual_infeasibilities == H.kHighsIllegalInfeasibilityCount)
    REQUIRE(info.max_dual_infeasibility == H.kHighsIllegalInfeasibilityMeasure)
    REQUIRE(info.sum_dual_infeasibilities == H.kHighsIllegalInfeasibilityMeasure)
    status = ekk:debugSimplex("test", kDual, 2)
    REQUIRE((status == kOk or status == HighsDebugStatus.kWarning))
    ekk:computeSimplexInfeasible()
    -- the residuals: a wrong basic value or a wrong dual is an error, not a logical error
    ekk:debugSimplex("test", kDual, 2, true)
    spoil(info.baseValue_, 3, function()
        local status = ekk:debugSimplex("test", kDual, 2)
        -- (the infeasibility records no longer match: a logical error; without them, the residual)
        REQUIRE(status == kLogicalError or status == HighsDebugStatus.kError)
        ekk:invalidatePrimalInfeasibilityRecord()
        REQUIRE(ekk:debugSimplex("test", kDual, 2) == HighsDebugStatus.kError)
    end)
    ekk:computeSimplexInfeasible()
    ekk:invalidateDualInfeasibilityRecord()
    spoil(info.workDual_, bounded, function()
        REQUIRE(ekk:debugSimplex("test", kDual, 2) == HighsDebugStatus.kError)
    end)
    ekk:computeSimplexInfeasible()
    spoil(info.workDual_, basic, function()
        REQUIRE(ekk:debugSimplex("test", kDual, 2) == HighsDebugStatus.kError)
    end)

    -- an updated dual against the computed one
    REQUIRE(ekk:debugUpdatedDual(1.5, 1.5) == kOk)
    REQUIRE(ekk:debugUpdatedDual(1.5, 1.5 + 1e-13) == kOk)
    REQUIRE(ekk:debugUpdatedDual(1.5, 1.5 + 1e-9) == HighsDebugStatus.kSmallError)
    REQUIRE(ekk:debugUpdatedDual(1e6, 1e6 + 1e-5) == HighsDebugStatus.kSmallError) -- small in absolute terms too
    REQUIRE(ekk:debugUpdatedDual(1.5, 1.6) == HighsDebugStatus.kLargeError)
    REQUIRE(ekk:debugUpdatedDual(1e7, 1e7 + 1) == HighsDebugStatus.kLargeError) -- large in absolute terms
    REQUIRE(ekk:debugUpdatedDual(1e-9, -1e-9) == HighsDebugStatus.kLargeError) -- the sign

    -- the set of the nonbasic free columns of the primal simplex
    local num_free, nonbasic_free = 0, {}
    for iVar = 0, n + m - 1 do
        if info.workLower_[iVar] == -inf and info.workUpper_[iVar] == inf then
            num_free = num_free + 1
            if basis.nonbasicFlag_[iVar] == 1 then nonbasic_free[#nonbasic_free + 1] = iVar end
        end
    end
    REQUIRE(num_free >= 2)
    REQUIRE(#nonbasic_free >= 1)
    local set = H.HSet.new()
    set:setup(num_free, n + m)
    for _, iVar in ipairs(nonbasic_free) do set:add(iVar) end
    REQUIRE(ekk:debugNonbasicFreeColumnSet(num_free, set) == kOk)
    REQUIRE(ekk:debugNonbasicFreeColumnSet(num_free + 1, set) == kLogicalError)
    set:remove(nonbasic_free[1])
    REQUIRE(ekk:debugNonbasicFreeColumnSet(num_free, set) == kLogicalError) -- one is missing
    set:add(bounded)
    REQUIRE(ekk:debugNonbasicFreeColumnSet(num_free, set) == kLogicalError) -- one that is not free
    REQUIRE(ekk:debugNonbasicFreeColumnSet(0, H.HSet.new()) == kLogicalError)

    -- whether shifts or perturbations are left for the model status reached
    local function clean()
        info.costs_shifted, info.costs_perturbed, info.bounds_shifted, info.bounds_perturbed = false, false, false, false
    end
    for _, case in ipairs({
        { HighsModelStatus.kOptimal, false, false, false, false },
        { HighsModelStatus.kInfeasible, true, true, false, false },
        { HighsModelStatus.kUnboundedOrInfeasible, false, false, true, true },
        { HighsModelStatus.kUnbounded, true, true, true, true },
        { HighsModelStatus.kTimeLimit, true, true, true, true },
    }) do
        ekk.model_status_ = case[1]
        for at, name in ipairs({ "costs_shifted", "costs_perturbed", "bounds_shifted", "bounds_perturbed" }) do
            clean()
            REQUIRE(ekk:debugNoShiftsOrPerturbations() == true)
            info[name] = true
            REQUIRE(ekk:debugNoShiftsOrPerturbations() == case[at + 1], name)
        end
    end
    clean()
    ekk.model_status_ = HighsModelStatus.kNotset

    -- the retained data, with a factor that is not that of the basis
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kOk)
    local other = basis.basicIndex_[0]
    basis.nonbasicFlag_[other], basis.nonbasicFlag_[nonbasic] = 1, 0
    basis.nonbasicMove_[other], basis.nonbasicMove_[nonbasic] = basis.nonbasicMove_[nonbasic], 0
    basis.basicIndex_[0] = nonbasic
    REQUIRE(ekk:debugNlaCheckInvert("wrong factor") == HighsDebugStatus.kError)
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kLogicalError)
    ekk.status_.has_invert = false
    ekk.status_.has_basis = false
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kOk) -- nothing is retained: nothing to check
    ekk.status_.initialised_for_new_lp = false
    REQUIRE(ekk:debugRetainedDataOk(ekk.lp_) == kNotChecked)

    -- the free functions that HEkkDebug uses
    REQUIRE(ekk:debugComputeDual(true) == kOk)
    REQUIRE(ekk:debugComputeDual() == kOk)
    REQUIRE(ekk:debugSimplexDualInfeasible("test") == kOk)
    ekk:debugReportReinvertOnNumericalTrouble("test", 1, 1, 1, 1e-7, true)
    ekk:debugReportInitialBasis()
    ekk:debugReporting(-1)
    ekk:timeReporting(-1)
end)

TEST_CASE("Package4a-HEkk-numerical-trouble", "[highs_test_package4a]", function()
    local options = makeOptions()
    local ekk = prepare(boundKindsLp(), nil, options)
    local info = ekk.info_
    -- the measure is the relative difference of the pivot found from the column and from the row
    info.update_count = 3
    local reinvert, measure = ekk:reinvertOnNumericalTrouble("test", 2, 2.5, 1e-7)
    REQUIRE(reinvert == true)
    REQUIRE(measure == 0.25)
    -- at the default threshold the first step is to the maximum for few updates
    REQUIRE(info.factor_pivot_threshold == min(0.1 * H.kPivotThresholdChangeFactor, H.kMaxPivotThreshold))
    REQUIRE(ekk.simplex_nla_.factor_.pivot_threshold == info.factor_pivot_threshold)
    -- in agreement: nothing to do
    local threshold = info.factor_pivot_threshold
    reinvert, measure = ekk:reinvertOnNumericalTrouble("test", -2, 2, 1e-7)
    REQUIRE(reinvert == false and measure == 0)
    REQUIRE(info.factor_pivot_threshold == threshold)
    -- no updates: a new factor would be the same
    info.update_count = 0
    reinvert, measure = ekk:reinvertOnNumericalTrouble("test", 2, 3, 1e-7)
    REQUIRE(reinvert == false and measure == 0.5)
    -- below the default the threshold goes up to it at most
    info.update_count = 30
    info.factor_pivot_threshold = 0.05
    reinvert = ekk:reinvertOnNumericalTrouble("test", 2, 3, 1e-7)
    REQUIRE(reinvert == true)
    REQUIRE(info.factor_pivot_threshold == H.kDefaultPivotThreshold)
    -- after many updates it stays where it is
    reinvert = ekk:reinvertOnNumericalTrouble("test", 2, 3, 1e-7)
    REQUIRE(reinvert == true)
    REQUIRE(info.factor_pivot_threshold == H.kDefaultPivotThreshold)
    -- and it does not pass the maximum
    info.update_count = 3
    info.factor_pivot_threshold = H.kMaxPivotThreshold
    reinvert = ekk:reinvertOnNumericalTrouble("test", 2, 3, 1e-7)
    REQUIRE(reinvert == true)
    REQUIRE(info.factor_pivot_threshold == H.kMaxPivotThreshold)

    -- flipping a boxed nonbasic variable to its other bound
    local basis = ekk.basis_
    REQUIRE(basis.nonbasicMove_[2] == 1 and info.workValue_[2] == -1)
    ekk:flipBound(2)
    REQUIRE(basis.nonbasicMove_[2] == -1 and info.workValue_[2] == 4)
    ekk:flipBound(2)
    REQUIRE(basis.nonbasicMove_[2] == 1 and info.workValue_[2] == -1)
    -- zeroing the duals of the basic variables
    for iVar = 0, 11 do info.workDual_[iVar] = 1 + iVar end
    ekk:zeroBasicDuals()
    for iVar = 0, 11 do REQUIRE(info.workDual_[iVar] == ((iVar >= 7) and 0 or 1 + iVar)) end
    -- the infeasibilities of dual phase 1 by the bounds of the LP
    for iVar = 0, 11 do info.workDual_[iVar] = (iVar % 2 == 0) and 0.5 or -0.25 end
    basis.nonbasicFlag_[8] = 1 -- row 1 (lower only) and row 4 (free) as if nonbasic
    basis.nonbasicFlag_[11] = 1
    ekk:computeSimplexLpDualInfeasible()
    -- columns: 0 lower only (0.5: fine), 1 upper only (-0.25: fine), 5 free (-0.25: infeasible), boxed and
    -- fixed never; rows have the sign of their dual turned: row 1 lower only (-0.5: infeasible), row 4 free
    REQUIRE(ekk.analysis_.num_dual_phase_1_lp_dual_infeasibility == 3)
    REQUIRE(ekk.analysis_.max_dual_phase_1_lp_dual_infeasibility == 0.5)
    REQUIRE(ekk.analysis_.sum_dual_phase_1_lp_dual_infeasibility == 1)
    for iVar = 0, 11 do info.workDual_[iVar] = -info.workDual_[iVar] end
    ekk:computeSimplexLpDualInfeasible()
    -- now column 0 (-0.5), column 1 (0.25), column 5 (0.25) and row 4; row 1 is fine
    REQUIRE(ekk.analysis_.num_dual_phase_1_lp_dual_infeasibility == 4)
    REQUIRE(ekk.analysis_.max_dual_phase_1_lp_dual_infeasibility == 0.5)
    REQUIRE(ekk.analysis_.sum_dual_phase_1_lp_dual_infeasibility == 1.25)
    basis.nonbasicFlag_[8], basis.nonbasicFlag_[11] = 0, 0
    -- the infeasibilities reported for each algorithm and phase
    ekk:computeDual()
    ekk:invalidatePrimalInfeasibilityRecord()
    ekk:invalidateDualInfeasibilityRecord()
    ekk:computeInfeasibilitiesForReporting(SimplexAlgorithm.kPrimal)
    REQUIRE(info.num_primal_infeasibilities >= 0 and info.num_dual_infeasibilities >= 0)
    ekk:invalidatePrimalInfeasibilityRecord()
    ekk:invalidateDualInfeasibilityRecord()
    ekk:computeInfeasibilitiesForReporting(SimplexAlgorithm.kDual, H.kSolvePhase1)
    REQUIRE(info.num_primal_infeasibilities >= 0)
    REQUIRE(info.num_dual_infeasibilities == H.kHighsIllegalInfeasibilityCount)
    ekk:computeInfeasibilitiesForReporting(SimplexAlgorithm.kDual, H.kSolvePhase2)
    REQUIRE(info.num_dual_infeasibilities >= 0)
    ekk:invalidatePrimalMaxSumInfeasibilityRecord()
    ekk:invalidateDualMaxSumInfeasibilityRecord()
    REQUIRE(info.num_primal_infeasibilities >= 0 and info.num_dual_infeasibilities >= 0)
    REQUIRE(info.max_primal_infeasibility == H.kHighsIllegalInfeasibilityMeasure)
    REQUIRE(info.sum_dual_infeasibilities == H.kHighsIllegalInfeasibilityMeasure)
end)

-- ---------------------------------------------------------------------------------------------
-- HighsSimplexAnalysis, HEkkInterface, HApp
-- ---------------------------------------------------------------------------------------------

TEST_CASE("Package4a-HighsSimplexAnalysis", "[highs_test_package4a]", function()
    local analysis = H.HighsSimplexAnalysis.new()
    REQUIRE(analysis.timer_ == nil)
    REQUIRE(analysis.pointer_serial_factor_clocks == nil)
    for _, name in ipairs({ "analyse_lp_data", "analyse_simplex_summary_data", "analyse_simplex_runtime_data",
        "analyse_simplex_time", "analyse_factor_data", "analyse_factor_time", "analyse_simplex_data" }) do
        REQUIRE(analysis[name] == false, name)
    end
    REQUIRE(analysis.edge_weight_mode == H.EdgeWeightMode.kSteepestEdge)
    REQUIRE(analysis.min_correct_dual_primal_flip_dual_infeasibility == inf)
    for _, name in ipairs({ "numRow", "numCol", "numTot", "simplex_strategy", "solve_phase",
        "simplex_iteration_count", "devex_iteration_count", "pivotal_row_index", "leaving_variable",
        "entering_variable", "rebuild_reason", "reduced_rhs_value", "reduced_cost_value", "edge_weight",
        "edge_weight_error", "primal_delta", "primal_step", "dual_step", "pivot_value_from_column",
        "pivot_value_from_row", "factor_pivot_threshold", "numerical_trouble", "objective_value",
        "num_primal_infeasibility", "num_dual_infeasibility", "sum_primal_infeasibility", "sum_dual_infeasibility",
        "num_dual_phase_1_lp_dual_infeasibility", "max_dual_phase_1_lp_dual_infeasibility",
        "sum_dual_phase_1_lp_dual_infeasibility", "num_devex_framework", "col_aq_density", "row_ep_density",
        "row_ap_density", "row_DSE_density", "col_steepest_edge_density", "col_basic_feasibility_change_density",
        "row_basic_feasibility_change_density", "col_BFRT_density", "primal_col_density", "dual_col_density",
        "num_costly_DSE_iteration", "costly_DSE_measure", "multi_iteration_count", "multi_chosen", "multi_finished",
        "min_concurrency", "num_concurrency", "max_concurrency", "num_col_price", "num_row_price",
        "num_row_price_with_switch", "num_primal_cycling_detections", "num_dual_cycling_detections",
        "num_quad_chuzc", "num_heap_chuzc", "sum_quad_chuzc_size", "sum_heap_chuzc_size", "max_quad_chuzc_size",
        "max_heap_chuzc_size", "num_improve_choose_column_row_call", "num_remove_pivot_from_pack",
        "num_correct_dual_primal_flip", "max_correct_dual_primal_flip", "num_correct_dual_cost_shift",
        "max_correct_dual_cost_shift_dual_infeasibility", "max_correct_dual_cost_shift", "net_num_single_cost_shift",
        "num_single_cost_shift", "max_single_cost_shift", "sum_single_cost_shift" }) do
        REQUIRE(analysis[name] == 0, name)
    end
    REQUIRE(analysis.rebuild_reason_string == "")

    local lp = boundKindsLp()
    lp.model_name_ = "kinds"
    local options = makeOptions()
    analysis.col_aq_density, analysis.dual_col_density = 0.5, 0.25
    analysis.num_devex_framework = 3
    analysis:setup("the LP", lp, options, 21)
    REQUIRE(analysis.numRow == 5 and analysis.numCol == 7 and analysis.numTot == 12)
    REQUIRE(analysis.model_name_ == "kinds")
    REQUIRE(analysis.lp_name_ == "the LP")
    REQUIRE(analysis.col_aq_density == 0 and analysis.dual_col_density == 1)
    REQUIRE(analysis.num_devex_framework == 0)
    REQUIRE(analysis.entering_variable == -1 and analysis.pivotal_row_index == -1)
    REQUIRE(analysis.analyse_simplex_summary_data == false and analysis.analyse_factor_data == false)
    -- the levels of analysis are flags; the timers are not ported, so the timing flags stay off
    options.highs_analysis_level = H.kHighsAnalysisLevelModelData + H.kHighsAnalysisLevelSolverSummaryData +
        H.kHighsAnalysisLevelSolverTime + H.kHighsAnalysisLevelNlaData + H.kHighsAnalysisLevelNlaTime
    analysis:setup("the LP", lp, options, 21)
    REQUIRE(analysis.analyse_lp_data == true)
    REQUIRE(analysis.analyse_simplex_summary_data == true)
    REQUIRE(analysis.analyse_simplex_runtime_data == false)
    REQUIRE(analysis.analyse_simplex_data == true)
    REQUIRE(analysis.analyse_factor_data == true)
    REQUIRE(analysis.analyse_simplex_time == false)
    REQUIRE(analysis.analyse_factor_time == false)
    REQUIRE(analysis.pointer_serial_factor_clocks == nil)
    options.highs_analysis_level = H.kHighsAnalysisLevelSolverRuntimeData
    analysis:setup("the LP", lp, options, 21)
    REQUIRE(analysis.analyse_simplex_summary_data == false)
    REQUIRE(analysis.analyse_simplex_runtime_data == true)
    REQUIRE(analysis.analyse_simplex_data == true)

    -- what the solvers call for the records and reports does nothing, whatever it is given
    local v = HVector.new()
    v:setup(5)
    analysis:simplexTimerStart(3)
    analysis:simplexTimerStop(3, 0)
    REQUIRE(analysis:simplexTimerRunning(3) == false)
    REQUIRE(analysis:simplexTimerNumCall(3) == 0)
    REQUIRE(analysis:simplexTimerRead(3) == 0)
    analysis:operationRecordBefore(H.kSimplexNlaFtran, v, 0.5)
    analysis:operationRecordBefore(H.kSimplexNlaFtran, 3, 0.5)
    analysis:operationRecordAfter(H.kSimplexNlaFtran, v)
    analysis:operationRecordAfter(H.kSimplexNlaFtran, 3)
    analysis:iterationRecord()
    analysis:iterationRecordMajor()
    analysis:iterationReport()
    analysis:invertReport()
    analysis:invertReport(true)
    analysis:userInvertReport(true)
    analysis:userInvertReport(true, true)
    analysis:summaryReport()
    analysis:summaryReportFactor()
    analysis:reportSimplexTimer()
    analysis:reportFactorTimer()
    analysis:reportInvertFormData()
    REQUIRE(analysis:numInvert() == 0)

    -- the record of the accuracy of the dual steepest edge weights
    analysis:setup("the LP", lp, makeOptions(), 0)
    analysis:dualSteepestEdgeWeightError(8, 1) -- far too low: rejected, and a low error
    analysis:dualSteepestEdgeWeightError(1, 8) -- far too high
    analysis:dualSteepestEdgeWeightError(2, 1) -- low, but accepted
    -- the data of the factor
    options.highs_analysis_level = H.kHighsAnalysisLevelNlaData
    local ekk = prepare(lp, nil, options)
    REQUIRE(ekk.analysis_.analyse_factor_data == false) -- set up in solve(), not before
    ekk.analysis_:setup("", ekk.lp_, options, 0)
    ekk.status_.has_fresh_invert = false
    REQUIRE(ekk:computeFactor() == 0)
    REQUIRE(ekk.analysis_:numInvert() == 1)
end)

TEST_CASE("Package4a-HEkkInterface", "[highs_test_package4a]", function()
    if not (H.appendColsToLpVectors and H.appendRowsToLpVectors) then
        SKIP("pending: appendColsToLpVectors and appendRowsToLpVectors of lp_data/HighsLpUtils (package 5)")
    end
    local ekk = newEkk(boundKindsLp())
    ekk:appendColsToVectors(2, vec(1, 2), vec(0, -1), vec(3, inf))
    REQUIRE(ekk.lp_.col_cost_.n == 9)
    REQUIRE(ekk.lp_.col_cost_[8] == 2 and ekk.lp_.col_lower_[7] == 0 and ekk.lp_.col_upper_[8] == inf)
    ekk:appendRowsToVectors(1, vec(-4), vec(4))
    REQUIRE(ekk.lp_.row_lower_.n == 6)
    REQUIRE(ekk.lp_.row_lower_[5] == -4 and ekk.lp_.row_upper_[5] == 4)
end)

TEST_CASE("Package4a-HApp", "[highs_test_package4a]", function()
    REQUIRE(type(H.solveLpSimplex) == "function")
    REQUIRE(type(H.returnFromSolveLpSimplex) == "function")
    for _, name in ipairs({ "considerScaling", "resetModelStatusAndHighsInfo", "highsStatusFromHighsModelStatus",
        "HighsInfo" }) do
        if not H[name] then SKIP("pending: " .. name .. " of the support of the Highs class (package 5)") end
    end
    -- An LP that is optimal at the logical basis is solved without an engine: without scaling, and
    -- with it (the matrix has an entry that the scaling changes), where the scaled LP is solved
    -- and the solution taken back to the unscaled LP
    for _, scale_strategy in ipairs({ H.kSimplexScaleStrategyOff, H.kSimplexScaleStrategyEquilibration,
        H.kSimplexScaleStrategyMaxValue }) do
        local d = { [0] = { [0] = 1, 8 }, { [0] = 1, -1 } }
        local lp = lpFromDense(d, 2, 2, { 1, 2 }, { 0, 0 }, { inf, inf }, { -inf, -3 }, { 4, inf }, nil, 1.5)
        local options = makeOptions()
        options.simplex_scale_strategy = scale_strategy
        local solver_object = {
            lp_ = lp,
            basis_ = H.HighsBasis.new(),
            solution_ = H.HighsSolution.new(),
            highs_info_ = H.HighsInfo.new(),
            ekk_instance_ = H.HEkk.new(),
            callback_ = nil,
            options_ = options,
            timer_ = nil,
            profiling_ = nil,
            model_status_ = HighsModelStatus.kNotset,
        }
        local basis_table, solution_table = solver_object.basis_, solver_object.solution_
        for call = 1, 2 do -- the second call starts from what the first left in the HEkk
            REQUIRE(H.solveLpSimplex(solver_object) == HighsStatus.kOk)
            REQUIRE(solver_object.model_status_ == HighsModelStatus.kOptimal)
            REQUIRE(lp.is_moved_ == false and lp.is_scaled_ == false)
            REQUIRE(lp.col_cost_[1] == 2 and lp.a_matrix_.value_[2] == 8)
            local highs_info = solver_object.highs_info_
            REQUIRE(highs_info.objective_function_value == 1.5)
            REQUIRE(highs_info.simplex_iteration_count == 0)
            REQUIRE(highs_info.num_primal_infeasibilities == 0)
            REQUIRE(highs_info.num_dual_infeasibilities == 0)
            REQUIRE(highs_info.primal_solution_status == H.kSolutionStatusFeasible)
            REQUIRE(highs_info.dual_solution_status == H.kSolutionStatusFeasible)
            REQUIRE(highs_info.basis_validity == H.kBasisValidityValid)
            -- the basis and the solution of the solver object are filled in place
            REQUIRE(solver_object.basis_ == basis_table and solver_object.solution_ == solution_table)
            REQUIRE(basis_table.valid == true)
            REQUIRE(vecEqual(basis_table.col_status, vec(HighsBasisStatus.kLower, HighsBasisStatus.kLower)))
            REQUIRE(vecEqual(basis_table.row_status, vec(HighsBasisStatus.kBasic, HighsBasisStatus.kBasic)))
            REQUIRE(vecEqual(solution_table.col_value, vec(0, 0)))
            REQUIRE(vecEqual(solution_table.col_dual, vec(1, 2)))
            local ekk = solver_object.ekk_instance_
            REQUIRE(rawequal(ekk.simplex_nla_.lp_, lp))
            REQUIRE(ekk:debugNlaScalingOk(lp))
            REQUIRE(ekk.status_.has_invert and ekk.status_.has_basis)
            REQUIRE(ekk.simplex_stats_.valid)
        end
    end
    -- an LP without rows is not for the simplex solver
    local lp = lpFromDense({}, 0, 2, { 1, 2 }, { 0, 0 }, { 1, 1 }, {}, {})
    local solver_object = { lp_ = lp, basis_ = H.HighsBasis.new(), solution_ = H.HighsSolution.new(),
        highs_info_ = H.HighsInfo.new(), ekk_instance_ = H.HEkk.new(), options_ = makeOptions(),
        model_status_ = HighsModelStatus.kNotset }
    REQUIRE(H.solveLpSimplex(solver_object) == HighsStatus.kError)
end)

-- ---------------------------------------------------------------------------------------------
-- Against HiGHS itself
-- ---------------------------------------------------------------------------------------------

-- What HiGHS 1.16.0 (highspy) reports for LPs of the generator above when it is given a basis and
-- stopped by an iteration limit of zero, with presolve and scaling off: the objective, the
-- infeasibilities, the solution and the basis at that basis, with no perturbation left. The basis
-- is the one HiGHS returns: the one it was given, but for the bounds that the dual simplex flipped
-- nonbasic boxed variables to before its first iteration, and for the status of nonbasic fixed
-- variables, which HiGHS takes from the sign of their dual.
local highs_reference = {
    { seed = 101, num_col = 9, num_row = 6, sense = 1, structurals = 3,
        -- setBasis HighsStatus.kOk, run HighsStatus.kWarning, HighsModelStatus.kIterationLimit, 0 iterations
        objective = -0.47222222222222215,
        primal = { 3, 19.75, 29.916666666666664 }, dual = { 6, 2.3518518518518521, 7.012731481481481 },
        col_value = { 1, -1.8888888888888886, 3, 1.6666666666666667, 0, 0, -2, 2, 1.5 },
        row_value = { 6.5, 1, -3.5, -14.75, 10.749999999999998, -2 },
        col_dual = { 0, 0, -0.82407407407407407, 0, 2.3518518518518521, -2, -1.6111111111111112, -1.46875, 0.83333333333333337 },
        row_dual = { -0, -0.33101851851851849, -0.037037037037037035, -0, -0, -0.083333333333333329 },
        col_status = { 1, 1, 0, 1, 3, 0, 2, 0, 0 },
        row_status = { 1, 0, 0, 1, 1, 2 } },
    { seed = 202, num_col = 12, num_row = 8, sense = -1, structurals = 4,
        -- setBasis HighsStatus.kOk, run HighsStatus.kWarning, HighsModelStatus.kIterationLimit, 0 iterations
        objective = -5.0306919642857135,
        primal = { 5, 23.770833333333336, 41.270833333333336 }, dual = { 9, 3.7801339285714288, 11.350446428571429 },
        col_value = { -1.5, 1.5, 1.515625, 0, 2.625, -2.5, 3, -0.5, 7.166666666666667, 0, 1.0647321428571428, 1 },
        row_value = { -3.5, -1.1666666666666661, -8, -3.166666666666667, -0, 24.270833333333336, 4, 0 },
        col_dual = { 1.1768973214285707, -3.7801339285714288, -0, -2.8883928571428568, -0, 0.5887276785714286, 0.3214285714285714, -0.75, -0, -0.93303571428571419, -0, -2.7321428571428568 },
        row_dual = { -0.5055803571428571, 0, 0, 0, 0.42857142857142855, 0, 0.5, 0.70535714285714279 },
        col_status = { 0, 2, 1, 2, 1, 0, 2, 0, 1, 3, 1, 2 },
        row_status = { 2, 1, 1, 1, 3, 1, 0, 0 } },
    { seed = 303, num_col = 7, num_row = 5, sense = 1, structurals = 2,
        -- setBasis HighsStatus.kOk, run HighsStatus.kWarning, HighsModelStatus.kIterationLimit, 0 iterations
        objective = -23.3125,
        primal = { 3, 39.25, 48.375 }, dual = { 1, 71.5, 71.5 },
        col_value = { -3.5, 1.5, 1.5, 3, 0, 10.75, 1 },
        row_value = { -1.5, -6.625, 10, -38.25, 13.75 },
        col_dual = { 0, 0, 20.375, 31.25, -71.5, 0, -1.5 },
        row_dual = { -2.25, -0, -14.75, -0, -0 },
        col_status = { 1, 2, 0, 0, 3, 1, 2 },
        row_status = { 2, 1, 2, 1, 1 } },
    { seed = 404, num_col = 15, num_row = 10, sense = -1, structurals = 6,
        -- setBasis HighsStatus.kOk, run HighsStatus.kWarning, HighsModelStatus.kIterationLimit, 0 iterations
        objective = 21.752279746254331,
        primal = { 4, 23.137160385626643, 37.825069905262723 }, dual = { 7, 8.7856203831225734, 13.388125495597013 },
        col_value = { 0.37871958599390687, 2, 1.5, 2.5, 1.1134969325153377, -1, 1.5, -2.075518550978674, 1.6014356662910565, 4.1059012562080044, 2.8067484662576687, -2, -2.5, -0.5, 0 },
        row_value = { -1.5, -8.5109553023663445, -3.5, -2.5, 15.250438212094654, 3, 2, 5.5, 18.637160385626643, -11.75 },
        col_dual = { -0, 4.5343213972705643, -4.1289282584199327, 8.7481532490296736, -0, 0.46372229873544513, -8.7856203831225734, -0, -0, -0, -0, -0.36652789950335973, -2.755587204206837, 3.7783220650223277, 0.80108300989107328 },
        row_dual = { -0.042162263678477752, 0, -0.14313885063227744, -0.40479320562580862, 0, -0.42900964066608244, 2.5, 0.20486415425065732, 0, 0 },
        col_status = { 1, 2, 0, 0, 1, 0, 2, 1, 1, 1, 1, 2, 0, 0, 3 },
        row_status = { 2, 1, 0, 0, 1, 2, 0, 2, 1, 1 } },
}

TEST_CASE("Package4a-HEkk-against-HiGHS", "[highs_test_package4a]", function()
    local function close(x, y) return x == y or abs(x - y) <= 1e-9 * max(1, abs(y)) end
    for _, reference in ipairs(highs_reference) do
        local n, m = reference.num_col, reference.num_row
        local label = "seed " .. reference.seed
        local lp = randomLp(Random(reference.seed), n, m, 0.4, reference.sense)
        local basis = H.HighsBasis.new()
        basis.valid = true
        basis.alien = false
        basis.useful = true
        basis.debug_origin_name = "HiGHS"
        basis.col_status = vecFrom(reference.col_status)
        basis.row_status = vecFrom(reference.row_status)
        local ekk = prepare(lp, basis)
        -- where the simplex solvers leave HEkk when they bail out at the iteration limit
        ekk.model_status_ = HighsModelStatus.kIterationLimit
        ekk.exit_algorithm_ = SimplexAlgorithm.kDual
        REQUIRE(ekk:returnFromSolve(HighsStatus.kWarning) == HighsStatus.kWarning, label)
        local info = ekk.info_
        REQUIRE(close(info.primal_objective_value, reference.objective), label .. " objective")
        REQUIRE(info.num_primal_infeasibilities == reference.primal[1], label .. " num primal")
        REQUIRE(close(info.max_primal_infeasibility, reference.primal[2]), label .. " max primal")
        REQUIRE(close(info.sum_primal_infeasibilities, reference.primal[3]), label .. " sum primal")
        REQUIRE(info.num_dual_infeasibilities == reference.dual[1], label .. " num dual")
        REQUIRE(close(info.max_dual_infeasibility, reference.dual[2]), label .. " max dual")
        REQUIRE(close(info.sum_dual_infeasibilities, reference.dual[3]), label .. " sum dual")
        local solution = ekk:getSolution()
        for j = 0, n - 1 do
            REQUIRE(close(solution.col_value[j], reference.col_value[j + 1]), label .. " col_value")
            REQUIRE(close(solution.col_dual[j], reference.col_dual[j + 1]), label .. " col_dual")
        end
        for i = 0, m - 1 do
            REQUIRE(close(solution.row_value[i], reference.row_value[i + 1]), label .. " row_value")
            REQUIRE(close(solution.row_dual[i], reference.row_dual[i + 1]), label .. " row_dual")
        end
        local highs_basis = ekk:getHighsBasis(ekk.lp_)
        REQUIRE(vecEqual(highs_basis.col_status, basis.col_status), label .. " col_status")
        REQUIRE(vecEqual(highs_basis.row_status, basis.row_status), label .. " row_status")
        local structurals = 0
        for j = 0, n - 1 do
            if highs_basis.col_status[j] == HighsBasisStatus.kBasic then structurals = structurals + 1 end
        end
        REQUIRE(structurals == reference.structurals, label)
    end
end)

-- ---------------------------------------------------------------------------------------------
-- The special LPs of HiGHS's tests
-- ---------------------------------------------------------------------------------------------

local special_lp_names = { "issue272Lp", "issue280Lp", "issue282Lp", "issue285Lp", "issue295Lp", "issue306Lp",
    "issue425Lp", "issue669Lp", "primalDualInfeasible1Lp", "primalDualInfeasible2Lp", "primalDualInfeasible3Lp",
    "scipLpi2Lp", "scipLpi3Lp", "distillationLp", "blendingLp", "blendingMaxLp", "ThreeDLp" }

TEST_CASE("Package4a-SpecialLps-initialise", "[highs_test_package4a]", function()
    -- Each special LP at its logical basis and at a basis with structural columns: the simplex data
    -- against the dense calculation
    local special_lps = SpecialLps.new()
    local random = Random(2718)
    for _, name in ipairs(special_lp_names) do
        for pass = 1, 2 do
            local lp = H.HighsLp.new()
            special_lps[name](special_lps, lp)
            lp:setMatrixDimensions()
            lp.a_matrix_:ensureColwise()
            local m, n = lp.num_row_, lp.num_col_
            local basis
            if pass == 2 then
                basis = highsBasisFor(lp, chooseBasis(random, lp, max(1, floor(min(m, n) / 2))), random)
            end
            local ekk = prepare(lp, basis)
            REQUIRE(ekk.status_.has_invert, name)
            checkWorkArrays(ekk)
            checkAgainstDense(ekk, 1e-8, name)
            checkInfeasibilities(ekk, name)
            checkObjectives(ekk, name)
            local optimal = ekk.info_.num_primal_infeasibilities == 0 and ekk.info_.num_dual_infeasibilities == 0
            REQUIRE(ekk.model_status_ == (optimal and HighsModelStatus.kOptimal or HighsModelStatus.kNotset), name)
        end
    end
end)

TEST_CASE("Package4a-SpecialLps-solve", "[highs_test_package4a]", function()
    if not (H.HEkkDual and H.HEkkPrimal) then
        SKIP("pending: the dual and primal simplex engines (HEkkDual, HEkkPrimal) of package 4")
    end
    -- With the engines, HEkk::solve gives the status and the objective that HiGHS's tests expect
    local special_lps = SpecialLps.new()
    for _, name in ipairs(special_lp_names) do
        local lp = H.HighsLp.new()
        local require_model_status, optimal_objective = special_lps[name](special_lps, lp)
        lp:setMatrixDimensions()
        lp.a_matrix_:ensureColwise()
        local options = makeOptions()
        options.allow_unbounded_or_infeasible = true
        local ekk = newEkk(lp, options)
        ekk:initialiseSimplexStats()
        local status = ekk:solve()
        REQUIRE(status ~= HighsStatus.kError, name)
        if require_model_status == HighsModelStatus.kOptimal then
            REQUIRE(ekk.model_status_ == HighsModelStatus.kOptimal, name)
            REQUIRE(special_lps:objectiveOk(ekk.info_.primal_objective_value, optimal_objective, false), name)
        else
            REQUIRE(ekk.model_status_ ~= HighsModelStatus.kOptimal, name)
        end
    end
end)
