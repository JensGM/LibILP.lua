-- Not from HiGHS: a comparison with the reference solver (PORTING.md, method step 3).
--
-- The LPs of check/TestPdlp.cpp and of the other PDLP cases of HiGHS's tests
-- (TestHiPdlp, TestIpm's test-1966, TestLpSolvers's avgas) are solved by the
-- port's PDLP entry points called directly (H.solveLpCupdlp, H.solveLpHiPdlp,
-- as HighsSolve's solveLp would call them), with the options the tests set and
-- presolve off, and compared with highspy 1.16.0 run with solver=pdlp or
-- solver=hipdlp, presolve=off. Compared: the model status, the objective value
-- (to TestPdlp's double_equal_tolerance, 1e-3) and the PDLP iteration count,
-- which must be the same: the arithmetic is done in the same order.
--
-- The expected numbers were made by tests/oracle/oracle_pdlp.py. A "warm"
-- case runs twice: the second run starts from the solution of the first, as
-- Highs::setSolution passes it (row values recomputed from the column values).
-- highspy reports what the Highs class makes of PDLP's answer; where that is
-- more than PDLP's own model status (an unbounded LP, which Highs settles
-- after PDLP stops), the case says so.
local H = dofile("tests/load.lua")()
for _, name in ipairs({ "lp_data/HighsSolution",
    "pdlp/cupdlp/glbopts", "pdlp/cupdlp/cupdlp_defs", "pdlp/cupdlp/cupdlp_cs", "pdlp/cupdlp/cupdlp_linalg",
    "pdlp/cupdlp/cupdlp_utils", "pdlp/cupdlp/cupdlp_scaling", "pdlp/cupdlp/cupdlp_restart",
    "pdlp/cupdlp/cupdlp_step", "pdlp/cupdlp/cupdlp_proj", "pdlp/cupdlp/cupdlp_solver", "pdlp/CupdlpWrapper",
    "pdlp/hipdlp/solver_results", "pdlp/hipdlp/defs", "pdlp/hipdlp/linalg", "pdlp/hipdlp/logger",
    "pdlp/hipdlp/restart", "pdlp/hipdlp/scaling", "pdlp/hipdlp/pdhg", "pdlp/HiPdlpWrapper" }) do
    if not H.loaded[name] then
        dofile("src/" .. name .. ".lua")
        H.loaded[name] = true
    end
end

local HighsModelStatus = H.HighsModelStatus
local inf = H.kHighsInf
local double_equal_tolerance = 1e-3

local statusOf = {
    ["Optimal"] = HighsModelStatus.kOptimal,
    ["Iteration limit reached"] = HighsModelStatus.kIterationLimit,
    ["Primal infeasible or unbounded"] = HighsModelStatus.kUnboundedOrInfeasible,
    ["Unbounded"] = HighsModelStatus.kUnbounded,
}

local function lp(ncol, nrow, cost, cl, cu, rl, ru, start, index, value, sense, rowwise)
    local m = H.HighsLp.new()
    m.num_col_, m.num_row_ = ncol, nrow
    m.col_cost_, m.col_lower_, m.col_upper_ = H.vecFrom(cost), H.vecFrom(cl), H.vecFrom(cu)
    m.row_lower_, m.row_upper_ = H.vecFrom(rl), H.vecFrom(ru)
    m.a_matrix_.format_ = rowwise and H.MatrixFormat.kRowwise or H.MatrixFormat.kColwise
    m.a_matrix_.num_col_, m.a_matrix_.num_row_ = ncol, nrow
    m.a_matrix_.start_, m.a_matrix_.index_, m.a_matrix_.value_ = H.vecFrom(start), H.vecFrom(index), H.vecFrom(value)
    m.sense_ = sense or H.ObjSense.kMinimize
    -- solveLp is handed a column-wise matrix
    m.a_matrix_:ensureColwise()
    return m
end

local MAX = H.ObjSense.kMaximize
local models = {
    ["distillation"] = function()
        return lp(2, 3, { 8, 10 }, { 0, 0 }, { inf, inf }, { 7, 12, 6 }, { inf, inf, inf }, { 0, 3, 6 },
            { 0, 1, 2, 0, 1, 2 }, { 2, 3, 2, 2, 4, 1 })
    end,
    ["3d"] = function()
        return lp(3, 2, { 1, 2, 3 }, { 0, 0, 0 }, { inf, inf, inf }, { -inf, -inf }, { 3, 2 }, { 0, 1, 2, 4 },
            { 0, 1, 0, 1 }, { 1, 1, 2, 2 }, MAX)
    end,
    ["boxed-row"] = function()
        return lp(2, 2, { -1, -2 }, { 0, 0 }, { inf, 6 }, { 3, -4 }, { 10, 2 }, { 0, 2, 4 }, { 0, 1, 0, 1 },
            { 1, 1, 1, -1 })
    end,
    ["infeasible"] = function()
        return lp(2, 1, { -1, -2 }, { 0, 0 }, { inf, inf }, { -inf }, { -1 }, { 0, 1, 2 }, { 0, 0 }, { 1, 1 })
    end,
    ["unbounded"] = function()
        return lp(2, 1, { -1, -2 }, { 0, 0 }, { inf, inf }, { 1 }, { inf }, { 0, 1, 2 }, { 0, 0 }, { 1, 1 })
    end,
    ["restart-lp"] = function()
        return lp(3, 4, { 1, 3, 5 }, { 0, 0, 0 }, { inf, inf, inf }, { 1, 3, 2, -inf }, { inf, 3, 10, 5 },
            { 0, 4, 8, 12 }, { 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3 }, { 1, 1, 1, 1, 2, 1, 2, 2, 4, 3, 2, 3 }, MAX)
    end,
    ["test-1966"] = function()
        return lp(2, 2, { 2, -1 }, { 0, 0 }, { inf, inf }, { -inf, 2 }, { 1, inf }, { 0, 2, 4 }, { 0, 1, 0, 1 },
            { 1, -1, 1, -1 }, MAX, true)
    end,
    ["free-rows"] = function()
        return lp(3, 4, { 1, 2, 3 }, { 0, 0, 0 }, { inf, inf, inf }, { 1, -inf, 2, 4 }, { inf, inf, inf, 4 },
            { 0, 3, 6, 9 }, { 0, 1, 3, 0, 2, 3, 1, 2, 3 }, { 1, 1, 1, 1, 1, 1, -1, 1, 1 })
    end,
    ["all-free-rows"] = function()
        return lp(2, 2, { 1, 2 }, { 0, 1 }, { 3, 2 }, { -inf, -inf }, { inf, inf }, { 0, 2, 4 }, { 0, 1, 0, 1 },
            { 1, 1, 1, -1 })
    end,
}
models["distillation-iteration-limit-80"] = models["distillation"]
for _, file in ipairs({ "afiro", "adlittle", "avgas" }) do
    models[file] = function()
        local options = H.HighsOptions.new()
        local model = H.HighsModel.new()
        local text = H.readFile("tests/instances/" .. file .. ".mps")
        H.FilereaderMps.new():readModelFromString(options, text, model, file .. ".mps")
        model.lp_.a_matrix_:ensureColwise()
        return model.lp_
    end
end

-- made by tests/oracle/oracle_pdlp.py with highspy 1.16.0
local oracle = {
    { name = "distillation", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 31.200726275848766, iterations = 160 },
    } },
    { name = "distillation-iteration-limit-80", solver = "pdlp", options = { kkt_tolerance = 0.0001, pdlp_iteration_limit = 80 }, runs = {
        { status = "Iteration limit reached", objective = 30.838795772543733, iterations = 79 },
    } },
    { name = "3d", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 6.9999987477959005, iterations = 40 },
    } },
    { name = "boxed-row", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = -16.000019027575654, iterations = 80 },
    } },
    { name = "infeasible", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Primal infeasible or unbounded", objective = 0, iterations = 240 },
    } },
    { name = "unbounded", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Unbounded", objective = -2.2360679774997898, iterations = 1 },
    } },
    { name = "restart-lp", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 7.6660829073112398, iterations = 240 },
        { status = "Optimal", objective = 7.6660829073112398, iterations = 0 },
    } },
    { name = "test-1966", solver = "pdlp", options = {  }, runs = {
        { status = "Primal infeasible or unbounded", objective = 84.439553446349592, iterations = 9520 },
    } },
    { name = "free-rows", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 6.0001453057707179, iterations = 160 },
    } },
    { name = "all-free-rows", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 2, iterations = 40 },
    } },
    { name = "afiro", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = -464.75091597757654, iterations = 200 },
        { status = "Optimal", objective = -464.75091597757654, iterations = 0 },
    } },
    { name = "adlittle", solver = "pdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 225482.00336485286, iterations = 2400 },
        { status = "Optimal", objective = 225482.00336485286, iterations = 0 },
    } },
    { name = "avgas", solver = "pdlp", options = {  }, runs = {
        { status = "Optimal", objective = -7.7499999699309976, iterations = 200 },
    } },
    { name = "distillation", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 31.202142037144235, iterations = 160 },
    } },
    { name = "distillation-iteration-limit-80", solver = "hipdlp", options = { kkt_tolerance = 0.0001, pdlp_iteration_limit = 80 }, runs = {
        { status = "Iteration limit reached", objective = 0, iterations = 80 },
    } },
    { name = "3d", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 6.9995173303000549, iterations = 80 },
    } },
    { name = "boxed-row", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = -15.999996413002513, iterations = 120 },
    } },
    { name = "infeasible", solver = "hipdlp", options = { kkt_tolerance = 0.0001, pdlp_iteration_limit = 2000 }, runs = {
        { status = "Iteration limit reached", objective = 0, iterations = 2000 },
    } },
    { name = "unbounded", solver = "hipdlp", options = { kkt_tolerance = 0.0001, pdlp_iteration_limit = 2000 }, runs = {
        { status = "Iteration limit reached", objective = 0, iterations = 2000 },
    } },
    { name = "restart-lp", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 7.6667227624031788, iterations = 160 },
        { status = "Optimal", objective = 7.6667227624031788, iterations = 160 },
    } },
    { name = "test-1966", solver = "hipdlp", options = { pdlp_iteration_limit = 2000 }, runs = {
        { status = "Iteration limit reached", objective = 0, iterations = 2000 },
    } },
    { name = "free-rows", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 6.0001006608358241, iterations = 120 },
    } },
    { name = "all-free-rows", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 2, iterations = 0 },
    } },
    { name = "afiro", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = -464.75973944986538, iterations = 280 },
        { status = "Optimal", objective = -464.75973944986538, iterations = 280 },
    } },
    { name = "adlittle", solver = "hipdlp", options = { kkt_tolerance = 0.0001 }, runs = {
        { status = "Optimal", objective = 225388.62171154621, iterations = 1280 },
        { status = "Optimal", objective = 225388.62171154621, iterations = 1280 },
    } },
    { name = "avgas", solver = "hipdlp", options = {  }, runs = {
        { status = "Optimal", objective = -7.7499997414754977, iterations = 320 },
    } },
}

-- What the Highs class does after PDLP, which a direct call does not: the
-- model status the entry point itself returns
local wrapperStatus = {
    -- cuPDLP-C only reports "infeasible or unbounded"; Highs settles it
    ["pdlp unbounded"] = HighsModelStatus.kUnboundedOrInfeasible,
}

-- The objective as Highs computes it from the solution: offset + c'x
local function objective(model, solution)
    local value = model.offset_
    for iCol = 0, model.num_col_ - 1 do value = value + model.col_cost_[iCol] * solution.col_value[iCol] end
    return value
end

local function solve(case, model, solution)
    local options = H.HighsOptions.new()
    options.output_flag = false
    for key, value in pairs(case.options) do options[key] = value end
    local info = H.HighsInfo.new()
    local basis = H.HighsBasis.new()
    local entry = case.solver == "pdlp" and H.solveLpCupdlp or H.solveLpHiPdlp
    local status, model_status = entry(options, nil, model, basis, solution, HighsModelStatus.kNotset, info, nil)
    return status, model_status, info.pdlp_iteration_count
end

for _, case in ipairs(oracle) do
    TEST_CASE("pdlp-oracle-" .. case.solver .. "-" .. case.name, "[pdlp_oracle]", function()
        local key = case.solver .. " " .. case.name
        local model = models[case.name]()
        local solution = H.HighsSolution.new()
        for k, expected in ipairs(case.runs) do
            if k == 2 then
                -- Highs::setSolution: the column values and row duals of the
                -- first run, with the row values computed from the column values
                local given = H.HighsSolution.new()
                given.col_value = H.vecCopy(solution.col_value)
                given.row_dual = H.vecCopy(solution.row_dual)
                given.col_dual = H.vecCopy(solution.col_dual)
                given.row_value = H.vecNew(model.num_row_, 0)
                H.calculateRowValuesQuad(model, given.col_value, given.row_value)
                given.value_valid = true
                given.dual_valid = true
                solution = given
            end
            local status, model_status, iterations = solve(case, model, solution)
            CHECK(status == H.HighsStatus.kOk, "status " .. tostring(status))
            local want_status = wrapperStatus[key] or statusOf[expected.status]
            CHECK(model_status == want_status,
                ("run %d: model status %s, highspy %s"):format(k, tostring(model_status), expected.status))
            CHECK(iterations == expected.iterations,
                ("run %d: %d iterations, highspy %d"):format(k, iterations, expected.iterations))
            if model_status == HighsModelStatus.kOptimal then
                local obj = objective(model, solution)
                CHECK(math.abs(obj - expected.objective) < double_equal_tolerance,
                    ("run %d: objective %.17g, highspy %.17g"):format(k, obj, expected.objective))
            end
        end
    end)
end
