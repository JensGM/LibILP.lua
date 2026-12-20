-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: a comparison of the active set QP solver (qpsolver/) with the
-- reference solver, highspy 1.16.0, written to check the solver before the
-- Highs class can reach it. It goes when TestQpSolver.lua runs and passes.
--
-- The models are the small QPs that check/TestQpSolver.cpp defines in its
-- text, and those of the QP files in tests/instances/ (qptestnw.lp,
-- qpunbounded.lp, qpinfeasible.lp; qjh.lp and qjh_uncon.lp are test-qjh's
-- model). Each is solved twice: through the solver's own structures, built by
-- hand as solveQpAsm builds them (an Instance, Settings and Statistics, then
-- solveqp), and through solveQpAsm itself from a HighsLp and a HighsHessian.
--
-- The expected numbers were made by highspy (a script in the scratchpad of
-- the porting session, quass_oracle.py): the QP solved with presolve off and
-- the model's qp_regularization_value, and, for a model with rows, the phase 1
-- LP that computeStartingPointHighs solves (zero costs, presolve on). Phase 1
-- runs the LP solver through a Highs object, which waits for the simplex
-- (package 4), so here the solver is started from that LP's basis and
-- solution, given as a hot start: computeStartingPointHighs then takes them
-- instead of solving the LP, and the QP iterations start where HiGHS's do.
local H = dofile("tests/load.lua")()
dofile("tests/load.lua")("qpsolver/qpconst", "qpsolver/qpvector", "qpsolver/snippets", "qpsolver/eventhandler",
    "qpsolver/statistics", "qpsolver/settings", "qpsolver/matrix", "qpsolver/instance", "qpsolver/runtime",
    "qpsolver/pricing", "qpsolver/basis", "qpsolver/gradient", "qpsolver/reducedcosts", "qpsolver/reducedgradient",
    "qpsolver/factor", "qpsolver/dantzigpricing", "qpsolver/devexpricing", "qpsolver/steepestedgepricing",
    "qpsolver/ratiotest", "qpsolver/scaling", "qpsolver/quass", "qpsolver/a_asm", "qpsolver/feasibility_bounded",
    "qpsolver/feasibility_highs", "qpsolver/a_quass", "qpsolver/QpAsmWrapper")

local inf = H.kHighsInf
local vecFrom = H.vecFrom

-- From highspy. run_status is the HighsStatus of Highs::run, model_status the
-- HighsModelStatus, qp_iterations info.qp_iteration_count.
local expected = {
    qod1 = { run_status = 0, model_status = 7, objective = 0.0, col_value = { -0.5 }, row_value = {}, qp_iterations = 0 },
    qod2 = { run_status = 0, model_status = 7, objective = -0.25, col_value = { -0.5, 0.5 }, row_value = {}, qp_iterations = 0 },
    qod3 = { run_status = 0, model_status = 7, objective = -0.125, col_value = { -0.25, 0.75 }, row_value = { 0.5 }, qp_iterations = 1, phase1_status = 7, phase1_col_status = { 1, 3 }, phase1_row_status = { 0 }, phase1_col_value = { 0.5, 0.0 }, phase1_row_value = { 0.5 } },
    qjh_uncon = { run_status = 0, model_status = 7, objective = -5.5, col_value = { 1.0, 5.0, 2.0000000000000004 }, row_value = {}, qp_iterations = 0 },
    qjh = { run_status = 0, model_status = 7, objective = -5.250000000000001, col_value = { 0.5, 5.0, 1.4999999999999998 }, row_value = { 2.0 }, qp_iterations = 7, phase1_status = 7, phase1_col_status = { 0, 0, 0 }, phase1_row_status = { 1 }, phase1_col_value = { 0.0, 0.0, 0.0 }, phase1_row_value = { 0.0 } },
    max_negative_definite = { run_status = 0, model_status = 7, objective = 1.2499999999999991, col_value = { 0.0, 1.4999999999999996, 2.5000000000000004 }, row_value = { 4.0 }, qp_iterations = 5, phase1_status = 7, phase1_col_status = { 1, 0, 0 }, phase1_row_status = { 0 }, phase1_col_value = { 4.0, 0.0, 0.0 }, phase1_row_value = { 4.0 } },
    semi_definite0 = { run_status = 0, model_status = 7, objective = 2.0, col_value = { 5.551115123125783e-17, 2.0, 0.0 }, row_value = { 2.0 }, qp_iterations = 5, phase1_status = 7, phase1_col_status = { 1, 0, 0 }, phase1_row_status = { 0 }, phase1_col_value = { 2.0, 0.0, 0.0 }, phase1_row_value = { 2.0 } },
    semi_definite1 = { run_status = 0, model_status = 7, objective = -1.5, col_value = { 1.0, 0.0 }, row_value = { 1.0 }, qp_iterations = 1, phase1_status = 7, phase1_col_status = { 3, 1 }, phase1_row_status = { 0 }, phase1_col_value = { 0.0, 1.0 }, phase1_row_value = { 1.0 } },
    semi_definite2 = { run_status = 0, model_status = 7, objective = -1.5, col_value = { -1.0, 2.0 }, row_value = { 1.0 }, qp_iterations = 1, phase1_status = 7, phase1_col_status = { 1, 3 }, phase1_row_status = { 2 }, phase1_col_value = { 1.0, 0.0 }, phase1_row_value = { 1.0 } },
    min_negative_definite = { run_status = -1, model_status = 0, objective = 0.0, col_value = { 0.0 }, row_value = {}, qp_iterations = -1 },
    rowless_qp = { run_status = 0, model_status = 7, objective = -2.25, col_value = { 0.0, 1.5 }, row_value = {}, qp_iterations = 1 },
    pass_square_hessian = { run_status = 0, model_status = 7, objective = -0.19875776397515388, col_value = { 0.7577639868909374, 1.080745337703021, 1.0062111782261487, 1.155279497179893, 1.080745337703021 }, row_value = { 4.0, 0.0, 0.0 }, qp_iterations = 6, phase1_status = 7, phase1_col_status = { 1, 1, 0, 0, 0 }, phase1_row_status = { 0, 1, 0 }, phase1_col_value = { 4.0, -0.0, 0.0, 0.0, 0.0 }, phase1_row_value = { 4.0, 0.0, 0.0 } },
    qptestnw = { run_status = 0, model_status = 7, objective = -6.449999999999999, col_value = { 1.4000000000000001, 1.7000000000000002 }, row_value = { -2.0, -4.800000000000001, 2.0 }, qp_iterations = 4, phase1_status = 7, phase1_col_status = { 0, 0 }, phase1_row_status = { 1, 1, 1 }, phase1_col_value = { 0.0, 0.0 }, phase1_row_value = { 0.0, 0.0, 0.0 } },
    qpunbounded = { run_status = 0, model_status = 10, objective = 0.0, col_value = { 0.0, 0.0 }, row_value = {}, qp_iterations = 0 },
    qpinfeasible = { run_status = 0, model_status = 8, objective = 0.0, col_value = { 0.0, 0.0 }, row_value = { 0.0 }, qp_iterations = 0, phase1_status = 8, phase1_col_status = { 4, 4 }, phase1_row_status = { 1 }, phase1_col_value = { 0.0, 0.0 }, phase1_row_value = { 0.0 } },
}

-- The models: column-wise A, lower triangle of Q (with the zero diagonal
-- entries that Highs adds), sense 1 to minimize and -1 to maximize, and the
-- qp_regularization_value the model is solved with.
local models = {
    { name = "qod1", n = 1, m = 0, c = { 1.0 }, lo = { -inf }, up = { inf }, rlo = {}, rup = {}, As = { 0, 0 }, Ai = {}, Av = {},
        Qs = { 0, 1 }, Qi = { 0 }, Qv = { 2.0 }, sense = 1, offset = 0.25, reg = 0.0 },
    { name = "qod2", n = 2, m = 0, c = { 1.0, -1.0 }, lo = { -inf, -inf }, up = { inf, inf }, rlo = {}, rup = {}, As = { 0, 0, 0 }, Ai = {}, Av = {},
        Qs = { 0, 1, 2 }, Qi = { 0, 1 }, Qv = { 2.0, 2.0 }, sense = 1, offset = 0.25, reg = 0.0 },
    { name = "qod3", n = 2, m = 1, c = { 1.0, -1.0 }, lo = { -inf, -inf }, up = { inf, inf }, rlo = { 0.5 }, rup = { inf }, As = { 0, 1, 2 }, Ai = { 0, 0 }, Av = { 1.0, 1.0 },
        Qs = { 0, 1, 2 }, Qi = { 0, 1 }, Qv = { 2.0, 2.0 }, sense = 1, offset = 0.25, reg = 0.0 },
    { name = "qjh_uncon", n = 3, m = 0, c = { 0.0, -1.0, -3.0 }, lo = { -inf, -inf, -inf }, up = { inf, inf, inf }, rlo = {}, rup = {}, As = { 0, 0, 0, 0 }, Ai = {}, Av = {},
        Qs = { 0, 2, 3, 4 }, Qi = { 0, 2, 1, 2 }, Qv = { 2.0, -1.0, 0.2, 2.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "qjh", n = 3, m = 1, c = { 0.0, -1.0, -3.0 }, lo = { 0.0, 0.0, 0.0 }, up = { inf, inf, inf }, rlo = { -inf }, rup = { 2.0 }, As = { 0, 1, 1, 2 }, Ai = { 0, 0 }, Av = { 1.0, 1.0 },
        Qs = { 0, 2, 3, 4 }, Qi = { 0, 2, 1, 2 }, Qv = { 2.0, -1.0, 0.2, 2.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "max_negative_definite", n = 3, m = 1, c = { 1.0, 1.0, 2.0 }, lo = { 0.0, 0.0, 0.0 }, up = { inf, inf, inf }, rlo = { 4.0 }, rup = { inf }, As = { 0, 1, 2, 3 }, Ai = { 0, 0, 0 }, Av = { 1.0, 1.0, 1.0 },
        Qs = { 0, 2, 3, 4 }, Qi = { 0, 2, 1, 2 }, Qv = { -2.0, -1.0, -1.0, -1.0 }, sense = -1, offset = -1.0, reg = 0.0 },
    { name = "semi_definite0", n = 3, m = 1, c = { 1.0, 1.0, 2.0 }, lo = { 0.0, 0.0, 0.0 }, up = { inf, inf, inf }, rlo = { 2.0 }, rup = { inf }, As = { 0, 1, 2, 3 }, Ai = { 0, 0, 0 }, Av = { 1.0, 1.0, 1.0 },
        Qs = { 0, 2, 3, 4 }, Qi = { 0, 2, 1, 2 }, Qv = { 2.0, -1.0, 0.0, 1.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "semi_definite1", n = 2, m = 1, c = { -2.0, 0.0 }, lo = { -inf, -inf }, up = { inf, inf }, rlo = { 1.0 }, rup = { 1.0 }, As = { 0, 1, 2 }, Ai = { 0, 0 }, Av = { 1.0, 1.0 },
        Qs = { 0, 2, 3 }, Qi = { 0, 1, 1 }, Qv = { 1.0, -1.0, 1.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "semi_definite2", n = 2, m = 1, c = { 0.0, -1.0 }, lo = { -inf, -inf }, up = { inf, inf }, rlo = { -inf }, rup = { 1.0 }, As = { 0, 1, 2 }, Ai = { 0, 0 }, Av = { 1.0, 1.0 },
        Qs = { 0, 1, 2 }, Qi = { 0, 1 }, Qv = { 1.0, 0.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "min_negative_definite", n = 1, m = 0, c = { 0.0 }, lo = { 0.0 }, up = { inf }, rlo = {}, rup = {}, As = { 0, 0 }, Ai = {}, Av = {},
        Qs = { 0, 1 }, Qi = { 0 }, Qv = { -0.5 }, sense = 1, offset = 0.0, reg = 1e-7 },
    { name = "rowless_qp", n = 2, m = 0, c = { 0.0, -3.0 }, lo = { 0.0, 0.0 }, up = { inf, inf }, rlo = {}, rup = {}, As = { 0, 0, 0 }, Ai = {}, Av = {},
        Qs = { 0, 2, 3 }, Qi = { 0, 1, 1 }, Qv = { 2.0, 1.0, 2.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "pass_square_hessian", n = 5, m = 3, c = { 0.0, -4.0, -4.0, -2.0, -2.0 }, lo = { 0.0, 0.0, 0.0, 0.0, 0.0 }, up = { inf, inf, inf, inf, inf },
        rlo = { 4.0, 0.0, 0.0 }, rup = { 4.0, 0.0, 0.0 },
        As = { 0, 1, 3, 4, 5, 7 }, Ai = { 0, 0, 2, 1, 1, 1, 2 }, Av = { 1.0, 3.0, 1.0, 1.0, 1.0, -2.0, -1.0 },
        Qs = { 0, 3, 6, 9, 11, 12 }, Qi = { 0, 1, 3, 1, 2, 3, 2, 3, 4, 3, 4, 4 }, Qv = { 4.0, -1.0, 1.0, 8.0, -2.0, 3.0, 9.0, -3.0, 2.0, 6.0, -4.0, 5.0 },
        sense = 1, offset = 0.0, reg = 1e-7 },
    { name = "qptestnw", n = 2, m = 3, c = { -2.0, -5.0 }, lo = { 0.0, 0.0 }, up = { inf, inf }, rlo = { -2.0, -6.0, -2.0 }, rup = { inf, inf, inf },
        As = { 0, 3, 6 }, Ai = { 0, 1, 2, 0, 1, 2 }, Av = { 1.0, -1.0, -1.0, -2.0, -2.0, 2.0 },
        Qs = { 0, 1, 2 }, Qi = { 0, 1 }, Qv = { 2.0, 2.0 }, sense = 1, offset = 0.0, reg = 0.0 },
    { name = "qpunbounded", n = 2, m = 0, c = { 1.0, 0.0 }, lo = { 0.0, 0.0 }, up = { inf, 40.0 }, rlo = {}, rup = {}, As = { 0, 0, 0 }, Ai = {}, Av = {},
        Qs = { 0, 1, 2 }, Qi = { 0, 1 }, Qv = { 0.0, -1.0 }, sense = -1, offset = 0.0, reg = 1e-7 },
    { name = "qpinfeasible", n = 2, m = 1, c = { 1.0, 0.0 }, lo = { 0.0, 0.0 }, up = { 10.0, 10.0 }, rlo = { 42.0 }, rup = { inf }, As = { 0, 1, 2 }, Ai = { 0, 0 }, Av = { 1.0, 1.0 },
        Qs = { 0, 1, 2 }, Qi = { 0, 1 }, Qv = { 0.0, -1.0 }, sense = -1, offset = 0.0, reg = 1e-7 },
}

local function hessianOf(d)
    local hessian = H.HighsHessian.new()
    hessian.dim_ = d.n
    hessian.format_ = H.HessianFormat.kTriangular
    hessian.start_ = vecFrom(d.Qs)
    hessian.index_ = vecFrom(d.Qi)
    hessian.value_ = vecFrom(d.Qv)
    return hessian
end

local function lpOf(d)
    local lp = H.HighsLp.new()
    lp.num_col_ = d.n
    lp.num_row_ = d.m
    lp.col_cost_ = vecFrom(d.c)
    lp.col_lower_ = vecFrom(d.lo)
    lp.col_upper_ = vecFrom(d.up)
    lp.row_lower_ = vecFrom(d.rlo)
    lp.row_upper_ = vecFrom(d.rup)
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = d.n
    lp.a_matrix_.num_row_ = d.m
    lp.a_matrix_.start_ = vecFrom(d.As)
    lp.a_matrix_.index_ = vecFrom(d.Ai)
    lp.a_matrix_.value_ = vecFrom(d.Av)
    lp.offset_ = d.offset
    lp.sense_ = d.sense == -1 and H.ObjSense.kMaximize or H.ObjSense.kMinimize
    return lp
end

-- The Instance as solveQpAsm builds it from the model.
local function instanceOf(d)
    local instance = H.Instance.new(d.n, d.m)
    instance.sense = d.sense
    instance.num_con = d.m
    instance.num_var = d.n
    instance.A.mat.num_col = d.n
    instance.A.mat.num_row = d.m
    instance.A.mat.start = vecFrom(d.As)
    instance.A.mat.index = vecFrom(d.Ai)
    instance.A.mat.value = vecFrom(d.Av)
    instance.c.value = vecFrom(d.c)
    instance.offset = d.offset
    instance.con_lo = vecFrom(d.rlo)
    instance.con_up = vecFrom(d.rup)
    instance.var_lo = vecFrom(d.lo)
    instance.var_up = vecFrom(d.up)
    instance.Q.mat:clear()
    instance.Q.mat.num_col = d.n
    instance.Q.mat.num_row = d.n
    H.triangularToSquareHessian(hessianOf(d), instance.Q.mat.start, instance.Q.mat.index, instance.Q.mat.value)
    for i = 0, instance.c.value.n - 1 do
        if instance.c.value[i] ~= 0.0 then
            instance.c.index[instance.c.num_nz] = i
            instance.c.num_nz = instance.c.num_nz + 1
        end
    end
    if d.sense == -1 then
        for i = 0, instance.c.value.n - 1 do instance.c.value[i] = -instance.c.value[i] end
        for i = 0, instance.Q.mat.value.n - 1 do instance.Q.mat.value[i] = -instance.Q.mat.value[i] end
    end
    return instance
end

-- The Settings as solveQpAsm makes them with HiGHS's default options.
local function settingsOf(d, pricing)
    local settings = H.Settings.new()
    settings.reportingfequency = 100
    settings.reinvertfrequency = 1000
    settings.allow_hot_start = true
    settings.iteration_limit = H.kHighsIInf
    settings.nullspace_limit = 4000
    settings.hessian_regularization_value = d.reg
    settings.primal_feasibility_tolerance = 1e-7
    settings.time_limit = inf
    settings.lambda_zero_threshold = 1e-7
    settings.pricing = pricing or H.PricingStrategy.Devex
    return settings
end

-- The phase 1 LP's basis and solution, as a hot start.
local function hotStart(d, e)
    local basis = H.HighsBasis.new()
    local solution = H.HighsSolution.new()
    if e.phase1_col_status then
        basis.valid = true
        basis.alien = false
        basis.col_status = vecFrom(e.phase1_col_status)
        basis.row_status = vecFrom(e.phase1_row_status)
        solution.value_valid = true
        solution.col_value = vecFrom(e.phase1_col_value)
        solution.row_value = vecFrom(e.phase1_row_value)
    end
    return basis, solution
end

-- The objective of the model (not regularized) at x.
local function objectiveOf(d, x)
    local hessian = hessianOf(d)
    local value = d.offset
    for j = 0, d.n - 1 do value = value + d.c[j + 1] * x[j] end
    local quadratic = 0
    for j = 0, d.n - 1 do
        for k = hessian.start_[j], hessian.start_[j + 1] - 1 do
            local i = hessian.index_[k]
            local term = hessian.value_[k] * x[i] * x[j]
            quadratic = quadratic + (i == j and term or 2 * term)
        end
    end
    return value + 0.5 * quadratic
end

local function close(a, b, tolerance)
    return math.abs(a - b) <= tolerance * math.max(1, math.abs(b))
end

local function checkSolution(d, e, model_status, solution, tolerance, message)
    CHECK(model_status == e.model_status, message .. ": model status " .. tostring(model_status) .. ", expected " .. e.model_status)
    if e.model_status ~= H.HighsModelStatus.kOptimal or model_status ~= e.model_status then return end
    for j = 0, d.n - 1 do
        CHECK(close(solution.col_value[j], e.col_value[j + 1], tolerance),
            ("%s: x[%d] = %.17g, expected %.17g"):format(message, j, solution.col_value[j], e.col_value[j + 1]))
    end
    for i = 0, d.m - 1 do
        CHECK(close(solution.row_value[i], e.row_value[i + 1], tolerance),
            ("%s: row %d = %.17g, expected %.17g"):format(message, i, solution.row_value[i], e.row_value[i + 1]))
    end
    local objective = objectiveOf(d, solution.col_value)
    CHECK(close(objective, e.objective, tolerance),
        ("%s: objective %.17g, expected %.17g"):format(message, objective, e.objective))
end

-- A model without a feasible point to start from (qpinfeasible) goes to
-- phase 1 through the LP solver, as does the case at the end. Until the
-- Highs class and the simplex are there, the Highs object it uses raises
-- "not ported" (or fails inside the class, which is being written), and the
-- case is pending; once they are there, the case runs.
local function pendingOnLpSolver(fn)
    local ok, problem = pcall(fn)
    if not ok then
        if type(problem) == "string" and (problem:find("not ported", 1, true) or
                problem:find("^src/lp_data/") or problem:find("^src/simplex/")) then
            SKIP("pending: the Highs class (package 5) and the simplex (package 4): " .. problem)
        end
        error(problem, 0)
    end
end

local pricings = {
    { "Devex", H.PricingStrategy and H.PricingStrategy.Devex },
    { "DantzigWolfe", H.PricingStrategy and H.PricingStrategy.DantzigWolfe },
    { "SteepestEdge", H.PricingStrategy and H.PricingStrategy.SteepestEdge },
}

for _, d in ipairs(models) do
    local e = expected[d.name]
    TEST_CASE("quass-oracle-solveqp-" .. d.name, "[quass_oracle]", function() pendingOnLpSolver(function()
        for _, pricing in ipairs(pricings) do
            local instance = instanceOf(d)
            local settings = settingsOf(d, pricing[2])
            local stats = H.Statistics.new()
            local basis, solution = hotStart(d, e)
            local callback = H.HighsCallback.new(nil)
            local status, model_status = H.solveqp(instance, settings, stats, basis, solution, nil, callback)
            local expected_status = e.run_status == -1 and H.QpAsmStatus.kError or H.QpAsmStatus.kOk
            CHECK(status == expected_status, pricing[1] .. ": QpAsmStatus " .. tostring(status))
            if e.run_status == -1 then
                CHECK(model_status == H.HighsModelStatus.kSolveError, pricing[1] .. ": model status " .. tostring(model_status))
            else
                checkSolution(d, e, model_status, solution, d.reg > 0 and 1e-5 or 1e-7, pricing[1])
                -- Started from the same point, the same pricing takes the same iterations
                if pricing[1] == "Devex" then
                    CHECK(stats.num_iterations == e.qp_iterations,
                        ("QP iterations %d, expected %d"):format(stats.num_iterations, e.qp_iterations))
                end
            end
        end
    end) end)
end

for _, d in ipairs(models) do
    local e = expected[d.name]
    TEST_CASE("quass-oracle-solveQpAsm-" .. d.name, "[quass_oracle]", function() pendingOnLpSolver(function()
        for _, test_qp_oracle in ipairs({ false, true }) do
            local message = test_qp_oracle and "oracle Hessian" or "explicit Hessian"
            local options = H.HighsOptions.new()
            options.qp_regularization_value = d.reg
            options.qp_allow_hot_start = true
            options.test_qp_oracle = test_qp_oracle
            local basis, solution = hotStart(d, e)
            local info = H.HighsInfo.new()
            local callback = H.HighsCallback.new(nil)
            local status, model_status = H.solveQpAsm(options, nil, lpOf(d), hessianOf(d), basis, solution, info,
                callback)
            if e.run_status == -1 then
                CHECK(status == H.HighsStatus.kError, message .. ": status " .. tostring(status))
                CHECK(model_status == H.HighsModelStatus.kSolveError, message .. ": model status " .. tostring(model_status))
            else
                CHECK(status == H.HighsStatus.kOk, message .. ": status " .. tostring(status))
                checkSolution(d, e, model_status, solution, d.reg > 0 and 1e-5 or 1e-7, message)
                CHECK(info.qp_iteration_count == e.qp_iterations,
                    ("%s: QP iterations %d, expected %d"):format(message, info.qp_iteration_count, e.qp_iterations))
                if e.model_status == H.HighsModelStatus.kOptimal then
                    CHECK(basis.valid and basis.col_status.n == d.n and basis.row_status.n == d.m, message .. ": basis")
                end
            end
        end
    end) end)
end

-- Phase 1 through the LP solver: what solveqp does without a hot start.
TEST_CASE("quass-oracle-phase1-qptestnw", "[quass_oracle]", function()
    local d = models[13]
    local e = expected[d.name]
    pendingOnLpSolver(function()
        local instance = instanceOf(d)
        local settings = settingsOf(d)
        settings.allow_hot_start = false
        local stats = H.Statistics.new()
        local basis, solution = H.HighsBasis.new(), H.HighsSolution.new()
        local status, model_status = H.solveqp(instance, settings, stats, basis, solution, nil, H.HighsCallback.new(nil))
        checkSolution(d, e, model_status, solution, 1e-7, "phase 1 by HiGHS")
        CHECK(stats.num_iterations == e.qp_iterations)
    end)
end)
