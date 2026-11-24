-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
--
-- Not from HiGHS: a comparison with the reference solver (PORTING.md, "Method", step 3). The
-- primal simplex (simplex/HEkkPrimal) solves LPs from tests/instances/ and the small LPs of
-- SpecialLps.lua, and must give what HiGHS itself gives with presolve=off, solver=simplex and
-- simplex_strategy=4 (primal): the same model status, the objective value to a relative 1e-9
-- and the same number of simplex iterations (HiGHS is deterministic, and the port's random
-- numbers and factorisation are HiGHS's, so a faithful port takes the same steps).
--
-- The numbers below are made by tests/oracle/oracle_primal.py. Until the Highs class runs a
-- model, the LP is handed to the simplex as Highs::run does with presolve off: the model is read
-- (or built) and assessed as passModel does, made column-wise, and given with a fresh HEkk to
-- solveLpSimplex (simplex/HApp) in a HighsLpSolverObject.
--
-- Some of these HiGHS finishes with the dual simplex (the clean-up after primal phase 2, or the
-- solve of the unscaled LP after the scaled one): klein1, refinery, bgetam, gams10am, 80bau3b and
-- issue285Lp. They fail at "not ported: HEkkDual" until simplex/HEkkDual is there.
local H = dofile("tests/load.lua")()
-- Not in LibILP.toc yet
dofile("tests/load.lua")("lp_data/HighsSolution", "lp_data/HighsModelUtils", "simplex/HEkkControl",
    "simplex/HEkkDebug", "simplex/HEkkInterface", "simplex/HApp", "simplex/HEkkPrimal")
local SpecialLps = dofile("tests/ported/SpecialLps.lua")

-- tests/.venv/bin/python tests/oracle/oracle_primal.py
local expected = {
    ["afiro"]                  = { status = 7, objective = -464.75314285714285, iterations = 18 }, -- Optimal
    ["adlittle"]               = { status = 7, objective = 225494.96316238231, iterations = 91 }, -- Optimal
    ["avgas"]                  = { status = 7, objective = -7.75, iterations = 8 }, -- Optimal
    ["25fv47"]                 = { status = 7, objective = 5501.8458882867362, iterations = 4006 }, -- Optimal
    ["israel"]                 = { status = 7, objective = -896644.82186304557, iterations = 161 }, -- Optimal
    ["bandm"]                  = { status = 7, objective = -158.62801845012075, iterations = 661 }, -- Optimal
    ["e226"]                   = { status = 7, objective = -11.638929066370521, iterations = 500 }, -- Optimal
    ["etamacro"]               = { status = 7, objective = -755.71523330052787, iterations = 739 }, -- Optimal
    ["perold"]                 = { status = 7, objective = -9380.7552782362764, iterations = 2148 }, -- Optimal
    ["qap04"]                  = { status = 7, objective = 32.000000000000007, iterations = 99 }, -- Optimal
    ["chip"]                   = { status = 7, objective = -900, iterations = 2 }, -- Optimal
    ["galenet"]                = { status = 8, objective = 0, iterations = 6 }, -- Infeasible
    ["forest6"]                = { status = 8, objective = 451895.06298200146, iterations = 88 }, -- Infeasible
    ["box1"]                   = { status = 8, objective = 261, iterations = 113 }, -- Infeasible
    ["ex72a"]                  = { status = 8, objective = 305, iterations = 176 }, -- Infeasible
    ["klein1"]                 = { status = 8, objective = 0, iterations = 163 }, -- Infeasible
    ["refinery"]               = { status = 8, objective = 26069.638272943721, iterations = 476 }, -- Infeasible
    ["bgetam"]                 = { status = 8, objective = 119509.15959166856, iterations = 623 }, -- Infeasible
    ["gams10am"]               = { status = 8, objective = 1, iterations = 31 }, -- Infeasible
    ["80bau3b"]                = { status = 7, objective = 987224.19240909023, iterations = 7337 }, -- Optimal
    ["afiro-dantzig"]          = { status = 7, objective = -464.75314285714285, iterations = 17 }, -- Optimal
    ["adlittle-dantzig"]       = { status = 7, objective = 225494.96316238036, iterations = 100 }, -- Optimal
    ["avgas-dantzig"]          = { status = 7, objective = -7.75, iterations = 9 }, -- Optimal
    ["israel-dantzig"]         = { status = 7, objective = -896644.82186304557, iterations = 230 }, -- Optimal
    ["bandm-dantzig"]          = { status = 7, objective = -158.62801845012078, iterations = 823 }, -- Optimal
    ["e226-dantzig"]           = { status = 7, objective = -11.63892906637056, iterations = 617 }, -- Optimal
    ["etamacro-dantzig"]       = { status = 7, objective = -755.71523330052787, iterations = 790 }, -- Optimal
    ["galenet-dantzig"]        = { status = 8, objective = 0, iterations = 6 }, -- Infeasible
    ["forest6-dantzig"]        = { status = 8, objective = 460453.21923200123, iterations = 95 }, -- Infeasible
    ["box1-dantzig"]           = { status = 8, objective = 261, iterations = 85 }, -- Infeasible
    ["ex72a-dantzig"]          = { status = 8, objective = 396, iterations = 185 }, -- Infeasible
    ["afiro-steepest-edge"]    = { status = 7, objective = -464.75314285714285, iterations = 20 }, -- Optimal
    ["adlittle-steepest-edge"] = { status = 7, objective = 225494.96316238027, iterations = 83 }, -- Optimal
    ["avgas-steepest-edge"]    = { status = 7, objective = -7.75, iterations = 9 }, -- Optimal
    ["israel-steepest-edge"]   = { status = 7, objective = -896644.82186304475, iterations = 149 }, -- Optimal
    ["bandm-steepest-edge"]    = { status = 7, objective = -158.62801845012069, iterations = 546 }, -- Optimal
    ["e226-steepest-edge"]     = { status = 7, objective = -11.638929066370546, iterations = 329 }, -- Optimal
    ["etamacro-steepest-edge"] = { status = 7, objective = -755.71523330052787, iterations = 619 }, -- Optimal
    ["galenet-steepest-edge"]  = { status = 8, objective = 0, iterations = 6 }, -- Infeasible
    ["forest6-steepest-edge"]  = { status = 8, objective = 460453.21923200134, iterations = 86 }, -- Infeasible
    ["box1-steepest-edge"]     = { status = 8, objective = 261, iterations = 85 }, -- Infeasible
    ["ex72a-steepest-edge"]    = { status = 8, objective = 321, iterations = 212 }, -- Infeasible
    ["issue272Lp"]             = { status = 7, objective = 8.8333333333333339, iterations = 2 }, -- Optimal
    ["issue280Lp"]             = { status = 7, objective = 1, iterations = 0 }, -- Optimal
    ["issue282Lp"]             = { status = 7, objective = -18, iterations = 3 }, -- Optimal
    ["issue285Lp"]             = { status = 8, objective = -8, iterations = 1 }, -- Infeasible
    ["issue295Lp"]             = { status = 7, objective = -2, iterations = 1 }, -- Optimal
    ["issue306Lp"]             = { status = 7, objective = -1.1909999999999996, iterations = 5 }, -- Optimal
    ["issue425Lp"]             = { status = 8, objective = 4, iterations = 3 }, -- Infeasible
    ["primalDualInfeasible1Lp"] = { status = 8, objective = 2, iterations = 1 }, -- Infeasible
    ["primalDualInfeasible2Lp"] = { status = 8, objective = 0, iterations = 1 }, -- Infeasible
    ["primalDualInfeasible3Lp"] = { status = 8, objective = 0, iterations = 1 }, -- Infeasible
    ["scipLpi2Lp"]             = { status = 10, objective = 15, iterations = 1 }, -- Unbounded
    ["scipLpi3Lp"]             = { status = 8, objective = 10, iterations = 2 }, -- Infeasible
    ["distillationLp"]         = { status = 7, objective = 31.200000000000003, iterations = 2 }, -- Optimal
    ["blendingLp"]             = { status = 7, objective = -2850, iterations = 2 }, -- Optimal
    ["blendingMaxLp"]          = { status = 7, objective = 2850, iterations = 2 }, -- Optimal
    ["ThreeDLp"]               = { status = 7, objective = 7, iterations = 3 }, -- Optimal
}

local function primalOptions()
    local options = H.HighsOptions.new()
    options.output_flag = false
    options.log_options.output_flag = false
    options.presolve = "off"
    options.solver = "simplex"
    options.simplex_strategy = H.kSimplexStrategyPrimal
    return options
end

-- Solves lp by the simplex as Highs::run does with presolve off; returns the model status, the
-- objective value and the simplex iteration count
local function solvePrimal(lp, options)
    -- As Highs::passModel prepares the LP
    lp:setMatrixDimensions()
    lp:resetScale()
    H.assessLp(lp, options)
    lp:ensureColwise()
    local highs_info = H.HighsInfo.new()
    highs_info.simplex_iteration_count = 0
    local solver_object = H.HighsLpSolverObject.new(lp, H.HighsBasis.new(), H.HighsSolution.new(), highs_info,
        H.HEkk.new(), H.HighsCallback.new(), options, nil)
    H.solveLpSimplex(solver_object)
    return solver_object.model_status_, highs_info.objective_function_value, highs_info.simplex_iteration_count
end

local function compare(name, status, objective, iterations)
    local want = expected[name]
    CHECK(status == want.status, ("%s: model status %s, HiGHS %d"):format(name, tostring(status), want.status))
    CHECK(math.abs(objective - want.objective) <= 1e-9 * math.max(1, math.abs(want.objective)),
        ("%s: objective %.17g, HiGHS %.17g"):format(name, objective, want.objective))
    CHECK(iterations == want.iterations,
        ("%s: %s iterations, HiGHS %d"):format(name, tostring(iterations), want.iterations))
end

local function readLp(options, name)
    local filename = "tests/instances/" .. name .. ".mps"
    local model = H.HighsModel.new()
    local reader = H.Filereader.getFilereader(options.log_options, filename)
    REQUIRE(reader ~= nil)
    local read_status = reader:readModelFromFile(options, filename, model)
    REQUIRE(read_status == H.FilereaderRetcode.kOk)
    local lp = model.lp_
    lp:setMatrixDimensions()
    return lp
end

for _, name in ipairs({ "afiro", "adlittle", "avgas", "25fv47", "israel", "bandm", "e226", "etamacro", "perold",
    "qap04", "chip", "galenet", "forest6", "box1", "ex72a", "klein1", "refinery", "bgetam", "gams10am", "80bau3b" }) do
    TEST_CASE("primal-oracle-" .. name, "[primal_oracle]", function()
        local options = primalOptions()
        compare(name, solvePrimal(readLp(options, name), options))
    end)
end

-- The other primal edge weights (Devex, the default, is above): Dantzig and steepest edge
for _, edge_weight in ipairs({ { H.kSimplexEdgeWeightStrategyDantzig, "dantzig" },
    { H.kSimplexEdgeWeightStrategySteepestEdge, "steepest-edge" } }) do
    for _, name in ipairs({ "afiro", "adlittle", "avgas", "israel", "bandm", "e226", "etamacro", "galenet", "forest6",
        "box1", "ex72a" }) do
        local case = name .. "-" .. edge_weight[2]
        TEST_CASE("primal-oracle-" .. case, "[primal_oracle]", function()
            local options = primalOptions()
            options.simplex_primal_edge_weight_strategy = edge_weight[1]
            compare(case, solvePrimal(readLp(options, name), options))
        end)
    end
end

for _, name in ipairs({ "issue272Lp", "issue280Lp", "issue282Lp", "issue285Lp", "issue295Lp", "issue306Lp",
    "issue425Lp", "primalDualInfeasible1Lp", "primalDualInfeasible2Lp", "primalDualInfeasible3Lp", "scipLpi2Lp",
    "scipLpi3Lp", "distillationLp", "blendingLp", "blendingMaxLp", "ThreeDLp" }) do
    TEST_CASE("primal-oracle-" .. name, "[primal_oracle]", function()
        local special_lps = SpecialLps.new()
        local lp = H.HighsLp.new()
        special_lps[name](special_lps, lp)
        compare(name, solvePrimal(lp, primalOptions()))
    end)
end
