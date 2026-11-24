-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: a comparison of the port's dual simplex (simplex/HEkkDual*) with the reference
-- solver, highspy 1.16.0, until HiGHS's own cases reach it through the Highs class.
--
-- Each LP is set up as Highs::passModel and Highs::run (presolve off) would set it up, then solved
-- as solveLp (lp_data/HighsSolve) does it: by solveLpSimplex (simplex/HApp) and so HEkk::solve with
-- the serial dual simplex. The model status, the objective value (to a relative 1e-9) and the
-- simplex iteration count must be those of HiGHS: the port's random numbers and factorisation are
-- HiGHS's, so a faithful port takes the same iterations.
--
-- The expected numbers come from tests/oracle/dual_oracle.py (highspy with presolve=off,
-- solver=simplex, simplex_strategy=1).
local H = dofile("tests/load.lua")()
dofile("tests/load.lua")("simplex/HEkkControl", "simplex/HEkkInterface", "simplex/HEkkDebug", "simplex/HApp",
    "lp_data/HighsModelUtils", "lp_data/HighsSolution",
    "simplex/HEkkDualRow", "simplex/HEkkDualRHS", "simplex/HEkkDual", "simplex/HEkkDualMulti")
local SpecialLps = dofile("tests/ported/SpecialLps.lua")

-- From tests/oracle/dual_oracle.py. model_status: 7 optimal, 8 infeasible, 10 unbounded
local expected = {
    { name = "afiro", model_status = 7, objective = -464.75314285714279, iterations = 22 },
    { name = "adlittle", model_status = 7, objective = 225494.96316238021, iterations = 74 },
    { name = "avgas", model_status = 7, objective = -7.75, iterations = 6 },
    { name = "25fv47", model_status = 7, objective = 5501.845888286738, iterations = 3149 },
    { name = "issue272Lp", model_status = 7, objective = 8.8333333333333339, iterations = 2 },
    { name = "issue280Lp", model_status = 7, objective = 1, iterations = 0 },
    { name = "issue282Lp", model_status = 7, objective = -18, iterations = 2 },
    { name = "issue285Lp", model_status = 8, objective = -7.5, iterations = 1 },
    { name = "issue295Lp", model_status = 7, objective = -2, iterations = 2 },
    { name = "issue306Lp", model_status = 7, objective = -1.1909999999999998, iterations = 5 },
    { name = "issue425Lp", model_status = 8, objective = 4, iterations = 3 },
    { name = "primalDualInfeasible1Lp", model_status = 8, objective = 2, iterations = 2 },
    { name = "primalDualInfeasible2Lp", model_status = 8, objective = 0, iterations = 1 },
    { name = "primalDualInfeasible3Lp", model_status = 8, objective = 0, iterations = 1 },
    { name = "scipLpi2Lp", model_status = 10, objective = 13, iterations = 2 },
    { name = "scipLpi3Lp", model_status = 8, objective = 15, iterations = 1 },
    { name = "distillationLp", model_status = 7, objective = 31.200000000000003, iterations = 2 },
    { name = "blendingLp", model_status = 7, objective = -2850, iterations = 2 },
    { name = "blendingMaxLp", model_status = 7, objective = 2850, iterations = 2 },
    { name = "ThreeDLp", model_status = 7, objective = 7, iterations = 3 },
}

local function makeOptions()
    local options = H.HighsOptions.new()
    options.output_flag = false
    options.presolve = "off"
    options.solver = "simplex"
    options.simplex_strategy = H.kSimplexStrategyDual
    return options
end

-- The LP as Highs::readModel or Highs::passModel leaves it
local function getLp(name, options)
    local lp
    if SpecialLps[name] then
        lp = H.HighsLp.new()
        local special_lps = SpecialLps.new()
        special_lps[name](special_lps, lp)
    else
        local filename = "tests/instances/" .. name .. ".mps"
        local model = H.HighsModel.new()
        local reader = H.Filereader.getFilereader(options.log_options, filename)
        local code = reader:readModelFromFile(options, filename, model)
        REQUIRE(code == H.FilereaderRetcode.kOk, "reading " .. filename)
        lp = model.lp_
    end
    -- Highs::passModel
    lp:setMatrixDimensions()
    lp:resetScale()
    local status = H.assessLp(lp, options)
    REQUIRE(status ~= H.HighsStatus.kError, "assessLp")
    lp:ensureColwise()
    return lp
end

local function solveDual(name)
    local options = makeOptions()
    local lp = getLp(name, options)
    -- Highs::callSolveLp
    local solver_object = H.HighsLpSolverObject.new(lp, H.HighsBasis.new(), H.HighsSolution.new(),
        H.HighsInfo.new(), H.HEkk.new(), nil, options, nil)
    -- solveLp (lp_data/HighsSolve) without its debug of the solution, whose HighsSolutionDebug is
    -- not ported yet: the LP has rows and nonzeros, and the solver is simplex
    H.resetModelStatusAndHighsInfo(solver_object)
    local status = H.solveLpSimplex(solver_object)
    return status, solver_object
end

for _, case in ipairs(expected) do
    TEST_CASE("dual-oracle-" .. case.name, "[dual_oracle]", function()
        local _, solver_object = solveDual(case.name)
        local info = solver_object.highs_info_
        CHECK(solver_object.model_status_ == case.model_status,
            ("model status %s, HiGHS %d"):format(tostring(solver_object.model_status_), case.model_status))
        local objective = info.objective_function_value
        CHECK(math.abs(objective - case.objective) <= 1e-9 * math.max(1, math.abs(case.objective)),
            ("objective %.17g, HiGHS %.17g"):format(objective, case.objective))
        CHECK(info.simplex_iteration_count == case.iterations,
            ("iterations %d, HiGHS %d"):format(info.simplex_iteration_count, case.iterations))
    end)
end
