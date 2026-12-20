-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: a comparison of HiPO, HiGHS's own interior point solver
-- (src/ipm/hipo/ipm/ and its wrapper src/ipm/HipoWrapper.lua), with the
-- reference solver, highspy 1.16.0. Written to check HiPO before the Highs
-- class reaches it; it goes when TestHipo.lua runs and passes.
--
-- Each model is read with the port's reader (io/Filereader), made ready as
-- Highs::passModel makes it (the Hessian assessed, which leaves it in the
-- lower triangular form), and solved by calling the wrapper as HiGHS does:
-- solveHipo(options, timer, lp, Q, basis, solution, model_status, info,
-- callback), with presolve and crossover off.
--
-- The expected numbers come from tests/oracle/hipo_oracle.py. The highspy of
-- tests/.venv is built without HiPO (setOptionValue("solver", "hipo") gives
-- kError), so the LPs are compared with IPX and the QPs with the active set
-- QP solver: the same model status, and the objective to a relative 1e-6.
-- There is no HiPO iteration count to compare with; IPX's is listed for
-- reference only. Where HiPO reports a case in its own terms (a dual
-- infeasible QP is kUnboundedOrInfeasible, where the active set solver says
-- kUnbounded), the status HiPO gives is named beside the oracle's.
local H = dofile("tests/load.lua")()

-- What HiPO needs and LibILP.toc does not list yet (IPX, BASICLU, the
-- orderings and BLAS, FactorHiGHS and its auxiliary code), file by file in
-- the order of their folders; a file that needs one loaded after it is tried
-- again until nothing more loads.
do
    local pending = {}
    for _, folder in ipairs({ "ipm/basiclu", "ipm/ipx", "extern/amd", "extern/blas", "extern/rcm", "extern/metis",
        "ipm/hipo/auxiliary", "ipm/hipo/factorhighs" }) do
        local list = io.popen("cd src && find " .. folder .. " -name '*.lua' 2>/dev/null | sort")
        for path in list:lines() do pending[#pending + 1] = path:gsub("%.lua$", "") end
        list:close()
    end
    -- the namespace table of HiPO is made by auxiliary/Auxiliary, before the rest of HiPO
    table.insert(pending, 1, "ipm/hipo/auxiliary/Auxiliary")
    pending[#pending + 1] = "ipm/IpxWrapper"
    local progress = true
    while progress and #pending > 0 do
        progress = false
        local still = {}
        for _, name in ipairs(pending) do
            if H.loaded[name] then
                progress = true
            elseif pcall(dofile, "src/" .. name .. ".lua") then
                H.loaded[name] = true
                progress = true
            else
                still[#still + 1] = name
            end
        end
        pending = still
    end
end

dofile("tests/load.lua")("ipm/hipo/ipm/Status", "ipm/hipo/ipm/Parameters", "ipm/hipo/ipm/Options",
    "ipm/hipo/ipm/Info", "ipm/hipo/ipm/Control", "ipm/hipo/ipm/IpmData", "ipm/hipo/ipm/LinearSolver",
    "ipm/hipo/ipm/PreProcess", "ipm/hipo/ipm/Model", "ipm/hipo/ipm/Iterate", "ipm/hipo/ipm/KktMatrix",
    "ipm/hipo/ipm/FactorHighsSolver", "ipm/hipo/ipm/UpLookingSolver", "ipm/hipo/ipm/Solver", "ipm/HipoWrapper")

local HighsModelStatus = H.HighsModelStatus

-- From highspy (tests/oracle/hipo_oracle.py)
local cases = {
    { file = "afiro.mps", model_status = 7, objective = -464.7531428568735, ipx_iterations = 8 },
    { file = "adlittle.mps", model_status = 7, objective = 225494.96316240792, ipx_iterations = 14 },
    { file = "avgas.mps", model_status = 7, objective = -7.749999999653449, ipx_iterations = 7 },
    { file = "blending.mps", model_status = 7, objective = -3199.9999999995975, ipx_iterations = 5 },
    { file = "israel.mps", model_status = 7, objective = -896644.821862335, ipx_iterations = 24 },
    { file = "bgetam.mps", model_status = 8, objective = 2442.6540047390436, ipx_iterations = 8 },
    { file = "klein1.mps", model_status = 8, objective = 0.0, ipx_iterations = 12 },
    { file = "box1.mps", model_status = 8, objective = 368.40675325451235, ipx_iterations = 6 },
    { file = "qptestnw.lp", qp = true, model_status = 7, objective = -6.44999999999999 },
    { file = "qjh.lp", qp = true, model_status = 7, objective = -5.249999999999374 },
    { file = "qpinfeasible.lp", qp = true, model_status = 8, objective = 0.0 },
    { file = "qpunbounded.lp", qp = true, model_status = 10, objective = 0.0,
        hipo_model_status = HighsModelStatus.kUnboundedOrInfeasible },
    { file = "primal1.mps", qp = true, model_status = 7, objective = -0.03501296573347733 },
}

local function solveWithHipo(file)
    local options = H.HighsOptions.new()
    options.output_flag = false
    options.solver = H.kHipoString
    options.presolve = H.kHighsOffString
    options.run_crossover = H.kHighsOffString
    local filename = "tests/instances/" .. file
    local model = H.HighsModel.new()
    local reader = H.Filereader.getFilereader(options.log_options, filename)
    REQUIRE(reader ~= nil)
    REQUIRE(reader:readModelFromFile(options, filename, model) == H.FilereaderRetcode.kOk)
    -- as Highs::passModel does
    local lp = model.lp_
    lp:setMatrixDimensions()
    REQUIRE(H.assessLp(lp, options) ~= H.HighsStatus.kError)
    lp:ensureColwise()
    if model.hessian_.dim_ > 0 then REQUIRE(H.assessHessian(model.hessian_, options) ~= H.HighsStatus.kError) end
    local basis = H.HighsBasis.new()
    local solution = H.HighsSolution.new()
    local info = H.HighsInfo.new()
    local callback = H.HighsCallback.new(nil)
    local status, model_status = H.solveHipo(options, nil, model.lp_, model.hessian_, basis, solution,
        HighsModelStatus.kNotset, info, callback)
    return status, model_status, model, solution, info
end

for _, case in ipairs(cases) do
    TEST_CASE("HiPO against highspy: " .. case.file, "[hipo_oracle]", function()
        local status, model_status, model, solution, info = solveWithHipo(case.file)
        REQUIRE(status ~= H.HighsStatus.kError)
        REQUIRE(model_status == (case.hipo_model_status or case.model_status))
        if case.model_status == HighsModelStatus.kOptimal then
            REQUIRE(solution.value_valid)
            local objective = model:objectiveValue(solution.col_value)
            REQUIRE(math.abs(objective - case.objective) <= 1e-6 * math.max(1, math.abs(case.objective)))
        end
        REQUIRE(info.ipm_iteration_count > 0)
    end)
end
