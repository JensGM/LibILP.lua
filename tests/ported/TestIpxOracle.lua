-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: a comparison of IPX (src/ipm/ipx/) with the reference solver.
--
-- For LPs from tests/instances/ the model is read with the port's MPS reader, the IPX arrays
-- are filled as IpxWrapper.cpp's solveLpIpx fills them (fillInIpxData), the IPX parameters are
-- set as solveLpIpx sets them for HiGHS's default options, and H.Ipx.LpSolver solves, with
-- crossover on and with it off. Compared with highspy 1.16.0 run with solver=ipx,
-- presolve=off (tests/oracle/oracle_ipx.py, which printed the table below):
--
--   * the model status, as solveLpIpx derives it from the IPX status (H.solveLpIpx is run too);
--   * the objective value of the interior solution (crossover off), relative 1e-7, and of the
--     basic solution (crossover on), relative 1e-9;
--   * the number of IPM iterations (info.iter, HiGHS's ipm_iteration_count), and the number
--     of crossover updates, which a faithful port reproduces exactly.
--
-- IPX and BASICLU are not in LibILP.toc yet: their files are loaded here by name.
local H = dofile("tests/load.lua")()

local BASICLU = {
    "basiclu", "lu_def", "lu_list", "lu_file", "lu_internal", "lu_initialize", "lu_dfs", "lu_solve_symbolic",
    "lu_solve_triangular", "lu_garbage_perm", "lu_singletons", "lu_setup_bump", "lu_markowitz", "lu_pivot",
    "lu_factorize_bump", "lu_build_factors", "lu_condest", "lu_matrix_norm", "lu_residual_test",
    "lu_solve_dense", "lu_solve_sparse", "lu_solve_for_update", "lu_update", "basiclu_initialize",
    "basiclu_factorize", "basiclu_get_factors", "basiclu_solve_dense", "basiclu_solve_sparse",
    "basiclu_solve_for_update", "basiclu_update", "basiclu_object",
}
local IPX = {
    "ipx_status", "ipx_info", "ipx_parameters", "ipx_internal", "timer", "control", "info", "utils",
    "indexed_vector", "sparse_matrix", "sparse_utils", "model", "symbolic_invert", "guess_basis", "power_method",
    "lu_factorization", "lu_update", "basiclu_kernel", "basiclu_wrapper", "forrest_tomlin", "basis",
    "linear_operator", "normal_matrix", "diagonal_precond", "conjugate_residuals", "iterate", "kkt_solver",
    "kkt_solver_diag", "splitted_normal_matrix", "maxvolume", "kkt_solver_basis", "starting_basis", "ipm",
    "crossover", "lp_solver", "ipx_c",
}
local names = {}
for _, name in ipairs(BASICLU) do names[#names + 1] = "ipm/basiclu/" .. name end
for _, name in ipairs(IPX) do names[#names + 1] = "ipm/ipx/" .. name end
names[#names + 1] = "ipm/IpxWrapper"
local loaded, problem = pcall(dofile("tests/load.lua"), unpack(names))

-- tests/.venv/bin/python tests/oracle/oracle_ipx.py afiro adlittle avgas blending israel woodinfe
--     refinery smalllp scrs8 stair bandm e226
local EXPECTED = {
    { name = "afiro", status = "Optimal", objective = -464.75314285714285, ipm_iterations = 8, crossover_updates = 0,
      interior = { status = "Optimal", objective = -464.75314285687352, ipm_iterations = 8 } },
    { name = "adlittle", status = "Optimal", objective = 225494.96316238036, ipm_iterations = 14, crossover_updates = 1,
      interior = { status = "Optimal", objective = 225494.96316240792, ipm_iterations = 14 } },
    { name = "avgas", status = "Optimal", objective = -7.75, ipm_iterations = 7, crossover_updates = 0,
      interior = { status = "Optimal", objective = -7.7499999996534488, ipm_iterations = 7 } },
    { name = "blending", status = "Optimal", objective = -3200, ipm_iterations = 5, crossover_updates = 0,
      interior = { status = "Optimal", objective = -3199.9999999995975, ipm_iterations = 5 } },
    { name = "israel", status = "Optimal", objective = -896644.82186304557, ipm_iterations = 25, crossover_updates = 2,
      interior = { status = "Optimal", objective = -896644.82186233497, ipm_iterations = 24 } },
    { name = "woodinfe", status = "Infeasible", objective = 25366.816915023275, ipm_iterations = 6, crossover_updates = 0,
      interior = { status = "Infeasible", objective = 25366.816915023275, ipm_iterations = 6 } },
    { name = "refinery", status = "Infeasible", objective = -31441.282235416289, ipm_iterations = 14, crossover_updates = 0,
      interior = { status = "Infeasible", objective = -31441.282235416289, ipm_iterations = 14 } },
    { name = "smalllp", status = "Optimal", objective = 54, ipm_iterations = 5, crossover_updates = 1,
      interior = { status = "Optimal", objective = 54.000000000002615, ipm_iterations = 5 } },
    { name = "scrs8", status = "Optimal", objective = 904.29695380079136, ipm_iterations = 25, crossover_updates = 2,
      interior = { status = "Optimal", objective = 904.29695387258062, ipm_iterations = 24 } },
    { name = "stair", status = "Optimal", objective = -251.26695119296025, ipm_iterations = 16, crossover_updates = 1,
      interior = { status = "Optimal", objective = -251.26695119270136, ipm_iterations = 16 } },
    { name = "bandm", status = "Optimal", objective = -158.62801845012066, ipm_iterations = 18, crossover_updates = 7,
      interior = { status = "Optimal", objective = -158.62801845011302, ipm_iterations = 18 } },
    { name = "e226", status = "Optimal", objective = -11.638929066370551, ipm_iterations = 22, crossover_updates = 6,
      interior = { status = "Optimal", objective = -11.638929058727037, ipm_iterations = 22 } },
}

local function readLp(name)
    local options = H.HighsOptions.new()
    options.output_flag = false -- as highspy is run
    local model = H.HighsModel.new()
    local reader = H.FilereaderMps.new()
    local code = reader:readModelFromFile(options, "tests/instances/" .. name .. ".mps", model)
    if code ~= H.FilereaderRetcode.kOk then return nil, options end
    return model.lp_, options
end

-- The IPX parameters as solveLpIpx sets them from HiGHS's default options, with run_crossover
-- "on" (1) or "off" (0).
local function ipxParameters(options, run_crossover)
    local parameters = H.Ipx.Parameters.new()
    parameters.display = 0
    parameters.debug = 0
    parameters.highs_logging = true
    parameters.timeless_log = options.timeless_log
    parameters.log_options = options.log_options
    parameters.dualize = -1 -- kIpxDualizeStrategyLukas, the default
    parameters.ipm_feasibility_tol = math.min(options.primal_feasibility_tolerance, options.dual_feasibility_tolerance)
    parameters.ipm_optimality_tol = options.ipm_optimality_tolerance
    parameters.start_crossover_tol = options.start_crossover_tolerance
    parameters.analyse_basis_data = false
    parameters.time_limit = options.time_limit
    parameters.ipm_maxiter = options.ipm_iteration_limit
    parameters.run_crossover = run_crossover
    if run_crossover == 0 then parameters.start_crossover_tol = -1 end
    parameters.run_centring = 0
    parameters.max_centring_steps = options.max_centring_steps
    parameters.centring_ratio_tolerance = options.centring_ratio_tolerance
    return parameters
end

-- Solves with H.Ipx.LpSolver directly. Returns the IPX info and the objective value of the
-- interior solution (crossover off) or of the basic solution (crossover on).
local function solveIpx(lp, options, run_crossover)
    local lps = H.Ipx.LpSolver.new()
    lps:SetParameters(ipxParameters(options, run_crossover))
    lps:SetCallback(H.HighsCallback.new(nil))
    local Ap, Ai, Ax, obj, col_lb, col_ub, rhs, constraint_type = H.vec(), H.vec(), H.vec(), H.vec(), H.vec(),
        H.vec(), H.vec(), H.vec()
    local num_col, num_row, offset = H.fillInIpxData(lp, obj, col_lb, col_ub, Ap, Ai, Ax, rhs, constraint_type)
    local load_status = lps:LoadModel(num_col, offset, obj, col_lb, col_ub, num_row, Ap, Ai, Ax, rhs, constraint_type)
    if load_status ~= 0 then return nil, nil, "load status " .. load_status end
    lps:Solve()
    local info = lps:GetInfo()
    local x = H.vecNew(num_col, 0.0)
    if run_crossover == 1 and info.status_crossover ~= H.IPX_STATUS_not_run then
        lps:GetBasicSolution(x, H.vecNew(num_row, 0.0), H.vecNew(num_row, 0.0), H.vecNew(num_col, 0.0),
            H.vecNew(num_row, 0), H.vecNew(num_col, 0))
    else
        local function v(k) return H.vecNew(k, 0.0) end
        lps:GetInteriorSolution(x, v(num_col), v(num_col), v(num_row), v(num_row), v(num_col), v(num_col))
    end
    local objective = lp.offset_
    for j = 0, lp.num_col_ - 1 do objective = objective + lp.col_cost_[j] * x[j] end
    return info, objective
end

-- Solves through H.solveLpIpx. Returns the model status as a string.
local function solveWrapper(lp, options)
    local basis, solution, info = H.HighsBasis.new(), H.HighsSolution.new(), H.HighsInfo.new()
    local callback = H.HighsCallback.new(nil)
    local _, model_status = H.solveLpIpx(options, nil, lp, basis, solution, H.HighsModelStatus.kNotset, info,
        callback)
    return H.utilModelStatusToString and H.utilModelStatusToString(model_status) or model_status
end

local function relativeClose(a, b, tolerance)
    return math.abs(a - b) <= tolerance * math.max(1.0, math.abs(b))
end

for _, expected in ipairs(EXPECTED) do
    TEST_CASE("ipx-oracle-" .. expected.name, "[highs_ipx][oracle]", function()
        if not loaded then error(problem) end
        local lp, options = readLp(expected.name)
        REQUIRE(lp ~= nil)

        -- crossover on
        local info, objective, why = solveIpx(lp, options, 1)
        REQUIRE(info ~= nil, why)
        CHECK(info.status == H.IPX_STATUS_solved, "status " .. info.status)
        CHECK(info.iter == expected.ipm_iterations,
            ("IPM iterations %d, HiGHS %d"):format(info.iter, expected.ipm_iterations))
        CHECK(info.updates_crossover == expected.crossover_updates,
            ("crossover updates %d, HiGHS %d"):format(info.updates_crossover, expected.crossover_updates))
        local tolerance = expected.status == "Optimal" and 1e-9 or 1e-7
        CHECK(relativeClose(objective, expected.objective, tolerance),
            ("objective %.17g, HiGHS %.17g"):format(objective, expected.objective))

        -- crossover off
        options.run_crossover = H.kHighsOffString
        local interior, interior_objective = solveIpx(lp, options, 0)
        CHECK(interior.iter == expected.interior.ipm_iterations,
            ("IPM iterations without crossover %d, HiGHS %d"):format(interior.iter, expected.interior.ipm_iterations))
        CHECK(relativeClose(interior_objective, expected.interior.objective, 1e-7),
            ("interior objective %.17g, HiGHS %.17g"):format(interior_objective, expected.interior.objective))
        options.run_crossover = H.kHighsOnString

        -- the model status, through solveLpIpx
        local status = solveWrapper(lp, options)
        CHECK(status == expected.status, ("model status %s, HiGHS %s"):format(tostring(status), expected.status))
    end)
end
