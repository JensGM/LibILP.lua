-- Ported from check/TestIpx.cpp, HiGHS 1.16.0. MIT licence.
--
-- The namespace ipx of the original is the table H.Ipx here: ipx::LpSolver is
-- H.Ipx.LpSolver, ipx::Parameters is H.Ipx.Parameters. The arrays the original
-- hands over as pointers are vectors; constr_type (an array of char) is a
-- vector of one-character strings.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local kHighsInf = H.kHighsInf

-- Example for using IPX from its C++ interface. The program solves the Netlib
-- problem afiro.

local dev_run = false

local INFINITY = math.huge

local num_var = 12
local num_constr = 9
local offset = 0
local obj = H.vec(-0.2194, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, -0.32, -0.5564, 0.6, -0.48)
local lb = H.vecNew(num_var, 0.0)
local ub = H.vec(80.0, 283.303, 283.303, 312.813, 349.187, INFINITY,
    INFINITY, INFINITY, 57.201, 500.0, 500.501, 357.501)
-- Constraint matrix in CSC format with 0-based indexing.
local Ap = H.vec(0, 2, 6, 10, 14, 18, 20, 22, 24, 26, 28, 30, 32)
local Ai = H.vec(0, 5, 1, 6, 7, 8, 2, 6, 7, 8, 3, 6, 7, 8, 4, 6,
    7, 8, 1, 2, 2, 3, 2, 4, 0, 6, 0, 5, 2, 5, 5, 7)
local Ax = H.vec(-1.0, 0.301, 1.0, -1.0, 0.301, 1.06, 1.0,
    -1.0, 0.313, 1.06, 1.0, -1.0, 0.313, 0.96,
    1.0, -1.0, 0.326, 0.86, -1.0, 0.99078, 1.00922,
    -1.0, 1.01802, -1.0, 1.4, 1.0, 0.109, -1.0,
    -0.419111, 1.0, 1.4, -1.0)
local rhs = H.vec(0.0, 80.0, 0.0, 0.0, 0.0, 0.0, 0.0, 44.0, 300.0)
local constr_type = H.vec("<", "<", "=", "<", "<", "=", "<", "<", "<")

TEST_CASE("test-ipx", "[highs_ipx]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local lps = H.Ipx.LpSolver.new()
    local parameters = H.Ipx.Parameters.new()
    if not dev_run then parameters.display = 0 end
    parameters.highs_logging = false
    parameters.timeless_log = false
    parameters.time_limit = kHighsInf
    lps:SetParameters(parameters)

    -- Solve the LP.
    local load_status = lps:LoadModel(num_var, offset, obj, lb, ub, num_constr, Ap,
        Ai, Ax, rhs, constr_type)
    REQUIRE(load_status == 0)

    -- (the original starts the task scheduler here, highs::parallel::initialize_scheduler();
    -- the port runs on one thread and has none)

    -- set empty callback to avoid issues
    local callback = H.HighsCallback.new(nil)
    lps:SetCallback(callback)

    local status = lps:Solve()
    local is_solved = status == H.IPX_STATUS_solved
    REQUIRE(is_solved)

    -- Get solver and solution information.
    local info = lps:GetInfo()

    -- Get the interior solution (available if IPM was started).
    local x, xl, xu, slack = H.vecNew(num_var, 0), H.vecNew(num_var, 0), H.vecNew(num_var, 0), H.vecNew(num_constr, 0)
    local y, zl, zu = H.vecNew(num_constr, 0), H.vecNew(num_var, 0), H.vecNew(num_var, 0)
    lps:GetInteriorSolution(x, xl, xu, slack, y, zl, zu)

    REQUIRE(math.abs(x[11] - 339.9) < 1.0)
    REQUIRE(math.abs(xl[11] - 339.94) < 1.0)
    REQUIRE(math.abs(xu[11] - 17.55) < 1.0)
    REQUIRE(math.abs(slack[8] - 234.76) < 1.0)
    REQUIRE(math.abs(y[8]) < 1.0)
    REQUIRE(math.abs(zl[11]) < 1.0)
    REQUIRE(math.abs(zu[11]) < 1.0)

    -- Get the basic solution (available if crossover terminated without error).
    local ipx_col_value, ipx_row_value = H.vecNew(num_var, 0), H.vecNew(num_constr, 0)
    local ipx_row_dual, ipx_col_dual = H.vecNew(num_constr, 0), H.vecNew(num_var, 0)
    local ipx_row_status, ipx_col_status = H.vecNew(num_constr, 0), H.vecNew(num_var, 0)
    lps:GetBasicSolution(ipx_col_value, ipx_row_value, ipx_row_dual, ipx_col_dual,
        ipx_row_status, ipx_col_status)
    REQUIRE(math.abs(ipx_col_value[11] - 339.9) < 1)

    local _ = info -- surpress unused variable.

    -- hack to reset scheduler
    local h = Highs.new()
    h:resetThreadScheduler(true)
end)
