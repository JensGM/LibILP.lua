-- Ported from check/TestPresolveRules.cpp, HiGHS 1.16.0. MIT licence.
--
-- presolve::HPresolve and presolve::HighsPostsolveStack of the original are
-- H.HPresolve and H.HighsPostsolveStack here; their nested enums are fields
-- of the class (H.HighsPostsolveStack.OrigRowType.kCut, H.HPresolve.Result.kOk).
-- The overloads of HPresolve::setInput (an LP with options, or a MIP solver),
-- of HighsImplications::addVUB / addVLB (with or without the bound of the
-- column and whether it is integer) and of HighsPostsolveStack::getOrigRowIndex
-- / getOrigColIndex (the whole vector, or one entry) are told apart by the
-- type and the number of the arguments. `1 << kPresolveRuleX` is
-- `2 ^ H.kPresolveRuleX`.
--
-- Three things of the original have no counterpart, and their statements are
-- kept as comments where they stood:
--   * the task scheduler (highs::parallel::initialize_scheduler(1),
--     HighsTaskExecutor::shutdown(true)): the port runs on one thread;
--   * HighsTimer (mipsolver.timer_, and the timer handed to
--     HPresolve::setInput, which is left out: nil stands for the nullptr that
--     is its default) and
--   * HighsProfiling: timers and analysis records are dropped in the port.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf

local dev_run = false

-- void solveAndCheck(const std::string& message, const HighsLp& lp, Highs& h,
--                    const std::string& solver, bool use_presolve,
--                    const HighsInt require_presolved_model_num_col = -1,
--                    const HighsInt require_presolved_model_num_row = -1,
--                    const HighsInt require_presolved_model_num_nz = -1);
local solveAndCheck

-- void presolveOffOn(const std::string& message, const HighsLp& lp, Highs& h,
--                    const std::vector<std::string>& solvers,
--                    const HighsInt require_presolved_model_num_col = -1,
--                    const HighsInt require_presolved_model_num_row = -1,
--                    const HighsInt require_presolved_model_num_nz = -1);
local presolveOffOn

TEST_CASE("test-col-stuffing", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleColStuffing)
    REQUIRE(h:setOptionValue("presolve_rule_logging", true) == HighsStatus.kOk)
    -- Initial sweep doesn't yield reductions, but switch it off for clarity
    REQUIRE(h:setOptionValue("presolve_rule_off",
        2 ^ H.kPresolveRuleInitialSweep) == HighsStatus.kOk) -- 1 << kPresolveRuleInitialSweep
    local lp0 = true
    local lp1 = true
    local lp1a = true
    local lp1b = true

    if lp0 then
        lp.num_col_ = 3
        lp.num_row_ = 1
        lp.sense_ = ObjSense.kMaximize
        lp.col_cost_ = H.vec(1.8, 0.9, 1)
        H.vecAssign(lp.col_lower_, lp.num_col_, 0)
        H.vecAssign(lp.col_upper_, lp.num_col_, 1)
        lp.row_lower_ = H.vec(-kHighsInf)
        lp.row_upper_ = H.vec(4)
        lp.a_matrix_.format_ = MatrixFormat.kRowwise
        lp.a_matrix_.start_ = H.vec(0, lp.num_col_)
        H.vecResize(lp.a_matrix_.index_, lp.num_col_)
        for iEl = 0, lp.a_matrix_.index_.n - 1 do lp.a_matrix_.index_[iEl] = iEl end -- std::iota
        lp.a_matrix_.value_ = H.vec(3, 2, 2)

        for k = 0, 1 do
            REQUIRE(h:passModel(lp) == HighsStatus.kOk)
            h:setOptionValue("presolve_rule_test", H.kPresolveRuleColStuffing)
            h:run()
            if dev_run then h:writeSolution("", 1) end
            H.vecAssign(lp.integrality_, lp.num_col_, HighsVarType.kInteger)
        end
        lp:clear()
    end

    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, 1)
    lp.row_lower_ = H.vec(2.0)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, lp.num_col_)
    H.vecResize(lp.a_matrix_.index_, lp.num_col_)
    for iEl = 0, lp.a_matrix_.index_.n - 1 do lp.a_matrix_.index_[iEl] = iEl end -- std::iota
    local solvers = H.vec(H.kSimplexString, H.kIpmString,
        H.kHiPdlpString)
    if lp1 then
        H.vecAssign(lp.col_cost_, lp.num_col_, 1)
        H.vecAssign(lp.a_matrix_.value_, lp.num_col_, 1)
        presolveOffOn("Capturing neos-787933 issue", lp, h, solvers)
    end
    if lp1a then
        lp.col_cost_ = H.vec(2, 1)
        H.vecAssign(lp.a_matrix_.value_, lp.num_col_, 1)
        presolveOffOn("Variant A neos-787933 issue", lp, h, solvers)
    end
    if lp1b then
        lp.col_cost_ = H.vec(-2, -1)
        H.vecAssign(lp.a_matrix_.value_, lp.num_col_, 1)
        presolveOffOn("Variant B neos-787933 issue", lp, h, solvers)
    end
    lp:clear()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-implied-bound-aggregation", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Three VLB rows on a continuous variable z with binary variables
    -- x0, x1, x2 in a clique (from assignment equation). Probing should
    -- discover the clique and aggregation should merge the three VLBs
    -- into one stronger row.
    --
    -- min z
    -- x0 + x1 + x2 = 1
    -- z >= 10*x0  (stored as -z + 10*x0 <= 0)
    -- z >= 20*x1  (stored as -z + 20*x1 <= 0)
    -- z >= 30*x2  (stored as -z + 30*x2 <= 0)
    -- z >= 0, x0,x1,x2 binary
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1, 0, 0, 0)
    lp.col_lower_ = H.vec(0, 0, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(1, -kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(1, 0, 0, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 3, 5, 7, 9)
    lp.a_matrix_.index_ = H.vec(1, 2, 3, 0, 1, 0, 2, 0, 3)
    lp.a_matrix_.value_ = H.vec(-1, -1, -1, 1, 10, 1, 20, 1, 30)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    -- Populate VLBs: z >= 10*x0 (row 1), z >= 20*x1 (row 2), z >= 30*x2 (row 3)
    local implications = mipsolver.mipdata_.implications
    implications:addVLB(0, 1, 10.0, 0.0, 1)
    implications:addVLB(0, 2, 20.0, 0.0, 2)
    implications:addVLB(0, 3, 30.0, 0.0, 3)

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    -- The three VLBs form a clique, so aggregation merges them into one
    -- row: z - 10*x0 - 20*x1 - 30*x2 >= 0
    local presolved = mipsolver.model_
    local agg_row = -1
    for i = 0, mipsolver:numRow() - 1 do
        -- (`if (postsolve_stack.getOrigRowIndex(i) == 0) continue;` in the original)
        if postsolve_stack:getOrigRowIndex(i) ~= 0 then
            REQUIRE(agg_row == -1)
            agg_row = i
        end
    end
    REQUIRE(agg_row >= 0)
    REQUIRE(presolved.row_lower_[agg_row] == 0.0)
    REQUIRE(presolved.row_upper_[agg_row] == kHighsInf)

    local coeffs = H.vecNew(4, 0.0)
    for j = 0, presolved.num_col_ - 1 do
        for p = presolved.a_matrix_.start_[j],
            presolved.a_matrix_.start_[j + 1] - 1 do
            -- (`if (presolved.a_matrix_.index_[p] != agg_row) continue;` in the original)
            if presolved.a_matrix_.index_[p] == agg_row then
                coeffs[postsolve_stack:getOrigColIndex(j)] =
                    presolved.a_matrix_.value_[p]
            end
        end
    end
    REQUIRE(coeffs[0] == 1.0)
    REQUIRE(coeffs[1] == -10.0)
    REQUIRE(coeffs[2] == -20.0)
    REQUIRE(coeffs[3] == -30.0)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-implied-bound-aggregation-vub", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Three VUB rows on a continuous variable z with binary variables
    -- x0, x1, x2 where x0+x1+x2 = 2 (so at most one xi can be 0).
    -- The complement literals (1-x0), (1-x1), (1-x2) form a clique.
    -- VUBs have positive coefficients so the activating literal is x=0
    -- (val=0), exercising the complement offset path in mergeCliques.
    --
    -- max z
    -- x0 + x1 + x2 = 2
    -- z <= 10*x0 + 20  (stored as z - 10*x0 <= 20)
    -- z <= 20*x1 + 10  (stored as z - 20*x1 <= 10)
    -- z <= 30*x2        (stored as z - 30*x2 <= 0)
    -- 0 <= z <= 30, x0,x1,x2 binary
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(1, 0, 0, 0)
    lp.col_lower_ = H.vec(0, 0, 0, 0)
    lp.col_upper_ = H.vec(30, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(2, -kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(2, 20, 10, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 3, 5, 7, 9)
    lp.a_matrix_.index_ = H.vec(1, 2, 3, 0, 1, 0, 2, 0, 3)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, -10, 1, -20, 1, -30)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    -- Populate VUBs with positive coef (val=0 complement path):
    -- z <= 10*x0 + 20 (row 1), z <= 20*x1 + 10 (row 2), z <= 30*x2 (row 3)
    local implications = mipsolver.mipdata_.implications
    implications:addVUB(0, 1, 10.0, 20.0, 30.0, false, 1)
    implications:addVUB(0, 2, 20.0, 10.0, 30.0, false, 2)
    implications:addVUB(0, 3, 30.0, 0.0, 30.0, false, 3)

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    -- The three VUBs form a clique, so aggregation merges them into one
    -- row: z - 10*x0 - 20*x1 - 30*x2 <= -30
    local presolved = mipsolver.model_
    local agg_row = -1
    for i = 0, mipsolver:numRow() - 1 do
        -- (`if (postsolve_stack.getOrigRowIndex(i) == 0) continue;` in the original)
        if postsolve_stack:getOrigRowIndex(i) ~= 0 then
            REQUIRE(agg_row == -1)
            agg_row = i
        end
    end
    REQUIRE(agg_row >= 0)
    REQUIRE(presolved.row_lower_[agg_row] == -kHighsInf)
    REQUIRE(presolved.row_upper_[agg_row] == -30.0)

    local coeffs = H.vecNew(4, 0.0)
    for j = 0, presolved.num_col_ - 1 do
        for p = presolved.a_matrix_.start_[j],
            presolved.a_matrix_.start_[j + 1] - 1 do
            -- (`if (presolved.a_matrix_.index_[p] != agg_row) continue;` in the original)
            if presolved.a_matrix_.index_[p] == agg_row then
                coeffs[postsolve_stack:getOrigColIndex(j)] =
                    presolved.a_matrix_.value_[p]
            end
        end
    end
    REQUIRE(coeffs[0] == 1.0)
    REQUIRE(coeffs[1] == -10.0)
    REQUIRE(coeffs[2] == -20.0)
    REQUIRE(coeffs[3] == -30.0)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-implied-bound-aggregation-vlb-floor",
    "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- issue 3544: the VLB z >= 15*x1 + 5 has minimum 5 above the lower bound 0
    -- of z. aggregation standardized it relative to the lower bound and replaced
    -- its row, which lost z >= 5 when all literals are zero (possible due to the
    -- set packing row). the minimum of every VLB is a valid lower bound, so the
    -- standardization has to use lb = 5
    --
    -- min z
    -- x0 + x1 + x2 <= 1
    -- z >= 10*x0      (stored as -z + 10*x0 <= 0)
    -- z >= 15*x1 + 5  (stored as -z + 15*x1 <= -5)
    -- z >= 30*x2      (stored as -z + 30*x2 <= 0)
    -- 0 <= z <= 1000, x0,x1,x2 binary
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1, 0, 0, 0)
    lp.col_lower_ = H.vec(0, 0, 0, 0)
    lp.col_upper_ = H.vec(1000, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(1, 0, -5, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 3, 5, 7, 9)
    lp.a_matrix_.index_ = H.vec(1, 2, 3, 0, 1, 0, 2, 0, 3)
    lp.a_matrix_.value_ = H.vec(-1, -1, -1, 1, 10, 1, 15, 1, 30)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    -- populate VLBs: z >= 10*x0 (row 1), z >= 15*x1 + 5 (row 2), z >= 30*x2 (row
    -- 3)
    local implications = mipsolver.mipdata_.implications
    implications:addVLB(0, 1, 10.0, 0.0, 1)
    implications:addVLB(0, 2, 15.0, 5.0, 2)
    implications:addVLB(0, 3, 30.0, 0.0, 3)

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    -- the three VLBs form a clique, so aggregation merges them into one row:
    -- z - 5*x0 - 15*x1 - 25*x2 >= 5
    local presolved = mipsolver.model_
    local agg_row = -1
    for i = 0, mipsolver:numRow() - 1 do
        -- (`if (postsolve_stack.getOrigRowIndex(i) == 0) continue;` in the original)
        if postsolve_stack:getOrigRowIndex(i) ~= 0 then
            REQUIRE(agg_row == -1)
            agg_row = i
        end
    end
    REQUIRE(agg_row >= 0)
    REQUIRE(presolved.row_lower_[agg_row] == 5.0)
    REQUIRE(presolved.row_upper_[agg_row] == kHighsInf)

    local coeffs = H.vecNew(4, 0.0)
    for j = 0, presolved.num_col_ - 1 do
        for p = presolved.a_matrix_.start_[j],
            presolved.a_matrix_.start_[j + 1] - 1 do
            -- (`if (presolved.a_matrix_.index_[p] != agg_row) continue;` in the original)
            if presolved.a_matrix_.index_[p] == agg_row then
                coeffs[postsolve_stack:getOrigColIndex(j)] =
                    presolved.a_matrix_.value_[p]
            end
        end
    end
    REQUIRE(coeffs[0] == 1.0)
    REQUIRE(coeffs[1] == -5.0)
    REQUIRE(coeffs[2] == -15.0)
    REQUIRE(coeffs[3] == -25.0)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-implied-bound-aggregation-vub-ceiling",
    "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- mirror of test-implied-bound-aggregation-vlb-floor: the VUB
    -- w <= -15*x1 - 5 has maximum -5 below the upper bound 0 of w, so the
    -- standardization has to use ub = -5
    --
    -- max w
    -- x0 + x1 + x2 <= 1
    -- w <= -10*x0      (stored as w + 10*x0 <= 0)
    -- w <= -15*x1 - 5  (stored as w + 15*x1 <= -5)
    -- w <= -30*x2      (stored as w + 30*x2 <= 0)
    -- -1000 <= w <= 0, x0,x1,x2 binary
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(1, 0, 0, 0)
    lp.col_lower_ = H.vec(-1000, 0, 0, 0)
    lp.col_upper_ = H.vec(0, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(1, 0, -5, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 3, 5, 7, 9)
    lp.a_matrix_.index_ = H.vec(1, 2, 3, 0, 1, 0, 2, 0, 3)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 10, 1, 15, 1, 30)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    -- populate VUBs: w <= -10*x0 (row 1), w <= -15*x1 - 5 (row 2),
    -- w <= -30*x2 (row 3)
    local implications = mipsolver.mipdata_.implications
    implications:addVUB(0, 1, -10.0, 0.0, 1)
    implications:addVUB(0, 2, -15.0, -5.0, 2)
    implications:addVUB(0, 3, -30.0, 0.0, 3)

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    -- the three VUBs form a clique, so aggregation merges them into one row:
    -- w + 5*x0 + 15*x1 + 25*x2 <= -5
    local presolved = mipsolver.model_
    local agg_row = -1
    for i = 0, mipsolver:numRow() - 1 do
        -- (`if (postsolve_stack.getOrigRowIndex(i) == 0) continue;` in the original)
        if postsolve_stack:getOrigRowIndex(i) ~= 0 then
            REQUIRE(agg_row == -1)
            agg_row = i
        end
    end
    REQUIRE(agg_row >= 0)
    REQUIRE(presolved.row_lower_[agg_row] == -kHighsInf)
    REQUIRE(presolved.row_upper_[agg_row] == -5.0)

    local coeffs = H.vecNew(4, 0.0)
    for j = 0, presolved.num_col_ - 1 do
        for p = presolved.a_matrix_.start_[j],
            presolved.a_matrix_.start_[j + 1] - 1 do
            -- (`if (presolved.a_matrix_.index_[p] != agg_row) continue;` in the original)
            if presolved.a_matrix_.index_[p] == agg_row then
                coeffs[postsolve_stack:getOrigColIndex(j)] =
                    presolved.a_matrix_.value_[p]
            end
        end
    end
    REQUIRE(coeffs[0] == 1.0)
    REQUIRE(coeffs[1] == 5.0)
    REQUIRE(coeffs[2] == 15.0)
    REQUIRE(coeffs[3] == 25.0)

    -- HighsTaskExecutor::shutdown(true);
end)

--[==[
TEST_CASE("test-weakly-dominated-col-upper", "[highs_test_presolve_rules]", function()
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue("presolve_rule_logging", true) == HighsStatus.kOk)
    -- LP is
    --
    -- min -y, subject to x+y <= 0, x >= 0; 0 <= x <= 1, y free
    --
    -- Optimal solution is x = 1; y = -1, with x nonbasic with dual -1, and
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(1, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, 1)
    lp.row_upper_ = H.vec(0, kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 1, 0)
    lp.a_matrix_.value_ = H.vec(1, 1, 1)

    local maximize_first = true
    local sense_string = ""
    local test_string = ""

    for k = 0, 1 do
        -- Passes are minimize c^Tx and maximize -c^Tx according to
        -- maximize_first
        if maximize_first then
            lp.sense_ = ObjSense.kMaximize
            sense_string = "maximize"
            lp.col_cost_ = H.vec(0, 1)
        else
            lp.sense_ = ObjSense.kMinimize
            sense_string = "minimize"
            lp.col_cost_ = H.vec(0, -1)
        end
        --  REQUIRE(h:setOptionValue("presolve_rule_test", 0) == HighsStatus.kOk)
        --  test_string = "vanilla-presolve-" .. sense_string
        --  presolveOffOn(test_string, lp, h)

        REQUIRE(h:setOptionValue("presolve_rule_test",
            H.kPresolveRuleWeaklyDominatedColUpper) == HighsStatus.kOk)

        -- test_string = "initial-sweep+test-weakly-dominated-col-upper-" ..
        --     sense_string
        -- presolveOffOn(test_string, lp, h, 1, 1, 1)

        REQUIRE(h:setOptionValue("presolve_rule_off", 2 ^
            H.kPresolveRuleInitialSweep) == HighsStatus.kOk)

        test_string = "test-weakly-dominated-col-upper-" .. sense_string
        presolveOffOn(test_string, lp, h, 1, 2, 1)

        maximize_first = not maximize_first
    end
    Highs.resetThreadScheduler(true)
end)
]==]

TEST_CASE("test-parallel-rows-cut-ordering", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- Rows 0 and 1 are parallel (both [1, 1]). Row 0 is marked as a
    -- cut. detectParallelRowsAndCols must remove the cut row (0) and
    -- keep the non-cut row (1), not the other way around.
    -- Row 2 involves only col 0, breaking column parallelism.
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1, 2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(10, 10)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(5, 5, 3)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 3, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1)

    local options = H.HighsOptions.new()
    options.presolve_rule_test = H.kPresolveRuleParallelRowsAndCols
    options.presolve_rule_off = 2 ^ H.kPresolveRuleInitialSweep -- 1 << kPresolveRuleInitialSweep
    options.output_flag = dev_run

    -- HighsTimer timer;
    -- timer.start();

    local postsolve_stack = H.HighsPostsolveStack.new()
    postsolve_stack:initializeIndexMaps(lp.num_row_, lp.num_col_)
    -- Mark parallel row 0 as a cut
    postsolve_stack:setRowType(0,
        H.HighsPostsolveStack.OrigRowType.kCut)

    local presolve = H.HPresolve.new()
    presolve:setInput(lp, options, -1) -- (..., &timer) in the original
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    -- timer.stop();
    REQUIRE(status == HighsModelStatus.kNotset)
    -- One row must have been removed
    REQUIRE(lp.num_row_ == 1)
    -- The surviving row must be original row 1 (non-cut), not row 0 (cut)
    REQUIRE(postsolve_stack:getOrigRowIndex(0) == 1)
    REQUIRE(not postsolve_stack:isCutRow(0))
end)

TEST_CASE("test-effective-costs", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- Debugging ZeroObjSingletonContinuousCol for germanrr highlighted
    -- the deficiency in computing the active_cost_norm when the
    -- objective is f = z, with z = c^Tx and z free. In
    -- HighsSolution.cpp is the method getEffectiveCosts that
    -- substitutes all free column singletons into the objective to get
    -- the "effective costs".
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local test_all = true
    local test_lp1 = test_all
    local test_lp2 = test_all

    if test_lp1 then
        local lp = HighsLp.new()
        -- Here's a simpler example that reflects the behaviour observed
        -- with germanrr, where the cost row of the matrix introduced many
        -- large costs. Hence the presolved model had a large value for
        -- active_cost_norm but, after postsolve, the model had
        -- active_cost_norm = 1.

        local cost = 1e5
        local eps = 1e-4
        lp.model_name_ = "LP1"
        lp.num_col_ = 3
        lp.num_row_ = 2
        lp.col_cost_ = H.vec(0, 0, 1)
        lp.col_lower_ = H.vec(0, 0, -kHighsInf)
        lp.col_upper_ = H.vec(1, 1, kHighsInf)
        lp.a_matrix_.format_ = MatrixFormat.kRowwise
        lp.a_matrix_.start_ = H.vec(0, 3, 5)
        lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1)
        lp.a_matrix_.value_ = H.vec(cost, cost - eps, 1, 1, 1, 1)
        lp.row_lower_ = H.vec(0, 1)
        lp.row_upper_ = H.vec(0, 1)
        h:passModel(lp)

        h:run()
        REQUIRE(h:getInfo().active_cost_norm == cost)
    end
    if test_lp2 then
        -- Finally gas11 has 61 free column singletons: 55 in the first
        -- pass, and 6 in the second.
        local model = "gas11"
        local model_file =
            "tests/instances/" .. model .. ".mps"
        REQUIRE(h:readModel(model_file) == HighsStatus.kWarning)
        REQUIRE(h:setOptionValue(H.kPresolveString, H.kHighsOffString) ==
            HighsStatus.kOk)
        local return_status = h:run()
        REQUIRE(return_status == HighsStatus.kOk)
        local active_cost_norm = 2.000000001e+7
        REQUIRE(math.abs(h:getInfo().active_cost_norm - active_cost_norm) <= 1e-8)
    end
end)

TEST_CASE("test-fourier-motzkin", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleFourierMotzkin)
    h:setOptionValue("presolve_rule_logging", true)
    h:setOptionValue("log_dev_level", 1)

    local lp0 = true
    local lp1 = true -- Makes eliminations marginal, and leaves x2=0
    local lp2 = true

    -- No PDLP due to numerical issues with FM postsolve
    local solvers = H.vec(H.kSimplexString, H.kIpmString)

    -- From "A novel linear optimization presolve technique based on
    -- Fourier-Motzkin elimination", Zhang, Ploskas and Sahinidis,
    -- Mathematical Programming Computation (2026) 18:345-378
    local lp = HighsLp.new()

    lp.num_col_ = 4
    lp.num_row_ = 3

    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, kHighsInf)
    lp.col_upper_[0] = 40.0

    H.vecAssign(lp.row_lower_, lp.num_row_, -kHighsInf)
    lp.row_upper_ = H.vec(-30, 50, 40)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 3, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 3, 1, 2, 3, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(-1, 1, -1, 2, 1, 2, 3, -1, 3)

    if lp0 then
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        presolveOffOn("FM example from paper", lp, h, solvers)
    end

    lp.col_upper_[0] = 5.0
    lp.row_upper_ = H.vec(-30, 75, 50)

    if lp1 then
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        presolveOffOn("FM example from paper - tightened", lp, h, solvers)
    end

    lp.col_cost_ = H.vec(1, 2, 3, 4)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    if lp2 then
        -- Objective reformulation is needed since all costs are nonzero
        h:setOptionValue("presolve_fm_obj_reformulation", true)
        presolveOffOn("FM example from paper - tightened and with costs", lp, h,
            solvers, 1, 6, 6)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-parallel-cols-merge-lp", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- Example 8 (LP) from Gamrath et al. 2015: parallel column merge.
    --
    --   min  2x1 + 4x2 + x3
    --   s.t. -x1 - 2x2 - x3 <= -10
    --        0 <= x1 <= 3, 0 <= x2 <= 4, 0 <= x3 <= 5
    --
    -- Columns 1 and 2 are parallel with lambda = 2, c2 = lambda*c1.
    -- Merge y := x1 + 2x2 in [0, 11], cost 2y.
    -- Presolved: min 2y + x3, -y - x3 <= -10, y in [0,11], x3 in [0,5].
    -- Optimal x* = (0, 2.5, 5), obj = 15.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(2, 4, 1)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(3, 4, 5)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(-10)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 3)
    lp.a_matrix_.index_ = H.vec(0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-1, -2, -1)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleParallelRowsAndCols)
    h:presolve()
    REQUIRE(h:getPresolvedLp().num_col_ == 2)
    h:run()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(math.abs(h:getObjectiveValue() - 15) < 1e-8)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-parallel-cols-merge-ip", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Example 8 (IP) from Gamrath et al. 2015: parallel column merge.
    --
    --   min  2x1 + 4x2 + x3
    --   s.t. -x1 - 2x2 - x3 <= -10
    --        0 <= x1 <= 3, 0 <= x2 <= 4, 0 <= x3 <= 5
    --        x1, x2, x3 integer
    --
    -- Columns 1 and 2 are parallel with lambda = 2, c2 = lambda*c1.
    -- Merge y := x1 + 2x2 in {0, ..., 11}, cost 2y.
    -- Presolved: min 2y + x3, -y - x3 <= -10, y in [0,11], x3 in [0,5].
    -- Optimal x* = (1, 2, 5), obj = 15.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(2, 4, 1)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(3, 4, 5)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(-10)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 3)
    lp.a_matrix_.index_ = H.vec(0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-1, -2, -1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleParallelRowsAndCols)
    h:presolve()
    REQUIRE(h:getPresolvedLp().num_col_ == 2)
    h:run()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(math.abs(h:getObjectiveValue() - 15) < 1e-8)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-parallel-cols-merge-floor-rounding",
    "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exercises the floor branch in DuplicateColumn::undo postsolve rounding.
    -- Mixed integer/continuous parallel columns with colLower = -inf so that
    -- the initial postsolve decomposition pushes duplicateCol below its lower
    -- bound. After clipping duplicateCol to its lower bound, col is recomputed
    -- and floor-rounded.
    --
    --   min  x1 + 2x2 +  x3 + x4
    --   s.t. x1 + 2x2 + 3x3 + x4 >= 10
    --                    x3 + x4 <= 6
    --        x1 integer in (-inf, 5], x2 continuous in [3, 4],
    --        x3 integer in [0   , 5], x4 continuous in [0, 5]
    --
    -- col = x1 (integer), duplicateCol = x2 (continuous), colScale = 2.
    -- Merge y := x1 + 2x2 in (-inf, 13], cost y.
    -- After merge: min y + x3 + x4, y + 3x3 + x4 >= 10, x3 + x4 <= 6.
    -- Optimal: x3 = 5, x4 = 0, y = -5, obj = 0.
    -- Postsolve: col = min(0, 5) = 0, duplicateCol = (-5-0)/2 = -2.5 < 3.
    -- Clip duplicateCol to 3, recompute col = -5 - 2*3 = -11, floor(-11) = -11.
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 2
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1, 2, 1, 1)
    lp.col_lower_ = H.vec(-kHighsInf, 3, 0, 0)
    lp.col_upper_ = H.vec(5, 4, 5, 5)
    lp.row_lower_ = H.vec(10, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 6)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 2, 3)
    lp.a_matrix_.value_ = H.vec(1, 2, 3, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kContinuous)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleParallelRowsAndCols)
    h:presolve()
    REQUIRE(h:getPresolvedLp().num_col_ == 3)
    h:run()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(math.abs(h:getObjectiveValue()) < 1e-8)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-parallel-cols-merge-ceil-rounding",
    "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exercises the ceil branch in DuplicateColumn::undo postsolve rounding.
    -- Mixed integer/continuous parallel columns with finite colLower so that
    -- the initial postsolve decomposition pushes duplicateCol above its upper
    -- bound. After clipping duplicateCol to its upper bound, col is recomputed
    -- and ceil-rounded.
    --
    --   min  -x1 - 2x2 +  x3 + x4
    --   s.t.  x1 + 2x2 + 3x3 + x4 >= 10
    --        2x1 + 4x2 +  x3 + x4 <= 21
    --                     x3 + x4 <= 6
    --        x1 integer in [0, 10], x2 continuous in [0, 2],
    --        x3 integer in [0,  5], x4 continuous in [0, 5]
    --
    -- col = x1 (integer), duplicateCol = x2 (continuous), colScale = 2.
    -- Merge y := x1 + 2x2 in [0, 14], cost -y.
    -- After merge: min -y + x3 + x4, y + 3x3 + x4 >= 10, 2y + x3 + x4 <= 21.
    -- Optimal: x3 = 0, x4 = 0, y = 10.5, obj = -10.5.
    -- Postsolve: col = colLower = 0, duplicateCol = (10.5-0)/2 = 5.25 > 2.
    -- Clip duplicateCol to 2, recompute col = 10.5 - 2*2 = 6.5, ceil(6.5) = 7.
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 3
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(-1, -2, 1, 1)
    lp.col_lower_ = H.vec(0, 0, 0, 0)
    lp.col_upper_ = H.vec(10, 2, 5, 5)
    lp.row_lower_ = H.vec(10, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 21, 6)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 4, 8, 10)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 0, 1, 2, 3, 2, 3)
    lp.a_matrix_.value_ = H.vec(1, 2, 3, 1, 2, 4, 1, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kContinuous)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleParallelRowsAndCols)
    h:presolve()
    REQUIRE(h:getPresolvedLp().num_col_ == 3)
    h:run()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(math.abs(h:getObjectiveValue() + 10.5) < 1e-8)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-clique-extract-origin", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- normaliseCliqueRows flips >= rows to <= form so that extractCliques
    -- recognises them as set packing constraints with a row origin.
    -- Clique merging then extends the 3-clique from row 0 with (x3,0)
    -- and subsumes the size-2 cliques, deleting their origin rows.
    --   row 0: x0 + x1 + x2 <= 1       (set packing, 3-clique)
    --   row 1: -x0 + x3 >= 0           (x3 >= x0, implication)
    --   row 2: -x1 + x3 >= 0           (x3 >= x1, implication)
    --   row 3: -x2 + x3 >= 0           (x3 >= x2, implication)
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf, 0.0, 0.0, 0.0)
    lp.row_upper_ = H.vec(1.0, kHighsInf, kHighsInf, kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 2, 0, 3, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, 1.0, 1.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    REQUIRE(mipsolver:numRow() <= 1)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-normalise-unequal-coeff", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Same as test-clique-extract-origin but row 0 has unequal coefficients,
    -- exercising the normalisation path in normaliseCliqueRows.
    --   row 0: x0 + 2*x1 + 2*x2 <= 2  (unequal coeffs, clique covers all 3)
    --   row 1: -x0 + x3 >= 0
    --   row 2: -x1 + x3 >= 0
    --   row 3: -x2 + x3 >= 0
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf, 0.0, 0.0, 0.0)
    lp.row_upper_ = H.vec(2.0, kHighsInf, kHighsInf, kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 2, 0, 3, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(1.0, -1.0, 2.0, -1.0, 2.0, -1.0, 1.0, 1.0, 1.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    REQUIRE(mipsolver:numRow() <= 1)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-normalise-equation", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- 2x0 + 2x1 + 2x2 = 2 is a valid set partitioning constraint
    -- (coefficients == rhs). normaliseCliqueRows should normalise it
    -- and extractCliques should find a 3-clique with all pairs.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    lp.row_lower_ = H.vec(2.0)
    lp.row_upper_ = H.vec(2.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(2.0, 2.0, 2.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_rule_test", H.kPresolveRuleProbing)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    REQUIRE(status == HighsModelStatus.kNotset)

    local cliquetable = mipsolver.mipdata_.cliquetable
    -- ({0, 1}, {1, 1}) in the original: HighsCliqueTable::CliqueVar(col, val)
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    REQUIRE(cliquetable:haveCommonClique(CliqueVar.new(0, 1), CliqueVar.new(1, 1)))
    REQUIRE(cliquetable:haveCommonClique(CliqueVar.new(0, 1), CliqueVar.new(2, 1)))
    REQUIRE(cliquetable:haveCommonClique(CliqueVar.new(1, 1), CliqueVar.new(2, 1)))

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-normalise-trivial-fixing", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- 3*x0 + x1 + x2 <= 2: coefficient of x0 exceeds rhs,
    -- so normaliseCliqueRows fixes x0 to lower bound.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(2.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(3.0, 1.0, 1.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local result = presolve:normaliseCliqueRows(postsolve_stack)
    -- mipsolver.timer_.stop();
    REQUIRE(result == 0) -- static_cast<int>(result) == 0: H.HPresolve.Result.kOk
    -- x0 must have been fixed (recorded on the postsolve stack)
    REQUIRE(postsolve_stack:numReductions() == 1)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-normalise-complemented", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- 3*x0 - x1 - x2 <= -1: after complementing x1, x2 the transformed
    -- row is 3*x0 + (1-x1) + (1-x2) <= rhs=1. x0 has coefficient 3 > 1,
    -- so it is trivially fixed to 0. remaining complemented variables are
    -- normalised to -1 coefficients with row_upper = 1 - 2 = -1.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(-1.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(3.0, -1.0, -1.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local result = presolve:normaliseCliqueRows(postsolve_stack)
    -- mipsolver.timer_.stop();
    REQUIRE(result == 0) -- static_cast<int>(result) == 0: H.HPresolve.Result.kOk
    -- x0 must have been fixed (recorded on the postsolve stack)
    REQUIRE(postsolve_stack:numReductions() == 1)
    -- row should be normalised to -x1 - x2 <= -1
    REQUIRE(mipsolver.model_.row_upper_[0] == -1.0)
    REQUIRE(mipsolver.model_.row_lower_[0] == -kHighsInf)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-normalise-fix-to-upper", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- -3*x0 - x1 - x2 <= -4: after complementing all variables the transformed
    -- row is 3*(1-x0) + (1-x1) + (1-x2) <= rhs=1. x0 has complemented
    -- coefficient 3 > 1 and complementation -1, so it is fixed to upper bound.
    -- Remaining variables are normalised to -1 coefficients with
    -- row_upper = 1 - 2 = -1.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(-4.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(-3.0, -1.0, -1.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local result = presolve:normaliseCliqueRows(postsolve_stack)
    -- mipsolver.timer_.stop();
    REQUIRE(result == 0) -- static_cast<int>(result) == 0: H.HPresolve.Result.kOk
    -- x0 must have been fixed to upper bound
    REQUIRE(postsolve_stack:numReductions() == 1)
    -- row should be normalised to -x1 - x2 <= -1
    REQUIRE(mipsolver.model_.row_upper_[0] == -1.0)
    REQUIRE(mipsolver.model_.row_lower_[0] == -kHighsInf)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-normalise-non-integral-rhs", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- 2*x0 + 2*x1 <= 3.7: integralScale = 0.5 gives x0 + x1 <= 1.85.
    -- floor(1.85) = 1, so the normalised row is x0 + x1 <= 1 (a clique).
    -- With std::round the rhs would become 2, losing the clique.
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(3.7)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 2
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(2.0, 2.0)

    -- highs::parallel::initialize_scheduler(1);

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    -- HighsProfiling profiling;

    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    -- mipsolver.timer_.start();
    -- profiling.initialize(mipsolver.timer_, true, true);
    -- mipsolver.setProfiling(&profiling);
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_:init()
    mipsolver.mipdata_:setupDomainPropagation()

    local postsolve_stack =
        mipsolver.mipdata_.postSolveStack

    local presolve = H.HPresolve.new()
    presolve:setInput(mipsolver, -1)
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local result = presolve:normaliseCliqueRows(postsolve_stack)
    -- mipsolver.timer_.stop();
    REQUIRE(result == 0) -- static_cast<int>(result) == 0: H.HPresolve.Result.kOk
    -- row should be normalised to x0 + x1 <= 1
    REQUIRE(mipsolver.model_.row_upper_[0] == 1.0)
    REQUIRE(mipsolver.model_.row_lower_[0] == -kHighsInf)

    -- HighsTaskExecutor::shutdown(true);
end)

TEST_CASE("test-clique-no-delete-ranged-row", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Negative test: ranged rows must not be deleted by clique merging because
    -- the extracted clique is a relaxation (only captures one side).
    --   row 0: x0 + x1 + x2 <= 1       (set packing, 3-clique)
    --   row 1: 0 <= -x0 + x3 <= 1      (ranged)
    --   row 2: 0 <= -x1 + x3 <= 1      (ranged)
    --   row 3: 0 <= -x2 + x3 <= 1      (ranged)
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf, 0.0, 0.0, 0.0)
    lp.row_upper_ = H.vec(1.0, 1.0, 1.0, 1.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 4
    lp.a_matrix_.num_row_ = 4
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 2, 0, 3, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, 1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_.postSolveStack:initializeIndexMaps(4, 4)
    mipsolver.mipdata_:setupDomainPropagation()

    local cliquetable = mipsolver.mipdata_.cliquetable
    local domain = mipsolver.mipdata_:getDomain()

    cliquetable:extractCliques(mipsolver)
    cliquetable:runCliqueMerging(domain)

    local deleted = cliquetable:getDeletedRows()
    REQUIRE(deleted.n == 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-clique-implied-equality", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- 0.5 <= x0 + x1 <= 1: after rounding, lhs = ceil(0.5) = 1 and
    -- rhs = floor(1) = 1, so this is an equality clique (set partitioning).
    -- Without the fix, lhs was not computed and the clique was stored as
    -- non-equality (set packing), losing the lower bound if the row is deleted.
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(1.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(0.5)
    lp.row_upper_ = H.vec(1.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 2
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_.postSolveStack:initializeIndexMaps(1, 2)
    mipsolver.mipdata_:setupDomainPropagation()

    local cliquetable = mipsolver.mipdata_.cliquetable
    local domain = mipsolver.mipdata_:getDomain()

    cliquetable:extractCliques(mipsolver)

    -- fix x0 = 0 and propagate; for an equality clique x0 + x1 = 1,
    -- this forces x1 = 1. For a non-equality clique x0 + x1 <= 1,
    -- fixing x0 = 0 does not constrain x1.
    domain:fixCol(0, 0.0)
    domain:propagate()
    REQUIRE(not domain:infeasible())
    REQUIRE(domain:isFixed(1))
    REQUIRE(domain.col_lower_[1] == 1.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3364", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- Row i (2) is an equation with two parallel candidates in its bucket:
    -- A (0), which carries two integer singletons, and B (1), which is exactly
    -- parallel. A and B are never compared with each other: neither is an
    -- equation, so the singleton rules skip the pair. Visiting A adds row i into
    -- A, which leaves the integer inequality 2 s1 + 3 s2 <= 7, and rowPresolve
    -- on it calls storeRow(A). If the scan then went on to B, row i would be
    -- deleted with A's positions, leaving i's own nonzeros linked to a deleted
    -- row, which shrinkProblem would renumber to row -1.
    -- Rows D (3) and E (4) keep x0, x1 and x3 from being parallel columns; s1
    -- and s2 are integers whose coefficients have a fractional ratio, so they
    -- are not merged as parallel columns either.
    --
    --   cols: x0 x1 x3 s1 s2 x4 x5
    --   A:  x0 + 2 x1 + 3 x3 + 2 s1 + 3 s2  <= 13
    --   B:  x0 + 2 x1 + 3 x3                 <= 8
    --   i:  x0 + 2 x1 + 3 x3                  = 6
    --   D:  x0                     + x4      <= 7
    --   E:       x1                     + x5 <= 7
    local lp = HighsLp.new()
    lp.num_col_ = 7
    lp.num_row_ = 5
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(-1, -1, -1, 1, 1, -1, -1)
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, 10)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kContinuous)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, 6, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(13, 8, 6, 7, 7)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 4, 8, 11, 12, 13, 14, 15)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 0, 1, 2, 4, 0, 1, 2, 0, 0, 3, 4)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 2, 2, 2, 1, 3, 3, 3, 2, 3, 1, 1)
    lp.col_names_ = H.vec("x0", "x1", "x3", "s1", "s2", "x4", "x5")
    lp.row_names_ = H.vec("A", "B", "i", "D", "E")

    local options = H.HighsOptions.new()
    options.presolve_rule_test = H.kPresolveRuleParallelRowsAndCols
    -- Rows with singletons are only considered when LP presolve need not
    -- maintain a basis for postsolve
    options.solver = H.kIpmString
    options.run_crossover = H.kHighsOffString
    options.output_flag = dev_run

    -- HighsTimer timer;
    -- timer.start();

    local postsolve_stack = H.HighsPostsolveStack.new()
    postsolve_stack:initializeIndexMaps(lp.num_row_, lp.num_col_)

    local presolve = H.HPresolve.new()
    presolve:setInput(lp, options, -1) -- (..., &timer) in the original
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    --  timer.stop();
    REQUIRE(status == HighsModelStatus.kNotset)
    -- Every nonzero of the presolved model must belong to a row of it
    REQUIRE(lp.a_matrix_:isColwise())
    for iEl = 0, lp.a_matrix_.index_.n - 1 do
        local row = lp.a_matrix_.index_[iEl]
        REQUIRE(row >= 0)
        REQUIRE(row < lp.num_row_)
    end
end)

TEST_CASE("test-parallel-rows-singleton-count", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- rows C (0), D (1) and i (2) are parallel except for one singleton each,
    -- and row i is an equation. adding row i into its first candidate (C or D)
    -- leaves u - s <= -10 (or t - s <= -10), which is a forcing row, so s is
    -- fixed at its upper bound and removed from row i. row i is then the
    -- equation x + 2 y = -6 without singletons, and adding it into the other
    -- candidate leaves a singleton row. this second reduction is only found if
    -- the scan continues and the number of singletons in row i is up to date.
    -- rows F (3) and G (4) keep x and y from being parallel columns.
    --
    --   cols: x y s u t w1 w2
    --   C:  x + 2 y     + u             <= -6
    --   D:  x + 2 y         + t         <= -6
    --   i:  x + 2 y + s                  = 4
    --   F:  x                   + w1    <= 7
    --   G:      y                   + w2 <= 7
    local lp = HighsLp.new()
    lp.num_col_ = 7
    lp.num_row_ = 5
    lp.sense_ = ObjSense.kMinimize
    H.vecAssign(lp.col_cost_, lp.num_col_, 1)
    lp.col_lower_ = H.vec(-10, -10, 0, 0, 0, 0, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, 10)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, 4, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(-6, -6, 4, 7, 7)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 4, 8, 9, 10, 11, 12, 13)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 0, 1, 2, 4, 2, 0, 1, 3, 4)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1)

    local options = H.HighsOptions.new()
    options.presolve_rule_test = H.kPresolveRuleParallelRowsAndCols
    -- rows with singletons are only considered when LP presolve need not
    -- maintain a basis for postsolve
    options.solver = H.kIpmString
    options.run_crossover = H.kHighsOffString
    options.output_flag = dev_run

    -- HighsTimer timer;
    -- timer.start();

    local postsolve_stack = H.HighsPostsolveStack.new()
    postsolve_stack:initializeIndexMaps(lp.num_row_, lp.num_col_)

    local presolve = H.HPresolve.new()
    presolve:setInput(lp, options, -1) -- (..., &timer) in the original
    REQUIRE(presolve:okSetupPresolveDataStructures())
    local status = presolve:run(postsolve_stack)
    -- timer.stop();
    REQUIRE(status == HighsModelStatus.kNotset)
    -- rows C and D must have been removed, leaving rows i, F and G
    REQUIRE(lp.num_row_ == 3)
    REQUIRE(postsolve_stack:getOrigRowIndex(0) == 2)
    REQUIRE(postsolve_stack:getOrigRowIndex(1) == 3)
    REQUIRE(postsolve_stack:getOrigRowIndex(2) == 4)
end)

TEST_CASE("test-aggregator-ranged-row", "[highs_test_presolve_rules]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- x is free, so implied free, and z >= 0 has zero cost and appears only in
    -- the ranged row 1 <= x + z <= 2. the dual constraint of z implies that the
    -- row dual is non-positive, so the ranged row becomes dual implied free when
    -- the implied row dual bounds are computed. the aggregator then substitutes
    -- x = 2 - z using the upper side of the row
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1, 0)
    lp.col_lower_ = H.vec(-kHighsInf, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(2)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("presolve_rule_test", H.kPresolveRuleAggregator)
    h:presolve()
    -- x and the row have been removed
    REQUIRE(h:getPresolvedLp().num_col_ == 1)
    REQUIRE(h:getPresolvedLp().num_row_ == 0)

    -- the presolved problem is min -2 + z, z >= 0, with optimal solution z = 0
    -- and reduced cost 1
    local solution = H.HighsSolution.new()
    solution.col_value = H.vec(0)
    solution.col_dual = H.vec(1)
    solution.value_valid = true
    solution.dual_valid = true
    REQUIRE(h:postsolve(solution) == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(h:getInfo().num_dual_infeasibilities == 0)

    -- postsolved solution: x = 2, z = 0, row dual -1
    local postsolved = h:getSolution()
    REQUIRE(math.abs(postsolved.col_value[0] - 2) < 1e-8)
    REQUIRE(math.abs(postsolved.col_value[1]) < 1e-8)
    REQUIRE(math.abs(postsolved.row_dual[0] + 1) < 1e-8)

    Highs.resetThreadScheduler(true)
end)

function solveAndCheck(message, lp, h,
                       solver, use_presolve,
                       require_presolved_model_num_col,
                       require_presolved_model_num_row,
                       require_presolved_model_num_nz)
    if require_presolved_model_num_col == nil then require_presolved_model_num_col = -1 end
    if require_presolved_model_num_row == nil then require_presolved_model_num_row = -1 end
    if require_presolved_model_num_nz == nil then require_presolved_model_num_nz = -1 end
    local run_data = h:getRunData()
    local run_crossover = H.kHighsOnString
    local basis_postsolve = true
    if solver == H.kIpmString then
        run_crossover = H.kHighsOffString
        basis_postsolve = false
    elseif solver == H.kHiPdlpString then
        basis_postsolve = false
    end
    local presolve = use_presolve and H.kHighsOnString or H.kHighsOffString
    h:setOptionValue(H.kPresolveString, presolve)
    h:setOptionValue(H.kRunCrossoverString, run_crossover)
    h:setOptionValue(H.kSolverString, solver)
    -- if (dev_run) printf: dropped
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    if dev_run then h:writeSolution("", 1) end
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(h:getInfo().num_dual_infeasibilities == 0)
    if use_presolve then
        -- Ensure that the model is reduced as expected
        if require_presolved_model_num_col >= 0 then
            REQUIRE(run_data.presolved_model_num_col ==
                require_presolved_model_num_col)
        end
        if require_presolved_model_num_row >= 0 then
            REQUIRE(run_data.presolved_model_num_row ==
                require_presolved_model_num_row)
        end
        if require_presolved_model_num_nz >= 0 then
            REQUIRE(run_data.presolved_model_num_nz ==
                require_presolved_model_num_nz)
        end
        if require_presolved_model_num_col == 0 and
            require_presolved_model_num_row == 0 then
            REQUIRE(h:getInfo().simplex_iteration_count == 0)
        end
        -- Ensure that any basis postsolve is correct
        if basis_postsolve then
            REQUIRE(run_data.num_simplex_iterations_after_postsolve == 0)
        end
    end
end

function presolveOffOn(message, lp, h,
                       solvers,
                       require_presolved_model_num_col,
                       require_presolved_model_num_row,
                       require_presolved_model_num_nz)
    if require_presolved_model_num_col == nil then require_presolved_model_num_col = -1 end
    if require_presolved_model_num_row == nil then require_presolved_model_num_row = -1 end
    if require_presolved_model_num_nz == nil then require_presolved_model_num_nz = -1 end
    -- Presolve off - to get the optimal solution to debug presolve
    solveAndCheck(message, lp, h, H.kSimplexString, false)
    -- Presolve on with each solver
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        solveAndCheck(message, lp, h, solver, true, require_presolved_model_num_col,
            require_presolved_model_num_row,
            require_presolved_model_num_nz)
    end
end
