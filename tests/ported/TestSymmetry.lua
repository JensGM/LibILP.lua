-- Ported from check/TestSymmetry.cpp, HiGHS 1.16.0. MIT licence.
--
-- HighsOrbitopeMatrix::operator()(row, col) of the original is the __call of
-- the orbitope here: orb(0, 1). HighsCliqueTable::CliqueVar(col, val) is
-- H.HighsCliqueTable.CliqueVar.new(col, val). The calls that start and stop
-- the task executor (HighsTaskExecutor::initialize(1), ::shutdown()) have no
-- counterpart: the port runs on one thread.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local kHighsInf = H.kHighsInf

local dev_run = false

local function buildAssignmentModel()
    -- 3 tasks assigned to 4 identical machines.
    -- Variables x[i][j] = 1 if task i uses machine j.
    -- Constraints:
    --   x[i][1] + x[i][2] + x[i][3] + x[i][4] >= 1  (coverage, i=1,2,3)
    --   x[1][j] + x[2][j] + x[3][j] <= 1            (packing , j=1,2,3,4)
    --
    -- Different costs per task break task-symmetry, keeping only machine
    -- symmetry. The 4 machines are interchangeable => full orbitope with 3 rows
    -- and 4 columns.
    local lp = HighsLp.new()
    lp.num_col_ = 12
    lp.num_row_ = 7
    lp.col_cost_ = H.vec(1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3)
    H.vecAssign(lp.col_lower_, 12, 0.0)
    H.vecAssign(lp.col_upper_, 12, 1.0)
    H.vecAssign(lp.integrality_, 12, H.HighsVarType.kInteger)
    lp.row_lower_ = H.vec(1, 1, 1, -kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf)
    H.vecAssign(lp.row_upper_, 7, 1.0)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24)
    lp.a_matrix_.index_ = H.vec(0, 3, 0, 4, 0, 5, 0, 6, 1, 3, 1, 4,
        1, 5, 1, 6, 2, 3, 2, 4, 2, 5, 2, 6)
    H.vecAssign(lp.a_matrix_.value_, 24, 1.0)
    return lp
end

-- HighsCliqueTable::CliqueVar clique[] = {{c0, 1}, {c1, 1}, {c2, 1}, {c3, 1}};
local function clique(c0, c1, c2, c3)
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    return H.vec(CliqueVar.new(c0, 1), CliqueVar.new(c1, 1), CliqueVar.new(c2, 1), CliqueVar.new(c3, 1))
end

TEST_CASE("symmetry-orbitope-detection", "[highs_test_symmetry]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = buildAssignmentModel()

    -- HighsTaskExecutor::initialize(1);

    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)

    local initialized = detection:initializeDetection()
    REQUIRE(initialized)

    -- run symmetry detection
    local symmetries = H.HighsSymmetries.new()
    detection:run(symmetries)

    -- Should find generators (4 machines need 3 generators)
    REQUIRE(symmetries.numGenerators > 0)

    -- Should find exactly one full orbitope (3 rows x 4 columns)
    REQUIRE(symmetries.orbitopes.n == 1)
    REQUIRE(symmetries.orbitopes[0].numRows == 3)
    REQUIRE(symmetries.orbitopes[0].rowLength == 4)

    -- Exercise determineOrbitopeType / detectSetPackingRows.
    -- Register assignment cliques: for each task i, x[i][1..4] form a clique.
    local cliquetable = H.HighsCliqueTable.new(12)
    local clique0 = clique(0, 1, 2, 3)
    local clique1 = clique(4, 5, 6, 7)
    local clique2 = clique(8, 9, 10, 11)
    cliquetable:doAddClique(clique0, 4, true)
    cliquetable:doAddClique(clique1, 4, true)
    cliquetable:doAddClique(clique2, 4, true)

    symmetries.orbitopes[0]:determineOrbitopeType(cliquetable)

    -- All 3 rows should be detected as set packing
    REQUIRE(symmetries.orbitopes[0].numSetPackingRows == 3)

    -- HighsTaskExecutor::shutdown();
end)

TEST_CASE("symmetry-get-branching-column", "[highs_test_symmetry]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exercise getBranchingColumn: if we ask to branch on a column that is not
    -- the leftmost unfixed in its orbitope row, it should return the leftmost.
    local lp = buildAssignmentModel()

    -- HighsTaskExecutor::initialize(1);

    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)
    REQUIRE(detection:initializeDetection())

    local symmetries = H.HighsSymmetries.new()
    detection:run(symmetries)
    REQUIRE(symmetries.orbitopes.n == 1)

    local cliquetable = H.HighsCliqueTable.new(12)
    local clique0 = clique(0, 1, 2, 3)
    local clique1 = clique(4, 5, 6, 7)
    local clique2 = clique(8, 9, 10, 11)
    cliquetable:doAddClique(clique0, 4, true)
    cliquetable:doAddClique(clique1, 4, true)
    cliquetable:doAddClique(clique2, 4, true)
    symmetries.orbitopes[0]:determineOrbitopeType(cliquetable)

    local orb = symmetries.orbitopes[0]
    local colLower = H.vecNew(12, 0.0)
    local colUpper = H.vecNew(12, 1.0)

    -- With all columns unfixed, branching on orb(0,1) should redirect to orb(0,0)
    local redirected = orb:getBranchingColumn(colLower, colUpper, orb(0, 1))
    REQUIRE(redirected == orb(0, 0))

    -- If orb(0,0) is already fixed, branching on orb(0,1) should stay at orb(0,1)
    colLower[orb(0, 0)] = 1.0
    local notRedirected =
        orb:getBranchingColumn(colLower, colUpper, orb(0, 1))
    REQUIRE(notRedirected == orb(0, 1))

    -- HighsTaskExecutor::shutdown();
end)

TEST_CASE("symmetry-orbital-fixing", "[highs_test_symmetry]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Unit test for orbitalFixing (which dispatches to
    -- orbitalFixingForPackingOrbitope when all rows are set-packing).
    local lp = buildAssignmentModel()

    -- Use Highs to get MIP solver infrastructure
    local highs = Highs.new()
    highs:setOptionValue("output_flag", false)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ = H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    -- HighsTaskExecutor::initialize(1);

    -- Detect symmetry
    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)
    REQUIRE(detection:initializeDetection())

    local symmetries = H.HighsSymmetries.new()
    detection:run(symmetries)
    REQUIRE(symmetries.orbitopes.n == 1)

    -- Set up orbitope as packing
    local clique0 = clique(0, 1, 2, 3)
    local clique1 = clique(4, 5, 6, 7)
    local clique2 = clique(8, 9, 10, 11)
    mipsolver.mipdata_.cliquetable:doAddClique(clique0, 4, true)
    mipsolver.mipdata_.cliquetable:doAddClique(clique1, 4, true)
    mipsolver.mipdata_.cliquetable:doAddClique(clique2, 4, true)
    symmetries.orbitopes[0]:determineOrbitopeType(
        mipsolver.mipdata_.cliquetable)
    REQUIRE(symmetries.orbitopes[0].numSetPackingRows == 3)

    local orb = symmetries.orbitopes[0]

    -- Branch on columns in two different rows of the orbitope.
    -- Row 0 at column position 0, row 1 at column position 1.
    -- This creates a scenario where orbital fixing can deduce cross-row fixings.
    local domain = mipsolver.mipdata_:getDomain()
    domain:changeBound(H.HighsBoundType.kLower, orb(0, 0), 1.0,
        H.HighsDomain.Reason.branching())
    domain:changeBound(H.HighsBoundType.kLower, orb(1, 1), 1.0,
        H.HighsDomain.Reason.branching())

    -- Call the public orbitalFixing method
    local numFixed = orb:orbitalFixing(domain)

    -- Orbital fixing should deduce additional fixings from the orbitope structure
    REQUIRE(numFixed > 0)

    -- HighsTaskExecutor::shutdown();
end)

TEST_CASE("symmetry-orbital-fixing-full-orbitope", "[highs_test_symmetry]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Unit test for orbitalFixingForFullOrbitope.
    -- Without registering cliques, all rows are kRowNotPacking and the
    -- full orbitope path is taken.
    local lp = buildAssignmentModel()

    local highs = Highs.new()
    highs:setOptionValue("output_flag", false)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ = H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    -- HighsTaskExecutor::initialize(1);

    -- Detect symmetry
    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)
    REQUIRE(detection:initializeDetection())

    local symmetries = H.HighsSymmetries.new()
    detection:run(symmetries)
    REQUIRE(symmetries.orbitopes.n == 1)

    -- Call determineOrbitopeType with an empty clique table so columnToRow
    -- is populated but no rows are detected as set-packing.
    local cliquetable = H.HighsCliqueTable.new(12)
    symmetries.orbitopes[0]:determineOrbitopeType(cliquetable)
    REQUIRE(symmetries.orbitopes[0].numSetPackingRows == 0)

    local orb = symmetries.orbitopes[0]

    -- Branch by fixing entries to zero - this leaves free entries for the
    -- full orbitope algorithm to resolve via lexicographic reasoning.
    local domain = mipsolver.mipdata_:getDomain()
    domain:changeBound(H.HighsBoundType.kUpper, orb(0, 0), 0.0,
        H.HighsDomain.Reason.branching())
    domain:changeBound(H.HighsBoundType.kUpper, orb(1, 0), 0.0,
        H.HighsDomain.Reason.branching())

    -- Call orbitalFixing - should dispatch to orbitalFixingForFullOrbitope
    local numFixed = orb:orbitalFixing(domain)

    -- Full orbitope fixing should deduce fixings from the lexicographic structure
    REQUIRE(numFixed > 0)

    -- HighsTaskExecutor::shutdown();
end)

TEST_CASE("symmetry-propagate-orbitopes", "[highs_test_symmetry]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Unit test for HighsSymmetries::propagateOrbitopes which looks up
    -- branched columns in columnToOrbitope and dispatches to orbitalFixing.
    local lp = buildAssignmentModel()

    local highs = Highs.new()
    highs:setOptionValue("output_flag", false)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ = H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    -- HighsTaskExecutor::initialize(1);

    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)
    REQUIRE(detection:initializeDetection())

    local symmetries = H.HighsSymmetries.new()
    detection:run(symmetries)
    REQUIRE(symmetries.orbitopes.n == 1)

    -- Set up as packing orbitope
    local clique0 = clique(0, 1, 2, 3)
    local clique1 = clique(4, 5, 6, 7)
    local clique2 = clique(8, 9, 10, 11)
    mipsolver.mipdata_.cliquetable:doAddClique(clique0, 4, true)
    mipsolver.mipdata_.cliquetable:doAddClique(clique1, 4, true)
    mipsolver.mipdata_.cliquetable:doAddClique(clique2, 4, true)
    symmetries.orbitopes[0]:determineOrbitopeType(
        mipsolver.mipdata_.cliquetable)
    REQUIRE(symmetries.orbitopes[0].numSetPackingRows == 3)

    local orb = symmetries.orbitopes[0]

    -- Branch on two rows
    local domain = mipsolver.mipdata_:getDomain()
    domain:changeBound(H.HighsBoundType.kLower, orb(0, 0), 1.0,
        H.HighsDomain.Reason.branching())
    domain:changeBound(H.HighsBoundType.kLower, orb(1, 1), 1.0,
        H.HighsDomain.Reason.branching())

    -- Call propagateOrbitopes on HighsSymmetries
    local numFixed = symmetries:propagateOrbitopes(domain)

    REQUIRE(numFixed > 0)

    -- HighsTaskExecutor::shutdown();
end)

TEST_CASE("issue-3166", "[highs_test_symmetry]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/issue-3166.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)

    local lp = highs:getLp()

    -- HighsTaskExecutor::initialize(1);

    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)

    local initialized = detection:initializeDetection()
    REQUIRE(initialized)

    local symmetries = H.HighsSymmetries.new()
    detection:run(symmetries)

    REQUIRE(symmetries.numGenerators >= 0)

    -- HighsTaskExecutor::shutdown();
end)
