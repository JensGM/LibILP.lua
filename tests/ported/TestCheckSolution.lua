-- Ported from check/TestCheckSolution.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local kHighsInf = H.kHighsInf

local dev_run = false

-- A C++ copy of a struct (`HighsLp lp = highs.getLp();`): a deep copy, metatables kept.
local function copy(value, seen)
    if type(value) ~= "table" then return value end
    seen = seen or {}
    if seen[value] then return seen[value] end
    local result = {}
    seen[value] = result
    for k, v in pairs(value) do result[k] = copy(v, seen) end
    return setmetatable(result, getmetatable(value))
end

-- The original declares these two ahead of the cases and defines them after
-- "read-lp-file-rgn"; here they are defined before their first use.
local function runWriteReadCheckSolution(highs, test_name, model, require_model_status, write_solution_style)
    local run_status
    local return_status
    local solution_file
    local status = HighsModelStatus.kNotset
    run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)

    status = highs:getModelStatus()
    REQUIRE(status == require_model_status)

    os.execute("mkdir -p tests/tmp")
    solution_file = "tests/tmp/" .. test_name .. model .. ".sol"
    -- For models without names, Highs::writeSolution will return
    -- HighsStatus::kWarning
    local require_status = highs:getLp().col_names_.n ~= 0 and HighsStatus.kOk or HighsStatus.kWarning
    REQUIRE(highs:writeSolution(solution_file, write_solution_style) == require_status)
    if dev_run then
        REQUIRE(highs:writeSolution("", write_solution_style) == HighsStatus.kOk)
    end

    -- const bool& value_valid = highs.getSolution().value_valid;
    -- a reference to the field: the solution is kept, and the field is read
    -- where the original reads value_valid
    local solution = highs:getSolution()
    local valid, integral, feasible

    -- primalDualInfeasible1Lp has no values in the solution file so,
    -- after it's read, HiGHS::solution.value_valid is false
    return_status = highs:readSolution(solution_file)
    if solution.value_valid then
        REQUIRE(return_status == HighsStatus.kOk)
    else
        REQUIRE(return_status == HighsStatus.kWarning)
    end

    return_status, valid, integral, feasible = highs:assessPrimalSolution()
    if solution.value_valid then
        REQUIRE(return_status == HighsStatus.kOk)
    else
        REQUIRE(return_status == HighsStatus.kError)
    end
    run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)

    status = highs:getModelStatus()
    REQUIRE(status == require_model_status)

    os.remove(solution_file)

    Highs.resetThreadScheduler(true)
end

local function runSetLpSolution(model)
    local return_status
    local highs = Highs.new()
    local model_file = "tests/instances/" .. model .. ".mps"
    local info = highs:getInfo()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then highs:setOptionValue("log_dev_level", 1) end

    highs:readModel(model_file)
    highs:run()
    local simplex_iteration_count0 = info.simplex_iteration_count
    local solution = copy(highs:getSolution())
    highs:clear()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then highs:setOptionValue("log_dev_level", 1) end
    highs:readModel(model_file)

    return_status = highs:setSolution(solution)
    REQUIRE(return_status == HighsStatus.kOk)

    highs:run()
    -- Use a reduction in iteration count as a sanity check that
    -- starting from the optimal solution has worked
    local simplex_iteration_count1 = info.simplex_iteration_count
    REQUIRE(simplex_iteration_count1 < simplex_iteration_count0)

    -- Now write a sparse solution, and read it in to hot start
    local write_solution_style = H.kSolutionStyleSparse
    os.execute("mkdir -p tests/tmp")
    local solution_file = "tests/tmp/" .. model .. ".sol"
    if dev_run then return_status = highs:writeSolution("") end
    return_status = highs:writeSolution(solution_file, write_solution_style)
    REQUIRE(return_status == HighsStatus.kOk)

    highs:clear()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then highs:setOptionValue("log_dev_level", 1) end

    highs:readModel(model_file)
    return_status = highs:readSolution(solution_file)
    REQUIRE(return_status == HighsStatus.kOk)

    local run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)

    local status = highs:getModelStatus()
    REQUIRE(status == HighsModelStatus.kOptimal)

    highs:clear()

    os.remove(solution_file)

    Highs.resetThreadScheduler(true)
end

TEST_CASE("check-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "check-solution"
    local model = ""
    local model_file
    local read_status
    local require_read_status
    local require_model_status
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    --  const HighsInfo& info = highs.getInfo();

    local write_solution_style = H.kSolutionStyleRaw
    for pass = 0, 1 do
        local test_st_test23 = false
        if test_st_test23 then
            model = "st-test23"
            model_file = "st-test23.lp"
            require_read_status = HighsStatus.kWarning
        else
            model = "avgas" -- 25fv47";
            model_file = "tests/instances/" .. model .. ".mps"
            require_read_status = HighsStatus.kOk
        end

        read_status = highs:readModel(model_file)
        REQUIRE(read_status == require_read_status)

        require_model_status = HighsModelStatus.kOptimal
        test_name = test_name .. "-"
        runWriteReadCheckSolution(highs, test_name, model, require_model_status, write_solution_style)
        local special_lps = SpecialLps.new()
        local lp = H.HighsLp.new()
        local optimal_objective

        model = "distillation"
        require_model_status, optimal_objective = special_lps:distillationMip(lp)
        highs:passModel(lp)
        test_name = test_name .. "-"
        runWriteReadCheckSolution(highs, test_name, model, require_model_status, write_solution_style)

        lp:clear()
        model = "primalDualInfeasible1Lp"
        require_model_status = special_lps:primalDualInfeasible1Lp(lp)
        highs:passModel(lp)
        test_name = test_name .. "-"
        runWriteReadCheckSolution(highs, test_name, model, require_model_status, write_solution_style)
        -- Second pass uses sparse format
        write_solution_style = H.kSolutionStyleSparse
    end
end)

TEST_CASE("check-set-mip-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "check-set-mip-solution"
    local model = "flugpl" --"small_mip";//
    local model_file = "tests/instances/" .. model .. ".mps"
    local highs = Highs.new()
    local info = highs:getInfo()
    if dev_run then H.highsPrintStringAsHeading("Solving from scratch") end
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    local lp = copy(highs:getLp())

    highs:run()
    local optimal_solution = copy(highs:getSolution())

    local scratch_num_nodes = info.mip_node_count
    local scratch_num_simplex = info.simplex_iteration_count

    os.execute("mkdir -p tests/tmp")
    local sol_file = "tests/tmp/" .. test_name .. model .. ".sol"
    if dev_run then REQUIRE(highs:writeSolution("") == HighsStatus.kOk) end

    REQUIRE(highs:writeSolution(sol_file) == HighsStatus.kOk)

    highs:clear()
    highs:setOptionValue("output_flag", dev_run)

    local function headerAndPassModel(title)
        if dev_run then H.highsPrintStringAsHeading(title) end
        highs:passModel(lp)
    end

    local function runTestSearchAndClear()
        highs:run()
        local different_search = info.mip_node_count ~= scratch_num_nodes or
            info.simplex_iteration_count ~= scratch_num_simplex
        REQUIRE(different_search)
        highs:clearSolver()
    end

    local other_tests = true
    local test0 = other_tests
    local return_status -- not in the original: receives the status of assessPrimalSolution
    local valid, integral, feasible
    if test0 then
        headerAndPassModel("Solving from saved solution")
        REQUIRE(highs:setSolution(optimal_solution) == HighsStatus.kOk)
        return_status, valid, integral, feasible = highs:assessPrimalSolution()
        REQUIRE(return_status == HighsStatus.kOk)
        runTestSearchAndClear()
    end

    local test1 = other_tests
    if test1 then
        headerAndPassModel("Solving from solution file")
        REQUIRE(highs:readSolution(sol_file) == HighsStatus.kOk)
        return_status, valid, integral, feasible = highs:assessPrimalSolution()
        REQUIRE(return_status == HighsStatus.kOk)
        runTestSearchAndClear()
    end

    local test2 = other_tests
    if test2 then
        headerAndPassModel("Solving from saved integer solution")
        local solution = copy(optimal_solution)
        local solution_dl = 0
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] ~= HighsVarType.kInteger then
                solution_dl = solution_dl + math.abs(solution.col_value[iCol])
                solution.col_value[iCol] = 0
            end
        end
        REQUIRE(solution_dl ~= 0)
        REQUIRE(highs:setSolution(solution) == HighsStatus.kOk)
        return_status, valid, integral, feasible = highs:assessPrimalSolution()
        REQUIRE(return_status == HighsStatus.kWarning)
        runTestSearchAndClear()
    end

    local test3 = other_tests
    if test3 then
        headerAndPassModel("Solving from column solution file")
        local sol_file0 = "tests/tmp/" .. test_name .. ".sol"
        local file = io.open(sol_file0, "w")
        -- No entry for UE6
        file:write(
            "Model status\nOptimal\n\n# Primal solution " ..
            "values\nFeasible\nObjective 1201500\n# Columns 18\n" ..
            "STM1 0\nANM1 6\nUE1 0\nSTM2 60\n\nANM2 6\nUE2 0\nSTM3 60\nANM3 16\n" ..
            "UE3 0\nSTM4 70\nANM4 7\nUE4 0\nSTM5 70\nANM5 12\nUE5 0\nSTM6 75\nANM6 " ..
            "0\nUE6 0\n")
        file:close()
        REQUIRE(highs:readSolution(sol_file0) == HighsStatus.kOk)
        return_status, valid, integral, feasible = highs:assessPrimalSolution()
        REQUIRE(return_status == HighsStatus.kWarning)
        runTestSearchAndClear()
        os.remove(sol_file0)
    end

    local test4 = other_tests
    if test4 then
        headerAndPassModel("Solving from partial solution")
        local starting_solution = copy(optimal_solution)
        local k = 0
        -- Sets 2/3 of the integer variables to kHighsUndefined values
        local max_k = 2
        -- Set a proportion of the integer variables to a fractional value
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] == HighsVarType.kInteger then
                if k < max_k then
                    starting_solution.col_value[iCol] = H.kHighsUndefined
                    k = k + 1
                else
                    k = 0
                end
            end
        end
        -- Partial start solutions can also be (were originally) flagged
        -- by setting values for integer variables to fractional
        -- values. However, this was a bad idea and, until now, a value
        -- that was integer feasible but bound infeasible led to the
        -- integer variable being fixed to that value when solving for the
        -- unspecified integer variables.
        --
        -- Check that this bug has been fixed, and that a an integer
        -- infeasible but bound feasible value is handled correctly, by
        -- modifying a couple of the variables whose values are currently
        -- kHighsUndefined
        --
        -- Set column 3 to an integer feasible but bound infeasible value
        local iCol = 3
        REQUIRE(lp.integrality_[iCol] == HighsVarType.kInteger)
        REQUIRE(lp.col_lower_[iCol] == 57)
        REQUIRE(lp.col_upper_[iCol] == 75)
        REQUIRE(starting_solution.col_value[iCol] == H.kHighsUndefined)
        starting_solution.col_value[iCol] = 50

        -- Set column 6 to an integer infeasible but bound feasible value
        iCol = 6
        REQUIRE(lp.integrality_[iCol] == HighsVarType.kInteger)
        REQUIRE(lp.col_lower_[iCol] == 57)
        REQUIRE(lp.col_upper_[iCol] == 75)
        REQUIRE(starting_solution.col_value[iCol] == H.kHighsUndefined)
        starting_solution.col_value[iCol] = 65.5

        REQUIRE(highs:setSolution(starting_solution) == HighsStatus.kWarning)
        runTestSearchAndClear()
    end

    local test5 = other_tests
    if test5 then
        headerAndPassModel("Solving from sparse solution")
        local num_integer_variable = 0
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] == HighsVarType.kInteger then
                num_integer_variable = num_integer_variable + 1
            end
        end
        local index = H.vec()
        local value = H.vec()
        local is_set = H.vec()
        H.vecAssign(is_set, lp.num_col_, false)
        local num_to_set = 2
        assert(num_to_set > 0)
        local random = H.HighsRandom.new()
        -- for (HighsInt iSet = 0; iSet < num_to_set;) with `continue`s
        local iSet = 0
        while iSet < num_to_set do
            local iCol = random:integer(lp.num_col_)
            if lp.integrality_[iCol] == HighsVarType.kInteger then
                if not is_set[iCol] then
                    is_set[iCol] = true
                    H.vecPush(index, iCol)
                    H.vecPush(value, optimal_solution.col_value[iCol])
                    iSet = iSet + 1
                end
            end
        end
        local num_entries = index.n
        assert(num_entries == num_to_set)
        REQUIRE(highs:setSolution(num_entries, index, value) == HighsStatus.kOk)
        runTestSearchAndClear()
    end

    local test6 = other_tests
    if test6 then
        headerAndPassModel("Solving from illegal column solution file")
        local sol_file1 = "tests/tmp/" .. test_name .. ".sol"
        local file = io.open(sol_file1, "w")
        -- No entry for UE6
        file:write(
            "Model status\nOptimal\n\n# Primal solution " ..
            "values\nFeasible\nObjective 1201500\n# Columns 18\n" ..
            "STM1 0\nANM1 6\nUE1 0\nSTM2 60\n\nANM2 6\nUE2 0\nSTM3 60\nANM3 16\n" ..
            "UE3 0\nSTM4 70\nANM4 7\nUE4 0\nSTM5 70\nANM5 12\nUE5 0\nSTM6 75\nANM6 " ..
            "0\n")
        file:close()
        REQUIRE(highs:readSolution(sol_file1) == HighsStatus.kError)
        os.remove(sol_file1)
    end

    local test7 = true -- other_tests;
    if test7 then
        headerAndPassModel("Solving from illegal/empty solution, or with duplicates")
        -- index.data() is a null pointer, so num_entries = 0 is an error
        REQUIRE(highs:setSolution(0, nil, nil) == HighsStatus.kError)
        local index = H.vec(lp.num_col_)
        REQUIRE(highs:setSolution(-1, index, nil) == HighsStatus.kError)
        -- num_entries = 0 is now just a warning
        REQUIRE(highs:setSolution(0, index, nil) == HighsStatus.kWarning)
        -- index out of range
        REQUIRE(highs:setSolution(1, index, nil) == HighsStatus.kError)
        -- index out of range
        index = H.vec(-1)
        REQUIRE(highs:setSolution(1, index, nil) == HighsStatus.kError)
        -- Check that duplicate values are spotted
        index = H.vec(0, 1, 0)
        local value = H.vec(0, 1, 2)
        local num_entries = index.n
        REQUIRE(highs:setSolution(num_entries, index, value) == HighsStatus.kWarning)
    end

    assert(other_tests)
    os.remove(sol_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("set-pathological-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local solution = H.HighsSolution.new()

    solution:clear()
    highs:clearSolver()
    highs:addCol(1.0, 0, 1, 0, nil, nil)
    -- HighsInt index = 0; double value = 1.0; passed as &index, &value:
    -- arrays of one entry
    local index = H.vec(0)
    local value = H.vec(1.0)
    highs:addRow(0, 1, 1, index, value)
    H.vecPush(solution.col_value, 0)
    H.vecPush(solution.row_value, 0)
    highs:setSolution(solution)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    solution:clear()
    highs:clearModel()
    highs:addCol(1.0, -kHighsInf, kHighsInf, 0, nil, nil)
    H.vecPush(solution.col_value, 0)
    highs:setSolution(solution)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnbounded)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("check-set-lp-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    --  runSetLpSolution("avgas");
    runSetLpSolution("adlittle")
    runSetLpSolution("shell")
    runSetLpSolution("stair")
end)

TEST_CASE("check-set-rowwise-lp-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local num_col = 100
    local indices = H.vec()
    local values = H.vec()
    H.vecResize(indices, num_col)
    H.vecResize(values, num_col)
    for i = 0, num_col - 1 do
        indices[i] = i
        values[i] = math.sin(i + 1.0)
    end
    -- Round 1
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    for i = 0, num_col - 1 do
        highs:addCol(-1.0, 0.0, 1.0, 0, nil, nil)
        highs:changeColIntegrality(i, HighsVarType.kInteger)
    end
    highs:addRow(0.0, 1.0, num_col, indices, values)
    highs:run()
    local objective1 = highs:getInfo().objective_function_value
    local solution = copy(highs:getSolution())
    H.vecClear(solution.row_value)
    highs:clear()
    -- Round 2
    highs:setOptionValue("output_flag", dev_run)
    for i = 0, num_col - 1 do
        highs:addCol(-1.0, 0.0, 1.0, 0, nil, nil)
        highs:changeColIntegrality(i, HighsVarType.kInteger)
    end
    highs:addRow(0.0, 1.0, num_col, indices, values)
    highs:setSolution(solution)
    highs:run()
    local objective2 = highs:getInfo().objective_function_value
    REQUIRE(math.abs(objective1 - objective2) / math.max(1.0, objective1) < 1e-5)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("check-set-mip-solution-extra-row", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "check-set-mip-solution-extra-row"
    os.execute("mkdir -p tests/tmp")
    local solution_file_name = "tests/tmp/" .. test_name .. ".sol"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:addVar(0, 2)
    highs:addVar(0, 2)
    highs:changeColCost(0, 1)
    highs:changeColCost(1, 10)
    highs:changeColIntegrality(0, HighsVarType.kInteger)
    local index = H.vec(0, 1)
    local value = H.vec(1, 1)
    highs:addRow(1, kHighsInf, 2, index, value)
    highs:run()
    highs:writeSolution(solution_file_name)
    if dev_run then highs:writeSolution("", 1) end
    highs:clearSolver()
    -- Add a constraint that cuts off the optimal solution, but leaves
    -- the integer assignment feasible
    value[0] = 1
    value[1] = 4
    highs:addRow(4, kHighsInf, 2, index, value)
    -- Read the original solution - testing that the row section is not
    -- used
    REQUIRE(highs:readSolution(solution_file_name) == HighsStatus.kOk)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    os.remove(solution_file_name)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("check-set-illegal-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model_file = "tests/instances/avgas.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    local lp = highs:getLp()
    local solution = H.HighsSolution.new()
    REQUIRE(highs:setSolution(solution) == HighsStatus.kError)
    H.vecAssign(solution.col_value, lp.num_col_, 0)
    REQUIRE(highs:setSolution(solution) == HighsStatus.kOk)
end)

TEST_CASE("read-miplib-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "read-miplib-solution"
    local lp = H.HighsLp.new()
    lp.num_col_ = 5
    lp.num_row_ = 1
    lp.sense_ = H.ObjSense.kMaximize
    lp.col_cost_ = H.vec(8, 5, 3, 11, 7)
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, 1)
    H.vecAssign(lp.integrality_, lp.num_col_, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(11)
    lp.a_matrix_.format_ = H.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 4)
    lp.a_matrix_.value_ = H.vec(4, 3, 1, 5, 4)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("presolve", H.kHighsOffString)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    --  REQUIRE(h.writeSolution("", kSolutionStylePretty) == HighsStatus::kOk);
    local col_value = h:getSolution().col_value
    os.execute("mkdir -p tests/tmp")
    local miplib_sol_file = "tests/tmp/" .. test_name .. ".sol"
    local file = io.open(miplib_sol_file, "w")
    REQUIRE(file ~= nil)
    file:write("=obj= 22\n")
    for iCol = 0, lp.num_col_ - 1 do
        local col_name = "c" .. string.format("%d", iCol)
        H.vecPush(lp.col_names_, col_name)
        if not (math.abs(col_value[iCol]) < 1e-2) then
            local line = col_name .. " 1\n"
            file:write(line)
        end
    end
    file:close()
    -- Can't read file yet, as model has no column names
    REQUIRE(h:readSolution(miplib_sol_file) == HighsStatus.kError)

    -- Pass model again now that column names have been defined

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    --  REQUIRE(h.writeModel("miplib.mps") == HighsStatus::kOk);
    REQUIRE(h:readSolution(miplib_sol_file) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    os.remove(miplib_sol_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("read-lp-file-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "read-lp-file-solution"
    os.execute("mkdir -p tests/tmp")
    local model_file_name = "tests/tmp/" .. test_name .. ".lp"
    local solution_file_name = "tests/tmp/" .. test_name .. ".sol"
    local with_names = false
    local lp = H.HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 1, 1)
    lp.col_lower_ = H.vec(0, 10, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    if with_names then lp.col_names_ = H.vec("x", "y", "z") end
    lp.row_lower_ = H.vec(1, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 2)
    if with_names then lp.row_names_ = H.vec("r-lo", "r-up") end
    lp.a_matrix_.start_ = H.vec(0, 2, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    h:writeModel(model_file_name)
    h:writeSolution(solution_file_name)

    h:readModel(model_file_name)
    h:writeModel("")
    h:readSolution(solution_file_name)
    h:run()

    os.remove(model_file_name)
    os.remove(solution_file_name)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("read-lp-file-basis", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "read-lp-file-basis"
    os.execute("mkdir -p tests/tmp")
    local model_file_name = "tests/tmp/" .. test_name .. ".lp"
    local basis_file_name = "tests/tmp/" .. test_name .. ".bas"
    local with_names = false
    local lp = H.HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 1, 1)
    lp.col_lower_ = H.vec(0, 10, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    if with_names then lp.col_names_ = H.vec("x", "y", "z") end
    lp.row_lower_ = H.vec(1, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 2)
    if with_names then lp.row_names_ = H.vec("r-lo", "r-up") end
    lp.a_matrix_.start_ = H.vec(0, 2, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    -- Optimally x - basic; y - lower; z - lower
    h:writeModel(model_file_name)
    h:writeSolution("", 1)
    h:writeBasis("")
    h:writeBasis(basis_file_name)

    h:readModel(model_file_name)
    -- Variables now ordered y; z; x
    h:writeModel("")
    h:readBasis(basis_file_name)
    -- Old read basis yields initial basis: y - basic; z - lower; x -
    -- lower, using basis for original ordering with new ordering. Not
    -- optimal - in fact basis matrix B = [0] is singular!
    h:run()
    REQUIRE(h:getInfo().simplex_iteration_count == 0)

    os.remove(model_file_name)
    os.remove(basis_file_name)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("read-lp-file-rgn", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "read-lp-file-rgn"
    local filename = "tests/instances/rgn.mps"
    os.execute("mkdir -p tests/tmp")
    local model_file_name = "tests/tmp/" .. test_name .. ".lp"
    local solution_file_name = "tests/tmp/" .. test_name .. ".sol"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:writeSolution(solution_file_name) == HighsStatus.kOk)
    REQUIRE(h:writeModel(model_file_name) == HighsStatus.kOk)

    REQUIRE(h:readModel(model_file_name) == HighsStatus.kOk)
    REQUIRE(h:readSolution(solution_file_name) == HighsStatus.kOk)
    local return_status -- not in the original: receives the status of assessPrimalSolution
    local valid
    local integral
    local feasible
    return_status, valid, integral, feasible = h:assessPrimalSolution()
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(valid)
    REQUIRE(integral)
    REQUIRE(feasible)

    os.remove(model_file_name)
    os.remove(solution_file_name)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("miplib-sol-file", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "miplib-sol-file"
    os.execute("mkdir -p tests/tmp")
    local sol_file = "tests/tmp/" .. test_name .. ".sol"
    local lp_file = "tests/tmp/" .. test_name .. ".lp"
    local file = io.open(lp_file, "w")
    local file_content =
        "Minimize\n obj: 2 sel_2 + sel_3\nSubject To\nr0: sel_0 - sel_1 + sel_4 " ..
        ">= " ..
        "2\nEnd\n"
    file:write(file_content)
    file:close()
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(lp_file) == HighsStatus.kOk)

    file = io.open(sol_file, "w")
    file_content =
        "=obj= 203672547.1\nsel_0 1\nsel_1 0\nsel_2 0\nsel_3 0\nsel_4 1\n"
    file:write(file_content)
    file:close()
    REQUIRE(h:readSolution(sol_file) == HighsStatus.kOk)

    local solution = H.vecCopy(h:getSolution().col_value)
    REQUIRE(solution[0] == 0)
    REQUIRE(solution[1] == 0)
    REQUIRE(solution[2] == 1)
    REQUIRE(solution[3] == 0)
    REQUIRE(solution[4] == 1)

    REQUIRE(h:run() == HighsStatus.kOk)

    os.remove(lp_file)
    os.remove(sol_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3317", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "issue-3317"
    os.execute("mkdir -p tests/tmp")
    local sol_file = "tests/tmp/" .. test_name .. ".sol"
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(4, 4)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    local file = io.open(sol_file, "w")
    REQUIRE(file ~= nil)
    local file_content =
        "Model status\nFeasible\n\n# Primal solution values\nFeasible\nObjective " ..
        "0\n# Columns -1 partial\nx 4\n"
    file:write(file_content)
    file:close()
    -- Without column names, the solution file cannot be read
    REQUIRE(h:readSolution(sol_file) == HighsStatus.kError)

    REQUIRE(h:passColName(0, "x") == HighsStatus.kOk)
    REQUIRE(h:passColName(1, "y") == HighsStatus.kOk)

    REQUIRE(h:readSolution(sol_file) == HighsStatus.kOk)

    h:setOptionValue(H.kPresolveString, H.kHighsOffString)
    REQUIRE(h:run() == HighsStatus.kOk)

    os.remove(sol_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3499", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "issue-3499"
    os.execute("mkdir -p tests/tmp")
    local sol_file = "tests/tmp/" .. test_name .. ".sol"

    local file = io.open(sol_file, "w")
    REQUIRE(file ~= nil)
    local file_content =
        "Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective " ..
        "2\n"
    file:write(file_content)
    file:close()
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readSolution(sol_file) == HighsStatus.kError)

    os.remove(sol_file)
end)

TEST_CASE("lp-set-solution", "[highs_check_solution]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model = "shell" --"adlittle";//
    local model_file = "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("log_dev_level", 1)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    local info = h:getInfo()
    if dev_run then H.highsPrintStringAsHeading("No initial solution") end

    REQUIRE(h:run() == HighsStatus.kOk)

    local lp = h:getLp()

    local solution = H.HighsSolution.new()
    local col_value = solution.col_value -- std::vector<double>& col_value
    local col_index = H.vec()

    H.vecAssign(col_value, lp.num_col_, 0)
    REQUIRE(h:setSolution(solution) ~= HighsStatus.kError)

    if dev_run then H.highsPrintStringAsHeading("Zero initial solution") end
    REQUIRE(h:run() == HighsStatus.kOk)

    H.vecAssign(col_value, lp.num_col_, 1)
    REQUIRE(h:setSolution(solution) ~= HighsStatus.kError)

    if dev_run then H.highsPrintStringAsHeading("Unit initial solution") end
    REQUIRE(h:run() == HighsStatus.kOk)

    local random = H.HighsRandom.new()

    for iCol = 0, lp.num_col_ - 1 do
        col_value[iCol] = random:fraction()
    end
    REQUIRE(h:setSolution(solution) ~= HighsStatus.kError)

    if dev_run then H.highsPrintStringAsHeading("Random initial solution") end
    REQUIRE(h:run() == HighsStatus.kOk)

    H.vecClear(col_index)
    H.vecClear(col_value)
    for iCol = 0, lp.num_col_ - 1 do
        if not (random:fraction() < 0.5) then
            H.vecPush(col_index, iCol)
            H.vecPush(col_value, 1)
        end
    end
    local num_entries = col_value.n
    REQUIRE(h:setSolution(num_entries, col_index, col_value) ~= HighsStatus.kError)

    if dev_run then H.highsPrintStringAsHeading("Partial initial solution") end
    REQUIRE(h:run() == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)
