-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveDependent.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- The time taken by the factorization is read from this->timer (the field
-- `timer` of HPresolve, 0 without one) only for its log lines.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveDependent.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local stdmax, stdmin = H.stdmax, H.stdmin

-- this->timer->read()
local function timerRead(self)
    local timer = self.timer
    if timer ~= nil then return timer:read() end
    return 0
end


function HPresolve:removeDependentEquations(postsolve_stack)
    local model = self.model
    local options = self.options
    local analysis_ = self.analysis_
    local Avalue, Acol = self.Avalue, self.Acol
    local logging_on = analysis_.logging_on_
    if H.HPresolveEquationCount(self) == 0 then return Result.kOk end

    local function returnOk()
        analysis_.logging_on_ = logging_on
        if logging_on then analysis_:stopPresolveRuleLog(H.kPresolveRuleDependentEquations) end
        return Result.kOk
    end

    if logging_on then analysis_:startPresolveRuleLog(H.kPresolveRuleDependentEquations) end

    local matrix = H.HighsSparseMatrix.new()
    local num_equations = H.HPresolveEquationCount(self)
    matrix.num_col_ = num_equations
    matrix.num_row_ = model.num_col_ + 1
    H.vecResize(matrix.start_, num_equations + 1)
    matrix.start_[0] = 0
    H.vecClear(matrix.value_)
    H.vecClear(matrix.index_)

    local eqSet = H.vecNew(num_equations, 0)
    local row_count = H.vecNew(model.num_col_, 0)

    local i = 0
    local equationRows = H.HPresolveEquationRows(self)
    for e = 0, equationRows.n - 1 do
        local eq = equationRows[e]
        eqSet[i] = eq
        i = i + 1

        -- add entries of equation
        for index, value in self:getRowVector(eq):iter() do
            local iCol = index
            row_count[iCol] = row_count[iCol] + 1
            H.vecPush(matrix.value_, value)
            H.vecPush(matrix.index_, iCol)
        end

        -- add entry for artificial rhs column
        if model.row_lower_[eq] ~= 0.0 then
            H.vecPush(matrix.value_, model.row_lower_[eq])
            H.vecPush(matrix.index_, model.num_col_)
        end

        matrix.start_[i] = matrix.value_.n
    end
    -- Find the number of (true) variables in the system of equations as
    -- the number of columns with entries in at least one equation
    local num_variables = 0
    for iCol = 0, model.num_col_ - 1 do
        if row_count[iCol] ~= 0 then num_variables = num_variables + 1 end
    end
    local num_nz = matrix:numNz()
    local silent = self:silentLog()
    local plural = H.highsIntToPlural
    if not silent then
        H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
            "Considering dependency of %d equation%s in %d variable%s with %d nonzero%s\n",
            num_equations, plural(num_equations), num_variables, plural(num_variables), num_nz, plural(num_nz))
    end
    -- Identify any dependent equations
    local colSet = H.vecNew(num_equations, 0)
    for k = 0, num_equations - 1 do colSet[k] = k end -- std::iota
    local factor = H.HFactor.new()
    factor:setup(matrix, colSet)
    -- Set up a time limit to prevent the redundant rows factorization
    -- taking forever.
    --
    -- Allow no more than 1% of the time limit to be spent on removing
    -- dependent equations, but ensure that there is some limit since
    -- options->time_limit is infinity by default
    --
    -- ToDo: This is strictly non-deterministic, but so conservative
    -- that it'll only reap the cases when factor.build never finishes
    local kMaxDependentEquationsTime = 100
    local time_limit = stdmax(1.0, stdmin(0.01 * options.time_limit, kMaxDependentEquationsTime))
    factor:setTimeLimit(time_limit)
    -- Determine rank deficiency of the equations
    local time_taken = -timerRead(self)
    local build_return = factor:build()
    time_taken = time_taken + timerRead(self)
    -- Analyse what's been removed
    local num_removed_row = 0
    local num_removed_nz = 0
    local num_fictitious_rows_skipped = 0
    if build_return == H.kBuildKernelReturnTimeout then
        -- HFactor::build has timed out, so just return
        if not silent then
            if options.log_dev_level > 0 then
                H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
                    "GrepDependentEq,%s,%d,%d,%d,%d,%d,%d,%g,Terminated\n", model.model_name_, num_equations,
                    num_variables, model.num_col_, num_nz, num_removed_row, num_removed_nz, time_taken)
            end
            H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
                "   Dependent equations search terminated after %.3gs due to expected time exceeding limit\n",
                time_taken)
        end
        return returnOk()
    else
        local pct_off_timeout = 1e2 * math.abs(time_taken - time_limit) / time_limit
        if not silent and pct_off_timeout < 1.0 then
            H.highsLogUser(options.log_options, H.HighsLogType.kWarning,
                "   Dependent equations search finished within %.2f%% of limit of %.2fs: " ..
                "risk of non-deterministic behaviour if solve is repeated\n",
                pct_off_timeout, time_limit)
        end
    end
    -- build_return as rank_deficiency must be valid
    local rank_deficiency = build_return
    for k = 0, rank_deficiency - 1 do
        if factor.var_with_no_pivot[k] >= 0 then
            local redundant_row = eqSet[factor.var_with_no_pivot[k]]
            num_removed_row = num_removed_row + 1
            num_removed_nz = num_removed_nz + self.rowsize[redundant_row]
            postsolve_stack:redundantRow(redundant_row)
            self:removeRow(redundant_row)
        else
            num_fictitious_rows_skipped = num_fictitious_rows_skipped + 1
        end
    end
    if not silent then
        local fmt = H.highsFormatToString
        local ss = fmt("Dependent equations search")
        if options.log_dev_level > 0 then
            ss = ss .. fmt(" with %d / %d variable%s and %d nonzero%s", num_variables, model.num_col_,
                plural(num_variables), num_nz, plural(num_nz))
        end
        ss = ss .. fmt(" removed %d equation%s and %d nonzero%s", num_removed_row, plural(num_removed_row),
            num_removed_nz, plural(num_removed_nz))
        if options.log_dev_level > 0 then
            ss = ss .. fmt(" in %.2fs with bounds in (%.2f, %.2f)s", time_taken, factor.min_time_bound_ or 0,
                factor.max_time_bound_ or 0)
            if num_fictitious_rows_skipped ~= 0 then
                ss = ss .. fmt(", avoiding %d fictitious row%s", num_fictitious_rows_skipped,
                    plural(num_fictitious_rows_skipped))
            end
            H.highsLogDev(options.log_options, H.HighsLogType.kInfo, "%s\n", ss)
        else
            H.highsLogUser(options.log_options, H.HighsLogType.kInfo, "%s\n", ss)
        end
    end
    return returnOk()
end

function HPresolve:removeDependentFreeCols(postsolve_stack)
    -- (the rest of the C++ function is commented out as unreachable)
    return Result.kOk
end
