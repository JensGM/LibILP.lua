-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsFeasibilityJump.cpp, HiGHS 1.16.0. MIT licence.
--
-- HighsMipSolverData::feasibilityJump(): runs the Feasibility Jump heuristic
-- (mip/feasibilityjump.lua) on the presolved model. The method is put on
-- H.HighsMipSolverData, made here if mip/HighsMipSolverData.lua has not made
-- it yet (that file keeps the table it finds).
--
-- HiGHS is built with 32-bit HighsInt by default, so the HIGHSINT64 branch
-- (which skips the heuristic) is not taken. The rows are passed to
-- addConstraint as the arrays of the row-wise matrix and the position of the
-- row in them, where the C++ passes pointers.
local H = LibILP.highs

local vecNew = H.vecNew
local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsModelStatus = H.HighsModelStatus
local math_max, math_min, math_floor, math_ceil = math.max, math.min, math.floor, math.ceil

local inf = math.huge

local function need(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

local isfinite = H.isfinite -- (NaN-safe in the game: util/HighsVec)

local HighsMipSolverData = H.HighsMipSolverData or {}
H.HighsMipSolverData = HighsMipSolverData

function HighsMipSolverData:feasibilityJump()
    local fj = need("external_feasibilityjump")
    local mipsolver = self.mipsolver
    -- This is the (presolved) model being solved
    local model = mipsolver.model_
    local log_options = mipsolver.options_mip_.log_options
    local sense_multiplier = model.sense_

    local found_integer_feasible_solution = false
    local col_value = vecNew(model.num_col_, 0.0)
    local objective_function_value

    local incumbent = self.incumbent
    local use_incumbent = incumbent.n ~= 0
    local feastol = self.feastol

    -- Configure Feasibility Jump and pass it the problem
    local solver = fj.FeasibilityJumpSolver.new(log_options,
        --[[ seed = ]] mipsolver.options_mip_.random_seed,
        --[[ equalityTolerance = ]] self.epsilon,
        --[[ violationTolerance = ]] feastol)

    for col = 0, model.num_col_ - 1 do
        if col % 64 == 63 then H.tick() end -- (the port's yield point)
        local lower = model.col_lower_[col]
        local upper = model.col_upper_[col]

        local fjVarType
        if model.integrality_[col] == HighsVarType.kContinuous then
            fjVarType = fj.VarType.Continuous
        else
            fjVarType = fj.VarType.Integer
            lower = math_ceil(lower - feastol)
            upper = math_floor(upper + feastol)
        end

        -- (the two std::isnan tests first, so that no NaN is compared)
        local legal_bounds = not H.isnan(lower) and not H.isnan(upper) and lower <= upper and lower < kHighsInf and
            upper > -kHighsInf
        if not legal_bounds then
            need("highsLogUser")(log_options, H.HighsLogType.kInfo,
                "HighsMipSolverData::feasibilityJump() has detected " ..
                "infeasible/illegal bounds [%g, %g] for " ..
                "column %d: MIP is infeasible\n",
                lower, upper, col)
            return HighsModelStatus.kInfeasible
        end
        solver:addVar(fjVarType, lower, upper, sense_multiplier * model.col_cost_[col])

        local initial_assignment = 0.0
        if use_incumbent and isfinite(incumbent[col]) then
            initial_assignment = H.stdmax(lower, H.stdmin(upper, incumbent[col]))
        else
            if isfinite(lower) then
                initial_assignment = lower
            elseif isfinite(upper) then
                initial_assignment = upper
            end
        end
        col_value[col] = initial_assignment
    end

    local a_matrix = need("HighsSparseMatrix").new()
    a_matrix:createRowwise(model.a_matrix_)
    H.tick() -- (the port's yield point)

    for row = 0, model.num_row_ - 1 do
        if row % 32 == 31 then H.tick() end -- (the port's yield point)
        local hasFiniteLower = isfinite(model.row_lower_[row])
        local hasFiniteUpper = isfinite(model.row_upper_[row])
        if hasFiniteLower or hasFiniteUpper then
            local row_num_nz = a_matrix.start_[row + 1] - a_matrix.start_[row]
            -- row_index = a_matrix.index_.data() + a_matrix.start_[row], and so row_value
            local row_offset = a_matrix.start_[row]
            if hasFiniteLower then
                solver:addConstraint(fj.RowType.Gte, model.row_lower_[row], row_num_nz, a_matrix.index_,
                    a_matrix.value_, --[[ relax_continuous = ]] 0, row_offset)
            end
            if hasFiniteUpper then
                solver:addConstraint(fj.RowType.Lte, model.row_upper_[row], row_num_nz, a_matrix.index_,
                    a_matrix.value_, --[[ relax_continuous = ]] 0, row_offset)
            end
        end
    end

    local nnz = a_matrix:numNz()
    local kMaxTotalEffort = nnz * 1024 -- (size_t)nnz << 10
    local kMaxEffortSinceLastImprovement = nnz * 256 -- (size_t)nnz << 8

    local function fjControlCallback(status)
        if status.solution ~= nil then
            found_integer_feasible_solution = true
            -- col_value = std::vector<double>(status.solution, status.solution + status.numVars)
            col_value = vecNew(status.numVars, 0.0)
            for i = 0, status.numVars - 1 do col_value[i] = status.solution[i] end
            objective_function_value = model.offset_ + sense_multiplier * status.solutionObjectiveValue
        end
        if status.effortSinceLastImprovement > kMaxEffortSinceLastImprovement or status.totalEffort > kMaxTotalEffort then
            return fj.CallbackControlFlow.Terminate
        else
            return fj.CallbackControlFlow.Continue
        end
    end

    solver:solve(col_value, fjControlCallback)

    if found_integer_feasible_solution then
        -- Initial assignments that violate integrality or column bounds can lead to
        -- infeasible results. Even if those initial assignments should not occur,
        -- use trySolution rather than addIncumbent for an explicit check.
        self:trySolution(col_value, need("kSolutionSourceFeasibilityJump"))
    end
    return HighsModelStatus.kNotset
end
