-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveDualFixing.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- The lambdas of the C++ are local functions; HPRESOLVE_CHECKED_CALL inside
-- one returns from it, as in the C++.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveDualFixing.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local kHighsTiny = H.kHighsTiny
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs = math.abs
local stdmax, stdmin = H.stdmax, H.stdmin


function HPresolve:dualFixing(postsolve_stack, col)
    -- fix variables or tighten bounds using dual arguments
    -- see section 4.4 "Dual fixing, substitution and bound strengthening",
    -- Achterberg et al., Presolve Reductions in Mixed Integer Programming,
    -- INFORMS Journal on Computing 32(2):473-506.
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local Avalue, Arow, Acol = self.Avalue, self.Arow, self.Acol
    local result

    -- return if variable is already fixed
    if model.col_lower_[col] == model.col_upper_[col] then return Result.kOk end

    -- struct for single equation handling: { col = , val = , mark = }

    -- lambda for variable substitution
    local function substituteCol(col, row, direction, colBound, otherColBound)
        local maxSubstRowSize = 1000
        if self.rowsizeInteger[row] == 0 or self.rowsize[row] > maxSubstRowSize then return Result.kOk end
        -- check lhs and rhs for finiteness
        local lhsFinite = model.row_lower_[row] ~= -kHighsInf
        local rhsFinite = model.row_upper_[row] ~= kHighsInf
        if lhsFinite and rhsFinite then
            -- Row cannot be redundant if the column to be substituted can
            -- account for all row activity
            local pos = self:findNonzero(row, col)
            local colCoef = Avalue[pos]
            local activityRange = math_abs(colCoef) * (HighsCDouble.new(model.col_upper_[col]) - model.col_lower_[col])
            if activityRange:gt(HighsCDouble.new(model.row_upper_[row]) - model.row_lower_[row] + 2 * primal_feastol) then
                return Result.kOk
            end
        end

        -- use storeRow and getStoredRow since getRowVector's rowroot[row] would be
        -- overwritten by subsequent findNonZero calls, which would produce
        -- undefined behavior
        self:storeRow(row)
        local rowpositions = self.rowpositions
        for i = 0, rowpositions.n - 1 do
            local rowpos = rowpositions[i]
            local index, value = Acol[rowpos], Avalue[rowpos]
            -- skip column index that was passed to this lambda
            -- (`continue` in the C++)
            if index ~= col and
                -- only consider non-fixed binary variables
                not (model.integrality_[index] ~= HighsVarType.kInteger or model.col_lower_[index] ~= 0.0 or
                    model.col_upper_[index] ~= 1.0) and
                -- skip binary variable if setting it to its lower bound does not make the
                -- row redundant
                not ((rhsFinite and self.impliedRowBounds:getResidualSumUpperOrig(row, index, value) >
                        model.row_upper_[row] + primal_feastol) or
                    (lhsFinite and self.impliedRowBounds:getResidualSumLowerOrig(row, index, value) <
                        model.row_lower_[row] - primal_feastol)) then
                -- now compute the implied lower bound (direction = 1) or implied upper
                -- bound (direction = -1) provided that the binary variable is set to its
                -- upper bound.
                local bestBound
                if direction > 0 then
                    bestBound = self:computeImpliedLowerBound(col, index, model.col_upper_[index])
                else
                    bestBound = -self:computeImpliedUpperBound(col, index, model.col_upper_[index])
                end

                -- check if lower / upper bound is implied
                if bestBound >= direction * colBound - primal_feastol then
                    -- substitute variable
                    local offset = otherColBound
                    local scale = colBound - otherColBound
                    postsolve_stack:doubletonEquation(-1, col, index, 1.0, -scale, offset, model.col_lower_[col],
                        model.col_upper_[col], 0.0, false, false, H.HighsPostsolveStack.RowType.kEq,
                        H.HighsEmptySlice.new())
                    local r = self:substitute(col, index, offset, scale)
                    if r ~= Result.kOk then return r end
                    r = self:checkLimits(postsolve_stack)
                    if r ~= Result.kOk then return r end
                    break
                end
            end
        end
        return Result.kOk
    end

    -- lambda that checks column for single equation handling
    local function checkColumn(col, colDirection, row)
        if colDirection * model.col_cost_[col] < 0 then return false end
        for index, value in self:getColumnVector(col):iter() do
            -- skip equation we are inspecting; coefficient is positive (see sign
            -- adjustment performed by caller)
            -- skip redundant rows
            if index ~= row and not self:isRedundant(index) then
                -- another ranged row blocks variable in both directions -> cannot be a
                -- candidate for fixing
                if self:isRanged(index) then return false end
                -- compute row direction
                local rowDirection = (model.row_lower_[index] == -kHighsInf and model.row_upper_[index] ~= kHighsInf) and
                    1 or -1
                -- coefficient must have the correct sign
                if colDirection * rowDirection * value < 0 then return false end
            end
        end
        return true
    end

    -- lambda that computes activities for single equation handling: the
    -- reference arguments activity and activityFinite are passed in and returned
    ---@param val number
    ---@param activity HighsCDouble
    local function computeActivity(col, val, activity, activityFinite, direction)
        -- direction =  1 -> update upper bound on activity (supremum)
        -- direction = -1 -> update lower bound on activity (infimum)
        local bound = direction * val > 0 and model.col_upper_[col] or model.col_lower_[col]
        activityFinite = activityFinite and math_abs(bound) ~= kHighsInf
        if activityFinite then activity:add(HighsCDouble.new(val) * bound) end
        return activity, activityFinite
    end

    -- lambda for fixing variables
    local function fixCols(equationRowVector, direction)
        for k = 0, equationRowVector.n - 1 do
            local rowNz = equationRowVector[k]
            if direction * rowNz.mark < 0 then
                local r
                if direction * rowNz.val > 0 then
                    r = self:fixColToUpper(postsolve_stack, rowNz.col)
                else
                    r = self:fixColToLower(postsolve_stack, rowNz.col)
                end
                if r ~= Result.kOk then return r end
            end
        end
        return Result.kOk
    end

    -- lambda for handling single equations
    local function handleSingleEquation(row)
        local equationRowVector = H.vec()
        local numSPlus = 0
        local numSMinus = 0
        for index, value in self:getRowVector(row):iter() do
            -- flip column direction if coefficient is negative
            -- (equivalent to negating the column's coefficients)
            local colDirection = (value < 0 or 1 / value < 0) and -1 or 1 -- std::copysign(1, value)
            local mark = 0
            if checkColumn(index, colDirection, row) then
                -- store in S_+
                numSPlus = numSPlus + 1
                mark = 1
            elseif checkColumn(index, -colDirection, row) then
                -- store in S_-
                numSMinus = numSMinus + 1
                mark = -1
            end
            -- store non-zero
            H.vecPush(equationRowVector, { col = index, val = value, mark = mark })
        end
        -- return if both sets are empty
        if numSPlus == 0 and numSMinus == 0 then return Result.kOk end
        -- compute activities
        local activityTPlus = HighsCDouble.new(0.0)
        local activityTMinus = HighsCDouble.new(0.0)
        local activitySCPlus = HighsCDouble.new(0.0)
        local activitySCMinus = HighsCDouble.new(0.0)
        local activityTPlusFinite = true
        local activityTMinusFinite = true
        local activitySCPlusFinite = true
        local activitySCMinusFinite = true
        for k = 0, equationRowVector.n - 1 do
            local rowNz = equationRowVector[k]
            if rowNz.mark <= 0 or model.integrality_[rowNz.col] ~= HighsVarType.kContinuous then
                -- T_+
                activityTPlus, activityTPlusFinite = computeActivity(rowNz.col, rowNz.val, activityTPlus,
                    activityTPlusFinite, 1)
            else
                -- S^C_+
                activitySCPlus, activitySCPlusFinite = computeActivity(rowNz.col, rowNz.val, activitySCPlus,
                    activitySCPlusFinite, -1)
            end
            if rowNz.mark >= 0 or model.integrality_[rowNz.col] ~= HighsVarType.kContinuous then
                -- T_-
                activityTMinus, activityTMinusFinite = computeActivity(rowNz.col, rowNz.val, activityTMinus,
                    activityTMinusFinite, -1)
            else
                -- S^C_-
                activitySCMinus, activitySCMinusFinite = computeActivity(rowNz.col, rowNz.val, activitySCMinus,
                    activitySCMinusFinite, 1)
            end
            -- break if activities are not finite
            if (numSMinus == 0 or not activityTPlusFinite or not activitySCPlusFinite) and
                (numSPlus == 0 or not activityTMinusFinite or not activitySCMinusFinite) then
                break
            end
        end
        -- fix variables
        if numSMinus > 0 and activityTPlusFinite and activitySCPlusFinite and
            (activityTPlus + activitySCPlus):le(model.row_lower_[row] + primal_feastol) then
            -- fix all variables in S_-
            local r = fixCols(equationRowVector, 1)
            if r ~= Result.kOk then return r end
        elseif numSPlus > 0 and activityTMinusFinite and activitySCMinusFinite and
            (activityTMinus + activitySCMinus):ge(model.row_lower_[row] - primal_feastol) then
            -- fix all variables in S_+
            local r = fixCols(equationRowVector, -1)
            if r ~= Result.kOk then return r end
        end
        return Result.kOk
    end

    -- lambda for computing tighter bounds: returns the bool and newBound
    local function hasTighterBound(col, direction, currentBound, newBound)
        -- return if objective coefficient has wrong sign
        if direction * model.col_cost_[col] < 0 then return false, newBound end

        -- do not accept huge bounds
        local hugeBound = primal_feastol / kHighsTiny

        -- compute worst-case bounds (direction = 1: lower bound,
        -- direction = -1: upper bound)
        if direction > 0 then
            newBound = self:computeWorstCaseLowerBound(col)
        else
            newBound = -self:computeWorstCaseUpperBound(col)
        end

        -- return if bound is too large
        if newBound ~= -kHighsInf and
            (newBound >= direction * currentBound - primal_feastol or math_abs(newBound) > hugeBound) then
            return false, newBound
        end

        -- flip sign
        newBound = newBound * direction
        return true, newBound
    end

    -- lambda callback for lock computation
    local numDownLocks = 0
    local numUpLocks = 0
    local downLockRow = -1
    local upLockRow = -1
    local function lockCallback(row, hasDownLock, hasUpLock)
        -- count locks and remember row index
        if hasUpLock then
            numUpLocks = numUpLocks + 1
            upLockRow = row
        end
        if hasDownLock then
            numDownLocks = numDownLocks + 1
            downLockRow = row
        end
        -- stop early if there are locks in both directions, since the variable
        -- cannot be fixed in this case.
        return numDownLocks > 1 and numUpLocks > 1
    end
    -- compute locks
    self:computeLocks(col, true, lockCallback)

    -- If there are no up (down) locks, the variable must/can be fixed
    -- at its upper (lower) bound. Note that if there are no up (down)
    -- locks, then cost <= 0 (>= 0).
    --
    -- If |cost| > dual_feasibility_tolerance then fixing is forced, and
    -- may identify unboundedness
    --
    -- If |cost| <= dual_feasibility_tolerance, then the variable is
    -- dual feasible at any value, so only fix if the corresponding
    -- bound is finite
    if numDownLocks == 0 or numUpLocks == 0 then
        if numDownLocks == 0 then
            if model.col_cost_[col] > options.dual_feasibility_tolerance or model.col_lower_[col] > -kHighsInf then
                result = self:fixColToLower(postsolve_stack, col)
                if result ~= Result.kOk then return result end
            end
        else
            if model.col_cost_[col] < -options.dual_feasibility_tolerance or model.col_upper_[col] < kHighsInf then
                result = self:fixColToUpper(postsolve_stack, col)
                if result ~= Result.kOk then return result end
            end
        end
    else
        local hasSingleDownLock = numDownLocks == 1 and downLockRow ~= -1
        local hasSingleUpLock = numUpLocks == 1 and upLockRow ~= -1
        if hasSingleDownLock or hasSingleUpLock then
            local equationRow
            if hasSingleDownLock and self:isEquation(downLockRow) then
                equationRow = downLockRow
            elseif hasSingleUpLock and self:isEquation(upLockRow) then
                equationRow = upLockRow
            else
                equationRow = -1
            end
            if equationRow ~= -1 and not self.singleEquationChecked[equationRow] then
                -- see section 6.1 "Extension of dual fixing for single equations",
                -- Achterberg et al., Presolve Reductions in Mixed Integer
                -- Programming, INFORMS Journal on Computing 32(2):473-506.
                result = handleSingleEquation(equationRow)
                if result ~= Result.kOk then return result end
                self.singleEquationChecked[equationRow] = true
                self.numSingleEquationChecked = self.numSingleEquationChecked + 1
                if self.colDeleted[col] then return Result.kOk end
            elseif self.mipsolver ~= nil and model.col_lower_[col] ~= -kHighsInf and model.col_upper_[col] ~= kHighsInf then
                -- try substitution
                if hasSingleDownLock then
                    result = substituteCol(col, downLockRow, 1, model.col_upper_[col], model.col_lower_[col])
                    if result ~= Result.kOk then return result end
                    if self.colDeleted[col] then return Result.kOk end
                end
                if hasSingleUpLock then
                    result = substituteCol(col, upLockRow, -1, model.col_lower_[col], model.col_upper_[col])
                    if result ~= Result.kOk then return result end
                    if self.colDeleted[col] then return Result.kOk end
                end
            end
        end
        -- try to strengthen bounds
        local newBound = 0.0
        local tighter
        tighter, newBound = hasTighterBound(col, 1, model.col_upper_[col], newBound)
        if tighter then
            -- do not make bounds inconsistent
            newBound = stdmax(newBound, model.col_lower_[col])
            -- update upper bound
            if newBound < model.col_upper_[col] - primal_feastol then
                if newBound == model.col_lower_[col] then
                    result = self:fixColToLower(postsolve_stack, col)
                    if result ~= Result.kOk then return result end
                elseif model.integrality_[col] ~= HighsVarType.kContinuous then
                    result = self:changeColUpper(col, newBound)
                    if result ~= Result.kOk then return result end
                end
            end
        else
            tighter, newBound = hasTighterBound(col, -1, model.col_lower_[col], newBound)
            if tighter then
                -- do not make bounds inconsistent
                newBound = stdmin(newBound, model.col_upper_[col])
                if newBound > model.col_lower_[col] + primal_feastol then
                    -- update lower bound
                    if newBound == model.col_upper_[col] then
                        result = self:fixColToUpper(postsolve_stack, col)
                        if result ~= Result.kOk then return result end
                    elseif model.integrality_[col] ~= HighsVarType.kContinuous then
                        result = self:changeColLower(col, newBound)
                        if result ~= Result.kOk then return result end
                    end
                end
            end
        end
    end
    return Result.kOk
end
