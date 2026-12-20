-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveDominatedCols.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- The signatures are pairs of uint32_t bit sets: two numbers, handled with
-- the bit library (whose results are signed 32-bit numbers; only their bits
-- are compared).
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveDominatedCols.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local HighsVarType = H.HighsVarType
local HighsHashHelpers = H.HighsHashHelpers
local bit = bit
local band, bor, bnot, lshift = bit.band, bit.bor, bit.bnot, bit.lshift
local math_abs, math_floor = math.abs, math.floor
local stdmax, stdmin = H.stdmax, H.stdmin


function HPresolve:dominatedColumns(postsolve_stack)
    -- See section 6.4 "Dominated columns", Achterberg et al., Presolve Reductions
    -- in Mixed Integer Programming, INFORMS Journal on Computing 32(2):473-506.
    -- See also Gamrath, G., Koch, T., Martin, A. et al., Progress in presolving
    -- for mixed integer programming, Math. Prog. Comp. 7, 367–398 (2015).
    --
    -- Given a domination relationship x_j ≻ x_k (Definition 1 in Gamrath
    -- et al.), there exists an optimal solution where x_j = u_j or x_k = l_k
    -- (Theorem 2). If this can be verified (e.g. via implied bounds or
    -- cliques), the dominated variable is fixed. Otherwise, predictive bound
    -- analysis (Theorem 3) derives tighter bounds on x_j and x_k by computing
    -- implied bounds conditional on the other variable being at its extreme.
    -- Worst-case bounds (MINU/MAXU) use the worst-case row activity (maximal
    -- for ≤-constraints, minimal for ≥-constraints) to obtain bounds that are
    -- feasible independent of other variables' values.
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local mipsolver = self.mipsolver
    local Avalue, Arow, Acol = self.Avalue, self.Arow, self.Acol
    local colDeleted, rowDeleted, rowsize = self.colDeleted, self.rowDeleted, self.rowsize

    -- non-zero signatures for comparing columns
    local signaturesFirst = H.vecNew(model.num_col_, 0)
    local signaturesSecond = H.vecNew(model.num_col_, 0)

    -- count overall number of domination checks and number of checks performed
    -- for predictive bound analysis
    local numDomChecks = 0
    local numDomChecksPredBndAnalysis = 0

    local function addSignature(row, col, rowLowerFinite, rowUpperFinite)
        -- HighsHashHelpers::hash(row) >> 59
        local hhi = HighsHashHelpers.hash(row)
        local rowHashedPos = math_floor(hhi / 134217728) -- 2^27
        signaturesFirst[col] = bor(signaturesFirst[col], lshift(rowLowerFinite, rowHashedPos))
        signaturesSecond[col] = bor(signaturesSecond[col], lshift(rowUpperFinite, rowHashedPos))
    end

    local function checkDominationNonZero(row, aj, ak)
        if self:isRanged(row) then
            -- the row is an equality or ranged row, therefore the coefficients must
            -- be parallel, otherwise one of the inequalities given by the row rules
            -- out domination
            if math_abs(aj - ak) > options.small_matrix_value then return false end
            return true
        end

        -- normalize row to a <= constraint
        if model.row_upper_[row] == kHighsInf then
            aj = -aj
            ak = -ak
        end

        -- the coefficient of the dominating column needs to be smaller than or
        -- equal to the coefficient of the dominated column
        if aj > ak + options.small_matrix_value then return false end
        return true
    end

    local function checkDomination(scalj, j, scalk, k)
        -- increment counter
        numDomChecks = numDomChecks + 1

        -- rule out domination from integers to continuous variables
        if model.integrality_[j] == HighsVarType.kInteger and model.integrality_[k] == HighsVarType.kContinuous then
            return false
        end

        -- check the signatures
        local sjMinus = signaturesFirst[j]
        local sjPlus = signaturesSecond[j]
        if scalj == -1 then sjPlus, sjMinus = sjMinus, sjPlus end

        local skMinus = signaturesFirst[k]
        local skPlus = signaturesSecond[k]
        if scalk == -1 then skPlus, skMinus = skMinus, skPlus end

        -- the set of rows with a negative coefficient must be a superset of the
        -- dominated columns set of rows with a negative coefficient
        if band(bnot(sjMinus), skMinus) ~= 0 then return false end

        -- the set of rows with a positive coefficient must be a subset of the
        -- dominated columns set of rows with a positive coefficient
        if band(sjPlus, bnot(skPlus)) ~= 0 then return false end

        -- the dominating columns cost must be smaller or equal to the dominated
        -- columns cost
        if scalj * model.col_cost_[j] > scalk * model.col_cost_[k] + options.small_matrix_value then return false end

        -- finally check the column vectors
        for index, value in self:getColumnVector(j):iter() do
            local row = index
            local akPos = self:findNonzero(row, k)
            if not checkDominationNonZero(row, scalj * value, scalk * (akPos == -1 and 0.0 or Avalue[akPos])) then
                return false
            end
        end

        -- check row only occurring in the column vector of k
        for index, value, pos in self:getColumnVector(k):iter() do
            local row = index
            local ajPos = self:findNonzero(row, j)
            -- only rows in which aj does not occur are left to check
            if ajPos == -1 then
                if not checkDominationNonZero(row, 0.0, scalk * Avalue[pos]) then return false end
            end
        end

        return true
    end

    for i = 0, Avalue.n - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        if Avalue[i] ~= 0 then
            local row = Arow[i]
            local col = Acol[i]
            local rowLowerFinite = model.row_lower_[row] ~= -kHighsInf and 1 or 0
            local rowUpperFinite = model.row_upper_[row] ~= kHighsInf and 1 or 0

            if Avalue[i] > 0 then
                addSignature(row, col, rowLowerFinite, rowUpperFinite)
            else
                addSignature(row, col, rowUpperFinite, rowLowerFinite)
            end
        end
    end

    -- count number of fixed columns and modified bounds
    local numCols = 0
    local numFixedCols = 0
    local numFixedColsPredBndAnalysis = 0
    local numModifiedBndsPredBndAnalysis = 0

    -- parameters for predictive bound analysis
    local maxAverageNumDomChecksPredBndAnalysis = 10000
    local minAverageNumRedsPredBndAnalysis = 1e-2

    -- perform predictive bound analysis?
    local allowPredBndAnalysis = true
    local check_rowpositions = H.vec()

    local result
    for j = 0, model.num_col_ - 1 do
        if j % 4 == 3 then H.tick() end -- (the port's yield point)
        -- skip deleted columns
        if not colDeleted[j] then
            -- increment counter for number of columns
            numCols = numCols + 1

            -- initialise
            local bestRowPlus = -1
            local bestRowPlusLen = kHighsIInf
            local ajBestRowPlus = 0.0
            local bestRowMinus = -1
            local bestRowMinusLen = kHighsIInf
            local ajBestRowMinus = 0.0

            for index, value, pos in self:getColumnVector(j):iter() do
                local row = index
                local scale = model.row_upper_[row] ~= kHighsInf and 1 or -1

                local val = scale * Avalue[pos]
                if val > 0.0 and rowsize[row] < bestRowPlusLen then
                    bestRowPlus = row
                    bestRowPlusLen = rowsize[row]
                    ajBestRowPlus = Avalue[pos]
                end

                if val < 0.0 and rowsize[row] < bestRowMinusLen then
                    bestRowMinus = row
                    bestRowMinusLen = rowsize[row]
                    ajBestRowMinus = Avalue[pos]
                end
            end

            -- lambda for fixing variables
            local function fixCol(col, direction)
                numFixedCols = numFixedCols + 1
                local r
                if direction > 0 then
                    r = self:fixColToUpper(postsolve_stack, col)
                else
                    r = self:fixColToLower(postsolve_stack, col)
                end
                if r ~= Result.kOk then return r end
                -- remove row singletons and doubleton equations
                r = self:removeRowSingletons(postsolve_stack)
                if r ~= Result.kOk then return r end
                r = self:removeDoubletonEquations(postsolve_stack)
                if r ~= Result.kOk then return r end
                return Result.kOk
            end

            -- Predictive bound analysis (Theorem 3 from Gamrath et al. 2015).
            -- The paper defines x_j ≻ x_k (j dominates k). The code checks
            -- (direction * x_col) ≻ (direction_k * x_otherCol):
            --   direction = +1, multiplier = +1: x_j =  x_col,      x_k =  x_otherCol
            --   direction = +1, multiplier = -1: x_j =  x_col,      x_k = -x_otherCol
            --   direction = -1, multiplier = +1: x_j =  x_otherCol, x_k =  x_col
            --   direction = -1, multiplier = -1: x_j = -x_col,      x_k =  x_otherCol
            -- col is the column being tightened, otherCol is the conditioning
            -- column (whose value otherColBound is substituted).
            -- colIsAtUpper = true : col = x_j, apply (i)/(iii)/(v)
            -- colIsAtUpper = false: col = x_k, apply (ii)/(iv)/(vi)
            -- otherColCoeffPattern: +1 = same-sign, -1 = opposite-sign coefficient
            --                       filter (opposite signs from negated-column
            --                       domination)
            local function tightenBounds(col, colBound, colIsAtUpper, otherCol, otherColBound, otherColCoeffPattern)
                -- return if variable is already fixed
                if model.col_lower_[col] == model.col_upper_[col] then return Result.kOk end
                -- initialise bounds
                local lowerBound = -kHighsInf
                local upperBound = kHighsInf
                if colIsAtUpper then
                    -- For negated-column domination the paper's x_k is negated,
                    -- so (i)/(iii)/(v) below correspond to (ii)/(iv)/(vi) in the
                    -- paper with negated bounds and cost.
                    -- (i) x_j <= MINL^k_j(otherColBound)
                    upperBound = self:computeImpliedUpperBound(col, otherCol, otherColBound, otherColCoeffPattern)
                    -- (iii) x_j >= min{colBound, MAXL^k_j(otherColBound)}
                    lowerBound = stdmin(colBound,
                        self:computeImpliedLowerBound(col, otherCol, otherColBound, otherColCoeffPattern))
                    if model.col_cost_[col] <= 0 then
                        -- (v) if c_j <= 0, then x_j >= min{colBound,
                        --                                  MINU^k_j(otherColBound)}
                        local worstCaseUpper = self:computeWorstCaseUpperBound(col, otherCol, otherColBound,
                            otherColCoeffPattern)
                        lowerBound = stdmax(lowerBound, stdmin(colBound, worstCaseUpper))
                    end
                else
                    -- For negated-column domination the paper's x_j is negated,
                    -- so (ii)/(iv)/(vi) below correspond to (i)/(iii)/(v) in the
                    -- paper with negated bounds and cost.
                    -- (ii) x_k >= MAXL^j_k(otherColBound)
                    lowerBound = self:computeImpliedLowerBound(col, otherCol, otherColBound, otherColCoeffPattern)
                    -- (iv) x_k <= max{colBound, MINL^j_k(otherColBound)}
                    upperBound = stdmax(colBound,
                        self:computeImpliedUpperBound(col, otherCol, otherColBound, otherColCoeffPattern))
                    if model.col_cost_[col] >= 0 then
                        -- (vi) if c_k >= 0, then x_k <= max{colBound,
                        --                                   MAXU^j_k(otherColBound)}
                        local worstCaseLower = self:computeWorstCaseLowerBound(col, otherCol, otherColBound,
                            otherColCoeffPattern)
                        upperBound = stdmin(upperBound, stdmax(colBound, worstCaseLower))
                    end
                end
                -- update bounds
                if lowerBound < kHighsInf and lowerBound > model.col_lower_[col] + primal_feastol then
                    if lowerBound == model.col_upper_[col] then
                        numFixedColsPredBndAnalysis = numFixedColsPredBndAnalysis + 1
                        return fixCol(col, 1)
                    elseif model.integrality_[col] ~= HighsVarType.kContinuous then
                        numModifiedBndsPredBndAnalysis = numModifiedBndsPredBndAnalysis + 1
                        local r = self:changeColLower(col, lowerBound)
                        if r ~= Result.kOk then return r end
                    end
                end
                if upperBound > -kHighsInf and upperBound < model.col_upper_[col] - primal_feastol then
                    if upperBound == model.col_lower_[col] then
                        numFixedColsPredBndAnalysis = numFixedColsPredBndAnalysis + 1
                        return fixCol(col, -1)
                    elseif model.integrality_[col] ~= HighsVarType.kContinuous then
                        numModifiedBndsPredBndAnalysis = numModifiedBndsPredBndAnalysis + 1
                        local r = self:changeColUpper(col, upperBound)
                        if r ~= Result.kOk then return r end
                    end
                end
                return Result.kOk
            end

            -- lambda for checking whether two variables have the same type
            local function varsHaveSameType(col1, col2)
                return (model.integrality_[col1] ~= HighsVarType.kContinuous and
                        model.integrality_[col2] ~= HighsVarType.kContinuous) or
                    (model.integrality_[col1] ~= HighsVarType.kInteger and
                        model.integrality_[col2] ~= HighsVarType.kInteger)
            end

            -- lambda for (1) checking whether one of the two columns is dominated by
            -- the other one and (2) fixing variables or strengthening bounds
            local function checkCols(row, col, k, direction, multiplier, boundImplied, hasCliques, sameVarType)
                -- compute direction for dominated variable
                -- (1: lower bound; -1: upper bound)
                local direction_k = multiplier * direction
                -- get bounds
                local dominatingBound = direction > 0 and model.col_upper_[col] or model.col_lower_[col]
                local dominatedBound = direction_k > 0 and model.col_lower_[k] or model.col_upper_[k]
                -- check if bounds are finite
                local isDominatingBoundFinite = direction * dominatingBound ~= kHighsInf
                local isDominatedBoundFinite = direction_k * dominatedBound ~= -kHighsInf
                -- check whether variable 'k' can potentially be fixed. check if there are
                -- cliques in advance instead of directly searching for a common clique.
                local tryToFix = isDominatedBoundFinite and (boundImplied or hasCliques)
                -- check whether predictive bound analysis can be performed. both
                -- variables need to have the same type.
                local tryToStrengthenBounds = (isDominatingBoundFinite or isDominatedBoundFinite) and sameVarType
                if tryToFix or tryToStrengthenBounds then
                    -- increment counter for number of domination checks due to predictive
                    -- bound analysis
                    if not tryToFix then numDomChecksPredBndAnalysis = numDomChecksPredBndAnalysis + 1 end
                    -- check for domination
                    if checkDomination(direction, col, direction_k, k) then
                        local CliqueVar = H.HighsCliqueTable.CliqueVar
                        if tryToFix and (boundImplied or mipsolver.mipdata_.cliquetable:haveCommonClique(
                                CliqueVar.new(col, direction > 0 and 1 or 0),
                                CliqueVar.new(k, direction_k > 0 and 1 or 0))) then
                            -- direction =  1, multiplier =  1:
                            -- case (i)   ub(x_j) =  inf,  x_j >  x_k: set x_k = lb(x_k)
                            -- direction =  1, multiplier = -1:
                            -- case (ii)  ub(x_j) =  inf,  x_j > -x_k: set x_k = ub(x_k)
                            -- direction = -1, multiplier =  1:
                            -- case (iii) lb(x_j) = -inf, -x_j > -x_k: set x_k = ub(x_k)
                            -- direction = -1, multiplier = -1:
                            -- case (iv)  lb(x_j) = -inf, -x_j >  x_k: set x_k = lb(x_k)
                            local r = fixCol(k, -direction_k)
                            if r ~= Result.kOk then return r end
                        elseif tryToStrengthenBounds then
                            -- tighten bounds via predictive bound analysis, see Theorem 3
                            -- from Gamrath et al.'s paper
                            if isDominatedBoundFinite then
                                local r = tightenBounds(col, dominatingBound, direction > 0, k, dominatedBound,
                                    direction * direction_k)
                                if r ~= Result.kOk then return r end
                            end
                            if not colDeleted[col] and isDominatingBoundFinite then
                                local r = tightenBounds(k, dominatedBound, direction_k < 0, col, dominatingBound,
                                    direction * direction_k)
                                if r ~= Result.kOk then return r end
                            end
                        end
                    end
                end
                return Result.kOk
            end

            -- lambda for finding a domination relationship in the given row
            local function checkRow(row, col, direction, bestVal, hasCliques)
                if rowDeleted[row] then return Result.kOk end
                self:getRowPositions(row, check_rowpositions)
                for p = 0, check_rowpositions.n - 1 do
                    if p % 8 == 7 then H.tick() end -- (the port's yield point)
                    local pos = check_rowpositions[p]
                    -- (`continue` in the C++)
                    if not (Avalue[pos] == 0.0 or Arow[pos] ~= row) then
                        -- get column index
                        local k = Acol[pos]

                        -- skip column 'col' and deleted columns
                        if not (k == col or colDeleted[k]) then
                            -- get coefficient
                            local ak = Avalue[pos]

                            -- check if variables have the same type
                            local sameVarType = varsHaveSameType(col, k)

                            -- check if bound is implied (computed fresh due to earlier fixings)
                            local boundImplied
                            if direction > 0 then
                                boundImplied = self:isUpperImplied(col)
                            else
                                boundImplied = self:isLowerImplied(col)
                            end

                            -- skip checks if nothing to do
                            if boundImplied or hasCliques or sameVarType then
                                -- try to fix variables or strengthen bounds
                                -- check already known non-zeros in respective columns in advance to
                                -- avoid (potentially slow) element-wise comparison if possible.
                                if checkDominationNonZero(row, direction * bestVal, direction * ak) then
                                    local r = checkCols(row, col, k, direction, 1, boundImplied, hasCliques,
                                        sameVarType)
                                    if r ~= Result.kOk then return r end
                                    if colDeleted[col] or rowDeleted[row] then break end
                                end

                                if not colDeleted[k] and Avalue[pos] ~= 0.0 and Arow[pos] == row and
                                    checkDominationNonZero(row, direction * bestVal, -direction * ak) then
                                    local r = checkCols(row, col, k, direction, -1, boundImplied, hasCliques,
                                        sameVarType)
                                    if r ~= Result.kOk then return r end
                                    if colDeleted[col] or rowDeleted[row] then break end
                                end
                            end
                        end
                    end
                end
                return Result.kOk
            end

            -- check if bounds are implied or there are cliques
            local lowerImplied = self:isLowerImplied(j)
            local upperImplied = self:isUpperImplied(j)
            local hasNegCliques = self:isBinary(j) and mipsolver.mipdata_.cliquetable:numCliques(j, 0) > 0
            local hasPosCliques = self:isBinary(j) and mipsolver.mipdata_.cliquetable:numCliques(j, 1) > 0

            -- use row 'bestRowMinus'
            if bestRowMinus ~= -1 and (allowPredBndAnalysis or lowerImplied or hasNegCliques) then
                result = checkRow(bestRowMinus, j, -1, ajBestRowMinus, hasNegCliques)
                if result ~= Result.kOk then return result end
            end

            -- use row 'bestRowPlus'
            if not colDeleted[j] and bestRowPlus ~= -1 and (allowPredBndAnalysis or upperImplied or hasPosCliques) then
                result = checkRow(bestRowPlus, j, 1, ajBestRowPlus, hasPosCliques)
                if result ~= Result.kOk then return result end
            end

            -- do not use predictive bound analysis if it requires many domination
            -- checks and only yields few fixings or improved bounds on average
            local averageNumDomChecksPredBndAnalysis = math_floor(numDomChecksPredBndAnalysis / numCols)
            local averageNumRedsPredBndAnalysis = (numFixedColsPredBndAnalysis + numModifiedBndsPredBndAnalysis) /
                numCols
            allowPredBndAnalysis = allowPredBndAnalysis and
                (numDomChecksPredBndAnalysis <= 30 * maxAverageNumDomChecksPredBndAnalysis or
                    (averageNumDomChecksPredBndAnalysis <= maxAverageNumDomChecksPredBndAnalysis and
                        averageNumRedsPredBndAnalysis >= minAverageNumRedsPredBndAnalysis))
        end
    end

    -- (the "Fixed %d dominated columns ..." dev log line is dropped)

    return Result.kOk
end
