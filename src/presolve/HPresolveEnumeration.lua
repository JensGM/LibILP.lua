-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveEnumeration.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- The profiling scope is dropped; the PresolveProbingScope is closed on every
-- exit (the body runs in a local function, and the scope is closed after it).
-- A row signature (uint64_t) is two numbers, high and low 32 bits. The
-- candidate rows and the binaries of a row are sorted stably where HiGHS uses
-- pdqsort (both orders are total, so the result is the same).
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveEnumeration.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsHashHelpers = H.HighsHashHelpers
local bit = bit
local band, bor, lshift = bit.band, bit.bor, bit.lshift
local math_min, math_max, math_floor = math.min, math.max, math.floor
local vec, vecPush = H.vec, H.vecPush

local TWO32 = 4294967296

local function enumerateSolutions(self, postsolve_stack)
    local model = self.model
    local options = self.options
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local result
    local HighsBoundType = H.HighsBoundType
    local CliqueVar = H.HighsCliqueTable.CliqueVar

    -- prepare probing
    local firstCall = false
    result, firstCall = self:prepareProbing(postsolve_stack, firstCall)
    if result ~= Result.kOk then return result end

    local domain = mipdata:getDomain()
    local cliquetable = mipdata.cliquetable

    -- candidate row for the enumeration:
    -- { score = , score2 = , tieBreaker = , row = , signatureHi = , signatureLo = ,
    --   numBinaries = , numCoincidences = }
    -- (operator<: the tuple (score, score2, tieBreaker, row))
    local function candidateLess(a, b)
        if a.score ~= b.score then return a.score < b.score end
        if a.score2 ~= b.score2 then return a.score2 < b.score2 end
        if a.tieBreaker ~= b.tieBreaker then return a.tieBreaker < b.tieBreaker end
        return a.row < b.row
    end

    -- maximum size of a row and maximum number of rows that will be checked
    local maxRowSize = 8
    local maxNumRowsChecked = 400
    local maxNumSolutions = 2 ^ maxRowSize
    -- maximum percentage of overlap
    local maxPercentageRowOverlap = 50
    -- maximum number of consecutive fails
    local maxNumFails = 6

    -- lambda for checking binary rows: returns the bool and numnzs
    local function getBinaryRow(row, binvars)
        local numnzs = 0
        local ARstart_, ARindex_ = mipdata.ARstart_, mipdata.ARindex_
        for j = ARstart_[row], ARstart_[row + 1] - 1 do
            -- get index
            local col = ARindex_[j]
            -- skip fixed variables
            if not domain:isFixed(col) then
                -- skip row if there are non-binary variables or maximum number of
                -- elements is reached
                if not domain:isBinary(col) or numnzs >= maxRowSize then return false, numnzs end
                -- store binary variable
                binvars[numnzs] = col
                numnzs = numnzs + 1
            end
        end
        if numnzs == 0 then return false, numnzs end
        H.HPresolveSort(binvars, 0, numnzs, function(a, b) return a < b end)
        return true, numnzs
    end

    -- lambda for computing row score
    local function computeRowScore(binvars, numnzs)
        local score = 0
        local score2 = 0
        for i = 0, numnzs - 1 do
            local first, second = self:computeProbingScore(binvars[i])
            score = score + first
            score2 = score2 + second
        end
        return score / numnzs, score2 / numnzs
    end

    -- lambda for computing row signature: returns its high and low 32 bits
    local function computeRowSignature(binvars, numnzs)
        local hi, lo = 0, 0
        for i = 0, numnzs - 1 do
            -- HighsHashHelpers::hash(binvars[i]) >> 58
            local hhi = HighsHashHelpers.hash(binvars[i])
            local colHashedPos = math_floor(hhi / 67108864) -- 2^26
            if colHashedPos >= 32 then
                hi = bor(hi, lshift(1, colHashedPos - 32)) % TWO32
            else
                lo = bor(lo, lshift(1, colHashedPos)) % TWO32
            end
        end
        return hi, lo
    end

    -- lambda for computing the smallest overlap for which a row with numnzs
    -- binaries is too similar to a row that is at least as long (see
    -- removeSimilarRows)
    local function requiredRowOverlap(numnzs)
        return math_floor(((maxPercentageRowOverlap + 1) * numnzs + 99) / 100)
    end

    -- lambda for checking with the signatures whether two rows may overlap too
    -- much. a column in both rows sets the same bit in both signatures, so the
    -- common bits are at least the overlap minus the bits lost to coinciding
    -- columns in either row. the check never rejects similar rows; whether
    -- they are similar is decided by computeRowOverlap
    local function mayBeSimilar(row, row2)
        local numCoincidences = math_min(row.numCoincidences, row2.numCoincidences)
        local numCommonBits = HighsHashHelpers.popcnt(band(row.signatureHi, row2.signatureHi) % TWO32,
            band(row.signatureLo, row2.signatureLo) % TWO32)
        return numCommonBits + numCoincidences >= requiredRowOverlap(math_min(row.numBinaries, row2.numBinaries))
    end

    -- lambda for computing overlap of two binary rows
    local function computeRowOverlap(binvars, binvars2, numnzs, numnzs2)
        local overlap = 0
        local ir = 0
        local ir2 = 0
        while ir < numnzs and ir2 < numnzs2 do
            if binvars[ir] < binvars2[ir2] then
                ir = ir + 1
            elseif binvars[ir] > binvars2[ir2] then
                ir2 = ir2 + 1
            else
                ir = ir + 1
                ir2 = ir2 + 1
                overlap = overlap + 1
            end
        end
        return overlap
    end

    -- lambda for compiling candidate rows
    local function compileRows(rows)
        local binvars = H.vecNew(maxRowSize, 0)
        local numnzs = 0
        local random = H.HighsRandom.new(options.random_seed)
        for i = 0, mipsolver:numRow() - 1 do
            if i % 16 == 15 then H.tick() end -- (the port's yield point)
            -- skip redundant rows
            if not domain:isRedundantRow(i) then
                -- skip non-binary rows
                local ok
                ok, numnzs = getBinaryRow(i, binvars)
                if ok then
                    -- compute row score
                    local scoreFirst, scoreSecond = computeRowScore(binvars, numnzs)
                    -- compute signature and add row to vector
                    local sigHi, sigLo = computeRowSignature(binvars, numnzs)
                    local numCoincidences = numnzs - HighsHashHelpers.popcnt(sigHi, sigLo)
                    vecPush(rows, {
                        score = -scoreFirst,
                        score2 = -scoreSecond,
                        tieBreaker = random:integer(),
                        row = i,
                        signatureHi = sigHi,
                        signatureLo = sigLo,
                        numBinaries = numnzs,
                        numCoincidences = numCoincidences,
                    })
                end
            end
        end
    end

    -- lambda for removing similar rows
    local function removeSimilarRows(rows)
        if rows.n <= 1 then return end
        local binvars = H.vecNew(maxRowSize, 0)
        local binvars2 = H.vecNew(maxRowSize, 0)
        local numnzs
        local numnzs2
        local numRowsAccepted = 0
        local numRowsRemoved = 0
        local numComparisons = 0
        for i = 0, rows.n - 2 do
            H.tick() -- (the port's yield point)
            -- get row index and skip removed rows
            local r = rows[i].row
            if r ~= -1 then
                -- check if maximum number of rows is reached
                numRowsAccepted = numRowsAccepted + 1
                if numRowsAccepted >= maxNumRowsChecked then break end
                -- get indices of binary variables in the row
                local _
                _, numnzs = getBinaryRow(r, binvars)
                -- initialise counters
                local numRowsActive = 0
                local oldNumRowsRemoved = numRowsRemoved
                for ii = i + 1, rows.n - 1 do
                    -- get row index and skip removed rows
                    local r2 = rows[ii].row
                    if r2 ~= -1 then
                        -- compare signatures to see if there may be too much overlap
                        numRowsActive = numRowsActive + 1
                        if mayBeSimilar(rows[i], rows[ii]) then
                            -- get indices of binary variables in the row
                            _, numnzs2 = getBinaryRow(r2, binvars2)
                            -- check if there is too much overlap (compute overlap coefficient)
                            numComparisons = numComparisons + 1
                            local overlap = computeRowOverlap(binvars, binvars2, numnzs, numnzs2)
                            if math_floor((100 * overlap) / math_min(numnzs, numnzs2)) > maxPercentageRowOverlap then
                                -- mark row for removal
                                numRowsRemoved = numRowsRemoved + 1
                                rows[ii].row = -1
                            end
                        end
                    end
                end
                -- stop iterating if at most one of the remaining rows is active (not
                -- deleted)
                if numRowsActive - numRowsRemoved + oldNumRowsRemoved <= 1 then break end
            end
        end
        if numRowsRemoved > 0 then
            local k = 0
            for i = 0, rows.n - 1 do
                if rows[i].row ~= -1 then
                    rows[k] = rows[i]
                    k = k + 1
                end
            end
            for i = k, rows.n - 1 do rows[i] = nil end
            rows.n = k
        end
        if rows.n > maxNumRowsChecked then H.vecResize(rows, maxNumRowsChecked) end
    end

    -- vector of rows
    local rows = vec()

    -- compile rows and sort them
    compileRows(rows)
    H.HPresolveSort(rows, 0, rows.n, candidateLess)

    -- remove similar rows
    removeSimilarRows(rows)

    -- vectors for storing branching decisions and solutions
    -- struct branch: { numDomainChanges = , numChangedCols = }
    local solutions = vec()
    for i = 0, maxRowSize - 1 do vecPush(solutions, H.vecNew(maxNumSolutions, 0)) end
    local vars = H.vecNew(maxRowSize, 0)
    local branches = vec()
    for i = 0, maxRowSize - 1 do vecPush(branches, { numDomainChanges = 0, numChangedCols = 0 }) end
    local worstCaseBounds = H.vecNew(model.num_col_, 0)
    local worstCaseLowerBound = H.vecNew(model.num_col_, kHighsInf)
    local worstCaseUpperBound = H.vecNew(model.num_col_, -kHighsInf)
    local col_lower = H.vecCopy(domain.col_lower_)
    local col_upper = H.vecCopy(domain.col_upper_)

    -- lambda for finding a variable to branch on
    local function findBranchVar(numVars)
        -- find variable for branching
        for i = 0, numVars - 1 do
            if not domain:isFixed(vars[i]) then return vars[i] end
        end
        return -1
    end

    -- lambda for branching (just performs initial lower branch); returns numBranches
    local function doBranch(numVars, numBranches)
        -- find variable for branching
        local branchvar = findBranchVar(numVars)

        -- branch downwards
        numBranches = numBranches + 1
        branches[numBranches] = {
            numDomainChanges = domain:getDomainChangeStack().n,
            numChangedCols = domain:getChangedCols().n,
        }
        domain:changeBound(HighsBoundType.kUpper, branchvar, 0)
        return numBranches
    end

    -- lambda for backtracking: returns the bool and numBranches
    local function doBacktrack(numBranches)
        while numBranches >= 0 do
            -- get column index
            local domchg = domain:getDomainChangeStack()[branches[numBranches].numDomainChanges]
            local col = domchg.column
            local bndtype = domchg.boundtype
            -- backtrack
            domain:backtrack()
            domain:clearChangedCols(branches[numBranches].numChangedCols)
            if bndtype == HighsBoundType.kUpper then
                -- branch upwards
                domain:changeBound(HighsBoundType.kLower, col, 1)
                break
            else
                -- remove branch
                branches[numBranches] = { numDomainChanges = 0, numChangedCols = 0 }
                numBranches = numBranches - 1
            end
        end
        -- check if enumeration is complete
        return numBranches >= 0, numBranches
    end

    -- lambda for checking whether the values of two binary variables are
    -- identical in all feasible solutions
    local function identicalVars(numSolutions, index1, index2)
        for sol = 0, numSolutions - 1 do
            if solutions[index1][sol] ~= solutions[index2][sol] then return false end
        end
        return true
    end

    -- lambda for checking whether the values of two binary variables are
    -- complementary in all feasible solutions
    local function complementaryVars(numSolutions, index1, index2)
        for sol = 0, numSolutions - 1 do
            if solutions[index1][sol] ~= 1 - solutions[index2][sol] then return false end
        end
        return true
    end

    local function handleInfeasibility(infeasible)
        if infeasible then return Result.kPrimalInfeasible end
        return Result.kOk
    end

    -- returns numWorstCaseBounds
    local function removeWorstCaseBounds(pos, numWorstCaseBounds)
        worstCaseLowerBound[worstCaseBounds[pos]] = kHighsInf
        worstCaseUpperBound[worstCaseBounds[pos]] = -kHighsInf
        worstCaseBounds[pos] = worstCaseBounds[numWorstCaseBounds - 1]
        worstCaseBounds[numWorstCaseBounds - 1] = 0
        return numWorstCaseBounds - 1
    end

    local function updateWorstCaseBounds(col)
        -- update worst-case bounds
        worstCaseLowerBound[col] = H.stdmin(worstCaseLowerBound[col], domain.col_lower_[col])
        worstCaseUpperBound[col] = H.stdmax(worstCaseUpperBound[col], domain.col_upper_[col])
        -- check if worst-case bounds are not tighter than global bounds
        return worstCaseLowerBound[col] <= col_lower[col] and worstCaseUpperBound[col] >= col_upper[col]
    end

    -- returns numSolutions, numWorstCaseBounds, minNumActiveCols, maxNumActiveCols
    local function handleSolution(numVars, numSolutions, numWorstCaseBounds, minNumActiveCols, maxNumActiveCols)
        -- propagate
        domain:propagate()
        if domain:infeasible() then return numSolutions, numWorstCaseBounds, minNumActiveCols, maxNumActiveCols end
        -- handling of worst-case bounds
        if numSolutions == 0 then
            -- initialize
            local changedCols = domain:getChangedCols()
            for k = 0, changedCols.n - 1 do
                local col = changedCols[k]
                worstCaseBounds[numWorstCaseBounds] = col
                numWorstCaseBounds = numWorstCaseBounds + 1
                updateWorstCaseBounds(col)
            end
        else
            local i = 0
            while i < numWorstCaseBounds do
                local col = worstCaseBounds[i]
                if not domain:isChangedCol(col) then
                    -- no bound changes for this variable -> reset worst-case
                    -- bounds and remove variable
                    numWorstCaseBounds = removeWorstCaseBounds(i, numWorstCaseBounds)
                else
                    -- update worst-case bounds
                    if updateWorstCaseBounds(col) then
                        numWorstCaseBounds = removeWorstCaseBounds(i, numWorstCaseBounds)
                    else
                        i = i + 1
                    end
                end
            end
        end
        -- store solution and compute minimum and maximum number of active
        -- variables (i.e. those having solution value of 1)
        local numActiveCols = 0
        for i = 0, numVars - 1 do
            local solValue = domain.col_lower_[vars[i]] == 0.0 and 0 or 1
            solutions[i][numSolutions] = solValue
            if solValue ~= 0 then numActiveCols = numActiveCols + 1 end
        end
        minNumActiveCols = math_min(minNumActiveCols, numActiveCols)
        maxNumActiveCols = math_max(maxNumActiveCols, numActiveCols)
        numSolutions = numSolutions + 1
        return numSolutions, numWorstCaseBounds, minNumActiveCols, maxNumActiveCols
    end

    -- loop over candidate rows
    local numCliquesFound = 0
    local numFails = 0
    for r = 0, rows.n - 1 do
        -- get row index
        local row = rows[r].row
        -- skip redundant rows
        if not domain:isRedundantRow(row) then
            -- check row
            local ok, numVars = getBinaryRow(row, vars)
            if ok then
                -- main loop
                local numBranches = -1
                local numWorstCaseBounds = 0
                local numSolutions = 0
                local minNumActiveCols = numVars
                local maxNumActiveCols = 0
                while true do
                    local backtrack = domain:infeasible()
                    if not backtrack then
                        backtrack = findBranchVar(numVars) < 0
                        if backtrack then
                            numSolutions, numWorstCaseBounds, minNumActiveCols, maxNumActiveCols = handleSolution(
                                numVars, numSolutions, numWorstCaseBounds, minNumActiveCols, maxNumActiveCols)
                        end
                    end
                    -- branch or backtrack
                    if not backtrack then
                        numBranches = doBranch(numVars, numBranches)
                    else
                        local more
                        more, numBranches = doBacktrack(numBranches)
                        if not more then break end
                    end
                end

                -- no solutions -> infeasible
                result = handleInfeasibility(numSolutions == 0)
                if result ~= Result.kOk then return result end

                -- store current number of bound changes etc.
                local oldNumChangedCols = domain:getChangedCols().n
                local oldNumCliques = cliquetable:numCliques()
                local oldNumSubstitutions = cliquetable:getSubstitutions().n

                -- check if all variables form a clique
                if maxNumActiveCols == 1 or minNumActiveCols == numVars - 1 then
                    numCliquesFound = numCliquesFound + 1
                    local clique = H.vecNew(numVars, 0)
                    for i = 0, numVars - 1 do
                        clique[i] = CliqueVar.new(vars[i], maxNumActiveCols == 1 and 1 or 0)
                    end
                    cliquetable:addClique(mipsolver, clique, numVars, minNumActiveCols == maxNumActiveCols)
                    result = handleInfeasibility(domain:infeasible())
                    if result ~= Result.kOk then return result end
                end

                -- analyse worst-case bounds
                for i = 0, numWorstCaseBounds - 1 do
                    local col = worstCaseBounds[i]
                    if worstCaseLowerBound[col] > domain.col_lower_[col] then
                        -- tighten lower bound
                        domain:changeBound(HighsBoundType.kLower, col, worstCaseLowerBound[col],
                            H.HighsDomain.Reason.unspecified())
                        result = handleInfeasibility(domain:infeasible())
                        if result ~= Result.kOk then return result end
                    end
                    if worstCaseUpperBound[col] < domain.col_upper_[col] then
                        -- tighten upper bound
                        domain:changeBound(HighsBoundType.kUpper, col, worstCaseUpperBound[col],
                            H.HighsDomain.Reason.unspecified())
                        result = handleInfeasibility(domain:infeasible())
                        if result ~= Result.kOk then return result end
                    end
                    -- clean up
                    worstCaseLowerBound[col] = kHighsInf
                    worstCaseUpperBound[col] = -kHighsInf
                    worstCaseBounds[i] = 0
                end

                for i = 0, numVars - 2 do
                    -- get column index
                    local col = vars[i]
                    for ii = i + 1, numVars - 1 do
                        -- get column index
                        local col2 = vars[ii]
                        -- check if two binary variables take identical or complementary
                        -- values in all feasible solutions
                        if identicalVars(numSolutions, i, ii) then
                            -- add clique (1 - x_1) + x_2 = 1 to clique table
                            numCliquesFound = numCliquesFound + 1
                            local clique = H.vec(CliqueVar.new(col, 0), CliqueVar.new(col2, 1))
                            cliquetable:addClique(mipsolver, clique, 2, true)
                            result = handleInfeasibility(domain:infeasible())
                            if result ~= Result.kOk then return result end
                        elseif complementaryVars(numSolutions, i, ii) then
                            -- add clique (1 - x_1) + (1 - x_2) = 1 to clique table
                            numCliquesFound = numCliquesFound + 1
                            local clique = H.vec(CliqueVar.new(col, 0), CliqueVar.new(col2, 0))
                            cliquetable:addClique(mipsolver, clique, 2, true)
                            result = handleInfeasibility(domain:infeasible())
                            if result ~= Result.kOk then return result end
                        end
                    end
                end

                -- update bounds
                local changedCols = domain:getChangedCols()
                local numChangedCols = changedCols.n
                for k = 0, changedCols.n - 1 do
                    local col = changedCols[k]
                    col_lower[col] = domain.col_lower_[col]
                    col_upper[col] = domain.col_upper_[col]
                end

                -- clear changed cols
                domain:clearChangedCols()

                -- check if solution enumeration failed
                if numChangedCols ~= oldNumChangedCols or cliquetable:numCliques() ~= oldNumCliques or
                    cliquetable:getSubstitutions().n ~= oldNumSubstitutions then
                    numFails = 0
                else
                    numFails = numFails + 1
                    if numFails > maxNumFails then break end
                end
            end
        end
    end

    -- finalise probing
    local numVarsFixed = 0
    local numBndsTightened = 0
    local numVarsSubstituted = 0
    local liftedNonzeros = 0
    result, numVarsFixed, numBndsTightened, numVarsSubstituted, liftedNonzeros = self:finaliseProbing(postsolve_stack,
        firstCall, numVarsFixed, numBndsTightened, numVarsSubstituted, liftedNonzeros)
    if result ~= Result.kOk then return result end

    -- (the "Enumeration presolve: ..." dev log line is dropped)

    return self:checkLimits(postsolve_stack)
end

function HPresolve:enumerateSolutions(postsolve_stack)
    -- enumerate all solutions for pure binary constraints with a small number of
    -- variables
    -- (HighsProfilingScope clock(*mipsolver->profiling_, kMipClockEnumerationPresolve): dropped)
    local probingFlag = H.PresolveProbingScope.new(self.mipsolver.mipdata_.cliquetable)
    local result = enumerateSolutions(self, postsolve_stack)
    probingFlag:close()
    return result
end
