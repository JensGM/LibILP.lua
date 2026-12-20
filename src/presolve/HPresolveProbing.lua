-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveProbing.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- computeProbingScore(col) returns the two members of the std::pair.
-- The profiling scope is dropped; the time limit and the probing log read
-- this->timer, the field `timer` that HPresolve:setInputMip sets (without one
-- the clock reads 0).
-- The PresolveProbingScope is closed on every exit. The binaries and the
-- lifting table are sorted stably where HiGHS uses pdqsort (both orders are
-- total). liftingOpportunities, a std::unordered_map, is walked in increasing
-- row order, where HiGHS walks it in the order of its hash table.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveProbing.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs, math_max, math_min, math_floor = math.abs, math.max, math.min, math.floor
local vec, vecPush = H.vec, H.vecPush

-- std::pair<int64_t, HighsInt> computeProbingScore(HighsInt col) const
function HPresolve:computeProbingScore(col)
    local cliquetable = self.mipsolver.mipdata_.cliquetable
    local implicsUp = cliquetable:getNumImplications(col, 1)
    local implicsDown = cliquetable:getNumImplications(col, 0)
    return math_floor(math_min(5000, implicsUp * implicsDown) / (1 + self.numProbes[col])),
        math_min(100, implicsUp + implicsDown)
end

local function runProbing(self, postsolve_stack)
    local model = self.model
    local options = self.options
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local colDeleted, colsize = self.colDeleted, self.colsize
    local result

    self.probingEarlyAbort = false

    local oldNumProbed = self.numProbed

    -- prepare probing
    local firstCall = false
    result, firstCall = self:prepareProbing(postsolve_stack, firstCall)
    if result ~= Result.kOk then return result end

    local domain = mipdata:getDomain()
    local cliquetable = mipdata.cliquetable
    local implications = mipdata.implications

    -- store binary variables in vector with their number of implications on
    -- other binaries: std::tuple<int64_t, HighsInt, HighsInt, HighsInt> as { [1] .. [4] }
    local binaries = vec()

    if not cliquetable:isFull() then
        local random = H.HighsRandom.new(options.random_seed)
        for i = 0, model.num_col_ - 1 do
            if domain:isBinary(i) then
                local first, second = self:computeProbingScore(i)
                vecPush(binaries, { -first, -second, random:integer(), i })
            end
        end
    end
    if binaries.n ~= 0 then
        -- sort variables with many implications on other binaries first
        H.HPresolveSort(binaries, 0, binaries.n, function(a, b)
            for k = 1, 4 do
                if a[k] ~= b[k] then return a[k] < b[k] end
            end
            return false
        end)

        local numChangedCols = 0
        while domain:getChangedCols().n ~= numChangedCols do
            local c = domain:getChangedCols()[numChangedCols]
            numChangedCols = numChangedCols + 1
            if domain:isFixed(c) then self.probingNumDelCol = self.probingNumDelCol + 1 end
        end

        local numCliquesStart = cliquetable:numCliques()
        local numImplicsStart = implications:getNumImplications()
        local numDelStart = self.probingNumDelCol

        local function calcNumDel()
            return self.probingNumDelCol - numDelStart + implications.substitutions.n +
                cliquetable:getSubstitutions().n
        end

        local numDel = calcNumDel()

        local splayContingent = cliquetable.numNeighbourhoodQueries +
            math_max(mipsolver.submip and 0 or 100000, 10 * self:numNonzeros())
        local numFail = 0

        -- lambda to check if model has enough continuous variables to perform
        -- lifting for probing
        local function modelHasPercentageContVars(percentage)
            local num_cols, num_cont_cols = 0, 0
            for col = 0, colsize.n - 1 do
                if not colDeleted[col] then
                    num_cols = num_cols + 1
                    if model.integrality_[col] == HighsVarType.kContinuous then num_cont_cols = num_cont_cols + 1 end
                end
            end
            return 100 * num_cont_cols >= percentage * num_cols
        end

        -- collect up to 10 lifting opportunities per row
        local maxNumLiftOpps = math_max(100000, 10 * model.num_row_)

        -- only search for lifting opportunities if at least 2 percent of the
        -- variables in the problem are continuous
        local numLiftOpps = 0
        if mipsolver.options_mip_.mip_lifting_for_probing ~= -1 and modelHasPercentageContVars(2) then
            -- store lifting opportunities
            implications.storeLiftingOpportunity = function(row, col, val, coef)
                if coef == 0.0 then return end
                -- find lifting opportunities for row
                local htree = self.liftingOpportunities[row]
                if htree == nil then
                    htree = H.HighsHashTree.new()
                    self.liftingOpportunities[row] = htree
                end
                -- add element
                htree:insert_or_get({ first = col, second = val }, coef)
                numLiftOpps = numLiftOpps + 1
            end
        end

        -- Set up logging for probing
        local silent = self:silentLog()
        local iBin = -1
        local iBin_probed = -1
        local num_binary = binaries.n
        local timer = self.timer
        local tt = timer ~= nil and timer:read() or 0
        local tt0 = tt
        local log_tt = tt0
        local log_iBin_probed = iBin_probed
        local function probingLog()
            if silent or options.timeless_log then return end
            -- Ensure that enough time has elapsed, and at least on binary
            -- has been probed
            local log_tt_interval = 5.0
            if tt > log_tt + log_tt_interval and iBin_probed > log_iBin_probed then
                -- Get the average rate from the start of probing
                local rate0 = (tt - tt0) / iBin_probed
                -- Get the average rate since last logging
                local dl_iBin_probed = iBin_probed - log_iBin_probed
                local rate1 = (tt - log_tt) / dl_iBin_probed
                -- Assess the time for probing based on the greater rate
                local rate = H.stdmax(rate0, rate1)
                local rate_str = " (rate " .. H.highsTimeToString(1e3 * rate) .. "/ms"
                local expected_probing_finish_time = tt + rate * (num_binary - iBin_probed)
                local expected_probing_finish_time_str = " => expected probing finish time " ..
                    H.highsTimeSecondToString(expected_probing_finish_time) .. ")"
                local time_str = H.highsTimeSecondToString(tt)
                H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
                    "   Considered %d / %d binaries; %d probed %s%s %s\n", iBin, num_binary, iBin_probed,
                    rate_str, expected_probing_finish_time_str, time_str)
                log_tt = tt
                log_iBin_probed = iBin_probed
            end
        end

        local dualFixProbingEnabled = self.allow_rule_[H.kPresolveRuleDualFixProbing] and not mipsolver.submip
        if dualFixProbingEnabled then domain:getDualFixProbingPropagation():recomputeLocks() end

        for b = 0, binaries.n - 1 do
            local binvar = binaries[b]
            -- Count the binaries considered
            iBin = iBin + 1

            local i = binvar[4]
            if cliquetable:getSubstitution(i) == nil and domain:isBinary(i) then
                -- (`continue` in the C++ for the other case)
                -- Count the binaries probed
                iBin_probed = iBin_probed + 1

                -- Check for timeout (no timer: the clock reads 0)
                tt = timer ~= nil and timer:read() or 0
                if tt > options.time_limit then
                    H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
                        "Time limit reached in probing: consider not using probing by setting option " ..
                        "presolve_rule_off to 2^%-d = %d\n", H.kPresolveRuleProbing, 2 ^ H.kPresolveRuleProbing)
                    return Result.kStopped
                end

                -- Possibly log probing
                probingLog()

                local tightenLimits = (self.numProbed - oldNumProbed) >= 2500

                -- when a large percentage of columns have been deleted, stop this round
                -- of probing
                -- if (numDel > std::max(model->num_col_ * 0.2, 1000.)) break;
                if not tightenLimits then
                    self.probingEarlyAbort = numDel > math_max(1000, math_floor((model.num_row_ + model.num_col_) / 20))
                else
                    self.probingEarlyAbort = numDel > math_min(1000, math_floor((model.num_row_ + model.num_col_) / 20))
                end
                if self.probingEarlyAbort then break end

                -- break in case of too many new implications to not spent ages in
                -- probing
                if cliquetable:isFull() or
                    cliquetable:numCliques() - numCliquesStart > math_max(1000000, 2 * self:numNonzeros()) or
                    implications:getNumImplications() - numImplicsStart > math_max(1000000, 2 * self:numNonzeros()) then
                    break
                end

                if cliquetable.numNeighbourhoodQueries > splayContingent then break end

                if self.probingContingent - self.numProbed < 0 then break end

                local numBoundChgs = 0
                local numNewCliques = -cliquetable:numCliques()
                domain:setDualFixProbingActive(dualFixProbingEnabled)
                local probing_result
                probing_result, numBoundChgs = implications:runProbing(i, numBoundChgs)
                domain:setDualFixProbingActive(false)
                if probing_result then
                    self.probingContingent = self.probingContingent + numBoundChgs
                    numNewCliques = numNewCliques + cliquetable:numCliques()
                    numNewCliques = math_max(numNewCliques, 0)
                    while domain:getChangedCols().n ~= numChangedCols do
                        local c = domain:getChangedCols()[numChangedCols]
                        numChangedCols = numChangedCols + 1
                        if domain:isFixed(c) then self.probingNumDelCol = self.probingNumDelCol + 1 end
                    end
                    local newNumDel = calcNumDel()

                    if newNumDel > numDel then
                        self.probingContingent = self.probingContingent + numDel
                        if not mipsolver.submip then
                            splayContingent = splayContingent + 100 * (newNumDel + numDelStart)
                            splayContingent = splayContingent + 1000 * numNewCliques
                        end
                        numDel = newNumDel
                        numFail = 0
                    elseif mipsolver.submip or numNewCliques == 0 then
                        splayContingent = splayContingent - (tightenLimits and 250 or 100) * numFail
                        numFail = numFail + 1
                    else
                        splayContingent = splayContingent + 1000 * numNewCliques
                        numFail = 0
                    end

                    self.numProbed = self.numProbed + 1
                    self.numProbes[i] = self.numProbes[i] + 1

                    -- Stop collecting lifting opportunities if maximum is reached
                    if numLiftOpps >= maxNumLiftOpps then implications.storeLiftingOpportunity = nil end

                    if domain:infeasible() then return Result.kPrimalInfeasible end
                end
            end
        end

        -- finalise probing
        local numVarsFixed = 0
        local numBndsTightened = 0
        local numVarsSubstituted = 0
        local liftedNonzeros = 0
        result, numVarsFixed, numBndsTightened, numVarsSubstituted, liftedNonzeros = self:finaliseProbing(
            postsolve_stack, firstCall, numVarsFixed, numBndsTightened, numVarsSubstituted, liftedNonzeros)
        if result ~= Result.kOk then return result end

        self.probingNumDelCol = self.probingNumDelCol + numVarsSubstituted

        -- (the "%d probing evaluations: ..." dev log line is dropped)

        -- lifting for probing
        if mipsolver.options_mip_.mip_lifting_for_probing ~= -1 then
            -- only perform lifting if probing did not modify the problem so far
            if self.numDeletedRows == 0 and self.numDeletedCols == 0 and liftedNonzeros == 0 then
                result = self:liftingForProbing(postsolve_stack)
                if result ~= Result.kOk then return result end
            end
            -- clear lifting opportunities
            for k in pairs(self.liftingOpportunities) do self.liftingOpportunities[k] = nil end
            implications.storeLiftingOpportunity = nil
        end
    end

    return self:checkLimits(postsolve_stack)
end

function HPresolve:runProbing(postsolve_stack)
    -- (HighsProfilingScope clock(*mipsolver->profiling_, kMipClockProbingPresolve): dropped)
    -- The C++ makes the scope after resetting probingEarlyAbort and reading
    -- numProbed, which the clique table's flag does not affect.
    local probingFlag = H.PresolveProbingScope.new(self.mipsolver.mipdata_.cliquetable)
    local result = runProbing(self, postsolve_stack)
    probingFlag:close()
    return result
end

function HPresolve:liftingForProbing(postsolve_stack)
    -- this method implements lifting for probing as described by Achterberg et
    -- al. (2019) Presolve Reductions in Mixed Integer Programming. INFORMS
    -- Journal on Computing 32(2):473-506.
    local model = self.model
    local mipsolver = self.mipsolver
    local cliquetable = mipsolver.mipdata_.cliquetable
    local domain = mipsolver.mipdata_:getDomain()
    local Avalue = self.Avalue
    local rowDeleted, colDeleted = self.rowDeleted, self.colDeleted
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    local result

    -- collect best lifting opportunity for each row in a vector
    -- liftingvar: { first = <CliqueVar>, second = <coefficient> }
    -- liftingdata: std::tuple<HighsInt, std::vector<liftingvar>, double, HighsInt> as { [1] .. [4] }
    local liftingtable = vec()

    -- remember overall best score
    local bestscoretotal = -kHighsInf

    -- is lifting allowed to add non-zeros?
    local fillallowed = mipsolver.options_mip_.mip_lifting_for_probing > 0

    -- store clique variables and coefficients in a map, ordered by (col, val):
    -- the key 2 * col + val, the value { first = coef, second = pos }
    local coefficients = {}
    local coefficientCount = 0
    local function coefficientsClear()
        coefficients = {}
        coefficientCount = 0
    end

    -- consider lifting opportunities (in increasing row order)
    local liftingRows = {}
    for row in pairs(self.liftingOpportunities) do liftingRows[#liftingRows + 1] = row end
    table.sort(liftingRows)

    local numrowsremoved = 0
    for e = 1, #liftingRows do
        -- get row index and skip deleted rows
        local row = liftingRows[e]
        if not rowDeleted[row] then
            -- (`continue` in the C++ is a break out of this repeat ... until true block)
            repeat
                -- do not add non-zeros to dense rows
                local dense = self.rowsize[row] > math_max(1000, math_floor((model.num_col_ - self.numDeletedCols) / 20))

                -- iterate over elements in hash tree
                local htree = self.liftingOpportunities[row]
                local isredundant = false
                htree:for_each(function(data, coef)
                    local col = data.first
                    local val = data.second
                    local pos = self:findNonzero(row, col)
                    isredundant = isredundant or htree:contains({ first = col, second = 1 - val })
                    if not dense and (fillallowed or pos ~= -1) and not colDeleted[col] and not domain:isFixed(col) then
                        local key = 2 * col + val
                        if coefficients[key] == nil then coefficientCount = coefficientCount + 1 end
                        coefficients[key] = { first = coef, second = pos }
                    end
                end)

                -- remove redundant rows
                if isredundant then
                    numrowsremoved = numrowsremoved + 1
                    postsolve_stack:redundantRow(row)
                    self:removeRow(row)
                    coefficientsClear()
                    result = self:checkLimits(postsolve_stack)
                    if result ~= Result.kOk then return result end
                    break
                end

                -- skip rows with empty coefficient map
                if coefficientCount == 0 then break end

                -- vector to hold best clique
                local bestclique = vec()
                local bestscore = -kHighsInf
                local bestnfill = 0

                -- lambda for computing coefficient difference
                local function computeCoeffDiff(newvalue, nzpos)
                    return math_abs(newvalue - (nzpos == -1 and 0 or Avalue[nzpos]))
                end

                -- store candidates in a vector (in the order of the map)
                local keys = {}
                for key in pairs(coefficients) do keys[#keys + 1] = key end
                table.sort(keys)
                local candidates = vec()
                for k = 1, #keys do
                    local key = keys[k]
                    local elm = coefficients[key]
                    local cliquevar = CliqueVar.new(math_floor(key / 2), key % 2)
                    vecPush(candidates, cliquevar)
                    -- initialize best clique
                    local score = computeCoeffDiff(elm.first, elm.second)
                    if score > bestscore then
                        bestscore = score
                        bestnfill = elm.second == -1 and 1 or 0
                        bestclique = vec({ first = cliquevar, second = elm.first })
                    end
                end

                if candidates.n > 1 then
                    -- compute cliques
                    local cliques = cliquetable:computeMaximalCliques(candidates, self.primal_feastol)

                    -- identify clique with highest score
                    for c = 0, cliques.n - 1 do
                        local clique = cliques[c]
                        local score = HighsCDouble.new(0)
                        local nfill = 0
                        for v = 0, clique.n - 1 do
                            local cliquevar = clique[v]
                            -- coefficients[cliquevar] (operator[]: made if it is not there)
                            local key = 2 * cliquevar.col + cliquevar.val
                            if coefficients[key] == nil then
                                coefficients[key] = { first = 0.0, second = 0 }
                                coefficientCount = coefficientCount + 1
                            end
                            score:add(computeCoeffDiff(coefficients[key].first, coefficients[key].second))
                            if coefficients[key].second == -1 then nfill = nfill + 1 end
                        end
                        if score:gt(bestscore) then
                            bestscore = score:double()
                            bestnfill = nfill
                            bestclique = vec()
                            for v = 0, clique.n - 1 do
                                local cliquevar = clique[v]
                                vecPush(bestclique, {
                                    first = cliquevar,
                                    second = coefficients[2 * cliquevar.col + cliquevar.val].first,
                                })
                            end
                        end
                    end
                end

                -- store best clique
                vecPush(liftingtable, { row, bestclique, bestscore, bestnfill })
                bestscoretotal = math_max(bestscoretotal, bestscore)
                coefficientsClear()
            until true
        end
    end

    -- lambda for computing score
    local function computeOverallScore(score, numelms, numfillin)
        local weight = 0.5
        return weight * (score / bestscoretotal) + (1 - weight) * (numelms - numfillin) / numelms
    end

    -- sort according to score
    H.HPresolveSort(liftingtable, 0, liftingtable.n, function(opp1, opp2)
        local score1 = computeOverallScore(opp1[3], opp1[2].n, opp1[4])
        local score2 = computeOverallScore(opp2[3], opp2[2].n, opp2[4])
        if score1 == score2 then return opp1[1] < opp2[1] end
        return score1 > score2
    end)

    -- perform actual lifting
    local nfill = 0
    local nmod = 0
    local numrowsmodified = 0
    local maxnfill = math_max(10 * liftingtable.n, math_floor(self:numNonzeros() / 100))
    for l = 0, liftingtable.n - 1 do
        local lifting = liftingtable[l]
        -- get clique
        local row = lifting[1]
        local bestclique = lifting[2]

        -- check against max. fill-in
        local newfill = lifting[4]
        if nfill + newfill > maxnfill then break end
        nfill = nfill + newfill
        nmod = nmod + bestclique.n - newfill

        -- update matrix
        local update = HighsCDouble.new(0.0)
        for k = 0, bestclique.n - 1 do
            local elm = bestclique[k]
            -- get data
            local cliquevar = elm.first
            local coeff = elm.second
            -- add non-zero to matrix
            self:addToMatrix(row, cliquevar.col, coeff)
            -- compute term to update left-hand / right-hand side
            if cliquevar.val == 0 then update:add(coeff) end
        end

        -- update left-hand / right-hand sides
        numrowsmodified = numrowsmodified + 1
        self:addToRowLower(row, update)
        self:addToRowUpper(row, update)
    end

    -- (the "Lifting for probing removed ..." dev log line is dropped)
    local _ = numrowsremoved + numrowsmodified + nmod

    return Result.kOk
end
