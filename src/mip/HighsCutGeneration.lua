-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsCutGeneration.cpp and HighsCutGeneration.h, HiGHS 1.16.0. MIT licence.
--
-- Generates cuts from single row relaxations: lifted knapsack covers, lifted
-- mixed-binary and mixed-integer covers, and complemented MIR cuts.
--
-- How the C++ is carried over:
--   * The members `vals` and `inds` are pointers to the data of a vector in
--     C++: here they hold the vector itself (self.vals = vals_). Where the C++
--     swaps two vectors and one of them is the caller's, their contents are
--     swapped, so that the caller's table is the one that holds the result.
--   * `rhs`, `coverweight` and `lambda` are HighsCDouble; an assignment makes
--     a new one, as the C++ copies the value.
--   * generateCut, generateConflict and finalizeAndAddCut return the result
--     and the new rhs (the double& of the C++). The private methods with
--     reference parameters return them after their result:
--     preprocessBaseInequality() returns ok, hasUnboundedInts, hasGeneralInts, hasContinuous;
--     updateViolationAndNorm(index, aj, violation, norm) returns violation, norm.
--   * globaldom:tightenCoefficients(inds, vals, len, rhs) is read as returning
--     the new rhs (a double& in C++); cutpool:addCut(...) returns the cut's index.
--   * pdqsort and pdqsort_branchless are H.pdqsort and H.pdqsort_branchless,
--     std::partial_sort is H.std_partial_sort (libstdc++'s algorithm), and
--     std::partition is libstdc++'s algorithm, so that ties are ordered as in
--     HiGHS. The checks of HighsDebugSol are left out, as in a
--     HiGHS built without HIGHS_DEBUGSOL; so is the check of the efficacy
--     that HiGHS makes only in a debug build.
local H = LibILP.highs

local vec, vecPush, vecClear, vecResize = H.vec, H.vecPush, H.vecClear, H.vecResize
local HighsCDouble = H.HighsCDouble
local pairAdd, pairAddNum, pairSubNum, pairTimesNum, pairPlusNum, pairMinusNum, pairNumMinus, pairDivNum =
    HighsCDouble.pairAdd, HighsCDouble.pairAddNum, HighsCDouble.pairSubNum, HighsCDouble.pairTimesNum,
    HighsCDouble.pairPlusNum, HighsCDouble.pairMinusNum, HighsCDouble.pairNumMinus, HighsCDouble.pairDivNum
local pairPlus, pairMinus, pairTimes, pairDiv, pairSub =
    HighsCDouble.pairPlus, HighsCDouble.pairMinus, HighsCDouble.pairTimes, HighsCDouble.pairDiv, HighsCDouble.pairSub
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local kHighsTiny = H.kHighsTiny
local kHighsInvMacheps = H.kHighsInvMacheps
local math_floor, math_abs, math_max, math_min, math_sqrt = math.floor, math.abs, math.max, math.min, math.sqrt
local stdmax, stdmin = H.stdmax, H.stdmin
local math_ldexp, math_frexp, math_ceil = math.ldexp, math.frexp, math.ceil

-- pdqsort(v.begin() + first, v.begin() + last, comp): HiGHS's own pdqsort
-- (extern/pdqsort), so that ties end in the order they end in in HiGHS
local function sortRange(v, first, last, comp) H.pdqsort(v, first, last, comp) end

-- std::partition(v.begin() + first, v.begin() + last, pred): the position returned
local function partition(v, first, last, pred)
    while true do
        while true do
            if first == last then
                return first
            elseif pred(v[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then
                return first
            elseif not pred(v[last]) then
                last = last - 1
            else
                break
            end
        end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

-- v.erase(v.begin() + pos)
local function eraseAt(v, pos)
    for i = pos, v.n - 2 do v[i] = v[i + 1] end
    v[v.n - 1] = nil
    v.n = v.n - 1
end

-- a.swap(b) for vectors: the contents change places, the tables stay
local function swapContents(a, b)
    local n = math_max(a.n, b.n)
    for i = 0, n - 1 do a[i], b[i] = b[i], a[i] end
    a.n, b.n = b.n, a.n
end

-- a = b for vectors (a copy into a)
local function assignVec(a, b, count)
    count = count or b.n
    for i = 0, count - 1 do a[i] = b[i] end
    a.n = count
end

-- (int64_t)x: towards zero
local function trunc(x)
    if x >= 0 then return math_floor(x) end
    return -math_floor(-x)
end

-- static double fast_floor(double x) { return (int64_t)x - (x < (int64_t)x); }
local function fast_floor(x)
    local t = trunc(x)
    if x < t then return t - 1 end
    return t
end

local u64lt = H.u64.lt

local HighsCutGeneration = {}
HighsCutGeneration.__index = HighsCutGeneration
H.HighsCutGeneration = HighsCutGeneration

function HighsCutGeneration.new(lpRelaxation, cutpool)
    local mipsolver = lpRelaxation:getMipSolver()
    local self = setmetatable({
        lpRelaxation = lpRelaxation,
        cutpool = cutpool,
        randgen = H.HighsRandom.new(mipsolver.options_mip_.random_seed + lpRelaxation:getNumLpIterations() +
            cutpool:getNumCuts()),
        cover = vec(),
        coverweight = HighsCDouble.new(0.0),
        lambda = HighsCDouble.new(0.0),
        upper = vec(),
        solval = vec(),
        complementation = vec(),
        isintegral = vec(),
        feastol = mipsolver.mipdata_.feastol,
        epsilon = mipsolver.mipdata_.epsilon,
        vals = nil,
        inds = nil,
        rhs = HighsCDouble.new(0.0),
        integralSupport = false,
        integralCoefficients = false,
        rowlen = 0,
        initialScale = 0.0,
        integerinds = vec(),
        deltas = vec(),
        tmpVals = vec(),
        tmpInds = vec(),
        tmpComplementation = vec(),
        tmpSolval = vec(),
    }, HighsCutGeneration)
    return self
end

function HighsCutGeneration:determineCover(lpSol)
    if lpSol == nil then lpSol = true end
    local feastol = self.feastol
    if self.rhs:le(10 * feastol) then return false end

    local cover, isintegral, solval, upper = self.cover, self.isintegral, self.solval, self.upper
    local vals, inds = self.vals, self.inds
    local rowlen = self.rowlen
    vecClear(cover)

    for j = 0, rowlen - 1 do
        if isintegral[j] and not (lpSol and solval[j] <= feastol) then vecPush(cover, j) end
    end

    local maxCoverSize = cover.n
    local coversize = 0
    local r = self.randgen:integer()
    self.coverweight = HighsCDouble.new(0.0)
    local coverweight = self.coverweight
    local hash = H.HighsHashHelpers.hash
    -- HighsHashHelpers::hash(std::make_pair(inds[a], r)) > HighsHashHelpers::hash(std::make_pair(inds[b], r))
    local function hashGreater(a, b)
        local ahi, alo = hash({ first = inds[a], second = r })
        local bhi, blo = hash({ first = inds[b], second = r })
        return u64lt(bhi, blo, ahi, alo)
    end
    if lpSol then
        -- take all variables that sit at their upper bound always into the cover
        coversize = partition(cover, 0, cover.n, function(j) return solval[j] >= upper[j] - feastol end)

        for i = 0, coversize - 1 do
            local j = cover[i]

            coverweight:add(vals[j] * upper[j])
        end

        -- sort the remaining variables by the contribution to the rows activity in
        -- the current solution
        sortRange(cover, coversize, maxCoverSize, function(i, j)
            if upper[i] < 1.5 and upper[j] > 1.5 then return true end
            if upper[i] > 1.5 and upper[j] < 1.5 then return false end

            local contributionA = solval[i] * vals[i]
            local contributionB = solval[j] * vals[j]

            if contributionA > contributionB + feastol then return true end
            if contributionA < contributionB - feastol then return false end
            -- for equal contributions take the larger coefficients first
            -- because this makes some of the lifting functions more likely
            -- to generate a facet
            -- if the value is equal too, choose a random tiebreaker based
            -- on hashing the column index and the current number of pool
            -- cuts
            if math_abs(vals[i] - vals[j]) <= feastol then return hashGreater(i, j) end
            return vals[i] > vals[j]
        end)
    else
        -- the current solution
        local nodequeue = self.lpRelaxation:getMipSolver().mipdata_.nodequeue
        local complementation = self.complementation

        sortRange(cover, coversize, maxCoverSize, function(i, j)
            if solval[i] > feastol and solval[j] <= feastol then return true end
            if solval[i] <= feastol and solval[j] > feastol then return false end

            local numNodesA
            local numNodesB

            if complementation[i] then
                numNodesA = nodequeue:numNodesDown(inds[i])
            else
                numNodesA = nodequeue:numNodesUp(inds[i])
            end

            if complementation[j] then
                numNodesB = nodequeue:numNodesDown(inds[j])
            else
                numNodesB = nodequeue:numNodesUp(inds[j])
            end

            if numNodesA > numNodesB then return true end
            if numNodesA < numNodesB then return false end

            return hashGreater(i, j)
        end)
    end

    local minlambda = stdmax(10 * feastol, feastol * math_abs(self.rhs:double()))

    while coversize ~= maxCoverSize do
        local lambda = (coverweight - self.rhs):double()
        if lambda > minlambda then break end

        local j = cover[coversize]
        coverweight:add(vals[j] * upper[j])
        coversize = coversize + 1
    end
    if coversize == 0 then return false end

    coverweight:renormalize()
    self.lambda = coverweight - self.rhs

    if self.lambda:le(minlambda) then return false end

    vecResize(cover, coversize)

    return true
end

function HighsCutGeneration:separateLiftedKnapsackCover()
    local cover, vals = self.cover, self.vals
    local feastol, epsilon = self.feastol, self.epsilon
    local rowlen = self.rowlen
    local coversize = cover.n

    local S = H.vecNew(coversize, 0.0)
    local coverflag = H.vecNew(rowlen, 0)
    H.pdqsort_branchless(cover, 0, cover.n, function(a, b) return vals[a] > vals[b] end)

    local abartmp = HighsCDouble.new(vals[cover[0]])
    local sigma = HighsCDouble.new(self.lambda)
    for i = 1, coversize - 1 do
        local delta = abartmp - vals[cover[i]]
        local kdelta = i * delta
        if kdelta:double() < sigma:double() then
            abartmp = HighsCDouble.new(vals[cover[i]])
            sigma:sub(kdelta)
        else
            abartmp:sub(sigma * (1.0 / i))
            sigma = HighsCDouble.new(0.0)
            break
        end
    end

    if sigma:double() > 0 then abartmp = HighsCDouble.new(self.rhs) / coversize end

    local abar = abartmp:double()

    local sum = HighsCDouble.new(0.0)
    local cplussize = 0
    for i = 0, coversize - 1 do
        sum:add(stdmin(abar, vals[cover[i]]))
        S[i] = sum:double()

        if vals[cover[i]] > abar + feastol then
            cplussize = cplussize + 1
            coverflag[cover[i]] = 1
        else
            coverflag[cover[i]] = -1
        end
    end
    local halfintegral = false

    -- define the lifting function
    local g = function(z)
        local hfrac = z / abar
        local coef = 0.0

        local h = math_floor(hfrac + 0.5)
        if h ~= 0 and math_abs(hfrac - h) * stdmax(1.0, abar) <= epsilon and h <= cplussize - 1 then
            halfintegral = true
            coef = 0.5
        end

        h = math_max(h - 1, 0)
        while h < coversize do
            if z <= S[h] + feastol then break end
            h = h + 1
        end

        return coef + h
    end

    self.rhs = HighsCDouble.new(coversize - 1)

    for i = 0, rowlen - 1 do
        if vals[i] ~= 0.0 then
            if coverflag[i] == -1 then
                vals[i] = 1
            else
                vals[i] = g(vals[i])
            end
        end
    end

    if halfintegral then
        self.rhs:mul(2)
        for i = 0, rowlen - 1 do vals[i] = vals[i] * 2 end
    end

    -- resulting cut is always integral
    self.integralSupport = true
    self.integralCoefficients = true
end

function HighsCutGeneration:separateLiftedMixedBinaryCover()
    -- initialize indicators
    self.integralSupport = false
    self.integralCoefficients = false

    local cover, vals, isintegral = self.cover, self.vals, self.isintegral
    local epsilon = self.epsilon
    local rowlen = self.rowlen
    local coversize = cover.n
    local S = H.vecNew(coversize, 0.0)
    local coverflag = H.vecNew(rowlen, false)

    if coversize == 0 then return false end

    for i = 0, coversize - 1 do coverflag[cover[i]] = true end

    H.pdqsort_branchless(cover, 0, cover.n, function(a, b) return vals[a] > vals[b] end)
    local sum = HighsCDouble.new(0)

    local lambda = self.lambda
    local p = coversize
    for i = 0, coversize - 1 do
        if (vals[cover[i]] - lambda):le(epsilon) then
            p = i
            break
        end
        sum:add(vals[cover[i]])
        S[i] = sum:double()
    end
    if p == 0 then return false end
    -- define the lifting function
    local phi = function(a)
        for i = 0, p - 1 do
            if a <= (S[i] - lambda):double() then return (i * lambda):double() end

            if a <= S[i] then return ((i + 1) * lambda + (HighsCDouble.new(a) - S[i])):double() end
        end

        return (p * lambda + (HighsCDouble.new(a) - S[p - 1])):double()
    end

    self.rhs = -lambda

    self.integralCoefficients = false
    self.integralSupport = true
    for i = 0, rowlen - 1 do
        if not isintegral[i] then
            if vals[i] < 0 then
                self.integralSupport = false
            else
                vals[i] = 0
            end
        elseif coverflag[i] then
            vals[i] = stdmin(vals[i], lambda:double())
            self.rhs:add(vals[i])
        else
            vals[i] = phi(vals[i])
        end
    end

    return true
end

function HighsCutGeneration:separateLiftedMixedIntegerCover()
    -- initialize indicators
    self.integralSupport = false
    self.integralCoefficients = false

    local cover, vals, isintegral, upper, solval = self.cover, self.vals, self.isintegral, self.upper, self.solval
    local feastol, epsilon = self.feastol, self.epsilon
    local rowlen = self.rowlen
    local lambda = self.lambda
    local coversize = cover.n

    local l = -1

    local coverflag = H.vecNew(rowlen, false)
    for c = 0, cover.n - 1 do coverflag[cover[c]] = true end

    local comp = function(a, b) return vals[a] > vals[b] end
    H.pdqsort_branchless(cover, 0, cover.n, comp)

    -- (the vectors of HighsCDouble a, u, m are held as pairs of number
    -- arrays ahi, alo and so on, with their sizes an and un (u and m always
    -- have the same size); none of their entries is handed out. So are the
    -- HighsCDouble locals below; the sums usum, msum are pairs too)
    local ahi, alo = {}, {}
    local uhi, ulo = {}, {}
    local mhi, mlo = {}, {}

    local ushi, uslo = 0.0, 0.0 -- usum = HighsCDouble.new(0.0)
    local mshi, mslo = 0.0, 0.0 -- msum = HighsCDouble.new(0.0)
    -- set up the partial sums of the upper bounds, and the contributions
    for c = 0, coversize - 1 do
        local i = cover[c]

        uhi[c], ulo[c] = ushi, uslo -- u.push_back(usum)
        mhi[c], mlo[c] = mshi, mslo -- m.push_back(msum)
        ahi[c], alo[c] = vals[i], 0.0 -- a.push_back(vals[i])
        local ub = upper[i]
        ushi, uslo = pairAddNum(ushi, uslo, ub) -- usum:add(ub)
        -- msum:add(ub * a[c]): ub * a[c] is times(a[c], ub)
        local th, tl = pairTimesNum(ahi[c], alo[c], ub)
        mshi, mslo = pairAdd(mshi, mslo, th, tl)
    end
    local an = coversize

    uhi[coversize], ulo[coversize] = ushi, uslo
    mhi[coversize], mlo[coversize] = mshi, mslo
    local un = coversize + 1

    -- determine which variable in the cover we want to create the MIR inequality
    -- from which we lift we try to select a variable to have the highest chance
    -- of satisfying the facet conditions for the superadditive lifting function
    -- gamma to be satisfied.
    local lpos = -1
    local bestlCplusend = -1
    local bestlVal = 0.0
    local bestlAtUpper = true

    local isIntegral = H.HighsIntegers.isIntegral
    for i = 0, coversize - 1 do
        local j = cover[i]
        local ub = upper[j]

        local atUpper = solval[j] >= ub - feastol
        if not (atUpper and not bestlAtUpper) then
            -- (the HighsCDouble locals of this loop as pairs: mju is a double)
            local mju = ub * vals[j]
            local muhi, mulo = pairNumMinus(mju, lambda.hi, lambda.lo) -- mu = mju - lambda

            if not (muhi + mulo <= 10 * feastol) and not (math_abs(vals[j]) < 1000 * feastol) then
                local dhi, dlo = pairDivNum(muhi, mulo, vals[j])
                local mudival = dhi + dlo -- (mu / vals[j]):double()
                if not isIntegral(mudival, feastol) then
                    local eta = math_ceil(mudival)

                    -- ulminusetaplusone = HighsCDouble.new(ub) - eta + 1.0
                    local uhi, ulo = pairMinusNum(ub, 0.0, eta)
                    uhi, ulo = pairPlusNum(uhi, ulo, 1.0)
                    -- cplusthreshold = ulminusetaplusone * vals[j]
                    local chi, clo = pairTimesNum(uhi, ulo, vals[j])

                    -- std::upper_bound(cover.begin(), cover.end(), double(cplusthreshold),
                    --                  [&](double cplusthreshold, HighsInt i) { return cplusthreshold > vals[i]; })
                    local threshold = chi + clo
                    local lo, len = 0, cover.n
                    while len > 0 do
                        local half = math_floor(len / 2)
                        local middle = lo + half
                        if threshold > vals[cover[middle]] then
                            len = half
                        else
                            lo = middle + 1
                            len = len - half - 1
                        end
                    end
                    local cplusend = lo

                    local mchi, mclo = mhi[cplusend], mlo[cplusend] -- mcplus = HighsCDouble.new(m[cplusend])
                    if i < cplusend then mchi, mclo = pairSubNum(mchi, mclo, mju) end -- mcplus:sub(mju)

                    -- jlVal = (mcplus + eta * vals[j]):double(), eta * vals[j] a double
                    local jhi, jlo = pairPlusNum(mchi, mclo, eta * vals[j])
                    local jlVal = jhi + jlo

                    if jlVal > bestlVal or (not atUpper and bestlAtUpper) then
                        lpos = i
                        bestlCplusend = cplusend
                        bestlVal = jlVal
                        bestlAtUpper = atUpper
                    end
                end
            end
        end
    end

    if lpos == -1 then return false end

    l = cover[lpos]
    local alhi, allo = vals[l], 0.0 -- al = HighsCDouble.new(vals[l])
    local upperl = upper[l]
    -- mlu = upperl * al: times(al, upperl)
    local mluhi, mlulo = pairTimesNum(alhi, allo, upperl)
    local lamhi, lamlo = lambda.hi, lambda.lo
    local muhi, mulo = pairMinus(mluhi, mlulo, lamhi, lamlo) -- mu = mlu - lambda

    -- a.resize(bestlCplusend), cover.resize(bestlCplusend), u and m .resize(bestlCplusend + 1)
    an = bestlCplusend
    vecResize(cover, bestlCplusend)
    un = bestlCplusend + 1

    if lpos < bestlCplusend then
        -- a.erase(a.begin() + lpos)
        for q = lpos, an - 2 do ahi[q], alo[q] = ahi[q + 1], alo[q + 1] end
        an = an - 1
        eraseAt(cover, lpos)
        -- u.erase(u.begin() + lpos + 1), m.erase(m.begin() + lpos + 1)
        for q = lpos + 1, un - 2 do
            uhi[q], ulo[q] = uhi[q + 1], ulo[q + 1]
            mhi[q], mlo[q] = mhi[q + 1], mlo[q + 1]
        end
        un = un - 1
        for i = lpos + 1, bestlCplusend - 1 do
            uhi[i], ulo[i] = pairSubNum(uhi[i], ulo[i], upperl) -- u[i]:sub(upperl)
            mhi[i], mlo[i] = pairSub(mhi[i], mlo[i], mluhi, mlulo) -- m[i]:sub(mlu)
        end
    end

    local cplussize = an

    local mudival
    do
        local dhi, dlo = pairDiv(muhi, mulo, alhi, allo)
        mudival = dhi + dlo -- (mu / al):double()
    end
    local eta = math_ceil(mudival)
    -- r = mu - math_floor(mudival) * HighsCDouble.new(al): times(al, floor(mudival))
    local rhi, rlo
    do
        local thi, tlo = pairTimesNum(alhi, allo, math_floor(mudival))
        rhi, rlo = pairMinus(muhi, mulo, thi, tlo)
    end
    -- we multiply with r and it is important that it does not flip the sign
    -- so we safe guard against tiny numerical errors here
    if rhi + rlo < 0 then rhi, rlo = 0.0, 0.0 end -- r:lt(0), r = HighsCDouble.new(0)

    -- ulminusetaplusone = HighsCDouble.new(upperl) - eta + 1.0
    local uehi, uelo = pairMinusNum(upperl, 0.0, eta)
    uehi, uelo = pairPlusNum(uehi, uelo, 1.0)
    -- cplusthreshold = ulminusetaplusone * al
    local cthi, ctlo = pairTimes(uehi, uelo, alhi, allo)
    -- al - r, the same value wherever it is computed below
    local amrhi, amrlo = pairMinus(alhi, allo, rhi, rlo)
    local aldbl = alhi + allo -- al:double()

    local kmin = math_floor(eta - upperl - 0.5)

    local phi_l = function(av)
        local k = math_min(trunc(av / aldbl), -1)

        while k >= kmin do
            if k % 64 == 0 then H.tick() end -- (the port's yield point)
            -- k * al: times(al, k)
            local kahi, kalo = pairTimesNum(alhi, allo, k)
            local xhi, xlo = pairPlus(kahi, kalo, rhi, rlo) -- k * al + r
            if av >= xhi + xlo then
                -- av - (k + 1) * r
                local thi, tlo = pairTimesNum(rhi, rlo, k + 1)
                thi, tlo = pairNumMinus(av, thi, tlo)
                return thi + tlo
            end

            if av >= kahi + kalo then
                local thi, tlo = pairTimesNum(amrhi, amrlo, k) -- k * (al - r)
                return thi + tlo
            end
            k = k - 1
        end

        local thi, tlo = pairTimesNum(amrhi, amrlo, kmin) -- kmin * (al - r)
        return thi + tlo
    end

    local kmax = math_floor(upperl - eta + 0.5)

    local gamma_l = function(z)
        for i = 0, cplussize - 1 do
            local upperi = trunc(upper[cover[i]])
            local aihi, ailo = ahi[i], alo[i]

            for h = 0, upperi do
                if h % 32 == 31 then H.tick() end -- (the port's yield point)
                -- mih = m[i] + h * a[i]: h * a[i] is times(a[i], h)
                local mihhi, mihlo = pairTimesNum(aihi, ailo, h)
                mihhi, mihlo = pairPlus(mhi[i], mlo[i], mihhi, mihlo)
                -- uih = u[i] + h
                local uihhi, uihlo = pairPlusNum(uhi[i], ulo[i], h)
                -- mihplusdeltai = mih + a[i] - cplusthreshold
                local mdhi, mdlo = pairPlus(mihhi, mihlo, aihi, ailo)
                mdhi, mdlo = pairMinus(mdhi, mdlo, cthi, ctlo)
                if z <= mdhi + mdlo then
                    -- uih * ulminusetaplusone * (al - r)
                    local thi, tlo = pairTimes(uihhi, uihlo, uehi, uelo)
                    thi, tlo = pairTimes(thi, tlo, amrhi, amrlo)
                    return thi + tlo
                end

                -- k = trunc(((z - mihplusdeltai) / al):double()) - 1
                local k
                do
                    local thi, tlo = pairNumMinus(z, mdhi, mdlo)
                    thi, tlo = pairDiv(thi, tlo, alhi, allo)
                    k = trunc(thi + tlo) - 1
                end
                while k <= kmax do
                    if k % 64 == 0 then H.tick() end -- (the port's yield point)
                    -- mihplusdeltai + k * al + r
                    local thi, tlo = pairTimesNum(alhi, allo, k)
                    thi, tlo = pairPlus(mdhi, mdlo, thi, tlo)
                    thi, tlo = pairPlus(thi, tlo, rhi, rlo)
                    if z <= thi + tlo then
                        -- (uih * ulminusetaplusone + k) * (al - r)
                        thi, tlo = pairTimes(uihhi, uihlo, uehi, uelo)
                        thi, tlo = pairPlusNum(thi, tlo, k)
                        thi, tlo = pairTimes(thi, tlo, amrhi, amrlo)
                        return thi + tlo
                    end

                    -- mihplusdeltai + (k + 1) * al
                    thi, tlo = pairTimesNum(alhi, allo, k + 1)
                    thi, tlo = pairPlus(mdhi, mdlo, thi, tlo)
                    if z <= thi + tlo then
                        -- (uih * ulminusetaplusone) * (al - r) + z - mih - a[i] + cplusthreshold - (k + 1) * r
                        thi, tlo = pairTimes(uihhi, uihlo, uehi, uelo)
                        thi, tlo = pairTimes(thi, tlo, amrhi, amrlo)
                        thi, tlo = pairPlusNum(thi, tlo, z)
                        thi, tlo = pairMinus(thi, tlo, mihhi, mihlo)
                        thi, tlo = pairMinus(thi, tlo, aihi, ailo)
                        thi, tlo = pairPlus(thi, tlo, cthi, ctlo)
                        local khi, klo = pairTimesNum(rhi, rlo, k + 1)
                        thi, tlo = pairMinus(thi, tlo, khi, klo)
                        return thi + tlo
                    end
                    k = k + 1
                end
            end
        end

        local mchi, mclo = mhi[cplussize], mlo[cplussize]
        -- p = trunc(((z - m[cplussize]) / al):double()) - 1
        local p
        do
            local thi, tlo = pairNumMinus(z, mchi, mclo)
            thi, tlo = pairDiv(thi, tlo, alhi, allo)
            p = trunc(thi + tlo) - 1
        end
        while true do
            -- m[cplussize] + p * al + r
            local thi, tlo = pairTimesNum(alhi, allo, p)
            thi, tlo = pairPlus(mchi, mclo, thi, tlo)
            thi, tlo = pairPlus(thi, tlo, rhi, rlo)
            if z <= thi + tlo then
                -- (u[cplussize] * ulminusetaplusone + p) * (al - r)
                thi, tlo = pairTimes(uhi[cplussize], ulo[cplussize], uehi, uelo)
                thi, tlo = pairPlusNum(thi, tlo, p)
                thi, tlo = pairTimes(thi, tlo, amrhi, amrlo)
                return thi + tlo
            end

            -- m[cplussize] + (p + 1) * al
            thi, tlo = pairTimesNum(alhi, allo, p + 1)
            thi, tlo = pairPlus(mchi, mclo, thi, tlo)
            if z <= thi + tlo then
                -- (u[cplussize] * ulminusetaplusone) * (al - r) + z - m[cplussize] - (p + 1) * r
                thi, tlo = pairTimes(uhi[cplussize], ulo[cplussize], uehi, uelo)
                thi, tlo = pairTimes(thi, tlo, amrhi, amrlo)
                thi, tlo = pairPlusNum(thi, tlo, z)
                thi, tlo = pairMinus(thi, tlo, mchi, mclo)
                local khi, klo = pairTimesNum(rhi, rlo, p + 1)
                thi, tlo = pairMinus(thi, tlo, khi, klo)
                return thi + tlo
            end
            p = p + 1
        end
    end

    -- self.rhs = (HighsCDouble.new(upperl) - eta) * r - lambda
    do
        local thi, tlo = pairMinusNum(upperl, 0.0, eta)
        thi, tlo = pairTimes(thi, tlo, rhi, rlo)
        thi, tlo = pairMinus(thi, tlo, lamhi, lamlo)
        self.rhs = HighsCDouble.new(thi, tlo)
    end
    self.integralSupport = true
    self.integralCoefficients = false
    for i = 0, rowlen - 1 do
        if i % 8 == 7 then H.tick() end -- (the port's yield point)
        if vals[i] ~= 0.0 then
            if not isintegral[i] then
                if vals[i] < 0.0 then
                    self.integralSupport = false
                else
                    vals[i] = 0.0
                end
            elseif coverflag[i] then
                vals[i] = -phi_l(-vals[i])
                self.rhs:add(vals[i] * upper[i])
            else
                vals[i] = gamma_l(vals[i])
            end
        end
    end

    return true
end

function HighsCutGeneration:cmirCutGenerationHeuristic(minEfficacy, onlyInitialCMIRScale)
    if onlyInitialCMIRScale == nil then onlyInitialCMIRScale = false end
    -- initialize indicators
    self.integralSupport = false
    self.integralCoefficients = false

    local feastol = self.feastol
    local isintegral, upper, solval = self.isintegral, self.upper, self.solval
    local rowlen = self.rowlen

    local continuouscontribution = 0.0
    local continuoussqrnorm = 0.0

    local deltas, integerinds = self.deltas, self.integerinds
    vecClear(deltas)
    vecClear(integerinds)

    local maxabsdelta = 0.0
    local maxCMirScale = 1e6
    local f0min = 0.005
    local f0max = 0.995

    vecResize(self.complementation, rowlen, false)

    for i = 0, rowlen - 1 do
        if isintegral[i] then
            vecPush(integerinds, i)

            if upper[i] < 2 * solval[i] then self:flipComplementation(i) end

            if not onlyInitialCMIRScale then
                if solval[i] > feastol then
                    local delta = math_abs(self.vals[i])
                    if not (delta <= 1e-4 or delta == maxabsdelta) then
                        maxabsdelta = stdmax(maxabsdelta, delta)
                        vecPush(deltas, delta)
                    end
                end
            end
        else
            continuouscontribution, continuoussqrnorm = self:updateViolationAndNorm(i, self.vals[i],
                continuouscontribution, continuoussqrnorm)
        end
    end

    local vals = self.vals

    if continuoussqrnorm == 0 and deltas.n > 1 then
        local intScale = H.HighsIntegers.integralScale(deltas, feastol, kHighsTiny)

        if intScale ~= 0.0 and intScale <= 1e4 then
            local scalrhs = self.rhs:double() * intScale
            local downrhs = fast_floor(scalrhs)

            local f0 = scalrhs - downrhs
            if f0 >= f0min and f0 <= f0max then vecPush(deltas, 1.0 / intScale) end
        end
    end

    vecPush(deltas, stdmin(1.0, self.initialScale))
    if not onlyInitialCMIRScale then vecPush(deltas, maxabsdelta + stdmin(1.0, self.initialScale)) end

    if deltas.n == 0 then return false end

    H.pdqsort(deltas, 0, deltas.n) -- (std::less<double>: the branchless partition, as in C++)
    local curdelta = deltas[0]
    for i = 1, deltas.n - 1 do
        if deltas[i] - curdelta <= 10 * feastol then
            deltas[i] = 0.0
        else
            curdelta = deltas[i]
        end
    end

    -- deltas.erase(std::remove(deltas.begin(), deltas.end(), 0.0), deltas.end());
    local out = 0
    for i = 0, deltas.n - 1 do
        if deltas[i] ~= 0.0 then
            deltas[out] = deltas[i]
            out = out + 1
        end
    end
    deltas.n = out
    local bestdelta = -1
    local bestefficacy = minEfficacy

    -- the efficacy of the cMIR cut for the given delta
    local function efficacyFor(delta)
        local scale = 1.0 / delta
        local scalrhs = self.rhs:double() * scale
        local downrhs = fast_floor(scalrhs)

        local f0 = scalrhs - downrhs
        if f0 < f0min or f0 > f0max then return nil end
        local oneoveroneminusf0 = 1.0 / (1.0 - f0)
        if oneoveroneminusf0 > maxCMirScale then return nil end

        local contscale = scale * oneoveroneminusf0
        local sqrnorm = contscale * contscale * continuoussqrnorm
        local viol = contscale * continuouscontribution - downrhs

        for n = 0, integerinds.n - 1 do
            local j = integerinds[n]
            local scalaj = vals[j] * scale
            -- downaj = fast_floor(scalaj + kHighsTiny), with trunc, written out
            local x = scalaj + kHighsTiny
            local downaj
            if x >= 0 then downaj = math_floor(x) else downaj = -math_floor(-x) end
            if x < downaj then downaj = downaj - 1 end
            local fj = scalaj - downaj
            local aj = downaj + stdmax(0.0, (fj - f0) * oneoveroneminusf0)
            -- updateViolationAndNorm(j, aj, viol, sqrnorm) written out
            local sj = solval[j]
            viol = viol + aj * sj
            if not (aj > 0 and sj <= feastol) and not (aj < 0 and sj >= upper[j] - feastol) then
                sqrnorm = sqrnorm + aj * aj
            end
        end

        -- TODO: Add some minimum violation check, e.g., 0.001 * feastol?
        -- A NaN efficacy (0 / 0, or a NaN solution value) is nil: in every
        -- caller C++'s `efficacy > bestefficacy` is then false, which is what
        -- nil selects; the game's Lua would compare the NaN as true.
        local efficacy = viol / math_sqrt(sqrnorm)
        if H.isnan(efficacy) then return nil end
        return efficacy
    end

    for n = 0, deltas.n - 1 do
        if n % 8 == 7 then H.tick() end -- (the port's yield point)
        local delta = deltas[n]
        local efficacy = efficacyFor(delta)
        if efficacy ~= nil and efficacy > bestefficacy then
            bestdelta = delta
            bestefficacy = efficacy
        end
    end

    if bestdelta == -1 then return false end

    -- try if multiplying best delta by 2 4 or 8 gives a better efficacy
    local k = 1
    while not onlyInitialCMIRScale and k <= 3 do
        local delta = bestdelta * 2 ^ k
        local efficacy = efficacyFor(delta)
        if efficacy ~= nil and efficacy > bestefficacy then
            bestdelta = delta
            bestefficacy = efficacy
        end
        k = k + 1
    end

    -- try to flip complementation of integers to increase efficacy
    for n = 0, integerinds.n - 1 do
        if n % 8 == 7 then H.tick() end -- (the port's yield point)
        local kk = integerinds[n]
        if not (upper[kk] == kHighsInf) and not (solval[kk] <= feastol) then
            self:flipComplementation(kk)

            local efficacy = efficacyFor(bestdelta)
            if efficacy == nil then
                self:flipComplementation(kk)
            elseif efficacy > bestefficacy then
                bestefficacy = efficacy
            else
                self:flipComplementation(kk)
            end
        end
    end

    -- (the HighsCDouble locals below as pairs)
    -- scale = 1.0 / HighsCDouble.new(bestdelta)
    local shi, slo = pairDiv(1.0, 0.0, bestdelta, 0.0)
    -- scalrhs = self.rhs * scale
    local srhi, srlo = pairTimes(self.rhs.hi, self.rhs.lo, shi, slo)
    local downrhs = math_floor(srhi + srlo)

    local f0hi, f0lo = pairMinusNum(srhi, srlo, downrhs) -- f0 = scalrhs - downrhs
    -- oneoveroneminusf0 = 1.0 / (1.0 - f0)
    local oohi, oolo = pairNumMinus(1.0, f0hi, f0lo)
    oohi, oolo = pairDiv(1.0, 0.0, oohi, oolo)
    local f0dbl = f0hi + f0lo

    self.rhs = HighsCDouble.new(downrhs * bestdelta)
    self.integralSupport = true
    self.integralCoefficients = false
    for j = 0, rowlen - 1 do
        if vals[j] ~= 0.0 then
            if not isintegral[j] then
                if vals[j] > 0.0 then
                    vals[j] = 0.0
                else
                    -- (vals[j] * oneoveroneminusf0):double(): times(oneoveroneminusf0, vals[j])
                    local thi, tlo = pairTimesNum(oohi, oolo, vals[j])
                    vals[j] = thi + tlo
                    self.integralSupport = false
                end
            else
                -- scalaj = scale * vals[j]: times(scale, vals[j])
                local sjhi, sjlo = pairTimesNum(shi, slo, vals[j])
                local downaj
                do
                    local thi, tlo = pairPlusNum(sjhi, sjlo, kHighsTiny)
                    downaj = math_floor(thi + tlo)
                end
                local fjhi, fjlo = pairMinusNum(sjhi, sjlo, downaj) -- fj = scalaj - downaj
                local ajhi, ajlo = downaj, 0.0 -- aj = HighsCDouble.new(downaj)
                if fjhi + fjlo > f0dbl then -- fj:gt(f0)
                    -- aj:add((fj - f0) * oneoveroneminusf0)
                    local thi, tlo = pairMinus(fjhi, fjlo, f0hi, f0lo)
                    thi, tlo = pairTimes(thi, tlo, oohi, oolo)
                    ajhi, ajlo = pairAdd(ajhi, ajlo, thi, tlo)
                end

                -- (aj * bestdelta):double()
                local thi, tlo = pairTimesNum(ajhi, ajlo, bestdelta)
                vals[j] = thi + tlo
            end
        end
    end

    -- (#ifndef NDEBUG: the check of the efficacy of the cut is left out)

    return true
end

function HighsCutGeneration:scale(val)
    local _, expshift = math_frexp(val)
    expshift = -expshift

    -- Don't scale the coefficients by more than +1024 (violations can increase)
    expshift = math_min(10, expshift)

    -- Scale rhs
    self.rhs = HighsCDouble.ldexp(self.rhs, expshift)

    -- Scale row
    local vals = self.vals
    for i = 0, self.rowlen - 1 do vals[i] = math_ldexp(vals[i], expshift) end

    -- Return scaling factor
    return math_ldexp(1.0, expshift)
end

function HighsCutGeneration:postprocessCut(globaldom)
    local feastol, epsilon = self.feastol, self.epsilon
    local vals, inds = self.vals, self.inds
    -- right hand sides slightly below zero are likely due to numerical errors and
    -- can cause numerical troubles with scaling, so set them to zero
    if self.rhs:lt(0) and self.rhs:gt(-epsilon) then self.rhs = HighsCDouble.new(0) end

    if self.integralSupport and self.integralCoefficients then
        -- if the cut is known to be integral no postprocessing is needed and we
        -- simply remove zero coefficients
        for i = self.rowlen - 1, 0, -1 do
            if vals[i] == 0.0 then
                self.rowlen = self.rowlen - 1
                inds[i] = inds[self.rowlen]
                vals[i] = vals[self.rowlen]
            end
        end
        return true
    end

    -- determine maximal absolute coefficient
    local maxAbsValue = 0.0
    for i = 0, self.rowlen - 1 do maxAbsValue = stdmax(math_abs(vals[i]), maxAbsValue) end

    -- determine minimal allowed coefficient
    local minCoefficientValue = 100 * feastol * stdmax(maxAbsValue, 1e-3)

    -- remove small coefficients and check whether the remaining support is
    -- integral
    self.integralSupport = true
    for i = self.rowlen - 1, 0, -1 do
        if vals[i] ~= 0 then
            if math_abs(vals[i]) <= minCoefficientValue then
                if vals[i] < 0 then
                    local ub = globaldom.col_upper_[inds[i]]
                    if ub == kHighsInf then
                        return false
                    else
                        self.rhs:sub(ub * vals[i])
                    end
                else
                    local lb = globaldom.col_lower_[inds[i]]
                    if lb == -kHighsInf then
                        return false
                    else
                        self.rhs:sub(lb * vals[i])
                    end
                end

                vals[i] = 0.0
            elseif self.integralSupport and not self.lpRelaxation:isColIntegral(inds[i]) then
                self.integralSupport = false
            end
        end
    end

    -- remove zeros in place
    for i = self.rowlen - 1, 0, -1 do
        if vals[i] == 0.0 then
            self.rowlen = self.rowlen - 1
            inds[i] = inds[self.rowlen]
            vals[i] = vals[self.rowlen]
        end
    end

    if self.rowlen == 0 then return false end

    if self.integralSupport then
        -- integral support -> determine scale to make all coefficients integral
        local intscale = H.HighsIntegers.integralScale(vals, self.rowlen, feastol, epsilon)

        local scaleSmallestValToOne = true

        if intscale ~= 0.0 and intscale * stdmax(1.0, maxAbsValue) <= 4503599627370496 then -- 2^52
            -- A scale to make all value integral was found. The scale is only
            -- rejected if it is in a range where not all integral values are
            -- representable in double precision anymore or cannot be correctly
            -- rounded by adding 0.5 and casting to an int. The latter starts at 2^52
            -- + 1 since adding 0.5 will round upwards to the next even number for
            -- that magnitude. So the largest acceptable value is 2^52 and when at
            -- most that value we want to always use the scale to adjust the
            -- coefficients and right hand side for numerical safety reasons. If the
            -- resulting integral values are too large, however, we scale the cut down
            -- by shifting the exponent.
            local nearestInteger = H.HighsIntegers.nearestInteger
            self.rhs:renormalize()
            self.rhs:mul(intscale)
            maxAbsValue = nearestInteger(maxAbsValue * intscale)
            for i = 0, self.rowlen - 1 do
                local scaleval = intscale * HighsCDouble.new(vals[i])
                local intval = nearestInteger(scaleval:double())
                local delta = (scaleval - intval):double()

                vals[i] = intval

                -- if the coefficient would be strengthened by rounding, we add the
                -- upperbound constraint to make it exactly integral instead and
                -- therefore weaken the right hand side
                if delta < 0.0 then
                    local ub = globaldom.col_upper_[inds[i]]
                    if ub == kHighsInf then return false end

                    self.rhs:sub(delta * ub)
                else
                    local lb = globaldom.col_lower_[inds[i]]
                    if lb == -kHighsInf then return false end

                    self.rhs:sub(delta * lb)
                end
            end

            -- finally we can round down the right hand side. Therefore in most cases
            -- small errors for which the upper bound constraints where used and the
            -- right hand side was weakened, do not weaken the final cut.
            self.rhs = HighsCDouble.floor(self.rhs + feastol)

            if intscale * maxAbsValue * feastol < 0.5 then
                -- integral scale leads to small enough values, accept scale
                scaleSmallestValToOne = false
                self.integralCoefficients = true
            end
        end

        if scaleSmallestValToOne then
            -- integral scale lead to very large coefficient values. We now shift the
            -- exactly integral values down such that the smallest coefficient is
            -- around 1
            local minAbsValue = kHighsInf
            for i = 0, self.rowlen - 1 do minAbsValue = stdmin(math_abs(vals[i]), minAbsValue) end

            self:scale(minAbsValue - epsilon)
        end
    else
        -- the support is not integral, scale cut to have the largest coefficient
        -- around 1.0
        self:scale(maxAbsValue - epsilon)
    end

    return true
end

-- bool preprocessBaseInequality(bool& hasUnboundedInts, bool& hasGeneralInts, bool& hasContinuous):
-- returns ok, hasUnboundedInts, hasGeneralInts, hasContinuous
function HighsCutGeneration:preprocessBaseInequality()
    -- preprocess the inequality before cut generation
    -- 1. Determine the maximal activity to check for trivial redundancy and
    -- tighten coefficients
    -- 2. Check for presence of continuous variables and unbounded integers as not
    -- all methods for cut generation are applicable in that case
    -- 3. Remove coefficients that are below the feasibility tolerance to avoid
    -- numerical troubles, use bound constraints to cancel them and
    -- reject base inequalities where that is not possible due to unbounded
    -- variables
    local hasUnboundedInts = false
    local hasContinuous = false
    local hasGeneralInts = false
    local numZeros = 0
    local feastol = self.feastol
    local vals, inds, upper, solval = self.vals, self.inds, self.upper, self.solval
    local isintegral, complementation = self.isintegral, self.complementation

    local maxact = -feastol
    local maxAbsVal = 0
    for i = 0, self.rowlen - 1 do maxAbsVal = stdmax(math_abs(vals[i]), maxAbsVal) end

    self.initialScale = self:scale(maxAbsVal)

    vecResize(isintegral, self.rowlen, false)
    for i = 0, self.rowlen - 1 do
        -- we do not want to have integral variables with small coefficients as this
        -- may lead to numerical instabilities during cut generation
        -- Therefore we relax integral variables with small coefficients to
        -- continuous ones because they still might have a non-negligible
        -- contribution e.g. when they come from integral rows with coefficients on
        -- the larger side. When we relax them to continuous variables they will be
        -- complemented so that their solution value is closest to zero and then
        -- will be relaxed if their value is positive or their maximal contribution
        -- is below feasibility tolerance.
        isintegral[i] = self.lpRelaxation:isColIntegral(inds[i]) and math_abs(vals[i]) > 10 * feastol

        if not isintegral[i] then
            -- complement non-integer variable (cmir separation heuristic complements
            -- integral variables in the same way)
            if upper[i] < 2 * solval[i] then
                if complementation.n == 0 then vecResize(complementation, self.rowlen, false) end

                self:flipComplementation(i)
            end

            -- relax positive continuous variables and those with small contributions
            if vals[i] > 0 or math_abs(vals[i]) * upper[i] <= 10 * feastol then
                if vals[i] < 0 then
                    if upper[i] == kHighsInf then return false, hasUnboundedInts, hasGeneralInts, hasContinuous end
                    self.rhs:sub(vals[i] * upper[i])
                end

                numZeros = numZeros + 1
                vals[i] = 0.0
            else
                hasContinuous = true
            end
        else
            if upper[i] ~= kHighsInf and math_abs(vals[i] * upper[i]) > kHighsInvMacheps then
                return false, hasUnboundedInts, hasGeneralInts, hasContinuous
            end
            if upper[i] >= kHighsIInf then
                hasUnboundedInts = true
                hasGeneralInts = true
            elseif upper[i] ~= 1.0 then
                hasGeneralInts = true
            end

            if vals[i] > 0 then maxact = maxact + vals[i] * upper[i] end
        end
    end

    local maxLen = trunc(100 + 0.15 * self.lpRelaxation:numCols())

    if self.rowlen - numZeros > maxLen then
        local numCancel = self.rowlen - numZeros - maxLen
        local cancelNzs = vec()

        for i = 0, self.rowlen - 1 do
            local cancelSlack = vals[i] > 0 and solval[i] or upper[i] - solval[i]
            if cancelSlack <= feastol then vecPush(cancelNzs, i) end
        end

        if cancelNzs.n < numCancel then return false, hasUnboundedInts, hasGeneralInts, hasContinuous end
        if cancelNzs.n > numCancel then
            -- std::partial_sort(cancelNzs.begin(), cancelNzs.begin() + numCancel, cancelNzs.end(), comp)
            H.std_partial_sort(cancelNzs, 0, numCancel, cancelNzs.n,
                function(x, y) return math_abs(vals[x]) < math_abs(vals[y]) end)
        end

        for i = 0, numCancel - 1 do
            local j = cancelNzs[i]

            if vals[j] < 0 then
                self.rhs:sub(vals[j] * upper[j])
            else
                maxact = maxact - vals[j] * upper[j]
            end

            vals[j] = 0.0
        end

        numZeros = numZeros + numCancel
    end

    if numZeros ~= 0 then
        -- remove zeros in place
        local withComplementation = complementation.n ~= 0
        for i = self.rowlen - 1, 0, -1 do
            if vals[i] == 0.0 then
                self.rowlen = self.rowlen - 1
                local rowlen = self.rowlen
                inds[i] = inds[rowlen]
                vals[i] = vals[rowlen]
                upper[i] = upper[rowlen]
                solval[i] = solval[rowlen]
                isintegral[i] = isintegral[rowlen]
                if withComplementation then complementation[i] = complementation[rowlen] end
                numZeros = numZeros - 1
                if numZeros == 0 then break end
            end
        end
    end

    return self.rhs:lt(maxact), hasUnboundedInts, hasGeneralInts, hasContinuous
end

-- bool generateCut(HighsTransformedLp& transLp, std::vector<HighsInt>& inds, std::vector<double>& vals,
--                  double& rhs, bool onlyInitialCMIRScale = false): returns the result, rhs
function HighsCutGeneration:generateCut(transLp, inds_, vals_, rhs_, onlyInitialCMIRScale)
    if onlyInitialCMIRScale == nil then onlyInitialCMIRScale = false end
    H.tick() -- (the port's yield point)
    local feastol = self.feastol
    local intsPositive = true
    local ok
    ok, rhs_, intsPositive = transLp:transform(vals_, self.upper, self.solval, inds_, rhs_, intsPositive)
    if not ok then return false, rhs_ end
    H.tick() -- (the port's yield point)

    self.rowlen = inds_.n
    self.inds = inds_
    self.vals = vals_
    self.rhs = HighsCDouble.new(rhs_)
    vecClear(self.complementation)
    local hasUnboundedInts, hasGeneralInts, hasContinuous
    ok, hasUnboundedInts, hasGeneralInts, hasContinuous = self:preprocessBaseInequality()
    if not ok then return false, rhs_ end
    H.tick() -- (the port's yield point)

    -- it can happen that there is an unbounded integer variable during the
    -- transform call so that the integers are not transformed to positive values.
    -- Now the call to preprocessBaseInequality may have removed the unbounded
    -- integer, e.g. due to a small coefficient value, so that we can still use
    -- the lifted inequalities instead of cmir. We need to make sure, however,
    -- that the cut values are transformed to positive coefficients first, which
    -- we do below.
    if not hasUnboundedInts and not intsPositive then
        vecResize(self.complementation, self.rowlen, false)

        for i = 0, self.rowlen - 1 do
            if not (self.vals[i] > 0 or not self.isintegral[i]) then self:flipComplementation(i) end
        end
    end

    -- try to generate a cut
    if not self:tryGenerateCut(inds_, vals_, hasUnboundedInts, hasGeneralInts, hasContinuous, 10 * feastol,
            onlyInitialCMIRScale) then
        return false, rhs_
    end
    H.tick() -- (the port's yield point)

    -- remove the complementation if exists
    self:removeComplementation()

    -- remove zeros in place
    local inds, vals = self.inds, self.vals
    for i = self.rowlen - 1, 0, -1 do
        if vals[i] == 0.0 then
            self.rowlen = self.rowlen - 1
            inds[i] = inds[self.rowlen]
            vals[i] = vals[self.rowlen]
        end
    end

    -- transform the cut back into the original space, i.e. remove the bound
    -- substitution and replace implicit slack variables
    rhs_ = self.rhs:double()
    vecResize(vals_, self.rowlen, 0.0)
    vecResize(inds_, self.rowlen, 0)
    ok, rhs_ = transLp:untransform(vals_, inds_, rhs_)
    if not ok then return false, rhs_ end
    H.tick() -- (the port's yield point)

    self.rowlen = inds_.n
    self.inds = inds_
    self.vals = vals_
    self.rhs = HighsCDouble.new(rhs_)

    -- lpRelaxation.getMipSolver().mipdata_->debugSolution.checkCut(inds, vals, rowlen, rhs_);
    -- apply cut postprocessing including scaling and removal of small
    -- coefficients
    if not self:postprocessCut(transLp:getGlobaldom()) then return false, rhs_ end
    H.tick() -- (the port's yield point)
    rhs_ = self.rhs:double()
    vecResize(vals_, self.rowlen, 0.0)
    vecResize(inds_, self.rowlen, 0)

    -- lpRelaxation.getMipSolver().mipdata_->debugSolution.checkCut(inds_.data(), vals_.data(), rowlen, rhs_);

    -- finally determine the violation of the cut in the original space
    local violation = HighsCDouble.new(-rhs_)
    local sol = self.lpRelaxation:getSolution().col_value
    for i = 0, self.rowlen - 1 do violation:add(sol[inds_[i]] * vals_[i]) end

    if violation:le(10 * feastol) then return false, rhs_ end

    rhs_ = transLp:getGlobaldom():tightenCoefficients(self.inds, self.vals, self.rowlen, rhs_)
    H.tick() -- (the port's yield point)

    -- if the cut is violated by a small factor above the feasibility
    -- tolerance, add it to the cutpool
    local cutindex = self.cutpool:addCut(self.lpRelaxation:getMipSolver(), inds_, vals_, inds_.n, rhs_,
        self.integralSupport and self.integralCoefficients)

    -- only return true if cut was accepted by the cutpool, i.e. not a duplicate
    -- of a cut already in the pool
    return cutindex ~= -1, rhs_
end

-- bool generateConflict(const HighsDomain& localdom, const HighsDomain& globaldom,
--                       std::vector<HighsInt>& proofinds, std::vector<double>& proofvals, double& proofrhs):
-- returns the result, proofrhs
function HighsCutGeneration:generateConflict(localdomain, globaldom, proofinds, proofvals, proofrhs)
    self.inds = proofinds
    self.vals = proofvals
    self.rhs = HighsCDouble.new(proofrhs)
    self.rowlen = proofinds.n
    local inds, vals = self.inds, self.vals
    local rowlen = self.rowlen

    -- lpRelaxation.getMipSolver().mipdata_->debugSolution.checkCut(inds, vals, rowlen, proofrhs);

    -- DIFFERENCE from HiGHS (NaN): where the bound that the loop below takes
    -- off the right-hand side is infinite (a free or one-sided column in a
    -- dual proof), C++'s HighsCDouble rhs becomes infinite with a NaN low
    -- part, so rhs and the solution values are NaNs from there on, and the
    -- rest of the cut generation runs on comparisons with NaNs. The game's
    -- Lua compares a NaN as true, so that run cannot be followed there; the
    -- port gives up on such a proof (no cut, as when C++'s generation fails).
    if not H.isfinite(proofrhs) then return false, proofrhs end
    for i = 0, rowlen - 1 do
        local col = inds[i]
        local bound
        if vals[i] < 0 and globaldom.col_upper_[col] ~= kHighsInf then
            bound = globaldom.col_upper_[col]
        else
            bound = globaldom.col_lower_[col]
        end
        if bound == -kHighsInf or bound == kHighsInf then return false, proofrhs end
    end

    local complementation = self.complementation
    H.vecAssign(complementation, rowlen, false)

    local upper, solval = self.upper, self.solval
    vecResize(upper, rowlen, 0.0)
    vecResize(solval, rowlen, 0.0)

    local activity = 0.0
    for i = 0, rowlen - 1 do
        local col = inds[i]

        upper[i] = globaldom.col_upper_[col] - globaldom.col_lower_[col]

        if vals[i] < 0 then
            solval[i] = stdmin(globaldom.col_upper_[col], localdomain.col_upper_[col])
        else
            solval[i] = stdmax(globaldom.col_lower_[col], localdomain.col_lower_[col])
        end
        if vals[i] < 0 and globaldom.col_upper_[col] ~= kHighsInf then
            self.rhs:sub(globaldom.col_upper_[col] * vals[i])
            vals[i] = -vals[i]
            complementation[i] = true

            solval[i] = globaldom.col_upper_[col] - solval[i]
        else
            self.rhs:sub(globaldom.col_lower_[col] * vals[i])
            complementation[i] = false
            solval[i] = solval[i] - globaldom.col_lower_[col]
        end

        activity = activity + solval[i] * vals[i]
    end

    if self.rhs:lt(activity) then
        -- DIFFERENCE from HiGHS (NaN): with activity 0 (and rhs < 0) C++'s
        -- solScale is infinite, every solval becomes a NaN (0 * inf) or
        -- infinite, and the cut generation runs on NaN comparisons. The game's
        -- Lua compares a NaN as true, so the port gives up on the proof (no
        -- cut; under IEEE arithmetic every such case seen ended without one).
        if activity == 0 then return false, proofrhs end
        local solScale = self.rhs:double() / activity
        for i = 0, rowlen - 1 do solval[i] = solval[i] * solScale end
    end

    local ok, hasUnboundedInts, hasGeneralInts, hasContinuous = self:preprocessBaseInequality()
    if not ok then return false, proofrhs end

    -- try to generate a cut
    if not self:tryGenerateCut(proofinds, proofvals, hasUnboundedInts, hasGeneralInts, hasContinuous, self.feastol,
            false, false, false) then
        return false, proofrhs
    end

    -- remove the complementation
    inds, vals, complementation = self.inds, self.vals, self.complementation
    if complementation.n ~= 0 then
        for i = 0, self.rowlen - 1 do
            if complementation[i] then
                self.rhs:sub(globaldom.col_upper_[inds[i]] * vals[i])
                vals[i] = -vals[i]
            else
                self.rhs:add(globaldom.col_lower_[inds[i]] * vals[i])
            end
        end
    end

    -- apply cut postprocessing including scaling and removal of small
    -- coefficients
    if not self:postprocessCut(globaldom) then return false, proofrhs end

    vecResize(proofvals, self.rowlen, 0.0)
    vecResize(proofinds, self.rowlen, 0)
    proofrhs = self.rhs:double()

    local cutintegral = self.integralSupport and self.integralCoefficients

    proofrhs = globaldom:tightenCoefficients(proofinds, proofvals, self.rowlen, proofrhs)

    local cutindex = self.cutpool:addCut(self.lpRelaxation:getMipSolver(), proofinds, proofvals, self.rowlen,
        proofrhs, cutintegral, true, true, true)

    -- only return true if cut was accepted by the cutpool, i.e. not a duplicate
    -- of a cut already in the pool
    return cutindex ~= -1, proofrhs
end

-- bool finalizeAndAddCut(const HighsDomain& globaldom, std::vector<HighsInt>& inds, std::vector<double>& vals,
--                        double& rhs): returns the result, rhs
function HighsCutGeneration:finalizeAndAddCut(globaldom, inds_, vals_, rhs_)
    vecClear(self.complementation)
    self.rowlen = inds_.n
    self.inds = inds_
    self.vals = vals_
    self.rhs = HighsCDouble.new(rhs_)
    local inds, vals = inds_, vals_

    self.integralSupport = true
    self.integralCoefficients = false
    -- remove zeros in place
    for i = self.rowlen - 1, 0, -1 do
        if vals[i] == 0.0 then
            self.rowlen = self.rowlen - 1
            inds[i] = inds[self.rowlen]
            vals[i] = vals[self.rowlen]
        else
            self.integralSupport = self.integralSupport and self.lpRelaxation:isColIntegral(inds[i])
        end
    end

    vecResize(vals_, self.rowlen, 0.0)
    vecResize(inds_, self.rowlen, 0)

    -- lpRelaxation.getMipSolver().mipdata_->debugSolution.checkCut(inds, vals, rowlen, rhs_);
    -- apply cut postprocessing including scaling and removal of small
    -- coefficients
    if not self:postprocessCut(globaldom) then return false, rhs_ end
    rhs_ = self.rhs:double()
    vecResize(vals_, self.rowlen, 0.0)
    vecResize(inds_, self.rowlen, 0)

    -- lpRelaxation.getMipSolver().mipdata_->debugSolution.checkCut(inds_.data(), vals_.data(), rowlen, rhs_);

    -- finally determine the violation of the cut in the original space
    local violation = HighsCDouble.new(-rhs_)
    local sol = self.lpRelaxation:getSolution().col_value
    for i = 0, self.rowlen - 1 do violation:add(sol[inds[i]] * vals_[i]) end

    if violation:le(10 * self.feastol) then return false, rhs_ end

    rhs_ = globaldom:tightenCoefficients(inds, vals, self.rowlen, rhs_)

    -- if the cut is violated by a small factor above the feasibility
    -- tolerance, add it to the cutpool
    local cutindex = self.cutpool:addCut(self.lpRelaxation:getMipSolver(), inds_, vals_, inds_.n, rhs_,
        self.integralSupport and self.integralCoefficients)

    -- only return true if cut was accepted by the cutpool, i.e. not a duplicate
    -- of a cut already in the pool
    return cutindex ~= -1, rhs_
end

function HighsCutGeneration:flipComplementation(index)
    -- only variables with finite upper bounds can be complemented

    -- flip complementation
    local complementation, solval, upper, vals = self.complementation, self.solval, self.upper, self.vals
    complementation[index] = not complementation[index]
    solval[index] = upper[index] - solval[index]
    self.rhs:sub(upper[index] * vals[index])
    vals[index] = -vals[index]
end

function HighsCutGeneration:removeComplementation()
    -- remove the complementation if it exists
    local complementation = self.complementation
    if complementation.n == 0 then return end
    for i = 0, self.rowlen - 1 do
        if complementation[i] then self:flipComplementation(i) end
    end
end

-- void updateViolationAndNorm(HighsInt index, double aj, double& violation, double& norm) const:
-- returns violation, norm
function HighsCutGeneration:updateViolationAndNorm(index, aj, violation, norm)
    local solval = self.solval
    -- update violation
    violation = violation + aj * solval[index]

    -- update norm
    if aj > 0 and solval[index] <= self.feastol then return violation, norm end
    if aj < 0 and solval[index] >= self.upper[index] - self.feastol then return violation, norm end
    norm = norm + aj * aj
    return violation, norm
end

function HighsCutGeneration:tryGenerateCut(inds_, vals_, hasUnboundedInts, hasGeneralInts, hasContinuous,
                                           minEfficacy, onlyInitialCMIRScale, allowRejectCut, lpSol)
    if onlyInitialCMIRScale == nil then onlyInitialCMIRScale = false end
    if allowRejectCut == nil then allowRejectCut = true end
    if lpSol == nil then lpSol = true end
    -- use cmir if there are unbounded integer variables
    if hasUnboundedInts then return self:cmirCutGenerationHeuristic(minEfficacy, onlyInitialCMIRScale) end

    -- 0. Save data before determining cover and applying lifting functions
    assignVec(self.tmpVals, self.vals, self.rowlen)
    assignVec(self.tmpInds, self.inds, self.rowlen)
    assignVec(self.tmpComplementation, self.complementation)
    assignVec(self.tmpSolval, self.solval)
    local tmpRhs = HighsCDouble.new(self.rhs)

    -- 1. Determine a cover, cover does not need to be minimal as neither of
    --    the lifting functions have minimality of the cover as necessary facet
    --    condition
    local success = false
    local saveIntegalSupport = false
    local saveIntegralCoefficients = false
    repeat
        if not self:determineCover(lpSol) then break end
        H.tick() -- (the port's yield point)

        -- 2. use superadditive lifting function depending on structure of base
        --    inequality:
        --    We have 3 lifting functions available for pure binary knapsack sets,
        --    for mixed-binary knapsack sets and for mixed integer knapsack sets.
        if not hasContinuous and not hasGeneralInts then
            self:separateLiftedKnapsackCover()
            success = true
        elseif hasGeneralInts then
            success = self:separateLiftedMixedIntegerCover()
        else
            success = self:separateLiftedMixedBinaryCover()
        end
    until true

    local minMirEfficacy = minEfficacy
    local mirNaN = false -- (minMirEfficacy is a NaN in C++: see below)
    if success then
        -- save data that might otherwise be overwritten when calling the cmir
        -- separator
        saveIntegalSupport = self.integralSupport
        saveIntegralCoefficients = self.integralCoefficients

        -- compute violation and squared norm
        local violation = -self.rhs:double()
        local sqrnorm = 0.0
        -- (updateViolationAndNorm(i, vals[i], violation, sqrnorm) written out)
        local vals, solval, upper, feastol = self.vals, self.solval, self.upper, self.feastol
        for i = 0, self.rowlen - 1 do
            local aj, si = vals[i], solval[i]
            violation = violation + aj * si
            if not (aj > 0 and si <= feastol) and not (aj < 0 and si >= upper[i] - feastol) then
                sqrnorm = sqrnorm + aj * aj
            end
        end

        -- compute efficacy (distance cut off)
        local efficacy = violation / math_sqrt(sqrnorm)
        -- A NaN efficacy: C++'s `<=` is false, the cut is accepted and
        -- minMirEfficacy becomes a NaN, against which no cmir efficacy is
        -- greater, so cmirCutGenerationHeuristic returns false (bestdelta
        -- stays -1). mirNaN stands for that NaN, decided without comparing
        -- it, as the game's Lua compares a NaN as true.
        if H.isnan(efficacy) then
            mirNaN = true
            tmpRhs, self.rhs = self.rhs, tmpRhs
        elseif allowRejectCut and efficacy <= minEfficacy then
            -- reject cut
            success = false
            self.rhs = HighsCDouble.new(tmpRhs)
        else
            -- accept cut and increase minimum efficiency requirement for cmir cut
            minMirEfficacy = minMirEfficacy + efficacy
            tmpRhs, self.rhs = self.rhs, tmpRhs
        end
    end

    -- restore indices and values; lifting methods do not modify complementation
    -- and, thus, complementation-related data does not have to be restored here.
    self.inds = self.tmpInds
    self.vals = self.tmpVals
    H.tick() -- (the port's yield point)

    if not mirNaN and self:cmirCutGenerationHeuristic(minMirEfficacy, onlyInitialCMIRScale) then
        -- take the cmir cut as it is better
        swapContents(inds_, self.tmpInds)
        swapContents(vals_, self.tmpVals)
        self.inds = inds_
        self.vals = vals_
        return true
    elseif success then
        -- take the previous lifted cut as cmir could not improve
        -- we restore the old complementation vector, right hand side, and values
        self.rhs = HighsCDouble.new(tmpRhs)
        -- note that the solution vector solval also needs to be restored because it
        -- depends on the complementation. it would be OK not to restore solval, if
        -- there would be a guarantee that it is not used from here on.
        self.complementation, self.tmpComplementation = self.tmpComplementation, self.complementation
        self.solval, self.tmpSolval = self.tmpSolval, self.solval
        self.inds = inds_
        self.vals = vals_
        -- restore indicators
        self.integralSupport = saveIntegalSupport
        self.integralCoefficients = saveIntegralCoefficients
        return true
    else
        -- neither cmir nor lifted cut successful
        return false
    end
end
