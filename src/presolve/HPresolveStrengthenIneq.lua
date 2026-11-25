-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveStrengthenIneq.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- strengthenInequalities(postsolve_stack, num_strengthened) returns the
-- result and num_strengthened. The comparisons of HighsCDouble values are
-- those of their double values, as in HiGHS.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveStrengthenIneq.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local pairAdd, pairSub, pairMinus, pairTimes, pairTimesNum =
    HighsCDouble.pairAdd, HighsCDouble.pairSub, HighsCDouble.pairMinus, HighsCDouble.pairTimes, HighsCDouble.pairTimesNum
local factor = 134217729 -- (HighsCDouble's split factor, double((1 << 27) + 1))
local math_max = math.max
local band = bit.band


function HPresolve:strengthenInequalities(postsolve_stack, num_strengthened)
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local Avalue, Arow, Acol = self.Avalue, self.Arow, self.Acol
    local ARleft, ARright = self.ARleft, self.ARright
    local rowsize = self.rowsize
    local result

    local complementation = H.vec()
    local reducedcost = H.vec()
    local upper = H.vec()
    local indices = H.vec()
    local positions = H.vec()
    local stack = H.vec()
    local coefs = H.vec()
    local cover = H.vec()

    num_strengthened = 0
    -- Check for timeout according to this frequency
    local check_time_frequency = 100

    for row = 0, model.num_row_ - 1 do
        H.tick() -- (the port's yield point)
        -- (`continue` in the C++ is a break out of this repeat ... until true block)
        repeat
            if rowsize[row] <= 1 then break end
            if self:isRanged(row) then break end

            -- do not run on very dense rows as this could get expensive
            local rowsize_limit = math_max(1000, math.floor((model.num_col_ - self.numDeletedCols) / 20))
            if rowsize[row] > rowsize_limit then break end

            local maxviolation
            local continuouscontribution = HighsCDouble.new(0.0)
            -- maximum contribution of negligible terms not used in covers; a term is
            -- negligible if its maximum contribution is at most primal_feastol
            local smallcontribution = HighsCDouble.new(0.0)
            local scale

            if model.row_lower_[row] ~= -kHighsInf then
                -- ax >= lb, treat as -ax <= -lb --> -ax + lb <= 0
                maxviolation = HighsCDouble.new(model.row_lower_[row])
                scale = -1.0
            else
                -- ax <= ub --> ax - ub <= 0
                maxviolation = HighsCDouble.new(-model.row_upper_[row])
                scale = 1.0
            end

            H.vecClear(complementation)
            H.vecClear(reducedcost)
            H.vecClear(upper)
            H.vecClear(indices)
            H.vecClear(positions)
            H.vecPush(stack, self.rowroot[row])

            local skiprow = false

            -- (the walk below writes out the vector helpers, with the stack's
            -- length in sn and the lengths of the five vectors, which grow
            -- together, in nk; the pair operations pairMinus, pairTimesNum and
            -- pairAdd are written out, and maxviolation, continuouscontribution
            -- and smallcontribution, new tables nothing else refers to, are held
            -- as pairs during the walk and written back after it)
            local col_lower, col_upper, integrality = model.col_lower_, model.col_upper_, model.integrality_
            local kContinuous = HighsVarType.kContinuous
            local mh, ml = maxviolation.hi, maxviolation.lo
            local cch, ccl = continuouscontribution.hi, continuouscontribution.lo
            local sch, scl = smallcontribution.hi, smallcontribution.lo
            local sn = stack.n
            local nk = reducedcost.n
            while sn ~= 0 do
                -- pop element from stack
                sn = sn - 1
                local pos = stack[sn]
                stack[sn] = nil

                -- add non-zeros to stack
                local child = ARright[pos]
                if child ~= -1 then
                    stack[sn] = child
                    sn = sn + 1
                end
                child = ARleft[pos]
                if child ~= -1 then
                    stack[sn] = child
                    sn = sn + 1
                end

                -- get column index
                local col = Acol[pos]

                -- skip row if a column bound is not finite
                local cl, cu = col_lower[col], col_upper[col]
                skiprow = cl == -kHighsInf or cu == kHighsInf
                if skiprow then break end

                -- compute maximum violation
                -- scale =  1:  ax <=  ub --> violation =  ax - ub > 0
                -- scale = -1: -ax <= -lb --> violation = -ax + lb > 0
                -- this means that for scale = 1 we sum up an upper bound on constraint
                -- activity, and for scale = -1 we sum up a lower bound on constraint
                -- activity.
                -- (the HighsCDouble temporaries on pairs; ub becomes a table only
                -- where it is stored)
                local comp
                local weight = Avalue[pos] * scale
                -- ub = HighsCDouble.new(model.col_upper_[col]) - HighsCDouble.new(model.col_lower_[col]):
                -- pairMinus(cu, 0.0, cl, 0.0)
                local b = -cl
                local x = cu + b
                local z = x - cu
                local uhi, ulo = x, ((cu - (x - z)) + (b - z)) + 0.0 - 0.0
                local bnd
                if weight > 0 then
                    comp = 1
                    -- maxviolation:add(HighsCDouble.new(model.col_upper_[col]) * weight)
                    bnd = cu
                else
                    comp = -1
                    -- maxviolation:add(HighsCDouble.new(model.col_lower_[col]) * weight)
                    bnd = cl
                end
                -- th, tl = pairTimesNum(bnd, 0.0, weight)
                local hi = bnd * weight
                local s = factor * bnd
                local a1 = s - (s - bnd)
                local a2 = bnd - a1
                s = factor * weight
                local b1 = s - (s - weight)
                local b2 = weight - b1
                local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
                local c = 0.0 * weight
                x = c + hi
                z = x - c
                local th, tl = x, lo + ((c - (x - z)) + (hi - z))
                if comp == -1 then weight = -weight end
                -- mh, ml = pairAdd(mh, ml, th, tl)
                x = th + mh
                z = x - th
                mh, ml = x, (ml + ((th - (x - z)) + (mh - z))) + tl

                -- weight * ub: th, tl = pairTimesNum(uhi, ulo, weight)
                hi = uhi * weight
                s = factor * uhi
                a1 = s - (s - uhi)
                a2 = uhi - a1
                s = factor * weight
                b1 = s - (s - weight)
                b2 = weight - b1
                lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
                c = ulo * weight
                x = c + hi
                z = x - c
                th, tl = x, lo + ((c - (x - z)) + (hi - z))
                if integrality[col] == kContinuous then
                    -- continuouscontribution:add(weight * ub): pairAdd(cch, ccl, th, tl)
                    x = th + cch
                    z = x - th
                    cch, ccl = x, (ccl + ((th - (x - z)) + (cch - z))) + tl
                elseif th + tl <= primal_feastol then -- (weight * ub):le(primal_feastol)
                    -- smallcontribution:add(weight * ub): pairAdd(sch, scl, th, tl)
                    x = th + sch
                    z = x - th
                    sch, scl = x, (scl + ((th - (x - z)) + (sch - z))) + tl
                else
                    indices[nk] = nk -- (reducedcost.n)
                    positions[nk] = pos
                    reducedcost[nk] = HighsCDouble.new(weight)
                    complementation[nk] = comp
                    upper[nk] = HighsCDouble.new(uhi, ulo)
                    nk = nk + 1
                    indices.n, positions.n, reducedcost.n, complementation.n, upper.n = nk, nk, nk, nk, nk
                end
            end
            stack.n = sn
            maxviolation.hi, maxviolation.lo = mh, ml
            continuouscontribution.hi, continuouscontribution.lo = cch, ccl
            smallcontribution.hi, smallcontribution.lo = sch, scl

            -- Check for timeout according to frequency, unless a particularly
            -- dense row has just been analysed
            if band(row, check_time_frequency) == 0 or 10 * rowsize[row] > rowsize_limit then
                result = self:checkTimeLimit()
                if result ~= Result.kOk then return result, num_strengthened end
            end

            if skiprow then
                H.vecClear(stack)
                break
            end

            -- maxviolation <= 0 implies that the constraint is redundant:
            -- scale =  1: upper bound on activity <= model->row_upper_[row]
            -- scale = -1: model->row_lower_[row]  <= lower bound on activity
            if maxviolation:le(primal_feastol) then
                result = self:rowPresolve(postsolve_stack, row)
                if result ~= Result.kOk then return result, num_strengthened end
                break
            end

            local smallVal = H.stdmax(100 * primal_feastol, primal_feastol * maxviolation:double())
            while true do
                H.tick() -- (the port's yield point)
                if (maxviolation - continuouscontribution - smallcontribution):le(smallVal) or indices.n == 0 then
                    break
                end

                H.HPresolveSort(indices, 0, indices.n, function(i1, i2)
                    -- std::make_pair(reducedcost[i1], i1) > std::make_pair(reducedcost[i2], i2)
                    -- (HighsCDouble.double(reducedcost[i]) written out: the elements are HighsCDouble)
                    local c1, c2 = reducedcost[i1], reducedcost[i2]
                    local r1, r2 = c1.hi + c1.lo, c2.hi + c2.lo
                    if r2 < r1 then return true end
                    if r1 < r2 then return false end
                    return i2 < i1
                end)

                local lambda = maxviolation - continuouscontribution - smallcontribution

                H.vecClear(cover)

                -- (lambda, a new object nothing else refers to, is kept in lh, ll during
                -- the loop and written back after it; pairTimes, pairMinus and pairSub
                -- written out)
                local lh, ll = lambda.hi, lambda.lo
                for i = indices.n, 1, -1 do
                    if i % 32 == 0 then H.tick() end -- (the port's yield point)
                    local index = indices[i - 1]
                    -- delta = upper[index] * reducedcost[index]: pairTimes(u.hi, u.lo, r.hi, r.lo)
                    local u, r = upper[index], reducedcost[index]
                    local ahi, alo, vhi, vlo = u.hi, u.lo, r.hi, r.lo
                    local hi = ahi * vhi
                    local s = factor * ahi
                    local a1 = s - (s - ahi)
                    local a2 = ahi - a1
                    s = factor * vhi
                    local b1 = s - (s - vhi)
                    local b2 = vhi - b1
                    local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
                    local c = alo * vhi
                    local x = c + hi
                    local z = x - c
                    lo = lo + ((c - (x - z)) + (hi - z))
                    hi = x
                    c = ahi * vlo
                    x = c + hi
                    z = x - c
                    local dhi, dlo = x, lo + ((c - (x - z)) + (hi - z))

                    -- upper[index]:le(1000.0) and reducedcost[index]:gt(smallVal) and (lambda - delta):le(smallVal)
                    local inCover = false
                    if ahi + alo <= 1000.0 and vhi + vlo > smallVal then
                        -- pairMinus(lh, ll, dhi, dlo), then its double
                        local b = -dhi
                        x = lh + b
                        z = x - lh
                        inCover = x + (((lh - (x - z)) + (b - z)) + ll - dlo) <= smallVal
                    end
                    if inCover then
                        H.vecPush(cover, index)
                    else
                        -- lambda:sub(delta): pairSub(lh, ll, dhi, dlo)
                        local a = -dhi
                        x = a + lh
                        z = x - a
                        lh, ll = x, (ll + ((a - (x - z)) + (lh - z))) - dlo
                    end
                end
                lambda.hi, lambda.lo = lh, ll

                if cover.n == 0 or lambda:le(smallVal) then break end

                -- std::min_element with the comparator below: the first smallest
                local function coverLess(i1, i2)
                    if reducedcost[i1]:le(1e-3) or reducedcost[i2]:le(1e-3) then
                        return reducedcost[i1]:gt(reducedcost[i2])
                    end
                    return reducedcost[i1]:lt(reducedcost[i2])
                end
                local alpos = cover[0]
                for i = 1, cover.n - 1 do
                    if coverLess(cover[i], alpos) then alpos = cover[i] end
                end

                local al = reducedcost[alpos]
                H.vecResize(coefs, cover.n)
                local coverrhs = HighsCDouble.new(HighsCDouble.max(HighsCDouble.ceil(lambda / al - primal_feastol), 1.0))
                local slackupper = -coverrhs

                local step = HighsCDouble.new(kHighsInf)
                for i = 0, cover.n - 1 do
                    coefs[i] = HighsCDouble.ceil(HighsCDouble.min(reducedcost[cover[i]], lambda) / al -
                        options.small_matrix_value):double()
                    slackupper:add(upper[cover[i]] * coefs[i])
                    step = HighsCDouble.new(HighsCDouble.min(step, reducedcost[cover[i]] / coefs[i]))
                end
                step = HighsCDouble.new(HighsCDouble.min(step, maxviolation / coverrhs))
                maxviolation:sub(step * coverrhs)

                -- only the cover members' reduced costs change, so only they can become
                -- negligible; move their maximum contribution to smallcontribution and
                -- set their reduced cost to zero, so that they are removed below
                for i = 0, cover.n - 1 do
                    local index = cover[i]
                    reducedcost[index]:sub(step * coefs[i])
                    if (reducedcost[index] * upper[index]):le(primal_feastol) then
                        if reducedcost[index]:gt(0.0) then
                            smallcontribution:add(reducedcost[index] * upper[index])
                        end
                        reducedcost[index] = HighsCDouble.new(0.0)
                    end
                end

                -- terms with non-positive reduced cost contribute nothing
                local k = 0
                for i = 0, indices.n - 1 do
                    if not reducedcost[indices[i]]:le(0.0) then
                        indices[k] = indices[i]
                        k = k + 1
                    end
                end
                indices.n = k
                if (step * slackupper):le(primal_feastol) then
                    smallcontribution:add(step * slackupper)
                else
                    H.vecPush(indices, reducedcost.n)
                    H.vecPush(reducedcost, step)
                    H.vecPush(upper, slackupper)
                end
            end

            local threshold = (maxviolation + primal_feastol):double()

            local k = 0
            for i = 0, indices.n - 1 do
                local index = indices[i]
                if not (index >= positions.n or HighsCDouble.abs(reducedcost[index]):le(threshold)) then
                    indices[k] = index
                    k = k + 1
                end
            end
            indices.n = k
            if indices.n == 0 then break end

            -- rhs is changed in place
            ---@param rhs HighsCDouble
            ---@param direction number
            local function updateNonZeros(row, rhs, direction)
                for t = 0, indices.n - 1 do
                    local i = indices[t]
                    local coefdelta = direction * (reducedcost[i] - maxviolation)
                    local col = Acol[positions[i]]

                    if complementation[i] == -1 then
                        rhs:add(coefdelta * model.col_lower_[col])
                        self:addToMatrix(row, col, coefdelta:double())
                    else
                        rhs:sub(coefdelta * model.col_upper_[col])
                        self:addToMatrix(row, col, (-coefdelta):double())
                    end
                end
            end

            -- update / add non-zeros
            if scale < 0 then
                local lhs = HighsCDouble.new(model.row_lower_[row])
                updateNonZeros(row, lhs, -1)
                self:changeRowLower(row, lhs:double())
            else
                local rhs = HighsCDouble.new(model.row_upper_[row])
                updateNonZeros(row, rhs, 1)
                self:changeRowUpper(row, rhs:double())
            end

            num_strengthened = num_strengthened + indices.n
        until true
    end

    return Result.kOk, num_strengthened
end
