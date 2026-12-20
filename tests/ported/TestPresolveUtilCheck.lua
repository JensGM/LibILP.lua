-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: scaffolding for the utilities presolve stands on, util/HighsDataStack.h,
-- HighsMatrixSlice.h, HighsDisjointSets.h and HighsLinearSumBounds.{h,cpp}. HiGHS's own tests
-- reach them only through presolve (TestPresolve.lua, TestPresolveRules.lua); until those run and
-- pass, these checks stand in for them. This file goes when the presolve tests pass.
--
--   * HighsDataStack against a plain Lua list over random sequences of pushes, pops, position
--     saves and restores, single values (numbers, booleans, structs) and vectors mixed;
--   * each slice type against the same entries listed plainly, the tree walks against a
--     pre-order and an in-order walk written out here from their definitions;
--   * HighsDisjointSets against a naive labelling over random unions, for both values of its
--     template parameter;
--   * HighsLinearSumBounds against the sums recomputed from scratch after random sequences of its
--     update calls, with the counts of infinite contributions and the residual queries.
local H = dofile("tests/load.lua")()
dofile("tests/load.lua")("util/HighsDataStack", "util/HighsMatrixSlice", "util/HighsLinearSumBounds",
    "util/HighsDisjointSets")

local vec, vecFrom, vecPush = H.vec, H.vecFrom, H.vecPush
local HighsRandom = H.HighsRandom
local inf = math.huge

--------------------------------------------------------------------------
-- HighsDataStack
--------------------------------------------------------------------------

local Struct = {}
Struct.__index = Struct
local function newStruct(a, b, c) return setmetatable({ a = a, b = b, c = c }, Struct) end

local function sameValue(x, y)
    if type(x) ~= type(y) then return false end
    if type(x) ~= "table" then return x == y end
    if rawget(x, "n") ~= nil then
        if x.n ~= y.n then return false end
        for k = 0, x.n - 1 do
            if not sameValue(x[k], y[k]) then return false end
        end
        return true
    end
    return x.a == y.a and x.b == y.b and x.c == y.c and getmetatable(x) == getmetatable(y)
end

local function deepCopy(x)
    if type(x) ~= "table" then return x end
    local copy = {}
    for k, v in pairs(x) do copy[k] = deepCopy(v) end
    return setmetatable(copy, getmetatable(x))
end

-- a random value: kind is "number", "boolean", "struct" or "vector"
local function randomValue(random)
    local kind = random:integer(5)
    if kind == 0 then return "number", random:integer(-1000, 1000) / 8 end
    if kind == 1 then return "boolean", random:bit() end
    if kind == 2 then return "struct", newStruct(random:integer(100), random:fraction(), random:bit()) end
    local v = vec()
    local len = random:integer(4)
    for _ = 1, len do
        if kind == 3 then vecPush(v, random:integer(50))
        else vecPush(v, newStruct(random:integer(10), random:integer(10), false)) end
    end
    return "vector", v
end

-- pops the next value of the kind the model says, in one of the ways a caller may
local function popAs(stack, kind, random)
    if kind == "vector" then
        if random:bit() then
            -- an output vector with old entries in it, longer than what comes back
            local target = vec(7, 7, 7, 7, 7, 7, 7)
            local r = stack:pop(target)
            REQUIRE(rawequal(r, target), "pop(vector) returns the vector it filled")
            return target
        end
        return stack:pop()
    end
    if kind == "struct" and random:bit() then
        local target = newStruct(-1, -1, -1)
        local r = stack:pop(target)
        REQUIRE(rawequal(r, target), "pop(struct) returns the struct it filled")
        return target
    end
    return stack:pop()
end

TEST_CASE("HighsDataStack against a list model", "[presolve_util]", function()
    local random = HighsRandom.new(17)
    for round = 1, 40 do
        local stack = H.HighsDataStack.new()
        -- the model: the values pushed, in order (items[1..#items]), the kinds, and a position
        local items, kinds, originals = {}, {}, {}
        local position = 0
        local saved = {} -- { token = getCurrentDataSize(), count = #items }
        local lastToken = -1
        local copyStack, copyPosition
        for _ = 1, 200 do
            local op = random:integer(10)
            if op <= 3 then
                local kind, value = randomValue(random)
                stack:push(value)
                items[#items + 1] = deepCopy(value)
                kinds[#items] = kind
                originals[#items] = value
                -- the caller changes what it pushed: the stack keeps what was pushed
                if kind == "vector" then
                    if value.n > 0 then value[0] = "changed" end
                    vecPush(value, 99)
                elseif kind == "struct" then
                    value.a = "changed"
                end
            elseif op == 4 then
                local token = stack:getCurrentDataSize()
                CHECK(token >= lastToken, "positions grow with the data")
                if #saved > 0 and saved[#saved].count < #items then CHECK(token > saved[#saved].token) end
                lastToken = token
                saved[#saved + 1] = { token = token, count = #items }
            elseif op == 5 then
                stack:resetPosition()
                position = #items
            elseif op == 6 and #saved > 0 then
                local s = saved[random:integer(#saved) + 1]
                stack:setPosition(s.token)
                position = s.count
            elseif op == 7 and not copyStack then
                stack:resetPosition()
                position = #items
                copyStack = stack:copy()
                copyPosition = position
            elseif position > 0 then
                local count = random:integer(1, position + 1)
                for _ = 1, count do
                    local kind = kinds[position]
                    local got = popAs(stack, kind, random)
                    REQUIRE(sameValue(got, items[position]), ("pop %d of %s"):format(position, kind))
                    -- the caller changes what it got: the stack is unchanged
                    if type(got) == "table" then
                        if kind == "vector" then if got.n > 0 then got[0] = "mine" end else got.a = "mine" end
                    end
                    position = position - 1
                end
            end
        end
        -- and everything once more from the top
        stack:resetPosition()
        for k = #items, 1, -1 do
            REQUIRE(sameValue(popAs(stack, kinds[k], random), items[k]), "final pop " .. k)
        end
        -- the copy holds what was there when it was taken, and has its own position
        if copyStack then
            for k = copyPosition, 1, -1 do
                REQUIRE(sameValue(popAs(copyStack, kinds[k], random), items[k]), "pop of the copy " .. k)
            end
        end
    end
end)

TEST_CASE("HighsDataStack as the postsolve stack uses it", "[presolve_util]", function()
    -- reductionAdded records getCurrentDataSize() after the values of a reduction are pushed;
    -- undo goes back through the reductions with setPosition and pops in reverse order.
    local stack = H.HighsDataStack.new()
    local reductions = {}
    stack:push(newStruct(1, 2, 3))
    stack:push(vec(1, 2))
    stack:push(vec())
    reductions[1] = stack:getCurrentDataSize()
    stack:push(5)
    stack:push(true)
    reductions[2] = stack:getCurrentDataSize()
    stack:push(newStruct("x", "y", "z"))
    reductions[3] = stack:getCurrentDataSize()

    stack:resetPosition()
    REQUIRE(sameValue(stack:pop(), newStruct("x", "y", "z")))
    REQUIRE(stack:pop() == true)
    REQUIRE(stack:pop() == 5)
    local colValues = vec(4, 4, 4)
    stack:pop(colValues)
    REQUIRE(colValues.n == 0)
    local rowValues = vec()
    stack:pop(rowValues)
    REQUIRE(H.vecEqual(rowValues, vec(1, 2)))
    local r = newStruct()
    stack:pop(r)
    REQUIRE(r.a == 1 and r.b == 2 and r.c == 3 and getmetatable(r) == Struct)

    stack:setPosition(reductions[2])
    REQUIRE(stack:pop() == true)
    stack:setPosition(reductions[3])
    REQUIRE(stack:pop().a == "x")
    stack:setPosition(reductions[1])
    REQUIRE(stack:pop().n == 0)
end)

--------------------------------------------------------------------------
-- HighsMatrixSlice
--------------------------------------------------------------------------

local function walk(slice)
    local got = {}
    for index, value, pos in slice:iter() do got[#got + 1] = { index, value, pos } end
    return got
end

local function sameEntries(got, want)
    if #got ~= #want then return false, ("%d entries, expected %d"):format(#got, #want) end
    for k = 1, #want do
        for f = 1, 3 do
            if got[k][f] ~= want[k][f] then
                return false, ("entry %d field %d: %s, expected %s"):format(k, f, tostring(got[k][f]), tostring(want[k][f]))
            end
        end
    end
    return true
end

-- a pool of nodes with random indices and values
local function randomPool(random, size)
    local nodeIndex, nodeValue = vec(), vec()
    for _ = 1, size do
        vecPush(nodeIndex, random:integer(1000))
        vecPush(nodeValue, random:integer(-100, 100) / 4)
    end
    return nodeIndex, nodeValue
end

-- a random binary search tree on some of the nodes of a pool, linked through left and right
local function randomTree(random, size)
    local left, right = H.vecNew(size, -1), H.vecNew(size, -1)
    local keys = {}
    local root = -1
    for node = 0, size - 1 do
        if random:integer(4) ~= 0 then
            keys[node] = random:integer(1000)
            if root == -1 then
                root = node
            else
                local p = root
                while true do
                    if keys[node] < keys[p] then
                        if left[p] == -1 then left[p] = node break end
                        p = left[p]
                    else
                        if right[p] == -1 then right[p] = node break end
                        p = right[p]
                    end
                end
            end
        end
    end
    return left, right, root
end

-- the walks by their definitions: pre-order visits a node, then its left subtree, then its right
-- subtree; in-order visits the left subtree, then the node, then the right subtree
local function preOrder(node, left, right, out)
    if node == -1 then return out end
    out[#out + 1] = node
    preOrder(left[node], left, right, out)
    preOrder(right[node], left, right, out)
    return out
end

local function inOrder(node, left, right, out)
    if node == -1 then return out end
    inOrder(left[node], left, right, out)
    out[#out + 1] = node
    inOrder(right[node], left, right, out)
    return out
end

local function entriesAt(nodes, nodeIndex, nodeValue)
    local want = {}
    for k = 1, #nodes do want[k] = { nodeIndex[nodes[k]], nodeValue[nodes[k]], nodes[k] } end
    return want
end

TEST_CASE("HighsMatrixSlice: empty, compressed and indexed slices", "[presolve_util]", function()
    REQUIRE(#walk(H.HighsEmptySlice.new()) == 0)
    REQUIRE(#walk(H.HighsMatrixSlice.new(H.HighsEmptySlice)) == 0)

    local random = HighsRandom.new(3)
    for _ = 1, 50 do
        local size = random:integer(12)
        local index, value = randomPool(random, size)
        local start = random:integer(size + 1)
        local len = random:integer(size - start + 1)
        -- HighsCompressedSlice(index + start, value + start, len)
        local want = {}
        for k = start, start + len - 1 do want[#want + 1] = { index[k], value[k], nil } end
        REQUIRE(sameEntries(walk(H.HighsCompressedSlice.new(index, value, len, start)), want))
        REQUIRE(sameEntries(walk(H.HighsMatrixSlice.new(H.HighsCompressedSlice, index, value, len, start)), want))
        if start == 0 then
            REQUIRE(sameEntries(walk(H.HighsCompressedSlice.new(index, value, len)), want))
        end

        -- HighsIndexedSlice(index + start, denseValues, len): the value is denseValues[index]
        local dense = {}
        for k = 0, 999 do dense[k] = k * 0.5 - 7 end
        want = {}
        for k = start, start + len - 1 do want[#want + 1] = { index[k], dense[index[k]], nil } end
        REQUIRE(sameEntries(walk(H.HighsIndexedSlice.new(index, dense, len, start)), want))
    end
end)

TEST_CASE("HighsMatrixSlice: triplet list and position slices", "[presolve_util]", function()
    local random = HighsRandom.new(5)
    for _ = 1, 50 do
        local size = random:integer(1, 15)
        local nodeIndex, nodeValue = randomPool(random, size)
        -- a random list through some of the nodes
        local order = {}
        for node = 0, size - 1 do if random:bit() then order[#order + 1] = node end end
        for k = #order, 2, -1 do
            local j = random:integer(1, k + 1)
            order[k], order[j] = order[j], order[k]
        end
        local nodeNext = H.vecNew(size, -2)
        local head = order[1] or -1
        for k = 1, #order do nodeNext[order[k]] = order[k + 1] or -1 end
        local ok, why = sameEntries(walk(H.HighsTripletListSlice.new(nodeIndex, nodeValue, nodeNext, head)),
            entriesAt(order, nodeIndex, nodeValue))
        REQUIRE(ok, why)

        -- HighsTripletPositionSlice: the nodes listed in a vector of positions
        local positions = vecFrom(order)
        ok, why = sameEntries(walk(H.HighsTripletPositionSlice.new(nodeIndex, nodeValue, positions, positions.n)),
            entriesAt(order, nodeIndex, nodeValue))
        REQUIRE(ok, why)
    end

    -- the list slice reads the link when it advances, after the loop body, as ++ does
    local nodeIndex, nodeValue = vec(10, 11, 12, 13), vec(1, 2, 3, 4)
    local nodeNext = vec(1, 2, 3, -1)
    local seen = {}
    for index, _, pos in H.HighsTripletListSlice.new(nodeIndex, nodeValue, nodeNext, 0):iter() do
        seen[#seen + 1] = index
        if pos == 0 then nodeNext[0] = 3 end
    end
    REQUIRE(#seen == 2 and seen[1] == 10 and seen[2] == 13)
    REQUIRE(#walk(H.HighsTripletListSlice.new(nodeIndex, nodeValue, nodeNext, -1)) == 0)
    REQUIRE(#walk(H.HighsTripletPositionSlice.new(nodeIndex, nodeValue, vec(), 0)) == 0)
end)

TEST_CASE("HighsMatrixSlice: tree slices visit in pre-order and in-order", "[presolve_util]", function()
    -- a tree built by hand: node 4 at the root
    --            4
    --          /   \
    --         1     6
    --        / \     \
    --       0   3     5
    --          /
    --         2
    local left = vec(-1, 0, -1, 2, 1, -1, -1)
    local right = vec(-1, 3, -1, -1, 6, -1, 5)
    local nodeIndex = vec(100, 101, 102, 103, 104, 105, 106)
    local nodeValue = vec(0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5)
    local function nodesOf(slice)
        local nodes = {}
        for index, value, pos in slice:iter() do
            REQUIRE(index == nodeIndex[pos] and value == nodeValue[pos])
            nodes[#nodes + 1] = pos
        end
        return table.concat(nodes, " ")
    end
    REQUIRE(nodesOf(H.HighsTripletTreeSlicePreOrder.new(nodeIndex, nodeValue, left, right, 4)) == "4 1 0 3 2 6 5")
    REQUIRE(nodesOf(H.HighsTripletTreeSliceInOrder.new(nodeIndex, nodeValue, left, right, 4)) == "0 1 2 3 4 6 5")
    REQUIRE(table.concat(preOrder(4, left, right, {}), " ") == "4 1 0 3 2 6 5")
    REQUIRE(table.concat(inOrder(4, left, right, {}), " ") == "0 1 2 3 4 6 5")
    REQUIRE(nodesOf(H.HighsTripletTreeSlicePreOrder.new(nodeIndex, nodeValue, left, right, -1)) == "")
    REQUIRE(nodesOf(H.HighsTripletTreeSliceInOrder.new(nodeIndex, nodeValue, left, right, -1)) == "")
    REQUIRE(nodesOf(H.HighsMatrixSlice.new(H.HighsTripletTreeSliceInOrder, nodeIndex, nodeValue, left, right, 1)) ==
        "0 1 2 3")

    local random = HighsRandom.new(9)
    for _ = 1, 100 do
        local size = random:integer(1, 40)
        local nodeIndex2, nodeValue2 = randomPool(random, size)
        local left2, right2, root = randomTree(random, size)
        local ok, why = sameEntries(walk(H.HighsTripletTreeSlicePreOrder.new(nodeIndex2, nodeValue2, left2, right2, root)),
            entriesAt(preOrder(root, left2, right2, {}), nodeIndex2, nodeValue2))
        REQUIRE(ok, why)
        ok, why = sameEntries(walk(H.HighsTripletTreeSliceInOrder.new(nodeIndex2, nodeValue2, left2, right2, root)),
            entriesAt(inOrder(root, left2, right2, {}), nodeIndex2, nodeValue2))
        REQUIRE(ok, why)
    end
end)

--------------------------------------------------------------------------
-- HighsDisjointSets
--------------------------------------------------------------------------

TEST_CASE("HighsDisjointSets against a naive labelling", "[presolve_util]", function()
    local random = HighsRandom.new(11)
    for _, kMinimalRepresentative in ipairs({ false, true }) do
        for round = 1, 30 do
            local n = random:integer(1, 60)
            local sets
            if round % 3 == 0 then
                sets = H.HighsDisjointSets.new(kMinimalRepresentative)
                sets:reset(n)
            else
                sets = H.HighsDisjointSets.new(kMinimalRepresentative, n)
            end
            if not kMinimalRepresentative and round % 2 == 0 then
                sets = H.HighsDisjointSets.new()
                sets:reset(n)
            end
            local label = {}
            for i = 0, n - 1 do label[i] = i end
            for _ = 1, random:integer(2 * n) do
                local a, b = random:integer(n), random:integer(n)
                sets:merge(a, b)
                local la, lb = label[a], label[b]
                if la ~= lb then
                    for i = 0, n - 1 do if label[i] == lb then label[i] = la end end
                end
                -- check a few items now and then, so that path compression meets every shape
                if random:integer(4) == 0 then
                    local i = random:integer(n)
                    local repr = sets:getSet(i)
                    REQUIRE(label[repr] == label[i])
                end
            end
            local size = {}
            for i = 0, n - 1 do size[label[i]] = (size[label[i]] or 0) + 1 end
            for i = 0, n - 1 do
                local repr = sets:getSet(i)
                REQUIRE(label[repr] == label[i], "the representative is in the set")
                REQUIRE(sets:getSet(repr) == repr)
                REQUIRE(sets:getSetSize(repr) == size[label[i]])
                if kMinimalRepresentative then
                    local min = i
                    for j = 0, n - 1 do if label[j] == label[i] and j < min then min = j end end
                    REQUIRE(repr == min, "the representative is the smallest item")
                end
                for _ = 1, 3 do
                    local j = random:integer(n)
                    REQUIRE((sets:getSet(j) == repr) == (label[j] == label[i]))
                end
            end
        end
    end
end)

--------------------------------------------------------------------------
-- HighsLinearSumBounds
--------------------------------------------------------------------------

-- bounds are quarters or infinite, coefficients and scales are exact in binary, so that every
-- sum is exact and is compared with ==
local function randomLower(random)
    if random:integer(4) == 0 then return -inf end
    return random:integer(-40, 40) / 4
end

local function randomUpper(random)
    if random:integer(4) == 0 then return inf end
    return random:integer(-40, 40) / 4
end

local function randomCoef(random)
    local c = random:integer(1, 17) / 2
    if random:bit() then c = -c end
    return c
end

TEST_CASE("HighsLinearSumBounds against sums recomputed from scratch", "[presolve_util]", function()
    local random = HighsRandom.new(23)
    for round = 1, 30 do
        local numVar = random:integer(1, 12)
        local numSums = random:integer(1, 8)
        local varLower, varUpper, implVarLower, implVarUpper = vec(), vec(), vec(), vec()
        local implVarLowerSource, implVarUpperSource = vec(), vec()
        for _ = 1, numVar do
            vecPush(varLower, randomLower(random))
            vecPush(varUpper, randomUpper(random))
            vecPush(implVarLower, randomLower(random))
            vecPush(implVarUpper, randomUpper(random))
            vecPush(implVarLowerSource, random:integer(-1, numSums))
            vecPush(implVarUpperSource, random:integer(-1, numSums))
        end
        local bounds = H.HighsLinearSumBounds.new()
        bounds:setNumSums(numSums)
        bounds:setBoundArrays(varLower, varUpper, implVarLower, implVarUpper, implVarLowerSource, implVarUpperSource)
        -- the model: coef[sum][var]
        local coef = {}
        for s = 0, numSums - 1 do coef[s] = {} end

        local function implLower(sum, var)
            if implVarLowerSource[var] == sum then return varLower[var] end
            return math.max(implVarLower[var], varLower[var])
        end
        local function implUpper(sum, var)
            if implVarUpperSource[var] == sum then return varUpper[var] end
            return math.min(implVarUpper[var], varUpper[var])
        end
        -- from scratch: the finite part and the number of infinite contributions; `lower` and
        -- `upper` give a variable's bounds, `skip` is left out, `replace` = { var, bound } puts
        -- that bound in place of the one of its variable
        local function scratch(sum, wantLower, lower, upper, skip, replace)
            local total, numInf = 0, 0
            for var, c in pairs(coef[sum]) do
                if var ~= skip then
                    local b
                    if (c > 0) == wantLower then b = lower(sum, var) else b = upper(sum, var) end
                    if replace and replace[1] == var then b = replace[2] end
                    if math.abs(b) == inf then numInf = numInf + 1 else total = total + c * b end
                end
            end
            return total, numInf
        end
        local function origLower(_, var) return varLower[var] end
        local function origUpper(_, var) return varUpper[var] end
        local function asSum(total, numInf, wantLower)
            if numInf > 0 then return wantLower and -inf or inf end
            return total
        end

        local function checkSum(sum, where)
            local t, k = scratch(sum, true, implLower, implUpper)
            REQUIRE(bounds:getNumInfSumLower(sum) == k, where .. ": numInfSumLower")
            REQUIRE(bounds:getSumLower(sum) == asSum(t, k, true), where .. ": sumLower")
            local offset = random:integer(-8, 8) / 4
            REQUIRE(bounds:getSumLower(sum, offset) == asSum(t + offset, k, true), where .. ": sumLower+offset")
            REQUIRE(bounds:getSumLower(sum, H.HighsCDouble.new(offset)) == asSum(t + offset, k, true))
            t, k = scratch(sum, false, implLower, implUpper)
            REQUIRE(bounds:getNumInfSumUpper(sum) == k, where .. ": numInfSumUpper")
            REQUIRE(bounds:getSumUpper(sum) == asSum(t, k, false), where .. ": sumUpper")
            REQUIRE(bounds:getSumUpper(sum, offset) == asSum(t + offset, k, false))
            t, k = scratch(sum, true, origLower, origUpper)
            REQUIRE(bounds:getNumInfSumLowerOrig(sum) == k, where .. ": numInfSumLowerOrig")
            REQUIRE(bounds:getSumLowerOrig(sum) == asSum(t, k, true), where .. ": sumLowerOrig")
            REQUIRE(bounds:getSumLowerOrig(sum, offset) == asSum(t + offset, k, true))
            t, k = scratch(sum, false, origLower, origUpper)
            REQUIRE(bounds:getNumInfSumUpperOrig(sum) == k, where .. ": numInfSumUpperOrig")
            REQUIRE(bounds:getSumUpperOrig(sum) == asSum(t, k, false), where .. ": sumUpperOrig")
            REQUIRE(bounds:getSumUpperOrig(sum, offset) == asSum(t + offset, k, false))

            -- residuals, without and with a bound variable whose bound is replaced
            local vars = {}
            for var in pairs(coef[sum]) do vars[#vars + 1] = var end
            table.sort(vars)
            for _, var in ipairs(vars) do
                local c = coef[sum][var]
                REQUIRE(bounds:getImplVarLower(sum, var) == implLower(sum, var))
                REQUIRE(bounds:getImplVarUpper(sum, var) == implUpper(sum, var))
                t, k = scratch(sum, true, implLower, implUpper, var)
                REQUIRE(bounds:getResidualSumLower(sum, var, c) == asSum(t, k, true), where .. ": residual lower")
                t, k = scratch(sum, false, implLower, implUpper, var)
                REQUIRE(bounds:getResidualSumUpper(sum, var, c) == asSum(t, k, false), where .. ": residual upper")
                t, k = scratch(sum, true, origLower, origUpper, var)
                REQUIRE(bounds:getResidualSumLowerOrig(sum, var, c) == asSum(t, k, true), where .. ": residual lower orig")
                t, k = scratch(sum, false, origLower, origUpper, var)
                REQUIRE(bounds:getResidualSumUpperOrig(sum, var, c) == asSum(t, k, false), where .. ": residual upper orig")
                local other = vars[random:integer(1, #vars + 1)]
                if other ~= var then
                    local bc = coef[sum][other]
                    local value = random:bit() and randomLower(random) or randomUpper(random)
                    t, k = scratch(sum, true, implLower, implUpper, var, { other, value })
                    REQUIRE(bounds:getResidualSumLower(sum, var, c, other, bc, value) == asSum(t, k, true),
                        where .. ": residual lower with bound variable")
                    t, k = scratch(sum, false, implLower, implUpper, var, { other, value })
                    REQUIRE(bounds:getResidualSumUpper(sum, var, c, other, bc, value) == asSum(t, k, false),
                        where .. ": residual upper with bound variable")
                    t, k = scratch(sum, true, origLower, origUpper, var, { other, value })
                    REQUIRE(bounds:getResidualSumLowerOrig(sum, var, c, other, bc, value) == asSum(t, k, true),
                        where .. ": residual lower orig with bound variable")
                    t, k = scratch(sum, false, origLower, origUpper, var, { other, value })
                    REQUIRE(bounds:getResidualSumUpperOrig(sum, var, c, other, bc, value) == asSum(t, k, false),
                        where .. ": residual upper orig with bound variable")
                end
            end
        end

        local function sumsOf(var)
            local list = {}
            for s = 0, numSums - 1 do if coef[s][var] then list[#list + 1] = s end end
            return list
        end

        for step = 1, 120 do
            local op = random:integer(9)
            local sum, var = random:integer(numSums), random:integer(numVar)
            local where = ("round %d step %d op %d"):format(round, step, op)
            if op <= 1 then
                if not coef[sum][var] then
                    local c = randomCoef(random)
                    coef[sum][var] = c
                    bounds:add(sum, var, c)
                end
            elseif op == 2 then
                if coef[sum][var] then
                    bounds:remove(sum, var, coef[sum][var])
                    coef[sum][var] = nil
                end
            elseif op == 3 then
                local old = varUpper[var]
                varUpper[var] = randomUpper(random)
                for _, s in ipairs(sumsOf(var)) do bounds:updatedVarUpper(s, var, coef[s][var], old) end
            elseif op == 4 then
                local old = varLower[var]
                varLower[var] = randomLower(random)
                for _, s in ipairs(sumsOf(var)) do bounds:updatedVarLower(s, var, coef[s][var], old) end
            elseif op == 5 then
                local old, oldSource = implVarUpper[var], implVarUpperSource[var]
                implVarUpper[var] = randomUpper(random)
                implVarUpperSource[var] = random:integer(-1, numSums)
                for _, s in ipairs(sumsOf(var)) do
                    bounds:updatedImplVarUpper(s, var, coef[s][var], old, oldSource)
                end
            elseif op == 6 then
                local old, oldSource = implVarLower[var], implVarLowerSource[var]
                implVarLower[var] = randomLower(random)
                implVarLowerSource[var] = random:integer(-1, numSums)
                for _, s in ipairs(sumsOf(var)) do
                    bounds:updatedImplVarLower(s, var, coef[s][var], old, oldSource)
                end
            elseif op == 7 then
                local scales = { 2, -1, -0.5, 4, 0.25, -2 }
                local scale = scales[random:integer(1, #scales + 1)]
                bounds:sumScaled(sum, scale)
                for v, c in pairs(coef[sum]) do coef[sum][v] = c * scale end
            elseif op == 8 then
                -- a coefficient changed (or added or removed), and whether the bounds stay valid
                local oldCoef = coef[sum][var] or 0.0
                local newCoef = random:integer(3) == 0 and 0.0 or randomCoef(random)
                local lo, klo = scratch(sum, true, implLower, implUpper)
                local up, kup = scratch(sum, false, implLower, implUpper)
                local valid = bounds:implBndsValidAfterCoefChange(sum, var, oldCoef, newCoef)
                coef[sum][var] = newCoef ~= 0.0 and newCoef or nil
                local lo2, klo2 = scratch(sum, true, implLower, implUpper)
                local up2, kup2 = scratch(sum, false, implLower, implUpper)
                REQUIRE(valid == (klo2 <= klo and lo2 >= lo and kup2 <= kup and up2 <= up), where .. ": valid")
            else
                -- shrink: some sums go, the others move down
                local newIndices = vec()
                local newCoefs, newSize = {}, 0
                for s = 0, numSums - 1 do
                    if numSums > 1 and random:integer(3) == 0 then
                        vecPush(newIndices, -1)
                    else
                        vecPush(newIndices, newSize)
                        newCoefs[newSize] = coef[s]
                        newSize = newSize + 1
                    end
                end
                if newSize > 0 then
                    bounds:shrink(newIndices, newSize)
                    coef, numSums = newCoefs, newSize
                    -- the sources name sums too, and are renumbered as presolve renumbers them
                    -- (a source that was a removed sum names none: it was the source only for
                    -- that sum, so no remaining sum changes)
                    for v = 0, numVar - 1 do
                        local ls, us = implVarLowerSource[v], implVarUpperSource[v]
                        if ls ~= -1 then implVarLowerSource[v] = newIndices[ls] end
                        if us ~= -1 then implVarUpperSource[v] = newIndices[us] end
                    end
                    for s = 0, numSums - 1 do checkSum(s, where .. " after shrink") end
                    -- and the sums grow again, the new ones empty
                    if random:bit() then
                        bounds:setNumSums(numSums + 2)
                        for s = numSums, numSums + 1 do coef[s] = {} end
                        numSums = numSums + 2
                        for s = 0, numSums - 1 do checkSum(s, where .. " after growing") end
                    end
                end
            end
            if op ~= 9 then checkSum(sum < numSums and sum or 0, where) end
        end
        for s = 0, numSums - 1 do checkSum(s, ("round %d end"):format(round)) end
    end
end)
