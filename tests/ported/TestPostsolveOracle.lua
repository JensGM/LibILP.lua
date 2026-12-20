-- Not from HiGHS: the port's own check of presolve/HighsPostsolveStack against
-- the reference solver (PORTING.md, "Method", step 3).
--
-- A wrong postsolve gives wrong answers silently, so each kind of reduction is
-- checked on its own: a small LP is built by hand, the reduction is applied by
-- hand (the reduced LP is what remains), the matching record is pushed on a
-- postsolve stack, an optimal primal and dual solution and basis of the
-- reduced LP from HiGHS itself (highspy 1.16.0) is undone, and the result must
-- be primal feasible, dual feasible and complementary for the ORIGINAL LP,
-- with the reference solver's optimal objective, and its basis must have as
-- many basic variables as the original LP has rows.
--
-- The numbers in FIXTURE are printed by tests/oracle/oracle_postsolve.py,
-- which also checks that each reduced LP has the optimal objective of its
-- original. The push calls below are those HPresolve makes for the
-- reduction, with the slices it passes (a column or row of the original
-- matrix, as a vector of nonzeros).
local H = dofile("tests/load.lua")()
H = dofile("tests/load.lua")("presolve/HighsPostsolveStack")

local vec, vecFrom = H.vec, H.vecFrom
local kHighsInf = H.kHighsInf

-- While util/HighsDataStack.lua is not on disk, a stand-in with the interface
-- of util/HighsDataStack.h (push, pop, getCurrentDataSize, setPosition,
-- resetPosition) holds the values of each stack of this file.
local DataStack
do
    local file = io.open("src/util/HighsDataStack.lua")
    if file then
        file:close()
        dofile("tests/load.lua")("util/HighsDataStack")
    end
    if not H.HighsDataStack then
        DataStack = {}
        DataStack.__index = DataStack
        function DataStack.new() return setmetatable({ data = {}, size = 0, position = 0 }, DataStack) end
        function DataStack:resetPosition() self.position = self.size end
        function DataStack:push(r)
            self.size = self.size + 1
            self.data[self.size] = r
        end
        function DataStack:pop()
            local r = self.data[self.position]
            self.position = self.position - 1
            return r
        end
        function DataStack:setPosition(position) self.position = position end
        function DataStack:getCurrentDataSize() return self.size end
    end
end

local function newStack()
    local stack = H.HighsPostsolveStack.new()
    if DataStack then stack.reductionValues = DataStack.new() end
    return stack
end

local FIXTURE = {}
FIXTURE["fixed-col"] = {
    orig = { c = { 1, 2, 1.5, 3, -1, 0 }, lb = { 0, 0.5, 0, 0, 0, -math.huge }, ub = { 10, 0.5, 10, 4, 1, math.huge }, A = { { 1, 1, 1, 0, 0.5, 0 }, { 1, -1, 0, 1, 0, 0 }, { 1, 0, -1, 0, 0, 0 } }, rl = { 2, -math.huge, -0.5 }, ru = { math.huge, 1, math.huge }, offset = 0.0, obj = 1.0 },
    reduced = { c = { 1, 1.5 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 1 }, { 1, 0 }, { 1, -1 } }, rl = { 1, -math.huge, -0.5 }, ru = { math.huge, 1.5, math.huge }, offset = 0.0, obj = 1.0, col_value = { 1.0, 0.0 }, col_dual = { 0.0, 0.5 }, row_value = { 1.0, 1.0, 1.0 }, row_dual = { 1.0, -0.0, -0.0 }, col_status = { 1, 0 }, row_status = { 0, 1, 1 } },
}
FIXTURE["singleton-row"] = {
    orig = { c = { 2, 1 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 1 }, { 2, 0 }, { 1, 1 } }, rl = { 3, 2, -math.huge }, ru = { math.huge, math.huge, 100 }, offset = 0.0, obj = 4.0 },
    reduced = { c = { 2, 1 }, lb = { 1, 0 }, ub = { 10, 10 }, A = { { 1, 1 } }, rl = { 3 }, ru = { math.huge }, offset = 0.0, obj = 4.0, col_value = { 1.0, 2.0 }, col_dual = { 1.0, 0.0 }, row_value = { 3.0 }, row_dual = { 1.0 }, col_status = { 0, 1 }, row_status = { 0 } },
}
FIXTURE["forcing-row"] = {
    orig = { c = { 1, -1, 1 }, lb = { 0, 0, 0 }, ub = { 10, 10, 10 }, A = { { 1, 1, 0 }, { 0, 1, 1 } }, rl = { -math.huge, 1 }, ru = { 0, math.huge }, offset = 0.0, obj = 1.0 },
    reduced = { c = { 1 }, lb = { 0 }, ub = { 10 }, A = { { 1 } }, rl = { 1 }, ru = { math.huge }, offset = 0.0, obj = 1.0, col_value = { 1.0 }, col_dual = { 0.0 }, row_value = { 1.0 }, row_dual = { 1.0 }, col_status = { 1 }, row_status = { 0 } },
}
FIXTURE["forcing-column"] = {
    orig = { c = { 0, 1, 2 }, lb = { 0, 0, 0 }, ub = { math.huge, 10, 10 }, A = { { 1, 1, 0 }, { 0, 1, 1 } }, rl = { 2, 1 }, ru = { math.huge, math.huge }, offset = 0.0, obj = 1.0 },
    reduced = { c = { 1, 2 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 1 } }, rl = { 1 }, ru = { math.huge }, offset = 0.0, obj = 1.0, col_value = { 1.0, 0.0 }, col_dual = { 0.0, 1.0 }, row_value = { 1.0 }, row_dual = { 1.0 }, col_status = { 1, 0 }, row_status = { 0 } },
}
FIXTURE["free-col-substitution"] = {
    orig = { c = { 1, 1, -2 }, lb = { -math.huge, 0, 0 }, ub = { math.huge, 10, 10 }, A = { { 1, -1, -1 }, { 1, 0, 1 } }, rl = { 1, -math.huge }, ru = { 1, 5 }, offset = 0.0, obj = -1.0 },
    reduced = { c = { 2, -1 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 2 } }, rl = { -math.huge }, ru = { 4 }, offset = 1.0, obj = -1.0, col_value = { 0.0, 2.0 }, col_dual = { 2.5, 0.0 }, row_value = { 4.0 }, row_dual = { -0.5 }, col_status = { 0, 1 }, row_status = { 2 } },
}
FIXTURE["doubleton-equation"] = {
    orig = { c = { -2, -1, 1 }, lb = { 0, 0, 0 }, ub = { 10, 4, 10 }, A = { { 1, 2, 0 }, { 0, 1, 1 } }, rl = { 6, 2 }, ru = { 6, math.huge }, offset = 0.0, obj = -10.0 },
    reduced = { c = { -1.5, 1 }, lb = { 0, 0 }, ub = { 6, 10 }, A = { { -0.5, 1 } }, rl = { -1 }, ru = { math.huge }, offset = -3.0, obj = -10.0, col_value = { 6.0, 2.0 }, col_dual = { -1.0, 0.0 }, row_value = { -1.0 }, row_dual = { 1.0 }, col_status = { 2, 1 }, row_status = { 0 } },
}
FIXTURE["duplicate-row"] = {
    orig = { c = { 1, 2 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 1 }, { 2, 2 }, { 1, -1 } }, rl = { 2, 3, -math.huge }, ru = { math.huge, math.huge, 1 }, offset = 0.0, obj = 2.5 },
    reduced = { c = { 1, 2 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 2, 2 }, { 1, -1 } }, rl = { 4, -math.huge }, ru = { math.huge, 1 }, offset = 0.0, obj = 2.5, col_value = { 1.5, 0.5 }, col_dual = { 0.0, 0.0 }, row_value = { 4.0, 1.0 }, row_dual = { 0.75, -0.5 }, col_status = { 1, 1 }, row_status = { 0, 2 } },
}
FIXTURE["duplicate-column"] = {
    orig = { c = { 1, 2, 3 }, lb = { 0, 0, 0 }, ub = { 2, 3, 10 }, A = { { 1, 2, 1 }, { 1, 2, -1 } }, rl = { 5, -math.huge }, ru = { math.huge, 4 }, offset = 0.0, obj = 6.0 },
    reduced = { c = { 1, 3 }, lb = { 0, 0 }, ub = { 8, 10 }, A = { { 1, 1 }, { 1, -1 } }, rl = { 5, -math.huge }, ru = { math.huge, 4 }, offset = 0.0, obj = 6.0, col_value = { 4.5, 0.5 }, col_dual = { 0.0, 0.0 }, row_value = { 5.0, 4.0 }, row_dual = { 2.0, -1.0 }, col_status = { 1, 1 }, row_status = { 0, 2 } },
}
FIXTURE["equality-row-addition"] = {
    orig = { c = { 1, 2, 1 }, lb = { 0, 0, 0 }, ub = { 10, 10, 10 }, A = { { 1, 1, 0 }, { 1, 1, 1 } }, rl = { 2, 3 }, ru = { 2, math.huge }, offset = 0.0, obj = 3.0 },
    reduced = { c = { 1, 2, 1 }, lb = { 0, 0, 0 }, ub = { 10, 10, 10 }, A = { { 1, 1, 0 }, { 0, 0, 1 } }, rl = { 2, 1 }, ru = { 2, math.huge }, offset = 0.0, obj = 3.0, col_value = { 2.0, 0.0, 1.0 }, col_dual = { 0.0, 1.0, 0.0 }, row_value = { 2.0, 1.0 }, row_dual = { 1.0, 1.0 }, col_status = { 1, 0, 1 }, row_status = { 2, 0 } },
}
FIXTURE["equality-row-additions"] = {
    orig = { c = { 1, 2, 1 }, lb = { 0, 0, 0 }, ub = { 10, 10, 10 }, A = { { 1, 1, 0 }, { 1, 1, 1 }, { 2, 2, -1 } }, rl = { 2, 3, -math.huge }, ru = { 2, math.huge, 5 }, offset = 0.0, obj = 3.0 },
    reduced = { c = { 1, 2, 1 }, lb = { 0, 0, 0 }, ub = { 10, 10, 10 }, A = { { 1, 1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } }, rl = { 2, 1, -math.huge }, ru = { 2, math.huge, 1 }, offset = 0.0, obj = 3.0, col_value = { 2.0, 0.0, 1.0 }, col_dual = { 0.0, 1.0, 0.0 }, row_value = { 2.0, 1.0, -1.0 }, row_dual = { 1.0, 1.0, -0.0 }, col_status = { 1, 0, 1 }, row_status = { 2, 0, 1 } },
}
FIXTURE["implied-equation"] = {
    orig = { c = { 2, 1 }, lb = { 0, 0 }, ub = { 2, math.huge }, A = { { 1, 1 }, { 1, 3 } }, rl = { 2, 3 }, ru = { 10, math.huge }, offset = 0.0, obj = 2.0 },
    reduced = { c = { 2, 1 }, lb = { 0, -math.huge }, ub = { 2, math.huge }, A = { { 1, 1 }, { 1, 3 } }, rl = { 2, 3 }, ru = { 2, math.huge }, offset = 0.0, obj = 2.0, col_value = { 0.0, 2.0 }, col_dual = { 1.0, 0.0 }, row_value = { 2.0, 6.0 }, row_dual = { 1.0, -0.0 }, col_status = { 0, 1 }, row_status = { 2, 1 } },
}
FIXTURE["zero-cost-singleton"] = {
    orig = { c = { 1, 2, 0 }, lb = { 0, 0, 0 }, ub = { 10, 10, 1 }, A = { { 1, 1, 1 }, { 1, -1, 0 } }, rl = { 2, -2 }, ru = { 4, math.huge }, offset = 0.0, obj = 1.0 },
    reduced = { c = { 1, 2 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 1 }, { 1, -1 } }, rl = { 1, -2 }, ru = { 4, math.huge }, offset = 0.0, obj = 1.0, col_value = { 1.0, 0.0 }, col_dual = { 0.0, 1.0 }, row_value = { 1.0, 1.0 }, row_dual = { 1.0, -0.0 }, col_status = { 1, 0 }, row_status = { 0, 1 } },
}
FIXTURE["linear-transform"] = {
    orig = { c = { 1, 3 }, lb = { 2, 0 }, ub = { 12, 10 }, A = { { 1, 1 } }, rl = { 5 }, ru = { math.huge }, offset = 0.0, obj = 5.0 },
    reduced = { c = { 2, 3 }, lb = { 0, 0 }, ub = { 5, 10 }, A = { { 2, 1 } }, rl = { 3 }, ru = { math.huge }, offset = 2.0, obj = 5.0, col_value = { 1.5, 0.0 }, col_dual = { 0.0, 2.0 }, row_value = { 3.0 }, row_dual = { 1.0 }, col_status = { 1, 0 }, row_status = { 0 } },
}
FIXTURE["fourier-motzkin-obj-col"] = {
    orig = { c = { 1, 2 }, lb = { 0, 0 }, ub = { 10, 10 }, A = { { 1, 1 } }, rl = { 3 }, ru = { math.huge }, offset = 0.0, obj = 3.0 },
    reduced = { c = { 0, 0, 1 }, lb = { 0, 0, -math.huge }, ub = { 10, 10, math.huge }, A = { { 1, 1, 0 }, { 1, 2, -1 } }, rl = { 3, -math.huge }, ru = { math.huge, 0 }, offset = 0.0, obj = 3.0, col_value = { 3.0, 0.0, 3.0 }, col_dual = { 0.0, 1.0, 0.0 }, row_value = { 3.0, 0.0 }, row_dual = { 1.0, -1.0 }, col_status = { 1, 0, 1 }, row_status = { 0, 2 } },
}
FIXTURE["fourier-motzkin-block"] = {
    orig = { c = { 0, 1 }, lb = { -math.huge, 0 }, ub = { math.huge, 10 }, A = { { 1, -1 }, { -1, 0 } }, rl = { -math.huge, -math.huge }, ru = { 0, -2 }, offset = 0.0, obj = 2.0 },
    reduced = { c = { 1 }, lb = { 0 }, ub = { 10 }, A = { { -1 } }, rl = { -math.huge }, ru = { -2 }, offset = 0.0, obj = 2.0, col_value = { 2.0 }, col_dual = { 0.0 }, row_value = { -2.0 }, row_dual = { -1.0 }, col_status = { 1 }, row_status = { 2 } },
}

local RowType = H.HighsPostsolveStack.RowType
local Nonzero = H.HighsPostsolveStack.Nonzero

-- column j and row i of a dense matrix (zero-based j and i) as slices
-- (HighsCompressedSlice over the nonzeros, in the order of the matrix)
local function colSlice(A, j)
    local index, value = vec(), vec()
    for i = 1, #A do
        if A[i][j + 1] ~= 0 then
            H.vecPush(index, i - 1)
            H.vecPush(value, A[i][j + 1])
        end
    end
    return H.HighsCompressedSlice.new(index, value, index.n)
end

local function rowSlice(A, i)
    local index, value = vec(), vec()
    for j = 1, #A[i + 1] do
        if A[i + 1][j] ~= 0 then
            H.vecPush(index, j - 1)
            H.vecPush(value, A[i + 1][j])
        end
    end
    return H.HighsCompressedSlice.new(index, value, index.n)
end

-- Undoes what `setup` pushes, from the optimal solution and basis of the
-- reduced LP, and checks the result on the original LP. setup(stack, A)
-- returns newRowIndex, newColIndex (plain lists, as HPresolve's maps) for
-- compressIndexMaps, or nothing when the index spaces stay as they are.
local function checkCase(name, setup, withBasis)
    local F = FIXTURE[name]
    local orig, reduced = F.orig, F.reduced
    local numRow, numCol = #orig.rl, #orig.c
    local stack = newStack()
    stack:initializeIndexMaps(numRow, numCol)
    local newRowIndex, newColIndex = setup(stack, orig.A)
    if newRowIndex then stack:compressIndexMaps(vecFrom(newRowIndex), vecFrom(newColIndex)) end

    local solution = H.HighsSolution.new()
    solution.value_valid = true
    solution.dual_valid = true
    solution.col_value = vecFrom(reduced.col_value)
    solution.col_dual = vecFrom(reduced.col_dual)
    solution.row_value = vecFrom(reduced.row_value)
    solution.row_dual = vecFrom(reduced.row_dual)
    local basis = H.HighsBasis.new()
    basis.valid = withBasis ~= false
    basis.col_status = vecFrom(reduced.col_status)
    basis.row_status = vecFrom(reduced.row_status)

    stack:undo(H.HighsOptions.new(), solution, basis)

    local tol = 1e-7
    REQUIRE(solution.col_value.n == numCol)
    REQUIRE(solution.col_dual.n == numCol)
    REQUIRE(solution.row_dual.n == numRow)
    local objective = orig.offset
    for j = 0, numCol - 1 do
        local x = solution.col_value[j]
        objective = objective + orig.c[j + 1] * x
        -- primal feasible
        CHECK(x >= orig.lb[j + 1] - tol and x <= orig.ub[j + 1] + tol, ("col %d value %g"):format(j, x))
        -- the column dual is the reduced cost c - A^T y
        local reducedCost = orig.c[j + 1]
        for i = 0, numRow - 1 do reducedCost = reducedCost - orig.A[i + 1][j + 1] * solution.row_dual[i] end
        local d = solution.col_dual[j]
        CHECK(math.abs(d - reducedCost) <= tol, ("col %d dual %g, reduced cost %g"):format(j, d, reducedCost))
        -- dual feasible and complementary
        if x > orig.lb[j + 1] + tol then CHECK(d <= tol, ("col %d above its lower bound, dual %g"):format(j, d)) end
        if x < orig.ub[j + 1] - tol then CHECK(d >= -tol, ("col %d below its upper bound, dual %g"):format(j, d)) end
    end
    for i = 0, numRow - 1 do
        local activity = 0
        for j = 0, numCol - 1 do activity = activity + orig.A[i + 1][j + 1] * solution.col_value[j] end
        CHECK(activity >= orig.rl[i + 1] - tol and activity <= orig.ru[i + 1] + tol,
            ("row %d activity %g"):format(i, activity))
        local y = solution.row_dual[i]
        if activity > orig.rl[i + 1] + tol then CHECK(y <= tol, ("row %d above its lower bound, dual %g"):format(i, y)) end
        if activity < orig.ru[i + 1] - tol then CHECK(y >= -tol, ("row %d below its upper bound, dual %g"):format(i, y)) end
    end
    CHECK(math.abs(objective - orig.obj) <= 1e-7 * (1 + math.abs(orig.obj)),
        ("objective %g, reference %g"):format(objective, orig.obj))

    if basis.valid then
        REQUIRE(basis.col_status.n == numCol)
        REQUIRE(basis.row_status.n == numRow)
        local numBasic = 0
        for j = 0, numCol - 1 do
            if basis.col_status[j] == H.HighsBasisStatus.kBasic then numBasic = numBasic + 1 end
        end
        for i = 0, numRow - 1 do
            if basis.row_status[i] == H.HighsBasisStatus.kBasic then numBasic = numBasic + 1 end
        end
        CHECK(numBasic == numRow, ("%d basic variables for %d rows"):format(numBasic, numRow))
    end
end

TEST_CASE("postsolve-oracle-fixed-col", "[postsolve_oracle]", function()
    checkCase("fixed-col", function(stack, A)
        stack:removedFixedCol(1, 0.5, 2, colSlice(A, 1))
        stack:fixedColAtLower(3, 0, 3, colSlice(A, 3))
        stack:fixedColAtUpper(4, 1, -1, colSlice(A, 4))
        stack:fixedColAtZero(5, 0, colSlice(A, 5))
        return { 0, 1, 2 }, { 0, -1, 1, -1, -1, -1 }
    end)
end)

TEST_CASE("postsolve-oracle-singleton-and-redundant-row", "[postsolve_oracle]", function()
    checkCase("singleton-row", function(stack, A)
        stack:singletonRow(1, 0, 2, true, false)
        stack:redundantRow(2)
        return { 0, -1, -1 }, { 0, 1 }
    end)
end)

TEST_CASE("postsolve-oracle-forcing-row", "[postsolve_oracle]", function()
    checkCase("forcing-row", function(stack, A)
        -- as in HPresolve::rowPresolve: the forcing row, the columns fixed, the row removed
        stack:forcingRow(0, rowSlice(A, 0), 0, RowType.kLeq)
        stack:fixedColAtLower(0, 0, 1, colSlice(A, 0))
        stack:fixedColAtLower(1, 0, -1, colSlice(A, 1))
        stack:redundantRow(0)
        return { -1, 0 }, { -1, -1, 0 }
    end)
end)

TEST_CASE("postsolve-oracle-forcing-column", "[postsolve_oracle]", function()
    checkCase("forcing-column", function(stack, A)
        -- as in HPresolve::colPresolve: the column, then each of its rows
        stack:forcingColumn(0, colSlice(A, 0), 0, 0, true, false)
        stack:forcingColumnRemovedRow(0, 0, 2, rowSlice(A, 0))
        return { -1, 0 }, { -1, 0, 1 }
    end)
end)

TEST_CASE("postsolve-oracle-free-col-substitution", "[postsolve_oracle]", function()
    checkCase("free-col-substitution", function(stack, A)
        stack:freeColSubstitution(0, 0, 1, 1, RowType.kEq, rowSlice(A, 0), colSlice(A, 0))
        return { -1, 0 }, { -1, 0, 1 }
    end)
end)

TEST_CASE("postsolve-oracle-doubleton-equation", "[postsolve_oracle]", function()
    checkCase("doubleton-equation", function(stack, A)
        stack:doubletonEquation(0, 1, 0, 2, 1, 6, 0, 4, -1, false, true, RowType.kEq, colSlice(A, 1))
        return { -1, 0 }, { 0, -1, 1 }
    end)
end)

TEST_CASE("postsolve-oracle-duplicate-row", "[postsolve_oracle]", function()
    checkCase("duplicate-row", function(stack, A)
        -- row 1 stays (its lower bound tightened from row 0), row 0 = row 1 / 2 goes
        stack:duplicateRow(1, false, true, 0, 2)
        return { -1, 0, 1 }, { 0, 1 }
    end)
end)

TEST_CASE("postsolve-oracle-duplicate-column", "[postsolve_oracle]", function()
    checkCase("duplicate-column", function(stack, A)
        REQUIRE(stack:duplicateColumn(2, 0, 2, 0, 3, 0, 1, false, false, 1e-6))
        return { 0, 1 }, { 0, -1, 1 }
    end)
end)

TEST_CASE("postsolve-oracle-equality-row-addition", "[postsolve_oracle]", function()
    -- HPresolve adds equations only when no basis is needed for postsolve
    checkCase("equality-row-addition", function(stack, A)
        stack:equalityRowAddition(1, 0, -1, rowSlice(A, 0))
    end, false)
end)

TEST_CASE("postsolve-oracle-equality-row-additions", "[postsolve_oracle]", function()
    checkCase("equality-row-additions", function(stack, A)
        stack:equalityRowAdditions(0, rowSlice(A, 0), vec(Nonzero.new(1, -1), Nonzero.new(2, -2)))
    end, false)
end)

TEST_CASE("postsolve-oracle-implied-equation", "[postsolve_oracle]", function()
    checkCase("implied-equation", function(stack, A)
        stack:impliedEquation(0, true, rowSlice(A, 0))
    end)
end)

TEST_CASE("postsolve-oracle-zero-cost-singleton", "[postsolve_oracle]", function()
    checkCase("zero-cost-singleton", function(stack, A)
        stack:zeroCostSingleton(0, 2, 2, 4, 1, 4, 0, 1, 1, rowSlice(A, 0))
        return { 0, 1 }, { 0, 1, -1 }
    end)
end)

TEST_CASE("postsolve-oracle-linear-transform", "[postsolve_oracle]", function()
    checkCase("linear-transform", function(stack, A)
        stack:linearTransform(0, 2, 2)
    end)
end)

TEST_CASE("postsolve-oracle-fourier-motzkin-obj-col", "[postsolve_oracle]", function()
    checkCase("fourier-motzkin-obj-col", function(stack, A)
        -- the column z and the objective row are appended to the model
        stack:appendColToModel()
        stack:appendRowsToModel(1)
        stack:fourierMotzkinObjCol(2, 0, vec(Nonzero.new(0, 1), Nonzero.new(1, 2), Nonzero.new(2, -1)))
    end)
end)

TEST_CASE("postsolve-oracle-fourier-motzkin-block", "[postsolve_oracle]", function()
    checkCase("fourier-motzkin-block", function(stack, A)
        local S = H.HighsPostsolveStack
        -- x0 is eliminated from row 0 (coefficient 1) and row 1 (coefficient -1)
        stack:fourierMotzkinBlockPushStep(0,
            vec(S.FmeRowData.new(S.FmeRowHeader.new(0, -kHighsInf, 0), rowSlice(A, 0))),
            vec(S.FmeRowData.new(S.FmeRowHeader.new(1, -kHighsInf, -2), rowSlice(A, 1))))
        -- the new row (row 0 + row 1: -x1 <= -2) is appended as row 2
        stack:appendRowsToModel(1)
        local blockSteps = vec(S.FmeBlockStep.new(S.FmeStepHeader.new(-kHighsInf, kHighsInf, 0, 1, 1),
            vec(S.FmeNewRow.new(2, 0, 0))))
        local rowAncestry = {
            [2] = vec(S.FmeAncestryEntry.new(0, 0, 1, false), S.FmeAncestryEntry.new(0, 0, 1, true)),
        }
        stack:fourierMotzkinBlockFinalise(blockSteps, rowAncestry)
        return { -1, -1, 0 }, { -1, 0 }
    end)
end)

TEST_CASE("postsolve-oracle-reduced-primal-solution", "[postsolve_oracle]", function()
    -- getReducedPrimalSolution maps an original primal solution through the
    -- duplicate column and linear transform records, then the index maps
    local stack = newStack()
    stack:initializeIndexMaps(1, 3)
    stack:linearTransform(2, 2, 1)
    REQUIRE(stack:duplicateColumn(2, 0, 2, 0, 3, 0, 1, false, false, 1e-6))
    stack:compressIndexMaps(vecFrom({ 0 }), vecFrom({ 0, -1, 1 }))
    local reduced = stack:getReducedPrimalSolution(vecFrom({ 1, 0.5, 5 }))
    REQUIRE(reduced.n == 2)
    CHECK(reduced[0] == 2) -- 1 + 2 * 0.5
    CHECK(reduced[1] == 2) -- (5 - 1) / 2
end)
