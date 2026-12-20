-- Ported from check/TestHighsGFkSolve.cpp, HiGHS 1.16.0. MIT licence.
--
-- HighsGFkSolve::fromCSC<k>, setRhs<k> and solve<k> are templates on the field
-- order k; here k is their first argument: GFkSolve:fromCSC(k, ...),
-- GFkSolve:setRhs(k, row, val), GFkSolve:solve(k, reportSolution).
local H = dofile("tests/load.lua")()
-- package 7 is not in LibILP.toc yet: its files are loaded by name
dofile("tests/load.lua")("util/HighsSplay", "mip/HighsGFkSolve")

local dev_run = false

-- template <int k> in the original: k is the first parameter.
local function testGFkSolve(k, Avalue, Aindex, Astart, numRow)
    local GFkSolve = H.HighsGFkSolve.new()
    GFkSolve:fromCSC(k, Avalue, Aindex, Astart, numRow)
    GFkSolve:setRhs(k, numRow - 1, k - 1)

    local numCol = Astart.n - 1
    local nnz = Avalue.n
    for i = 0, numCol - 1 do
        for j = Astart[i], Astart[i + 1] - 1 do
            -- % of C++ truncates towards zero: math.fmod
            local val = math.fmod(Avalue[j], k)
            if val < 0 then val = val + k end
            REQUIRE(val >= 0)
            local pos = GFkSolve:findNonzero(Aindex[j], i)
            if val == 0 then
                nnz = nnz - 1
                REQUIRE(pos == -1)
            else
                REQUIRE(pos ~= -1)
                REQUIRE(GFkSolve:getAvalue()[pos] == val)
                REQUIRE(GFkSolve:getArow()[pos] == Aindex[j])
                REQUIRE(GFkSolve:getAcol()[pos] == i)
            end
        end
    end

    REQUIRE(nnz == GFkSolve:numNonzeros())

    GFkSolve:solve(k,
        function(solution, rhsIndex)
            REQUIRE(rhsIndex == 0)
            local numSolutionNnz = solution.n

            local solSums = H.vecNew(numRow, 0)
            for iEntry = 0, solution.n - 1 do
                local solentry = solution[iEntry]
                REQUIRE(solentry.weight > 0)
                REQUIRE(solentry.weight < k)
                for j = Astart[solentry.index], Astart[solentry.index + 1] - 1 do
                    local val = math.fmod(solSums[Aindex[j]] + (Avalue[j] * solentry.weight), k)
                    if val < 0 then val = val + k end
                    solSums[Aindex[j]] = val
                end
            end

            for i = 0, numRow - 2 do REQUIRE(solSums[i] == 0) end

            REQUIRE(solSums[numRow - 1] == k - 1)
        end)
end

TEST_CASE("GFkSolve", "[mip]", function()
    if not H.HighsGFkSolve then SKIP("pending: HighsGFkSolve (package 7)") end
    local Avalue = H.vec()
    local Aindex = H.vec()
    local Astart = H.vec()

    local randgen = H.HighsRandom.new()
    local numRow = 10
    local numCol = 100

    local rowInds = H.vecNew(numRow, 0)
    for i = 0, numRow - 1 do rowInds[i] = i end -- std::iota

    H.vecPush(Astart, 0)

    for i = 0, numCol - 1 do
        randgen:shuffle(rowInds, rowInds.n)
        local numentry = randgen:integer(5, 11)

        for j = 0, numentry - 1 do
            local val = randgen:integer(-10000, 10001)
            if val == 0 then val = val + 1 end
            H.vecPush(Avalue, randgen:integer(-10000, 10001))
            H.vecPush(Aindex, rowInds[j])
        end

        H.vecPush(Astart, Avalue.n)
    end

    testGFkSolve(2, Avalue, Aindex, Astart, numRow)
    testGFkSolve(3, Avalue, Aindex, Astart, numRow)
    testGFkSolve(5, Avalue, Aindex, Astart, numRow)
    testGFkSolve(7, Avalue, Aindex, Astart, numRow)
    testGFkSolve(11, Avalue, Aindex, Astart, numRow)
end)
