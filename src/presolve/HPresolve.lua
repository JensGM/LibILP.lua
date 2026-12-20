-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolve.cpp and HPresolve.h, HiGHS 1.16.0. MIT licence.
--
-- presolve::HPresolve is H.HPresolve. The methods of the class that HiGHS
-- 1.16.0 defines in the other presolve/HPresolve*.cpp files are added to the
-- same table by the Lua files of those names, which load after this one.
--
-- Members keep their HiGHS names and meaning. How the C++ types are held:
--   * std::vector: H.vec (field n). Vectors are only changed in place, never
--     replaced (except where the C++ swaps), so that HighsLinearSumBounds can
--     keep the bound vectors it is given by setBoundArrays.
--   * std::vector<HighsBool> (changedRowFlag, rowDeleted, colDeleted,
--     changedColFlag, singleEquationChecked, allow_rule_): Lua booleans.
--   * std::vector<std::pair<HighsInt, HighsInt>> substitutionOpportunities:
--     entries { first = row, second = col }.
--   * std::unordered_map liftingOpportunities: a table from row to its
--     H.HighsHashTree.
--   * std::set<std::pair<HighsInt, HighsInt>> equations: an H.StdPairSet of
--     (rowsize, row). An iterator into it cannot be kept in Lua, so
--     eqiters[row] holds the first member of the row's pair in the set (the
--     row size it was inserted with), and -1 stands for equations.end():
--       eqiters[row] != equations.end()   ->  eqiters[row] ~= -1
--       eqiters[row]->first               ->  eqiters[row]
--       equations.erase(eqiters[row])     ->  equations:erase(eqiters[row], row)
--     and `for (const auto& eq : equations)` is `for _, eq in equations:iter()`
--     with eq = { first = , second = } (an iteration this class adds to its set).
--   * std::set<HighsInt> (colImplSourceByRow, implRowDualSourceByCol): a small
--     set object of this file (HPresolve.IntSet), iterated in increasing order.
--   * Result is HPresolve.Result; StatusResult is HPresolve.StatusResult
--     (StatusResult.new(flag) or .new(result); s:flag() is bool(s), s:result()
--     is Result(s)).
--
-- Out-parameters are extra return values (PORTING.md):
--   checkUpdateColImpliedBounds(row)        returns ok, rowLower, rowUpper
--   checkUpdateRowDualImpliedBounds(col)    returns ok, dualRowLower, dualRowUpper
--   checkColBounds(col)                     returns result, isFixed
--   dualImpliedFreeGetRhsAndRowType(row, relaxRowDualBounds)  returns rhs, rowType
--   computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern,
--                    wantLower, wantUpper, wantWorstCaseLower, wantWorstCaseUpper)
--       returns lowerBound, upperBound, worstCaseLowerBound, worstCaseUpperBound
--       (the C++ pointers both ask for a bound and receive it)
-- isLowerStrictlyImplied(col, tolerance) and isUpperStrictlyImplied take the
-- tolerance as a number or nil (nullptr).
--
-- Overloads, told apart by the arguments: setInput(model, options, limit) and
-- setInput(mipsolver, limit) (no timer: PORTING.md); isLowerImplied(col
-- [, implLower]) and the like; isRedundant(row [, sumLower, sumUpper]);
-- updateColImpliedBounds(row [, col, val]); updateRowDualImpliedBounds(col)
-- and (row, col, val); removeFixedCol(col [, fixval]); addToMatrix(row, col,
-- val), addToMatrix(postsolve_stack, row_lower, row_upper, row_indices,
-- row_values) with vectors (of vectors) and the same with two numbers and two
-- vectors. HPresolve::substitute has two overloads in two files:
-- substitute(substcol, staycol, offset, scale, row) is here, the void
-- substitute(row, col, rhs) is in HPresolveAggregator.cpp; this file calls its
-- own one directly, and HPresolve:substitute with three arguments goes to
-- HPresolve.substituteRowColRhs (HPresolveAggregator.lua).
--
-- The matrix slices (getColumnVector, getRowVector, getSortedRowVector,
-- getStoredRow) are made by the classes of util/HighsMatrixSlice.lua, with the
-- C++ constructor arguments (vectors for the pointers). Inside this file the
-- nonzeros are walked directly, in the same order as those iterators.
local H = LibILP.highs

-- (read again by HPresolve.new, so that this file also loads before them)
local HighsCDouble = H.HighsCDouble
local HighsIntegers = H.HighsIntegers
local pairMinusNum, pairDivNum = HighsCDouble and HighsCDouble.pairMinusNum, HighsCDouble and HighsCDouble.pairDivNum
local pairTimesNum, pairPlusNum = HighsCDouble and HighsCDouble.pairTimesNum, HighsCDouble and HighsCDouble.pairPlusNum
local addToRowLowerPair, addToRowUpperPair -- (below, after addToRowUpper)
-- a zero to negate at run time: -zero is the -0.0 that unary minus gives HighsCDouble.new(x).lo
-- (a literal -0.0 could share the constant 0 in Lua 5.1)
local zero = 0.0

-- ((HighsCDouble.new(a) - b) / v):double() for numbers a, b, v, on pairs:
-- minus(CD(a), b), then div(., v)
local function cdSubDivDouble(a, b, v)
    local hi, lo = pairMinusNum(a, 0.0, b)
    hi, lo = pairDivNum(hi, lo, v)
    return hi + lo
end
local vec, vecPush, vecResize, vecAssign, vecClear = H.vec, H.vecPush, H.vecResize, H.vecAssign, H.vecClear

local kHighsInf = math.huge
local kHighsTiny = 1e-14
local kHighsSize_tInf = 18446744073709551616
-- HighsVarType::kContinuous, kInteger, kImplicitInteger
local kContinuous = 0
local kInteger = 1
local kImplicitInteger = 4

local math_abs, math_floor, math_ceil = math.abs, math.floor, math.ceil
local stdmax, stdmin = H.stdmax, H.stdmin
local math_log, math_frexp, math_ldexp = math.log, math.frexp, math.ldexp
local setmetatable, type = setmetatable, type

local kDoubleEpsilon = 2.220446049250313e-16 -- std::numeric_limits<double>::epsilon()

-- this->timer->read(): the timer is not passed to setInput (PORTING.md); the
-- callers set the field `timer` (the MIP solver's timer_, or the one the
-- PresolveComponent has), and without one the clock reads 0
local function timerRead(self)
    local timer = self.timer
    if timer ~= nil then return timer:read() end
    return 0
end

local HPresolve = {}
HPresolve.__index = HPresolve
H.HPresolve = HPresolve

-- The methods that HiGHS defines in the other presolve/HPresolve*.cpp files:
-- until their Lua file has added one, calling it says that it is not ported.
local methodsOfOtherFiles = {
    "aggregateVarBounds", "aggregator", "applyConflictGraphSubstitutions", "computeProbingScore",
    "convertImpliedInteger", "countFillin", "detectImpliedIntegers", "detectParallelRowsAndCols", "dominatedColumns",
    "dualFixing", "enumerateSolutions", "equalityRowAddition", "extractVarBounds", "finaliseProbing", "fourierMotzkin",
    "isImpliedInteger", "isImpliedIntegral", "liftingForProbing", "normaliseCliqueRows", "prepareProbing",
    "presolveRuleTest", "presolveRuleTestAggregator", "presolveRuleTestColStuffing", "presolveRuleTestFourierMotzkin",
    "presolveRuleTestParallelRowsAndCols", "presolveRuleTestProbing", "removeDependentEquations",
    "removeDependentFreeCols", "runProbing", "singletonColStuffing", "sparsify", "strengthenInequalities",
    "substituteFreeCol", "zeroCostSingleton",
}
do
    local pending = {}
    for _, name in ipairs(methodsOfOtherFiles) do pending[name] = true end
    setmetatable(HPresolve, {
        __index = function(_, key)
            if pending[key] then return function() H.notPorted("HPresolve::" .. key) end end
        end,
    })
end

local Result = {
    kOk = 0,
    kPrimalInfeasible = 1,
    kDualInfeasible = 2,
    kStopped = 3,
    kOutOfMemory = 4,
    kException = 5,
}
HPresolve.Result = Result
local kOk = Result.kOk

--------------------------------------------------------------------------
-- small helpers
--------------------------------------------------------------------------

-- std::round: halfway cases away from zero
local function round(x)
    if x >= 0 then
        local r = math_floor(x)
        if x - r >= 0.5 then r = r + 1 end
        return r
    end
    local r = math_floor(-x)
    if -x - r >= 0.5 then r = r + 1 end
    return -r
end

local function signbit(x) return x < 0 or (x == 0 and 1 / x < 0) end

local function copysign(a, b)
    a = math_abs(a)
    if signbit(b) then return -a end
    return a
end

-- std::log2, exact for powers of two
local log_2 = math_log(2)
local function log2(x)
    local m, e = math_frexp(x)
    return e + math_log(m) / log_2
end

local function exp2(k) return math_ldexp(1, k) end

local function fractionality(x) return (H.fractionality(x)) end

local function postsolveRowType()
    local stack = H.HighsPostsolveStack
    if not (stack and stack.RowType) then H.notPorted("HighsPostsolveStack::RowType") end
    return stack.RowType
end

-- the slices of util/HighsMatrixSlice.h, made with the C++ constructor's arguments
local function newSlice(name, ...) return H[name].new(...) end

-- for (const auto& eq : equations): `for _, eq in equations:iter()` with eq
-- a { first = , second = }, on the set of this class (H.StdPairSet has no
-- iteration of its own)
local function equationsIter(set)
    local pos = -1
    return function()
        pos = pos + 1
        if pos >= set:size() then return nil end
        local first, second = set:get(pos)
        return pos, { first = first, second = second }
    end
end


-- a member object whose class is not there yet: every use of it says so
local function missing(name)
    return setmetatable({}, { __index = function() H.notPorted(name) end })
end

local function newOf(name, ...)
    local class = H[name]
    if not class or not class.new then return missing(name) end
    return class.new(...)
end

local function newEquationSet()
    local set = newOf("StdPairSet")
    if rawget(H, "StdPairSet") then set.iter = equationsIter end
    return set
end

-- copy assignment to an object that other objects may refer to
local function assignObject(container, key, value)
    local old = container[key]
    if old ~= nil and type(old) == "table" and old.assign then
        old:assign(value)
    else
        container[key] = value
    end
end

-- a = b for vectors, in place
local function copyInto(dst, src)
    for i = 0, src.n - 1 do dst[i] = src[i] end
    dst.n = src.n
    return dst
end

--------------------------------------------------------------------------
-- struct StatusResult
--------------------------------------------------------------------------
local StatusResult = {}
StatusResult.__index = StatusResult
HPresolve.StatusResult = StatusResult

-- StatusResult(bool flag) and StatusResult(Result result)
function StatusResult.new(x)
    if type(x) == "boolean" then return setmetatable({ my_flag = x, my_result = kOk }, StatusResult) end
    return setmetatable({ my_flag = (x == kOk), my_result = x }, StatusResult)
end

function StatusResult:flag() return self.my_flag end

function StatusResult:result() return self.my_result end

--------------------------------------------------------------------------
-- std::set<HighsInt>
--------------------------------------------------------------------------
local IntSet = {}
IntSet.__index = IntSet
HPresolve.IntSet = IntSet

function IntSet.new() return setmetatable({ has = {}, count = 0 }, IntSet) end

function IntSet:emplace(x)
    if not self.has[x] then
        self.has[x] = true
        self.count = self.count + 1
    end
end

function IntSet:erase(x)
    if self.has[x] then
        self.has[x] = nil
        self.count = self.count - 1
    end
end

function IntSet:empty() return self.count == 0 end

function IntSet:size() return self.count end

-- the members in increasing order, as a vector
function IntSet:sorted()
    local list = {}
    local k = 0
    for x in pairs(self.has) do
        k = k + 1
        list[k] = x
    end
    table.sort(list)
    local v = { n = k }
    for i = 1, k do v[i - 1] = list[i] end
    return v
end

local function resizeSets(v, n)
    for i = v.n, n - 1 do v[i] = IntSet.new() end
    v.n = n
end

--------------------------------------------------------------------------
-- the class
--------------------------------------------------------------------------
function HPresolve.new()
    HighsCDouble = H.HighsCDouble
    HighsIntegers = H.HighsIntegers
    pairMinusNum, pairDivNum = HighsCDouble.pairMinusNum, HighsCDouble.pairDivNum
    pairTimesNum, pairPlusNum = HighsCDouble.pairTimesNum, HighsCDouble.pairPlusNum
    local self = setmetatable({
        -- pointer to model and options that where presolved
        model = nil,
        options = nil,
        timer = nil,
        mipsolver = nil,
        presolveCliqueTable = newOf("HPresolveCliqueTable"),
        primal_feastol = 0,
        may_require_basis_postsolve_ = false,
        may_require_dual_postsolve_ = false,
        allow_rule_ = vec(),

        -- triplet storage
        Avalue = vec(),
        Arow = vec(),
        Acol = vec(),

        -- linked list links for column based links for each nonzero
        colhead = vec(),
        Anext = vec(),
        Aprev = vec(),

        -- splay tree links for row based iteration and nonzero lookup
        rowroot = vec(),
        ARleft = vec(),
        ARright = vec(),

        -- length of rows and columns
        rowsize = vec(),
        rowsizeInteger = vec(),
        rowsizeImplInt = vec(),
        -- number of singleton columns in a row
        rowsizeSingleton = vec(),
        colsize = vec(),

        -- vector to store the nonzero positions of a row
        rowpositions = vec(),

        -- stack to reuse free slots
        freeslots = vec(),

        -- vectors holding implied bounds on primal and dual variables as well as
        -- their origins
        implColLower = vec(),
        implColUpper = vec(),
        colLowerSource = vec(),
        colUpperSource = vec(),
        rowDualLower = vec(),
        rowDualUpper = vec(),
        implRowDualLower = vec(),
        implRowDualUpper = vec(),
        rowDualLowerSource = vec(),
        rowDualUpperSource = vec(),
        colImplSourceByRow = vec(),
        implRowDualSourceByCol = vec(),

        -- implied bounds on values of primal and dual rows computed from the
        -- bounds of primal and dual variables
        impliedRowBounds = newOf("HighsLinearSumBounds"),
        impliedDualRowBounds = newOf("HighsLinearSumBounds"),

        changedRowIndices = vec(),
        changedRowFlag = vec(),
        changedColIndices = vec(),
        changedColFlag = vec(),

        substitutionOpportunities = vec(),

        liftingOpportunities = {},

        -- set with the sizes and indices of equation rows sorted by the size
        -- and a vector of their keys in the set by index for quick removal
        equations = newEquationSet(),
        eqiters = vec(),

        shrinkProblemEnabled = false,
        reductionLimit = 0,
        last_reduction_ = 0,

        -- vectors storing singleton rows and columns
        singletonRows = vec(),
        singletonColumns = vec(),

        -- flags to mark rows/columns as deleted
        rowDeleted = vec(),
        colDeleted = vec(),

        -- flags to skip repeated single-equation handling (dual fixing) on
        -- unchanged rows
        singleEquationChecked = vec(),

        numProbes = vec(),

        probingContingent = 0,
        probingNumDelCol = 0,
        numProbed = 0,

        -- counters for number of deleted rows and columns
        numDeletedRows = 0,
        numDeletedCols = 0,

        -- number of rows with singleEquationChecked set
        numSingleEquationChecked = 0,

        -- store old problem sizes to compute percentage reductions in
        -- presolve loop
        oldNumCol = 0,
        oldNumRow = 0,
        probingEarlyAbort = false,

        presolve_status_ = H.HighsPresolveStatus.kNotSet,
        analysis_ = newOf("HPresolveAnalysis"),
    }, HPresolve)
    return self
end

-- private functions for different shared functionality and matrix
-- modification

function HPresolve:reducedToEmpty()
    return self.numDeletedCols == self.model.num_col_ and self.numDeletedRows == self.model.num_row_
end

function HPresolve:hasPresolveDataStructures() return self.colDeleted.n > 0 end

function HPresolve:clearLiftingOpportunities(row)
    local search = self.liftingOpportunities[row]
    if search ~= nil then search:clear() end
end

function HPresolve:numNonzeros() return self.Avalue.n - self.freeslots.n end

function HPresolve:getPresolveLog() return self.analysis_.presolve_log_ end

function HPresolve:getPresolveStatus() return self.presolve_status_ end

function HPresolve:failed()
    local HighsPresolveStatus = H.HighsPresolveStatus
    return self.presolve_status_ == HighsPresolveStatus.kOutOfMemory or
        self.presolve_status_ == HighsPresolveStatus.kException or
        self.presolve_status_ == HighsPresolveStatus.kMatrixValueError
end

-- template <typename storageFormat>
-- HighsCDouble computeDynamism(const HighsMatrixSlice<storageFormat>& vector)
-- (this file computes the dynamism of its own rows and columns with
-- dynamismOfPositions / dynamismOfColumn below)
function HPresolve:computeDynamism(vector)
    local minAbsCoef = kHighsInf
    local maxAbsCoef = -kHighsInf
    for _, value in vector:iter() do
        local absCoef = math_abs(value)
        minAbsCoef = stdmin(minAbsCoef, absCoef)
        maxAbsCoef = stdmax(maxAbsCoef, absCoef)
    end
    return HighsCDouble.new(maxAbsCoef) / HighsCDouble.new(minAbsCoef)
end

local function dynamismOfPositions(Avalue, positions)
    local minAbsCoef = kHighsInf
    local maxAbsCoef = -kHighsInf
    for i = 0, positions.n - 1 do
        local absCoef = math_abs(Avalue[positions[i]])
        minAbsCoef = stdmin(minAbsCoef, absCoef)
        maxAbsCoef = stdmax(maxAbsCoef, absCoef)
    end
    return HighsCDouble.new(maxAbsCoef) / HighsCDouble.new(minAbsCoef)
end

local function dynamismOfColumn(self, col)
    local Avalue, Anext = self.Avalue, self.Anext
    local minAbsCoef = kHighsInf
    local maxAbsCoef = -kHighsInf
    local pos = self.colhead[col]
    while pos ~= -1 do
        local absCoef = math_abs(Avalue[pos])
        minAbsCoef = stdmin(minAbsCoef, absCoef)
        maxAbsCoef = stdmax(maxAbsCoef, absCoef)
        pos = Anext[pos]
    end
    return HighsCDouble.new(maxAbsCoef) / HighsCDouble.new(minAbsCoef)
end

-- The positions of a row in the order of HighsTripletTreeSlicePreOrder: a
-- Lua iterator, advanced lazily after each step as the C++ iterator is.
local function rowNonzeros(self, row)
    local root = self.rowroot[row]
    local left, right = self.ARleft, self.ARright
    local stack = { [0] = -1 }
    local top = 0
    local current = nil
    return function()
        if current == nil then
            current = root
        elseif current ~= -1 then
            if left[current] ~= -1 then
                if right[current] ~= -1 then
                    top = top + 1
                    stack[top] = right[current]
                end
                current = left[current]
            elseif right[current] ~= -1 then
                current = right[current]
            else
                current = stack[top]
                top = top - 1
            end
        end
        if current == -1 then return nil end
        return current
    end
end

--------------------------------------------------------------------------
-- HPresolve.cpp
--------------------------------------------------------------------------

function HPresolve:setInput(a, b, c)
    if c == nil and type(b) == "number" then return self:setInputMip(a, b) end
    local model_, options_, presolve_reduction_limit = a, b, c
    self.model = model_
    self.options = options_
    -- (the timer is not passed in the port)
    -- Set up the logic to allow presolve rules
    self:chooseRules()
    -- Set up profiling for presolve rules and logging for their effectiveness
    -- (the C++ passes references to the two counters: here functions that
    -- read them)
    self.analysis_:setup(self.model, self.options, function() return self.numDeletedRows end,
        function() return self.numDeletedCols end)
    -- (analysis_.presolveTimerStart(kPresolveClockPresolve): timers are dropped)
    self.wall_start_ = H.getWallTime and H.getWallTime() or nil

    if self.mipsolver == nil then
        self.primal_feastol = self.options.primal_feasibility_tolerance
        vecAssign(self.model.integrality_, self.model.num_col_, kContinuous)
    else
        self.primal_feastol = self.options.mip_feasibility_tolerance
    end

    -- Take value passed in as reduction limit, allowing different
    -- values to be used for initial presolve, and after restart
    self.reductionLimit = presolve_reduction_limit < 0 and kHighsSize_tInf or presolve_reduction_limit
    -- last_reduction_ is used to identify when HPresolve::checkLimits
    -- is called for the first time following a reduction
    self.last_reduction_ = 0
end

-- for MIP presolve: setInput(HighsMipSolver& mipsolver, presolve_reduction_limit)
function HPresolve:setInputMip(mipsolver, presolve_reduction_limit)
    self.mipsolver = mipsolver
    local mipdata = mipsolver.mipdata_
    self.presolveCliqueTable:rebuild(mipdata.cliquetable)

    self.probingContingent = 1000
    self.probingNumDelCol = 0
    self.numProbed = 0
    vecAssign(self.numProbes, mipsolver:numCol(), 0)

    if mipsolver.model_ ~= mipdata.presolvedModel then
        mipdata.presolvedModel:assign(mipsolver.model_)
        mipsolver.model_ = mipdata.presolvedModel
    else
        copyInto(mipdata.presolvedModel.col_lower_, mipdata:getDomain().col_lower_)
        copyInto(mipdata.presolvedModel.col_upper_, mipdata:getDomain().col_upper_)
    end

    mipdata.implications:resize(mipsolver:numCol(), mipsolver:numRow())

    self:setInput(mipdata.presolvedModel, mipsolver.options_mip_, presolve_reduction_limit)
    -- (C++ passes &mipsolver.timer_ to setInput)
    self.timer = mipsolver.timer_
end

function HPresolve:okSetupPresolveDataStructures()
    local model = self.model
    -- Lambda for resizing the implied bound data
    local function okResizeImpliedBoundData()
        vecResize(self.colLowerSource, model.num_col_, -1)
        vecResize(self.colUpperSource, model.num_col_, -1)
        vecResize(self.implColLower, model.num_col_, -kHighsInf)
        vecResize(self.implColUpper, model.num_col_, kHighsInf)
        resizeSets(self.colImplSourceByRow, model.num_row_)
        resizeSets(self.implRowDualSourceByCol, model.num_col_)
        vecResize(self.rowDualLower, model.num_row_, -kHighsInf)
        vecResize(self.rowDualUpper, model.num_row_, kHighsInf)
        vecResize(self.implRowDualLower, model.num_row_, -kHighsInf)
        vecResize(self.implRowDualUpper, model.num_row_, kHighsInf)
        vecResize(self.rowDualUpperSource, model.num_row_, -1)
        vecResize(self.rowDualLowerSource, model.num_row_, -1)

        for i = 0, model.num_row_ - 1 do
            if model.row_lower_[i] == -kHighsInf then self.rowDualUpper[i] = 0 end
            if model.row_upper_[i] == kHighsInf then self.rowDualLower[i] = 0 end
        end
        return true
    end

    -- Lambda for setting up the matrix
    local function okSetupMatrix()
        if model.a_matrix_:isRowwise() then
            -- Does this even happen?
            return self:okFromCSR(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)
        end
        return self:okFromCSC(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)
    end

    -- Lambda for resizing the change tracking data
    local function okResizeChangeData()
        -- initialize everything as changed, but do not add all indices
        -- since the first thing presolve will do is a scan for easy reductions
        -- of each row and column and set the flag of processed columns to false
        -- from then on they are added to the vector whenever there are changes
        vecResize(self.changedRowFlag, model.num_row_, true)
        vecResize(self.rowDeleted, model.num_row_, false)
        vecResize(self.changedColFlag, model.num_col_, true)
        vecResize(self.colDeleted, model.num_col_, false)
        vecResize(self.singleEquationChecked, model.num_row_, false)
        return true
    end

    if not okResizeImpliedBoundData() then return false end
    H.tick() -- (the port's yield point)
    if not okSetupMatrix() then return false end
    H.tick() -- (the port's yield point)

    -- numDeletedCols and numDeletedRows are not cumulative through the
    -- whole of presolve, but "since the last time the model had no
    -- deleted columns or rows" - ie from initialisation here, or from a
    -- call to shrinkProblem
    self.numDeletedCols = 0
    self.numDeletedRows = 0
    -- number of equations checked by the single-equation extension of dual
    -- fixing
    self.numSingleEquationChecked = 0
    -- Need to reset current number of deleted rows and columns in logging
    self.analysis_:resetNumDeleted()

    return okResizeChangeData()
end

function HPresolve:setupSubstitutionOpportunities()
    local Acol = self.Acol
    for row = 0, self.model.num_row_ - 1 do
        if row % 64 == 63 then H.tick() end -- (the port's yield point)
        if self:isDualImpliedFree(row) then
            for pos in rowNonzeros(self, row) do
                if self:isImpliedFree(Acol[pos]) then
                    vecPush(self.substitutionOpportunities, { first = row, second = Acol[pos] })
                end
            end
        end
    end
end

function HPresolve:rowCoefficientsIntegral(row, scale)
    local Avalue = self.Avalue
    local small_matrix_value = self.options.small_matrix_value
    for pos in rowNonzeros(self, row) do
        if fractionality(Avalue[pos] * scale) > small_matrix_value then return false end
    end

    return true
end

-- isLowerImplied(col) and isLowerImplied(col, implLower)
function HPresolve:isLowerImplied(col, implLower)
    if implLower == nil then implLower = self.implColLower[col] end
    -- checks whether the given implied lower bound on the column implies the
    -- column's lower bound
    local col_lower = self.model.col_lower_[col]
    return (col_lower == -kHighsInf or implLower >= col_lower - self.primal_feastol)
end

function HPresolve:isLowerStrictlyImplied(col, tolerance)
    local col_lower = self.model.col_lower_[col]
    return (col_lower == -kHighsInf or
        self.implColLower[col] > col_lower + (tolerance ~= nil and tolerance or self.primal_feastol))
end

-- isUpperImplied(col) and isUpperImplied(col, implUpper)
function HPresolve:isUpperImplied(col, implUpper)
    if implUpper == nil then implUpper = self.implColUpper[col] end
    -- checks whether the given implied upper bound on the column implies the
    -- column's upper bound
    local col_upper = self.model.col_upper_[col]
    return (col_upper == kHighsInf or implUpper <= col_upper + self.primal_feastol)
end

function HPresolve:isUpperStrictlyImplied(col, tolerance)
    local col_upper = self.model.col_upper_[col]
    return (col_upper == kHighsInf or
        self.implColUpper[col] < col_upper - (tolerance ~= nil and tolerance or self.primal_feastol))
end

function HPresolve:isStrictlyImpliedForDual(col, isLowerBound)
    -- checks whether the lower (upper) bound of a column is strictly implied by
    -- the rows; then the bound is never active, the reduced cost of the column
    -- cannot be positive (negative), and the dual constraint of the column has
    -- the side sum_i a_ij y_i >= (<=) c_j. for singleton columns, a bound that
    -- is implied within the primal feasibility tolerance suffices.
    local impliedMargin = self.colsize[col] ~= 1 and self.primal_feastol or -self.primal_feastol
    if isLowerBound then return self:isLowerStrictlyImplied(col, impliedMargin) end
    return self:isUpperStrictlyImplied(col, impliedMargin)
end

function HPresolve:isBinary(col)
    local model = self.model
    return model.integrality_[col] == kInteger and model.col_lower_[col] == 0.0 and model.col_upper_[col] == 1.0
end

function HPresolve:isImpliedFree(col) return self:isLowerImplied(col) and self:isUpperImplied(col) end

function HPresolve:isDualImpliedFree(row)
    return self:isEquation(row) or self:isDualImpliedLeq(row) or self:isDualImpliedGeq(row)
end

-- isDualImpliedLeq(row) and isDualImpliedLeq(row, implUpper)
function HPresolve:isDualImpliedLeq(row, implUpper)
    if implUpper == nil then implUpper = self.implRowDualUpper[row] end
    -- checks whether the row has a finite upper bound and the given implied
    -- upper bound implies that the row dual is non-positive
    return (self.model.row_upper_[row] ~= kHighsInf and implUpper <= self.options.dual_feasibility_tolerance)
end

-- isDualImpliedGeq(row) and isDualImpliedGeq(row, implLower)
function HPresolve:isDualImpliedGeq(row, implLower)
    if implLower == nil then implLower = self.implRowDualLower[row] end
    -- checks whether the row has a finite lower bound and the given implied
    -- lower bound implies that the row dual is non-negative
    return (self.model.row_lower_[row] ~= -kHighsInf and implLower >= -self.options.dual_feasibility_tolerance)
end

-- void dualImpliedFreeGetRhsAndRowType(row, double& rhs, RowType& rowType,
-- bool relaxRowDualBounds = false): returns rhs, rowType
function HPresolve:dualImpliedFreeGetRhsAndRowType(row, relaxRowDualBounds)
    local RowType = postsolveRowType()
    local model = self.model
    local rhs, rowType
    if self:isEquation(row) then
        rowType = RowType.kEq
        rhs = model.row_upper_[row]
    elseif self:isDualImpliedLeq(row) then
        rowType = RowType.kLeq
        rhs = model.row_upper_[row]
        if relaxRowDualBounds then self:changeRowDualUpper(row, kHighsInf) end
    else
        rowType = RowType.kGeq
        rhs = model.row_lower_[row]
        if relaxRowDualBounds then self:changeRowDualLower(row, -kHighsInf) end
    end
    return rhs, rowType
end

function HPresolve:isEquation(row) return (self.model.row_lower_[row] == self.model.row_upper_[row]) end

function HPresolve:isRanged(row)
    return (self.model.row_lower_[row] ~= -kHighsInf and self.model.row_upper_[row] ~= kHighsInf)
end

-- isRedundant(row, sumLower, sumUpper) and isRedundant(row)
function HPresolve:isRedundant(row, sumLower, sumUpper)
    if sumLower == nil then
        sumLower = self.impliedRowBounds:getSumLower(row)
        sumUpper = self.impliedRowBounds:getSumUpper(row)
    end
    return sumLower >= self.model.row_lower_[row] - self.primal_feastol and
        sumUpper <= self.model.row_upper_[row] + self.primal_feastol
end

function HPresolve:yieldsImpliedLowerBound(row, val)
    return ((val < 0 and self.model.row_upper_[row] ~= kHighsInf) or
        (val > 0 and self.model.row_lower_[row] ~= -kHighsInf))
end

function HPresolve:yieldsImpliedUpperBound(row, val) return self:yieldsImpliedLowerBound(row, -val) end

function HPresolve:isImpliedEquationAtLower(row)
    -- if the implied lower bound on a row dual is strictly positive then the
    -- row is an implied equation (using its lower bound) due to complementary
    -- slackness
    return self.model.row_lower_[row] ~= -kHighsInf and
        self.implRowDualLower[row] > self.options.dual_feasibility_tolerance
end

function HPresolve:isImpliedEquationAtUpper(row)
    -- if the implied upper bound on a row dual is strictly negative then the
    -- row is an implied equation (using its upper bound) due to complementary
    -- slackness
    return self.model.row_upper_[row] ~= kHighsInf and
        self.implRowDualUpper[row] < -self.options.dual_feasibility_tolerance
end

function HPresolve:chooseRules()
    local options = self.options
    local allow_rule_ = self.allow_rule_
    local silent = self:silentLog()
    local kInfo = H.HighsLogType.kInfo

    -- All rules can be switched off, although the most fundamental can
    -- only be switched off in initial sweep
    local function allowedOffInInitialSweep(rule)
        if rule == H.kPresolveRuleEmptyRow then return true end
        if rule == H.kPresolveRuleSingletonRow then return true end
        if rule == H.kPresolveRuleRedundantRow then return true end
        if rule == H.kPresolveRuleEmptyCol then return true end
        if rule == H.kPresolveRuleFixedCol then return true end
        return false
    end

    local function logRule(rule)
        H.highsLogUser(options.log_options, kInfo, " %1s Rule %2d (set bit %2d = %7d): %s\n",
            allowedOffInInitialSweep(rule) and "*" or " ", rule, rule, 2 ^ rule,
            H.utilPresolveRuleTypeToString(rule))
    end

    local function setRulesForFullMode()
        -- All rules on in full mode
        vecAssign(allow_rule_, H.kPresolveRuleCount, true)
    end

    local function setRulesForLightMode()
        -- All rules on by default
        setRulesForFullMode()
        -- Switch off the rules not used in presolve light
        allow_rule_[H.kPresolveRuleDominatedCol] = false
        allow_rule_[H.kPresolveRuleDependentEquations] = false
        allow_rule_[H.kPresolveRuleDependentFreeCols] = false
        allow_rule_[H.kPresolveRuleAggregator] = false
        allow_rule_[H.kPresolveRuleParallelRowsAndCols] = false
        allow_rule_[H.kPresolveRuleSparsify] = false
        allow_rule_[H.kPresolveRuleProbing] = false
        allow_rule_[H.kPresolveRuleEnumeration] = false
        allow_rule_[H.kPresolveRuleDualFixing] = false
        allow_rule_[H.kPresolveRuleZeroCostSingleton] = false
        allow_rule_[H.kPresolveRuleColStuffing] = false
        allow_rule_[H.kPresolveRuleFourierMotzkin] = false
    end

    local function setRulesForInitialSweepMode()
        -- All rules off by default
        vecAssign(allow_rule_, H.kPresolveRuleCount, false)
        -- Switch on the rules used in initial sweep
        allow_rule_[H.kPresolveRuleEmptyRow] = true
        allow_rule_[H.kPresolveRuleSingletonRow] = true
        allow_rule_[H.kPresolveRuleRedundantRow] = true
        allow_rule_[H.kPresolveRuleEmptyCol] = true
        allow_rule_[H.kPresolveRuleFixedCol] = true
        -- Switch on initial sweep!
        allow_rule_[H.kPresolveRuleInitialSweep] = true
    end

    local function ruleOffForPostsolve(postsolve_type, rule)
        -- If the rule is already switched off (by user action etc) then
        -- no action is needed
        if not allow_rule_[rule] then return end
        allow_rule_[rule] = false
        if not silent and options.log_dev_level ~= 0 then
            H.highsLogUser(options.log_options, H.HighsLogType.kWarning,
                "May require %s postsolve, so switched off \"%s\" rule\n", postsolve_type,
                H.utilPresolveRuleTypeToString(rule))
        end
    end

    if not silent and options.log_dev_level ~= 0 then
        -- State which rules can be off, and what bit to set
        H.highsLogUser(options.log_options, kInfo,
            "Permitted suppression of presolve rules via presolve_rule_off option:\n")
        for rule = H.kPresolveRuleMin, H.kPresolveRuleCount - 1 do logRule(rule) end
        H.highsLogUser(options.log_options, kInfo, " * Only in initial sweep\n")
    end

    -- Set the pre-defined rules on/off according to the mode
    if options.presolve_mode == H.kPresolveModeDefault then
        -- By default all presolve rules are allowed, but subsets for
        -- specific solvers (esp PDLP) can be set
        if H.usePdlp(options.solver) then
            setRulesForLightMode()
        else
            setRulesForFullMode()
        end
    elseif options.presolve_mode == H.kPresolveModeInitialSweep then
        setRulesForInitialSweepMode()
    elseif options.presolve_mode == H.kPresolveModeLight then
        setRulesForLightMode()
    elseif options.presolve_mode == H.kPresolveModeFull then
        setRulesForFullMode()
    else
        H.highsLogUser(options.log_options, H.HighsLogType.kError, "Unrecognised presolve mode %d\n",
            options.presolve_mode)
    end
    -- Possibly switch off specific rules defined by the user via
    -- presolve_rule_off
    if options.presolve_rule_off ~= 0 then
        -- Transform presolve_rule_off into logical settings in
        -- allow_rule_[*], commenting on the rules switched off
        if not silent then H.highsLogUser(options.log_options, kInfo, "Presolve rules switched off:\n") end
        -- Keep track of whether to add the qualifier "* Only in initial
        -- sweep" to the logging!
        local off_in_initial_sweep = false
        for rule = H.kPresolveRuleMin, H.kPresolveRuleCount - 1 do
            local bit_ = 2 ^ rule
            if bit.band(options.presolve_rule_off, bit_) ~= 0 then
                off_in_initial_sweep = allowedOffInInitialSweep(rule) or off_in_initial_sweep
                allow_rule_[rule] = false
                if not silent then logRule(rule) end
            end
        end
        if not silent and off_in_initial_sweep then
            H.highsLogUser(options.log_options, kInfo, " * Only in initial sweep\n")
        end
    end

    -- Finally switch off rules that are incompatible with dual or basis
    -- postsolve
    self.may_require_basis_postsolve_ = false
    self.may_require_dual_postsolve_ = false

    if self.mipsolver == nil then
        -- Record whether one or both of dual and basis postsolve may be
        -- required, and switch off rules that are correspondingly
        -- incompatible
        if H.mayRequireDualPostsolve(options) then
            self.may_require_dual_postsolve_ = true
            -- Cannot use weakly dominated column rule (see
            -- test-weakly-dominated-column-dual-postsolve)
            ruleOffForPostsolve("dual", H.kPresolveRuleWeaklyDominatedCol)
            -- Cannot use kPresolveRuleDualFixing rule (see
            -- test-dual-fixing-dual-postsolve)
            ruleOffForPostsolve("dual", H.kPresolveRuleDualFixing)
            -- Cannot use kPresolveRuleZeroCostSingleton (see
            -- hipo-ipx-pdlp-no-crossover)
            ruleOffForPostsolve("dual", H.kPresolveRuleZeroCostSingleton)
        end
        if H.mayRequireBasisPostsolve(options) then
            self.may_require_basis_postsolve_ = true
            -- Cannot use sparsify or any parallel row rule using
            -- EqualityRowAddition(s). Latter are avoided logically in
            -- HPresolve::detectParallelRowsAndCols
            ruleOffForPostsolve("basis", H.kPresolveRuleSparsify)
        end
        if self.may_require_dual_postsolve_ or self.may_require_basis_postsolve_ then
            -- Cannot use dominated column rule for either dual or basis
            -- postsolve (see issue-3342)
            ruleOffForPostsolve("dual or basis", H.kPresolveRuleDominatedCol)
        end
    end
    -- If dominated column rule is off, weakly dominated column rule
    -- isn't currently considered, because checks for weakly dominated
    -- columns are currently only in HPresolve::detectDominatedCol, but
    -- this makes it explicit
    if not allow_rule_[H.kPresolveRuleDominatedCol] then allow_rule_[H.kPresolveRuleWeaklyDominatedCol] = false end
end

function HPresolve:link(pos)
    local Acol, Arow, Anext, Aprev, colhead = self.Acol, self.Arow, self.Anext, self.Aprev, self.colhead
    local colsize = self.colsize
    local col, row = Acol[pos], Arow[pos]
    Anext[pos] = colhead[col]
    Aprev[pos] = -1
    colhead[col] = pos
    if Anext[pos] ~= -1 then Aprev[Anext[pos]] = pos end

    colsize[col] = colsize[col] + 1

    self.ARleft[pos] = -1
    self.ARright[pos] = -1
    self.rowroot[row] = H.highs_splay_link(pos, self.rowroot[row], self.ARleft, self.ARright, Acol)

    self.rowsize[row] = self.rowsize[row] + 1
    local integrality = self.model.integrality_[col]
    if integrality == kInteger then
        self.rowsizeInteger[row] = self.rowsizeInteger[row] + 1
    elseif integrality == kImplicitInteger then
        self.rowsizeImplInt[row] = self.rowsizeImplInt[row] + 1
    end

    local rowsizeSingleton = self.rowsizeSingleton
    if colsize[col] == 1 then
        rowsizeSingleton[row] = rowsizeSingleton[row] + 1
    elseif colsize[col] == 2 then
        local other = Arow[Anext[pos]]
        rowsizeSingleton[other] = rowsizeSingleton[other] - 1
    end
end

function HPresolve:unlink(pos)
    local Acol, Arow, Anext, Aprev, colhead = self.Acol, self.Arow, self.Anext, self.Aprev, self.colhead
    local colsize = self.colsize
    local col, row = Acol[pos], Arow[pos]
    local next = Anext[pos]
    local prev = Aprev[pos]

    if next ~= -1 then Aprev[next] = prev end

    if prev ~= -1 then
        Anext[prev] = next
    else
        colhead[col] = next
    end
    colsize[col] = colsize[col] - 1

    if not self.colDeleted[col] then
        if colsize[col] == 1 then
            vecPush(self.singletonColumns, col)
        else
            self:markChangedCol(col)
        end
    end

    self.rowroot[row] = H.highs_splay_unlink(pos, self.rowroot[row], self.ARleft, self.ARright, Acol)
    self.rowsize[row] = self.rowsize[row] - 1
    local integrality = self.model.integrality_[col]
    if integrality == kInteger then
        self.rowsizeInteger[row] = self.rowsizeInteger[row] - 1
    elseif integrality == kImplicitInteger then
        self.rowsizeImplInt[row] = self.rowsizeImplInt[row] - 1
    end

    local rowsizeSingleton = self.rowsizeSingleton
    if colsize[col] == 0 then
        rowsizeSingleton[row] = rowsizeSingleton[row] - 1
    elseif colsize[col] == 1 then
        local other = Arow[colhead[col]]
        rowsizeSingleton[other] = rowsizeSingleton[other] + 1
    end

    if not self.rowDeleted[row] then
        if self.rowsize[row] == 1 then
            vecPush(self.singletonRows, row)
        else
            self:markChangedRow(row)
        end
    end

    self:matrixNonZeroChanged(row, col, self.Avalue[pos], 0.0, self.rowDeleted[row], self.colDeleted[col])

    -- remove non-zero
    self.Avalue[pos] = 0

    vecPush(self.freeslots, pos)
end

function HPresolve:markChangedRow(row)
    if not self.changedRowFlag[row] then
        vecPush(self.changedRowIndices, row)
        self.changedRowFlag[row] = true
    end
    self:resetSingleEquationChecked(row)
end

function HPresolve:markChangedCol(col)
    if not self.changedColFlag[col] then
        vecPush(self.changedColIndices, col)
        self.changedColFlag[col] = true
    end
    local Arow, Anext = self.Arow, self.Anext
    local pos = self.colhead[col]
    while pos ~= -1 do
        if not self:resetSingleEquationChecked(Arow[pos]) then break end
        pos = Anext[pos]
    end
end

function HPresolve:resetSingleEquationChecked(row)
    -- clears the flag of the row and returns whether any row is still flagged
    if self.singleEquationChecked[row] then
        self.singleEquationChecked[row] = false
        self.numSingleEquationChecked = self.numSingleEquationChecked - 1
    end
    return self.numSingleEquationChecked > 0
end

function HPresolve:getMaxAbsColVal(col)
    local Avalue, Anext = self.Avalue, self.Anext
    local maxVal = 0.0
    local pos = self.colhead[col]
    while pos ~= -1 do
        maxVal = stdmax(math_abs(Avalue[pos]), maxVal)
        pos = Anext[pos]
    end
    return maxVal
end

function HPresolve:getMaxAbsRowVal(row)
    local Avalue = self.Avalue
    local maxVal = 0.0

    for pos in rowNonzeros(self, row) do maxVal = stdmax(math_abs(Avalue[pos]), maxVal) end

    return maxVal
end

-- bool checkUpdateRowDualImpliedBounds(col, double* dualRowLower = nullptr,
-- double* dualRowUpper = nullptr): returns the flag and both bounds
function HPresolve:checkUpdateRowDualImpliedBounds(col)
    -- check if implied bounds of row duals in given column can be updated
    -- (i.e. dual row has finite bounds and number of infinite contributions to
    -- corresponding activity bounds is at most one)

    -- if the column has an infinite lower bound the reduced cost cannot be
    -- positive, i.e. the column corresponds to a <= constraint in the dual
    -- with right hand side -cost which becomes a >= constraint with side
    -- +cost. Furthermore, we can ignore strictly redundant primal column
    -- bounds and treat them as if they are infinite
    local myDualRowLower = self:isStrictlyImpliedForDual(col, true) and self.model.col_cost_[col] or -kHighsInf

    local myDualRowUpper = self:isStrictlyImpliedForDual(col, false) and self.model.col_cost_[col] or kHighsInf

    local ok = (myDualRowLower ~= -kHighsInf and self.impliedDualRowBounds:getNumInfSumUpperOrig(col) <= 1) or
        (myDualRowUpper ~= kHighsInf and self.impliedDualRowBounds:getNumInfSumLowerOrig(col) <= 1)
    return ok, myDualRowLower, myDualRowUpper
end

-- the lambda checkImpliedBound of updateRowDualImpliedBounds(row, col, val),
-- with what it captures (this, dual_feasibility_tolerance, threshold) as
-- arguments: a function made once instead of a closure per call
local function dualCheckImpliedBound(self, dual_feasibility_tolerance, threshold, row, col, val, dualRowBnd,
                                     residualAct, direction)
    if direction * residualAct <= -kHighsInf then return end
    local impliedBound = cdSubDivDouble(dualRowBnd, residualAct, val) -- ((CD(dualRowBnd) - residualAct) / val):double()

    if math_abs(impliedBound) * kHighsTiny > dual_feasibility_tolerance then return end

    if direction * val > 0 then
        -- only tighten bound if it is tighter by a wide enough margin
        if impliedBound < self.implRowDualUpper[row] - threshold then
            self:changeImplRowDualUpper(row, impliedBound, col)
        end
    else
        if impliedBound > self.implRowDualLower[row] + threshold then
            self:changeImplRowDualLower(row, impliedBound, col)
        end
    end
end

-- updateRowDualImpliedBounds(row, col, val) and updateRowDualImpliedBounds(col)
function HPresolve:updateRowDualImpliedBounds(row, col, val)
    if col == nil then
        -- update dual implied bounds of all rows in given column
        col = row
        if not self:checkUpdateRowDualImpliedBounds(col) then return end
        local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
        local pos = self.colhead[col]
        while pos ~= -1 do
            self:updateRowDualImpliedBounds(Arow[pos], col, Avalue[pos])
            pos = Anext[pos]
        end
        return
    end
    -- propagate implied row dual bound
    local ok, dualRowLower, dualRowUpper = self:checkUpdateRowDualImpliedBounds(col)
    if not ok then return end

    local dual_feasibility_tolerance = self.options.dual_feasibility_tolerance
    local threshold = 1000 * dual_feasibility_tolerance

    -- (the lambda checkImpliedBound is dualCheckImpliedBound below, with what it
    -- captures as arguments)
    if dualRowUpper ~= kHighsInf then
        dualCheckImpliedBound(self, dual_feasibility_tolerance, threshold, row, col, val, dualRowUpper,
            self.impliedDualRowBounds:getResidualSumLowerOrig(col, row, val), 1)
    end

    if dualRowLower ~= -kHighsInf then
        dualCheckImpliedBound(self, dual_feasibility_tolerance, threshold, row, col, val, dualRowLower,
            self.impliedDualRowBounds:getResidualSumUpperOrig(col, row, val), -1)
    end
end

-- bool checkUpdateColImpliedBounds(row, double* rowLower = nullptr,
-- double* rowUpper = nullptr): returns the flag and both bounds
function HPresolve:checkUpdateColImpliedBounds(row)
    -- check if implied bounds of columns in given row can be updated (i.e. if
    -- row's left-hand or right-hand side is finite and number of infinite
    -- contributions to corresponding activity bounds is at most one)
    local model = self.model
    local myRowLower = self:isImpliedEquationAtUpper(row) and model.row_upper_[row] or model.row_lower_[row]
    local myRowUpper = self:isImpliedEquationAtLower(row) and model.row_lower_[row] or model.row_upper_[row]

    local ok = (myRowLower ~= -kHighsInf and self.impliedRowBounds:getNumInfSumUpperOrig(row) <= 1) or
        (myRowUpper ~= kHighsInf and self.impliedRowBounds:getNumInfSumLowerOrig(row) <= 1)
    return ok, myRowLower, myRowUpper
end

-- the lambda checkImpliedBound of updateColImpliedBounds(row, col, val), with
-- what it captures (this, primal_feastol, threshold; model and mipsolver are
-- read from this) as arguments: a function made once instead of a closure per call
local function colCheckImpliedBound(self, primal_feastol, threshold, row, col, val, rowBnd, residualAct, direction)
    if direction * residualAct <= -kHighsInf then return kOk end
    local impliedBound = cdSubDivDouble(rowBnd, residualAct, val) -- ((CD(rowBnd) - residualAct) / val):double()

    if math_abs(impliedBound) * kHighsTiny > primal_feastol then return kOk end

    local model = self.model
    local mipsolver = self.mipsolver

    -- do not use the implied bound if this a not a model row, since the
    -- row can be removed and should not be used, e.g., to identify a
    -- column as implied free
    local useImplBound = mipsolver == nil or not mipsolver.mipdata_.postSolveStack:isCutRow(row)

    if direction * val > 0 then
        -- upper bound
        -- when solving a MIP, keep (1) tighter bounds on integer variables
        -- or (2) implied bound (as column bound)
        local updateColBound = mipsolver ~= nil and
            ((model.integrality_[col] ~= kContinuous and impliedBound < model.col_upper_[col] - primal_feastol) or
                (not useImplBound and impliedBound < model.col_upper_[col] - threshold))

        -- only tighten bound if it is tighter by a wide enough margin
        if useImplBound and impliedBound < self.implColUpper[col] - threshold then
            self:changeImplColUpper(col, impliedBound, row)
        end
        if updateColBound then
            local r = self:changeColUpper(col, impliedBound)
            if r ~= kOk then return r end
        end
    else
        -- lower bound
        -- when solving a MIP, keep (1) tighter bounds on integer variables
        -- or (2) implied bound (as column bound)
        local updateColBound = mipsolver ~= nil and
            ((model.integrality_[col] ~= kContinuous and impliedBound > model.col_lower_[col] + primal_feastol) or
                (not useImplBound and impliedBound > model.col_lower_[col] + threshold))

        -- only tighten bound if it is tighter by a wide enough margin
        if useImplBound and impliedBound > self.implColLower[col] + threshold then
            self:changeImplColLower(col, impliedBound, row)
        end
        if updateColBound then
            local r = self:changeColLower(col, impliedBound)
            if r ~= kOk then return r end
        end
    end
    return kOk
end

-- updateColImpliedBounds(row, col, val) and updateColImpliedBounds(row)
function HPresolve:updateColImpliedBounds(row, col, val)
    if col == nil then
        -- update implied bounds of all columns in given row
        if not self:checkUpdateColImpliedBounds(row) then return kOk end
        local Acol, Avalue = self.Acol, self.Avalue
        for pos in rowNonzeros(self, row) do
            H.tick() -- (the port's yield point)
            local r = self:updateColImpliedBounds(row, Acol[pos], Avalue[pos])
            if r ~= kOk then return r end
        end
        return kOk
    end
    -- propagate implied column bound upper bound if row has an upper bound
    local ok, rowLower, rowUpper = self:checkUpdateColImpliedBounds(row)
    if not ok then return kOk end

    local primal_feastol = self.primal_feastol
    local threshold = 1000 * primal_feastol

    -- (the lambda checkImpliedBound is colCheckImpliedBound above, with what it
    -- captures as arguments)
    if rowUpper ~= kHighsInf then
        local r = colCheckImpliedBound(self, primal_feastol, threshold, row, col, val, rowUpper,
            self.impliedRowBounds:getResidualSumLowerOrig(row, col, val), 1)
        if r ~= kOk then return r end
    end

    if rowLower ~= -kHighsInf then
        local r = colCheckImpliedBound(self, primal_feastol, threshold, row, col, val, rowLower,
            self.impliedRowBounds:getResidualSumUpperOrig(row, col, val), -1)
        if r ~= kOk then return r end
    end

    return kOk
end

function HPresolve:resetColImpliedBounds(col, row)
    if row == nil then row = -1 end
    if not self.colDeleted[col] then
        -- set implied bounds to infinite values if (1) they were deduced from
        -- the given row or (2) no row was given
        if self.colLowerSource[col] ~= -1 and (row == -1 or self.colLowerSource[col] == row) then
            self:changeImplColLower(col, -kHighsInf, -1)
        end
        if self.colUpperSource[col] ~= -1 and (row == -1 or self.colUpperSource[col] == row) then
            self:changeImplColUpper(col, kHighsInf, -1)
        end
    elseif row ~= -1 and not self.rowDeleted[row] then
        -- remove column from row-wise implied bound storage
        self.colImplSourceByRow[row]:erase(col)
    end
end

function HPresolve:resetRowDualImpliedBounds(row, col)
    if col == nil then col = -1 end
    if not self.rowDeleted[row] then
        -- set implied bounds to infinite values if (1) they were deduced from
        -- the given column or (2) no column was given
        if self.rowDualLowerSource[row] ~= -1 and (col == -1 or self.rowDualLowerSource[row] == col) then
            self:changeImplRowDualLower(row, -kHighsInf, -1)
        end
        if self.rowDualUpperSource[row] ~= -1 and (col == -1 or self.rowDualUpperSource[row] == col) then
            self:changeImplRowDualUpper(row, kHighsInf, -1)
        end
    elseif col ~= -1 and not self.colDeleted[col] then
        -- remove row from column-wise implied bound storage
        self.implRowDualSourceByCol[col]:erase(row)
    end
end

function HPresolve:resetColImpliedBoundsDerivedFromRow(row)
    -- reset implied column bounds affected by a modification in a row
    -- (removed / added non-zeros, etc.)
    if self.colImplSourceByRow[row]:empty() then return end
    -- affectedCols.swap(colImplSourceByRow[row])
    local affectedCols = self.colImplSourceByRow[row]
    self.colImplSourceByRow[row] = IntSet.new()
    local cols = affectedCols:sorted()
    for i = 0, cols.n - 1 do
        -- set implied bounds to infinite values if they were deduced from the
        -- given row
        self:resetColImpliedBounds(cols[i], row)
    end
end

function HPresolve:resetRowDualImpliedBoundsDerivedFromCol(col)
    -- reset implied row dual bounds affected by a modification in a column
    -- (removed / added non-zeros, etc.)
    if self.implRowDualSourceByCol[col]:empty() then return end
    -- affectedRows.swap(implRowDualSourceByCol[col])
    local affectedRows = self.implRowDualSourceByCol[col]
    self.implRowDualSourceByCol[col] = IntSet.new()
    local rows = affectedRows:sorted()
    for i = 0, rows.n - 1 do
        -- set implied bounds to infinite values if they were deduced from the
        -- given column
        self:resetRowDualImpliedBounds(rows[i], col)
    end
end

function HPresolve:resetRowDualImpliedBoundsIfDualSideLost(col, isLowerBound)
    -- while the column's lower (upper) bound is strictly implied, the dual
    -- constraint of the column has the side sum_i a_ij y_i >= (<=) c_j, which
    -- yields lower (upper) bounds on y_i for positive coefficients and upper
    -- (lower) bounds for negative coefficients. the side >= (<=) is lost when
    -- the lower (upper) bound is no longer strictly implied, i.e. when it is
    -- tightened such that it may become active, or when the implied lower
    -- (upper) bound from the rows is relaxed. then the implied row dual bounds
    -- derived from the lost side are reset.
    if self:isStrictlyImpliedForDual(col, isLowerBound) then return end
    if self.implRowDualSourceByCol[col]:empty() then return end
    -- walk the column rather than implRowDualSourceByCol[col], since the sign
    -- of the coefficient is needed and looking it up with findNonzero would
    -- splay the row, which invalidates a traversal of the row by a caller
    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local pos = self.colhead[col]
    while pos ~= -1 do
        local row = Arow[pos]
        if (Avalue[pos] > 0) == isLowerBound then
            if self.rowDualLowerSource[row] == col then self:changeImplRowDualLower(row, -kHighsInf, -1) end
        else
            if self.rowDualUpperSource[row] == col then self:changeImplRowDualUpper(row, kHighsInf, -1) end
        end
        pos = Anext[pos]
    end
end

function HPresolve:matrixNonZeroChanged(row, col, oldCoef, newCoef, rowIsDeleted, colIsDeleted)
    if not colIsDeleted then
        -- update dual activity; relaxed activity bound invalidates derived
        -- implied bounds
        if not self.impliedDualRowBounds:implBndsValidAfterCoefChange(col, row, oldCoef, newCoef) then
            self:resetRowDualImpliedBoundsDerivedFromCol(col)
            -- not relaxed; only reset if sourced from this column
        elseif self.rowDualLowerSource[row] == col or self.rowDualUpperSource[row] == col then
            self:resetRowDualImpliedBounds(row, col)
        end
    else
        -- col is deleted; unconditionally reset derived implied bounds
        self:resetRowDualImpliedBoundsDerivedFromCol(col)
    end

    if not rowIsDeleted then
        -- update primal activity; relaxed activity bound invalidates derived
        -- implied bounds
        if not self.impliedRowBounds:implBndsValidAfterCoefChange(row, col, oldCoef, newCoef) then
            self:resetColImpliedBoundsDerivedFromRow(row)
            -- not relaxed; only reset if sourced from this row
        elseif self.colLowerSource[col] == row or self.colUpperSource[col] == row then
            self:resetColImpliedBounds(col, row)
        end
    else
        -- row is deleted; unconditionally reset derived implied bounds
        self:resetColImpliedBoundsDerivedFromRow(row)
    end

    -- modifications to row invalidate lifting opportunities
    self:clearLiftingOpportunities(row)

    -- inform implication table about row modification
    if self.mipsolver ~= nil then self.mipsolver.mipdata_.implications:rowModified(row) end
end

function HPresolve:changeRowLower(row, newLower, skipRowDualUpdate)
    local model = self.model
    local oldLower = model.row_lower_[row]
    if oldLower == newLower then return end
    model.row_lower_[row] = newLower

    if not skipRowDualUpdate then
        if oldLower == -kHighsInf and newLower ~= -kHighsInf then
            -- row gained a finite lower bound: dual upper bound loosens from 0
            -- to kHighsInf, so implied dual bounds derived through columns in
            -- this row may be stale (too tight) and must be reset
            self:changeRowDualUpper(row, kHighsInf)
            local Acol = self.Acol
            for pos in rowNonzeros(self, row) do self:resetRowDualImpliedBoundsDerivedFromCol(Acol[pos]) end
        elseif oldLower ~= -kHighsInf and newLower == -kHighsInf then
            -- row lost its finite lower bound: dual upper bound tightens from
            -- kHighsInf to 0; existing implied dual bounds remain valid and new
            -- tightening opportunities are picked up by
            -- updateRowDualImpliedBounds
            self:changeRowDualUpper(row, 0.0)
        end
    end

    -- tightening preserves validity of column implied bounds; only reset on
    -- loosening
    if newLower < oldLower then self:resetColImpliedBoundsDerivedFromRow(row) end
    if self.mipsolver ~= nil then self.mipsolver.mipdata_.implications:rowModified(row) end
    self:markChangedRow(row)
end

function HPresolve:changeRowUpper(row, newUpper, skipRowDualUpdate)
    local model = self.model
    local oldUpper = model.row_upper_[row]
    if oldUpper == newUpper then return end
    model.row_upper_[row] = newUpper

    if not skipRowDualUpdate then
        if oldUpper == kHighsInf and newUpper ~= kHighsInf then
            -- row gained a finite upper bound: dual lower bound loosens from 0
            -- to -kHighsInf, so implied dual bounds derived through columns in
            -- this row may be stale (too tight) and must be reset
            self:changeRowDualLower(row, -kHighsInf)
            local Acol = self.Acol
            for pos in rowNonzeros(self, row) do self:resetRowDualImpliedBoundsDerivedFromCol(Acol[pos]) end
        elseif oldUpper ~= kHighsInf and newUpper == kHighsInf then
            -- row lost its finite upper bound: dual lower bound tightens from
            -- -kHighsInf to 0; existing implied dual bounds remain valid and new
            -- tightening opportunities are picked up by
            -- updateRowDualImpliedBounds
            self:changeRowDualLower(row, 0.0)
        end
    end

    -- tightening preserves validity of column implied bounds; only reset on
    -- loosening
    if newUpper > oldUpper then self:resetColImpliedBoundsDerivedFromRow(row) end
    if self.mipsolver ~= nil then self.mipsolver.mipdata_.implications:rowModified(row) end
    self:markChangedRow(row)
end

-- delta is a HighsCDouble (or a number)
function HPresolve:addToRowLower(row, delta)
    if self.model.row_lower_[row] == -kHighsInf then return end
    self:changeRowLower(row, HighsCDouble.double(delta + self.model.row_lower_[row]))
end

function HPresolve:addToRowUpper(row, delta)
    if self.model.row_upper_[row] == kHighsInf then return end
    self:changeRowUpper(row, HighsCDouble.double(delta + self.model.row_upper_[row]))
end

-- addToRowLower and addToRowUpper with a HighsCDouble delta given as dhi, dlo:
-- HighsCDouble.double(delta + rowbound) is plus(delta, rowbound)
addToRowLowerPair = function(self, row, dhi, dlo)
    local rowLower = self.model.row_lower_[row]
    if rowLower == -kHighsInf then return end
    local hi, lo = pairPlusNum(dhi, dlo, rowLower)
    self:changeRowLower(row, hi + lo)
end

addToRowUpperPair = function(self, row, dhi, dlo)
    local rowUpper = self.model.row_upper_[row]
    if rowUpper == kHighsInf then return end
    local hi, lo = pairPlusNum(dhi, dlo, rowUpper)
    self:changeRowUpper(row, hi + lo)
end

function HPresolve:findNonzero(row, col)
    if self.rowroot[row] == -1 then return -1 end

    self.rowroot[row] = H.highs_splay(col, self.rowroot[row], self.ARleft, self.ARright, self.Acol)

    if self.Acol[self.rowroot[row]] == col then return self.rowroot[row] end

    return -1
end

function HPresolve:shrinkProblem(postsolve_stack)
    local model = self.model
    -- The final call to shrinkProblem, or if it's called on return from
    --  if (numDeletedCols == 0 && numDeletedRows == 0) return;
    local oldNumCol = model.num_col_
    local oldNumRow = model.num_row_
    -- If HPresolve::shrinkProblem has been called before setting up the
    -- full presolve data structures - implying that presolve has
    -- terminated in HPresolveInitialSweep::run, when the model is
    -- up-to-date, so no shrinkage is required
    if not self:hasPresolveDataStructures() then return end
    model.num_col_ = 0
    model.num_row_ = 0
    local newColIndex = H.vecNew(oldNumCol, 0)
    local newRowIndex = H.vecNew(oldNumRow, 0)
    local have_col_names = model.col_names_.n > 0
    local have_row_names = model.row_names_.n > 0
    local colDeleted, rowDeleted = self.colDeleted, self.rowDeleted
    local implColLower, implColUpper = self.implColLower, self.implColUpper
    local colLowerSource, colUpperSource = self.colLowerSource, self.colUpperSource
    local implRowDualSourceByCol, colImplSourceByRow = self.implRowDualSourceByCol, self.colImplSourceByRow
    local colhead, colsize, changedColFlag = self.colhead, self.colsize, self.changedColFlag
    -- Shrink the col data
    for i = 0, oldNumCol - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        if colDeleted[i] then
            newColIndex[i] = -1
        else
            newColIndex[i] = model.num_col_
            model.num_col_ = model.num_col_ + 1
            local j = newColIndex[i]
            if j < i then
                model.col_cost_[j] = model.col_cost_[i]
                model.col_lower_[j] = model.col_lower_[i]
                model.col_upper_[j] = model.col_upper_[i]
                model.integrality_[j] = model.integrality_[i]
                implColLower[j] = implColLower[i]
                implColUpper[j] = implColUpper[i]
                colLowerSource[j] = colLowerSource[i]
                colUpperSource[j] = colUpperSource[i]
                implRowDualSourceByCol[j] = implRowDualSourceByCol[i]
                colhead[j] = colhead[i]
                colsize[j] = colsize[i]
                if have_col_names then model.col_names_[j] = model.col_names_[i] end
                changedColFlag[j] = changedColFlag[i]
            end
        end
    end
    if model.fme_obj_col_ >= 0 then model.fme_obj_col_ = newColIndex[model.fme_obj_col_] end
    vecAssign(colDeleted, model.num_col_, false)
    vecResize(model.col_cost_, model.num_col_)
    vecResize(model.col_lower_, model.num_col_)
    vecResize(model.col_upper_, model.num_col_)
    vecResize(model.integrality_, model.num_col_)
    vecResize(implColLower, model.num_col_)
    vecResize(implColUpper, model.num_col_)
    vecResize(colLowerSource, model.num_col_)
    vecResize(colUpperSource, model.num_col_)
    resizeSets(implRowDualSourceByCol, model.num_col_)
    vecResize(colhead, model.num_col_)
    vecResize(colsize, model.num_col_)
    if have_col_names then vecResize(model.col_names_, model.num_col_, "") end
    vecResize(changedColFlag, model.num_col_, false)
    self.numDeletedCols = 0
    -- Shrink the row data
    local rowDualLower, rowDualUpper = self.rowDualLower, self.rowDualUpper
    local implRowDualLower, implRowDualUpper = self.implRowDualLower, self.implRowDualUpper
    local rowDualLowerSource, rowDualUpperSource = self.rowDualLowerSource, self.rowDualUpperSource
    local rowroot, rowsize, rowsizeInteger = self.rowroot, self.rowsize, self.rowsizeInteger
    local rowsizeImplInt, rowsizeSingleton = self.rowsizeImplInt, self.rowsizeSingleton
    local changedRowFlag, singleEquationChecked = self.changedRowFlag, self.singleEquationChecked
    for i = 0, oldNumRow - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        if rowDeleted[i] then
            newRowIndex[i] = -1
        else
            newRowIndex[i] = model.num_row_
            model.num_row_ = model.num_row_ + 1
            local j = newRowIndex[i]
            if j < i then
                model.row_lower_[j] = model.row_lower_[i]
                model.row_upper_[j] = model.row_upper_[i]
                rowDualLower[j] = rowDualLower[i]
                rowDualUpper[j] = rowDualUpper[i]
                implRowDualLower[j] = implRowDualLower[i]
                implRowDualUpper[j] = implRowDualUpper[i]
                rowDualLowerSource[j] = rowDualLowerSource[i]
                rowDualUpperSource[j] = rowDualUpperSource[i]
                colImplSourceByRow[j] = colImplSourceByRow[i]
                rowroot[j] = rowroot[i]
                rowsize[j] = rowsize[i]
                rowsizeInteger[j] = rowsizeInteger[i]
                rowsizeImplInt[j] = rowsizeImplInt[i]
                rowsizeSingleton[j] = rowsizeSingleton[i]
                if have_row_names then model.row_names_[j] = model.row_names_[i] end
                changedRowFlag[j] = changedRowFlag[i]
                singleEquationChecked[j] = singleEquationChecked[i]
            end
        end
    end
    for i = 0, model.num_col_ - 1 do
        if colLowerSource[i] ~= -1 then colLowerSource[i] = newRowIndex[colLowerSource[i]] end
        if colUpperSource[i] ~= -1 then colUpperSource[i] = newRowIndex[colUpperSource[i]] end
    end

    for i = 0, model.num_row_ - 1 do
        if rowDualLowerSource[i] ~= -1 then rowDualLowerSource[i] = newColIndex[rowDualLowerSource[i]] end
        if rowDualUpperSource[i] ~= -1 then rowDualUpperSource[i] = newColIndex[rowDualUpperSource[i]] end
    end

    for i = 0, model.num_col_ - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        local newSet = IntSet.new()
        local rows = implRowDualSourceByCol[i]:sorted()
        for k = 0, rows.n - 1 do
            local row = rows[k]
            if newRowIndex[row] ~= -1 then newSet:emplace(newRowIndex[row]) end
        end
        implRowDualSourceByCol[i] = newSet
    end

    for i = 0, model.num_row_ - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        local newSet = IntSet.new()
        local cols = colImplSourceByRow[i]:sorted()
        for k = 0, cols.n - 1 do
            local col = cols[k]
            if newColIndex[col] ~= -1 then newSet:emplace(newColIndex[col]) end
        end
        colImplSourceByRow[i] = newSet
    end
    vecAssign(rowDeleted, model.num_row_, false)
    vecResize(model.row_lower_, model.num_row_)
    vecResize(model.row_upper_, model.num_row_)
    vecResize(rowDualLower, model.num_row_)
    vecResize(rowDualUpper, model.num_row_)
    vecResize(implRowDualLower, model.num_row_)
    vecResize(implRowDualUpper, model.num_row_)
    vecResize(rowDualLowerSource, model.num_row_)
    vecResize(rowDualUpperSource, model.num_row_)
    resizeSets(colImplSourceByRow, model.num_row_)
    vecResize(rowroot, model.num_row_)
    vecResize(rowsize, model.num_row_)
    vecResize(rowsizeInteger, model.num_row_)
    vecResize(rowsizeImplInt, model.num_row_)
    vecResize(rowsizeSingleton, model.num_row_)
    if have_row_names then vecResize(model.row_names_, model.num_row_, "") end
    vecResize(changedRowFlag, model.num_row_, false)
    vecResize(singleEquationChecked, model.num_row_, false)

    self.numDeletedRows = 0
    postsolve_stack:compressIndexMaps(newRowIndex, newColIndex)
    self.impliedRowBounds:shrink(newRowIndex, model.num_row_)
    self.impliedDualRowBounds:shrink(newColIndex, model.num_col_)

    local Avalue, Acol, Arow = self.Avalue, self.Acol, self.Arow
    for i = 0, Avalue.n - 1 do
        if Avalue[i] ~= 0 then
            Acol[i] = newColIndex[Acol[i]]
            Arow[i] = newRowIndex[Arow[i]]
        end
    end

    -- update index sets
    local function remapAndCompact(v, newIndex)
        local k = 0
        for i = 0, v.n - 1 do
            local x = newIndex[v[i]]
            if x ~= -1 then
                v[k] = x
                k = k + 1
            end
        end
        v.n = k
    end
    remapAndCompact(self.singletonColumns, newColIndex)
    remapAndCompact(self.changedColIndices, newColIndex)
    remapAndCompact(self.singletonRows, newRowIndex)
    remapAndCompact(self.changedRowIndices, newRowIndex)

    local substitutionOpportunities = self.substitutionOpportunities
    for i = 0, substitutionOpportunities.n - 1 do
        local rowColPair = substitutionOpportunities[i]
        -- skip deleted elements
        if rowColPair.first ~= -1 then
            rowColPair.first = newRowIndex[rowColPair.first]
            rowColPair.second = newColIndex[rowColPair.second]
        end
    end
    do
        local k = 0
        for i = 0, substitutionOpportunities.n - 1 do
            local p = substitutionOpportunities[i]
            if not (p.first == -1 or p.second == -1) then
                substitutionOpportunities[k] = p
                k = k + 1
            end
        end
        substitutionOpportunities.n = k
    end

    -- todo remove equation set and replace with a vector of doubleton eqs
    self.equations:clear()
    vecAssign(self.eqiters, model.num_row_, -1)
    for i = 0, model.num_row_ - 1 do
        if self:isEquation(i) then
            self.equations:emplace(rowsize[i], i)
            self.eqiters[i] = rowsize[i]
        end
    end

    local mipsolver = self.mipsolver
    if mipsolver ~= nil then
        local mipdata = mipsolver.mipdata_
        mipdata.rowMatrixSet = false
        assignObject(mipdata, "objectiveFunction", H.HighsObjectiveFunction.new(mipsolver))
        assignObject(mipdata.domains, 0, H.HighsDomain.new(mipsolver))
        mipdata.cliquetable:rebuild(model.num_col_, postsolve_stack, mipdata:getDomain(), newColIndex, newRowIndex)
        self.presolveCliqueTable:rebuild(mipdata.cliquetable)
        mipdata.implications:rebuild(model.num_col_, newColIndex, newRowIndex)
        assignObject(mipdata.cutpools, 0,
            H.HighsCutPool.new(mipsolver.model_.num_col_, mipsolver.options_mip_.mip_pool_age_limit,
                mipsolver.options_mip_.mip_pool_soft_limit, 0))
        assignObject(mipdata.conflictpools, 0,
            H.HighsConflictPool.new(5 * mipsolver.options_mip_.mip_pool_age_limit,
                mipsolver.options_mip_.mip_pool_soft_limit))

        local numProbes = self.numProbes
        for i = 0, oldNumCol - 1 do
            if newColIndex[i] ~= -1 then numProbes[newColIndex[i]] = numProbes[i] end
        end

        mipdata.debugSolution:shrink(newColIndex)
        vecResize(numProbes, model.num_col_)
    end
    -- Need to set the constraint matrix dimensions
    model:setMatrixDimensions()
    -- Need to reset current number of deleted rows and columns in logging
    self.analysis_:resetNumDeleted()
end

-- addToMatrix(row, col, val);
-- addToMatrix(postsolve_stack, row_lower, row_upper, row_indices, row_values)
-- with vectors, and with two numbers and two vectors (one row)
function HPresolve:addToMatrix(a, b, c, d, e)
    if type(a) == "table" then
        if type(b) == "number" then
            return self:addToMatrix(a, vec(b), vec(c), vec(d), vec(e))
        end
        return self:addRowsToMatrix(a, b, c, d, e)
    end
    local row, col, val = a, b, c
    local pos = self:findNonzero(row, col)

    self:markChangedRow(row)
    self:markChangedCol(col)

    if pos == -1 then
        local freeslots = self.freeslots
        if freeslots.n == 0 then
            pos = self.Avalue.n
            vecPush(self.Avalue, val)
            vecPush(self.Arow, row)
            vecPush(self.Acol, col)
            vecPush(self.Anext, -1)
            vecPush(self.Aprev, -1)
            vecPush(self.ARleft, -1)
            vecPush(self.ARright, -1)
        else
            pos = freeslots[freeslots.n - 1]
            H.vecPop(freeslots)
            self.Avalue[pos] = val
            self.Arow[pos] = row
            self.Acol[pos] = col
            self.Aprev[pos] = -1
        end

        self:link(pos)
        self:matrixNonZeroChanged(row, col, 0.0, val, false, false)
    else
        local sum = self.Avalue[pos] + val
        if math_abs(sum) <= self.options.small_matrix_value then
            self:unlink(pos)
        else
            self:matrixNonZeroChanged(row, col, self.Avalue[pos], sum, false, false)
            self.Avalue[pos] = sum
        end
    end
end

-- bool addToMatrix(postsolve_stack, const std::vector<double>& row_lower,
--                  const std::vector<double>& row_upper,
--                  const std::vector<std::vector<HighsInt>>& row_indices,
--                  const std::vector<std::vector<double>>& row_values)
function HPresolve:addRowsToMatrix(postsolve_stack, row_lower, row_upper, row_indices, row_values)
    local model = self.model
    -- update number of rows
    local num_rows = row_indices.n
    if num_rows == 0 then return true end
    local oldNumRows = model.num_row_
    model.num_row_ = model.num_row_ + num_rows
    model.a_matrix_.num_row_ = model.a_matrix_.num_row_ + num_rows

    -- resize postsolve vectors
    postsolve_stack:appendRowsToModel(num_rows)

    -- add row bounds
    for i = 0, row_lower.n - 1 do vecPush(model.row_lower_, row_lower[i]) end
    for i = 0, row_upper.n - 1 do vecPush(model.row_upper_, row_upper[i]) end

    -- initialise row sizes
    vecResize(self.rowroot, model.num_row_, -1)
    vecResize(self.rowsize, model.num_row_, 0)
    vecResize(self.rowsizeInteger, model.num_row_, 0)
    vecResize(self.rowsizeImplInt, model.num_row_, 0)
    vecResize(self.rowsizeSingleton, model.num_row_, 0)

    -- initialise row duals
    vecResize(self.rowDualLower, model.num_row_, -kHighsInf)
    vecResize(self.rowDualUpper, model.num_row_, kHighsInf)
    for i = oldNumRows, model.num_row_ - 1 do
        if model.row_lower_[i] == -kHighsInf then self.rowDualUpper[i] = 0 end
        if model.row_upper_[i] == kHighsInf then self.rowDualLower[i] = 0 end
    end

    -- initialise implied row duals
    vecResize(self.implRowDualLower, model.num_row_, -kHighsInf)
    vecResize(self.implRowDualUpper, model.num_row_, kHighsInf)
    vecResize(self.rowDualLowerSource, model.num_row_, -1)
    vecResize(self.rowDualUpperSource, model.num_row_, -1)
    resizeSets(self.colImplSourceByRow, model.num_row_)

    -- initialise flags
    vecResize(self.changedRowFlag, model.num_row_, false)
    vecResize(self.rowDeleted, model.num_row_, false)
    vecResize(self.singleEquationChecked, model.num_row_, false)

    -- initialise row names
    vecResize(model.row_names_, model.num_row_, "")

    -- resize vector for equations
    vecResize(self.eqiters, model.num_row_, -1)

    -- resize vectors for implied row bounds
    self.impliedRowBounds:setNumSums(model.num_row_)

    -- set bound arrays again (pointers may get invalidated by reallocation)
    self.impliedDualRowBounds:setBoundArrays(self.rowDualLower, self.rowDualUpper, self.implRowDualLower,
        self.implRowDualUpper, self.rowDualLowerSource, self.rowDualUpperSource)

    local mipsolver = self.mipsolver
    if mipsolver ~= nil then mipsolver.mipdata_.implications:resize(mipsolver:numCol(), mipsolver:numRow()) end

    for i = 0, num_rows - 1 do
        -- new row index
        local row = oldNumRows + i

        -- add non-zeros
        local indices, values = row_indices[i], row_values[i]
        for j = 0, indices.n - 1 do self:addToMatrix(row, indices[j], values[j]) end

        -- add row singleton
        if self.rowsize[row] == 1 then vecPush(self.singletonRows, row) end

        -- add equation
        if self:isEquation(row) then
            self.equations:emplace(self.rowsize[row], row)
            self.eqiters[row] = self.rowsize[row]
        end
    end

    return true
end

function HPresolve:getColumnVector(col)
    return newSlice("HighsTripletListSlice", self.Arow, self.Avalue, self.Anext, self.colhead[col])
end

function HPresolve:getRowVector(row)
    return newSlice("HighsTripletTreeSlicePreOrder", self.Acol, self.Avalue, self.ARleft, self.ARright,
        self.rowroot[row])
end

function HPresolve:getSortedRowVector(row)
    return newSlice("HighsTripletTreeSliceInOrder", self.Acol, self.Avalue, self.ARleft, self.ARright,
        self.rowroot[row])
end

function HPresolve:markRowDeleted(row)
    -- remove equations from set of equations
    if self:isEquation(row) and self.eqiters[row] ~= -1 then
        self.equations:erase(self.eqiters[row], row)
        self.eqiters[row] = -1
    end

    -- prevents row from being added to change vector
    self.changedRowFlag[row] = true
    self.rowDeleted[row] = true
    self.numDeletedRows = self.numDeletedRows + 1
    self:resetSingleEquationChecked(row)
end

function HPresolve:markColDeleted(col)
    -- prevents col from being added to change vector
    self.changedColFlag[col] = true
    self.colDeleted[col] = true
    self.numDeletedCols = self.numDeletedCols + 1
    if col == self.model.fme_obj_col_ then self.model.fme_obj_col_ = -1 end
    if self.mipsolver ~= nil and self.mipsolver.mipdata_.cliquesExtracted then
        self.presolveCliqueTable:eliminateCol(col)
    end
end

function HPresolve:changeColUpper(col, newUpper)
    local model = self.model
    if model.integrality_[col] ~= kContinuous then
        newUpper = math_floor(newUpper + self.primal_feastol)
        if newUpper == model.col_upper_[col] then return kOk end
    end

    local oldUpper = model.col_upper_[col]
    model.col_upper_[col] = newUpper

    -- a tighter upper bound may no longer be strictly implied; then the <=
    -- side of the dual constraint is lost
    self:resetRowDualImpliedBoundsIfDualSideLost(col, false)

    local r = self:checkColBounds(col)
    if r ~= kOk then return r end

    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local pos = self.colhead[col]
    while pos ~= -1 do
        self.impliedRowBounds:updatedVarUpper(Arow[pos], col, Avalue[pos], oldUpper)
        self:markChangedRow(Arow[pos])
        pos = Anext[pos]
    end
    if self.mipsolver ~= nil and model.col_lower_[col] == model.col_upper_[col] then
        r = self:updateCliqueTableFixedCol(col, model.col_lower_[col])
        if r ~= kOk then return r end
    end
    return kOk
end

function HPresolve:changeColLower(col, newLower)
    local model = self.model
    if model.integrality_[col] ~= kContinuous then
        newLower = math_ceil(newLower - self.primal_feastol)
        if newLower == model.col_lower_[col] then return kOk end
    end

    local oldLower = model.col_lower_[col]
    model.col_lower_[col] = newLower

    -- a tighter lower bound may no longer be strictly implied; then the >=
    -- side of the dual constraint is lost
    self:resetRowDualImpliedBoundsIfDualSideLost(col, true)

    local r = self:checkColBounds(col)
    if r ~= kOk then return r end

    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local pos = self.colhead[col]
    while pos ~= -1 do
        self.impliedRowBounds:updatedVarLower(Arow[pos], col, Avalue[pos], oldLower)
        self:markChangedRow(Arow[pos])
        pos = Anext[pos]
    end
    if self.mipsolver ~= nil and model.col_lower_[col] == model.col_upper_[col] then
        r = self:updateCliqueTableFixedCol(col, model.col_lower_[col])
        if r ~= kOk then return r end
    end
    return kOk
end

function HPresolve:changeColBounds(col, newLower, newUpper)
    local r
    if newLower > self.model.col_upper_[col] then
        -- change upper bound first
        r = self:changeColUpper(col, newUpper)
        if r ~= kOk then return r end
        r = self:changeColLower(col, newLower)
        if r ~= kOk then return r end
    else
        -- change lower bound first
        r = self:changeColLower(col, newLower)
        if r ~= kOk then return r end
        r = self:changeColUpper(col, newUpper)
        if r ~= kOk then return r end
    end
    return kOk
end

-- Result checkColBounds(col, bool* isFixed = nullptr): returns result, isFixed
function HPresolve:checkColBounds(col)
    local model = self.model
    local primal_feastol = self.primal_feastol
    local boundDiff = model.col_upper_[col] - model.col_lower_[col]
    local isFixed = false
    if boundDiff <= primal_feastol and
        (boundDiff <= self.options.small_matrix_value or self:getMaxAbsColVal(col) * boundDiff <= primal_feastol) then
        -- check for primal infeasibility
        if boundDiff < -primal_feastol then return Result.kPrimalInfeasible, isFixed end
        -- check for unboundedness
        if math_abs(model.col_lower_[col]) == kHighsInf then return Result.kDualInfeasible, isFixed end
        -- column is fixed
        isFixed = true
    end
    return kOk, isFixed
end

function HPresolve:changeRowDualUpper(row, newUpper)
    local oldUpper = self.rowDualUpper[row]
    self.rowDualUpper[row] = newUpper

    local Acol, Avalue = self.Acol, self.Avalue
    for pos in rowNonzeros(self, row) do
        self.impliedDualRowBounds:updatedVarUpper(Acol[pos], row, Avalue[pos], oldUpper)
        self:markChangedCol(Acol[pos])
    end
end

function HPresolve:changeRowDualLower(row, newLower)
    local oldLower = self.rowDualLower[row]
    self.rowDualLower[row] = newLower

    local Acol, Avalue = self.Acol, self.Avalue
    for pos in rowNonzeros(self, row) do
        self.impliedDualRowBounds:updatedVarLower(Acol[pos], row, Avalue[pos], oldLower)
        self:markChangedCol(Acol[pos])
    end
end

function HPresolve:changeImplColUpper(col, newUpper, originRow)
    local model = self.model
    local primal_feastol = self.primal_feastol
    local oldImplUpper = self.implColUpper[col]
    local oldUpperSource = self.colUpperSource[col]
    if oldImplUpper >= model.col_upper_[col] - primal_feastol and newUpper < model.col_upper_[col] - primal_feastol then
        -- the dual constraint can be considered a >= constraint and was free,
        -- or a <= constraint before
        self:markChangedCol(col)
    end
    -- the column becomes implied free if its lower bound is implied and the
    -- new implied bound implies its upper bound, which was not implied before
    local newImpliedFree = self:isLowerImplied(col) and not self:isUpperImplied(col) and
        self:isUpperImplied(col, newUpper)

    -- remember the source of this upper bound, so that we can correctly
    -- identify weak domination
    if oldUpperSource ~= originRow then
        if oldUpperSource ~= -1 and oldUpperSource ~= self.colLowerSource[col] then
            self.colImplSourceByRow[oldUpperSource]:erase(col)
        end
        if originRow ~= -1 then self.colImplSourceByRow[originRow]:emplace(col) end

        self.colUpperSource[col] = originRow
    end

    -- update implied bound
    self.implColUpper[col] = newUpper

    -- if the implied upper bound was relaxed, the upper bound may no longer be
    -- strictly implied; then the <= side of the dual constraint is lost
    self:resetRowDualImpliedBoundsIfDualSideLost(col, false)

    -- if the old and the new implied bound are not better than the upper
    -- bound, nothing needs to be updated
    if not newImpliedFree and stdmin(oldImplUpper, newUpper) >= model.col_upper_[col] then return end

    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local pos = self.colhead[col]
    local visited = 0 -- (for the port's yield point: a long column)
    while pos ~= -1 do
        visited = visited + 1
        if visited % 256 == 0 then H.tick() end -- (the port's yield point)
        local row = Arow[pos]
        self.impliedRowBounds:updatedImplVarUpper(row, col, Avalue[pos], oldImplUpper, oldUpperSource)
        if newImpliedFree and self:isDualImpliedFree(row) then
            vecPush(self.substitutionOpportunities, { first = row, second = col })
        end

        self:markChangedRow(row)
        pos = Anext[pos]
    end
end

function HPresolve:changeImplColLower(col, newLower, originRow)
    local model = self.model
    local primal_feastol = self.primal_feastol
    local oldImplLower = self.implColLower[col]
    local oldLowerSource = self.colLowerSource[col]
    if oldImplLower <= model.col_lower_[col] + primal_feastol and newLower > model.col_lower_[col] + primal_feastol then
        -- the dual constraint can additionally be considered a <= constraint
        -- and was free, or a >= constraint before
        self:markChangedCol(col)
    end
    -- the column becomes implied free if its upper bound is implied and the
    -- new implied bound implies its lower bound, which was not implied before
    local newImpliedFree = self:isUpperImplied(col) and not self:isLowerImplied(col) and
        self:isLowerImplied(col, newLower)

    -- remember the source of this lower bound, so that we can correctly
    -- identify weak domination
    if oldLowerSource ~= originRow then
        if oldLowerSource ~= -1 and oldLowerSource ~= self.colUpperSource[col] then
            self.colImplSourceByRow[oldLowerSource]:erase(col)
        end
        if originRow ~= -1 then self.colImplSourceByRow[originRow]:emplace(col) end

        self.colLowerSource[col] = originRow
    end

    -- update implied bound
    self.implColLower[col] = newLower

    -- if the implied lower bound was relaxed, the lower bound may no longer be
    -- strictly implied; then the >= side of the dual constraint is lost
    self:resetRowDualImpliedBoundsIfDualSideLost(col, true)

    -- if the old and the new implied bound are not better than the lower
    -- bound, nothing needs to be updated
    if not newImpliedFree and stdmax(oldImplLower, newLower) <= model.col_lower_[col] then return end

    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local pos = self.colhead[col]
    local visited = 0 -- (for the port's yield point: a long column)
    while pos ~= -1 do
        visited = visited + 1
        if visited % 256 == 0 then H.tick() end -- (the port's yield point)
        local row = Arow[pos]
        self.impliedRowBounds:updatedImplVarLower(row, col, Avalue[pos], oldImplLower, oldLowerSource)
        if newImpliedFree and self:isDualImpliedFree(row) then
            vecPush(self.substitutionOpportunities, { first = row, second = col })
        end

        self:markChangedRow(row)
        pos = Anext[pos]
    end
end

function HPresolve:changeImplRowDualUpper(row, newUpper, originCol)
    local dual_feasibility_tolerance = self.options.dual_feasibility_tolerance
    local oldImplUpper = self.implRowDualUpper[row]
    local oldUpperSource = self.rowDualUpperSource[row]

    -- mark the row as changed if the row dual becomes negative: then the row
    -- is an implied equation at its upper bound, or the problem is dual
    -- infeasible if the row has no upper bound (see rowPresolve)
    if oldImplUpper >= -dual_feasibility_tolerance and newUpper < -dual_feasibility_tolerance then
        self:markChangedRow(row)
    end

    -- the row becomes dual implied free if it was not dual implied free before
    -- and the new implied bound implies that the row dual is non-positive;
    -- then implied free columns in the row are substitution candidates. note
    -- that this includes ranged rows, and never holds for free rows, which
    -- cannot be dual implied free
    local newDualImplied = not self:isDualImpliedFree(row) and self:isDualImpliedLeq(row, newUpper)

    -- remember the source of this upper bound, so that we can correctly
    -- identify weak domination
    if oldUpperSource ~= originCol then
        if oldUpperSource ~= -1 and oldUpperSource ~= self.rowDualLowerSource[row] then
            self.implRowDualSourceByCol[oldUpperSource]:erase(row)
        end
        if originCol ~= -1 then self.implRowDualSourceByCol[originCol]:emplace(row) end

        self.rowDualUpperSource[row] = originCol
    end

    -- update implied bound
    self.implRowDualUpper[row] = newUpper

    -- nothing needs to be updated
    if not newDualImplied and stdmin(oldImplUpper, newUpper) >= self.rowDualUpper[row] then return end

    local Acol, Avalue = self.Acol, self.Avalue
    local visited = 0 -- (for the port's yield point: a long row)
    for pos in rowNonzeros(self, row) do
        visited = visited + 1
        if visited % 256 == 0 then H.tick() end -- (the port's yield point)
        local col = Acol[pos]
        self.impliedDualRowBounds:updatedImplVarUpper(col, row, Avalue[pos], oldImplUpper, oldUpperSource)
        self:markChangedCol(col)

        if newDualImplied and self:isImpliedFree(col) then
            vecPush(self.substitutionOpportunities, { first = row, second = col })
        end
    end
end

function HPresolve:changeImplRowDualLower(row, newLower, originCol)
    local dual_feasibility_tolerance = self.options.dual_feasibility_tolerance
    local oldImplLower = self.implRowDualLower[row]
    local oldLowerSource = self.rowDualLowerSource[row]

    -- mark the row as changed if the row dual becomes positive: then the row
    -- is an implied equation at its lower bound, or the problem is dual
    -- infeasible if the row has no lower bound (see rowPresolve)
    if oldImplLower <= dual_feasibility_tolerance and newLower > dual_feasibility_tolerance then
        self:markChangedRow(row)
    end

    -- the row becomes dual implied free if it was not dual implied free before
    -- and the new implied bound implies that the row dual is non-negative;
    -- then implied free columns in the row are substitution candidates. note
    -- that this includes ranged rows, and never holds for free rows, which
    -- cannot be dual implied free
    local newDualImplied = not self:isDualImpliedFree(row) and self:isDualImpliedGeq(row, newLower)

    -- remember the source of this lower bound, so that we can correctly
    -- identify weak domination
    if oldLowerSource ~= originCol then
        if oldLowerSource ~= -1 and oldLowerSource ~= self.rowDualUpperSource[row] then
            self.implRowDualSourceByCol[oldLowerSource]:erase(row)
        end
        if originCol ~= -1 then self.implRowDualSourceByCol[originCol]:emplace(row) end

        self.rowDualLowerSource[row] = originCol
    end

    -- update implied bound
    self.implRowDualLower[row] = newLower

    -- nothing needs to be updated
    if not newDualImplied and stdmax(oldImplLower, newLower) <= self.rowDualLower[row] then return end

    local Acol, Avalue = self.Acol, self.Avalue
    local visited = 0 -- (for the port's yield point: a long row)
    for pos in rowNonzeros(self, row) do
        visited = visited + 1
        if visited % 256 == 0 then H.tick() end -- (the port's yield point)
        local col = Acol[pos]
        self.impliedDualRowBounds:updatedImplVarLower(col, row, Avalue[pos], oldImplLower, oldLowerSource)
        self:markChangedCol(col)

        if newDualImplied and self:isImpliedFree(col) then
            vecPush(self.substitutionOpportunities, { first = row, second = col })
        end
    end
end

function HPresolve:scaleMIP(postsolve_stack)
    local model = self.model
    local Acol, Avalue, Anext = self.Acol, self.Avalue, self.Anext
    for i = 0, model.num_row_ - 1 do
        if not (self.rowDeleted[i] or self.rowsize[i] < 1 or
                self.rowsizeInteger[i] + self.rowsizeImplInt[i] == self.rowsize[i]) then
            self:storeRow(i)

            local maxAbsVal = 0.0

            local rowpositions = self.rowpositions
            for j = 0, rowpositions.n - 1 do
                local nzPos = rowpositions[j]
                if model.integrality_[Acol[nzPos]] == kContinuous then
                    maxAbsVal = stdmax(math_abs(Avalue[nzPos]), maxAbsVal)
                end
            end

            local scale = exp2(round(-log2(maxAbsVal)))
            if scale ~= 1.0 then
                if model.row_upper_[i] == kHighsInf then scale = -scale end

                self:scaleStoredRow(i, scale)
            end
        end
    end

    for i = 0, model.num_col_ - 1 do
        if not (self.colDeleted[i] or self.colsize[i] < 1 or model.integrality_[i] ~= kContinuous) then
            local maxAbsVal = 0

            local pos = self.colhead[i]
            while pos ~= -1 do
                maxAbsVal = stdmax(math_abs(Avalue[pos]), maxAbsVal)
                pos = Anext[pos]
            end

            local scale = exp2(round(-log2(maxAbsVal)))
            if scale ~= 1.0 then
                local r = self:transformColumn(postsolve_stack, i, scale, 0.0)
                if r ~= kOk then return r end
            end
        end
    end
    return kOk
end

-- getRowPositions(row, std::vector<HighsInt>& myrowpositions): fills the
-- vector with the positions in the order of HighsTripletTreeSliceInOrder
function HPresolve:getRowPositions(row, myrowpositions)
    vecClear(myrowpositions)

    local left, right = self.ARleft, self.ARright
    local stack = { [0] = -1 }
    local top = 0
    local currentNode = self.rowroot[row]
    if currentNode == -1 then return end
    while left[currentNode] ~= -1 do
        top = top + 1
        stack[top] = currentNode
        currentNode = left[currentNode]
    end
    while currentNode ~= -1 do
        vecPush(myrowpositions, currentNode)
        if right[currentNode] ~= -1 then
            currentNode = right[currentNode]
            while left[currentNode] ~= -1 do
                top = top + 1
                stack[top] = currentNode
                currentNode = left[currentNode]
            end
        else
            currentNode = stack[top]
            top = top - 1
        end
    end
end

function HPresolve:storeRow(row) self:getRowPositions(row, self.rowpositions) end

function HPresolve:getStoredRow()
    return newSlice("HighsTripletPositionSlice", self.Acol, self.Avalue, self.rowpositions, self.rowpositions.n)
end

local function okFromTriplets(self, Aval)
    local model = self.model
    vecClear(self.Avalue)
    vecClear(self.Acol)
    vecClear(self.Arow)

    vecClear(self.freeslots)
    vecAssign(self.colhead, model.num_col_, -1)
    vecAssign(self.rowroot, model.num_row_, -1)
    vecAssign(self.colsize, model.num_col_, 0)
    vecAssign(self.rowsize, model.num_row_, 0)
    vecAssign(self.rowsizeInteger, model.num_row_, 0)
    vecAssign(self.rowsizeImplInt, model.num_row_, 0)
    vecAssign(self.rowsizeSingleton, model.num_row_, 0)

    local impliedRowBounds, impliedDualRowBounds = self.impliedRowBounds, self.impliedDualRowBounds
    impliedRowBounds:setNumSums(0)
    impliedDualRowBounds:setNumSums(0)
    impliedRowBounds:setBoundArrays(model.col_lower_, model.col_upper_, self.implColLower, self.implColUpper,
        self.colLowerSource, self.colUpperSource)
    impliedRowBounds:setNumSums(model.num_row_)
    impliedDualRowBounds:setBoundArrays(self.rowDualLower, self.rowDualUpper, self.implRowDualLower,
        self.implRowDualUpper, self.rowDualLowerSource, self.rowDualUpperSource)
    impliedDualRowBounds:setNumSums(model.num_col_)

    -- Avalue = Aval
    copyInto(self.Avalue, Aval)
end

local function okLinkTriplets(self, nrow)
    local nnz = self.Avalue.n
    vecResize(self.Anext, nnz)
    vecResize(self.Aprev, nnz)
    vecResize(self.ARleft, nnz)
    vecResize(self.ARright, nnz)
    -- matrixNonZeroChanged cannot be used here: after shrinkProblem,
    -- implied bound source sets are non-empty and resets would destroy
    -- preserved implied bounds
    local Arow, Acol, Avalue = self.Arow, self.Acol, self.Avalue
    local impliedRowBounds, impliedDualRowBounds = self.impliedRowBounds, self.impliedDualRowBounds
    for pos = 0, nnz - 1 do
        if pos % 64 == 63 then H.tick() end -- (the port's yield point)
        self:link(pos)
        impliedRowBounds:add(Arow[pos], Acol[pos], Avalue[pos])
        impliedDualRowBounds:add(Acol[pos], Arow[pos], Avalue[pos])
    end

    if self.equations:empty() then
        vecAssign(self.eqiters, nrow, -1)
        for i = 0, nrow - 1 do
            if i % 256 == 255 then H.tick() end -- (the port's yield point)
            -- register equation
            if self:isEquation(i) then
                self.equations:emplace(self.rowsize[i], i)
                self.eqiters[i] = self.rowsize[i]
            end
        end
    end
    return true
end

function HPresolve:okFromCSC(Aval, Aindex, Astart)
    okFromTriplets(self, Aval)

    local ncol = Astart.n - 1
    local Acol, Arow = self.Acol, self.Arow
    for i = 0, ncol - 1 do
        if i % 128 == 127 then H.tick() end -- (the port's yield point)
        for k = Astart[i], Astart[i + 1] - 1 do
            vecPush(Acol, i)
            vecPush(Arow, Aindex[k])
        end
    end

    return okLinkTriplets(self, self.model.num_row_)
end

function HPresolve:okFromCSR(ARval, ARindex, ARstart)
    okFromTriplets(self, ARval)

    local nrow = ARstart.n - 1
    local Acol, Arow = self.Acol, self.Arow
    for i = 0, nrow - 1 do
        for k = ARstart[i], ARstart[i + 1] - 1 do
            vecPush(Arow, i)
            vecPush(Acol, ARindex[k])
        end
    end

    return okLinkTriplets(self, nrow)
end

function HPresolve:reinsertEquation(row)
    -- check if this is an equation row and it now has a different size
    if self:isEquation(row) and self.eqiters[row] ~= -1 and self.eqiters[row] ~= self.rowsize[row] then
        -- if that is the case reinsert it into the equation set that is
        -- ordered by sparsity
        self.equations:erase(self.eqiters[row], row)
        self.equations:emplace(self.rowsize[row], row)
        self.eqiters[row] = self.rowsize[row]
    end
end

function HPresolve:transformColumn(postsolve_stack, col, scale, constant)
    local model = self.model
    -- replace column x by x = scale * x' + constant
    if self.mipsolver ~= nil then self.mipsolver.mipdata_.implications:columnTransformed(col, scale, constant) end

    postsolve_stack:linearTransform(col, scale, constant)

    -- new variable x' has the following bounds:
    -- scale > 0 --> (lb - constant) / scale <= x' <= (ub - constant) / scale
    -- scale < 0 --> (ub - constant) / scale <= x' <= (lb - constant) / scale
    -- each matrix coefficient a will be replaced by scale * a and, therefore,
    -- the contributions to the constraint activities will change as follows:
    -- a * lb --> (a * scale) * (lb - constant) / scale = a * (lb - constant)
    -- a * ub --> (a * scale) * (ub - constant) / scale = a * (ub - constant).
    -- therefore, for now the scaling can be neglected and the bounds on
    -- constraint activities can be updated using the constant term.
    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local impliedRowBounds = self.impliedRowBounds
    if constant ~= 0.0 then
        local oldLower = model.col_lower_[col]
        local oldUpper = model.col_upper_[col]
        model.col_upper_[col] = model.col_upper_[col] - constant
        model.col_lower_[col] = model.col_lower_[col] - constant

        local pos = self.colhead[col]
        while pos ~= -1 do
            impliedRowBounds:updatedVarLower(Arow[pos], col, Avalue[pos], oldLower)
            impliedRowBounds:updatedVarUpper(Arow[pos], col, Avalue[pos], oldUpper)
            pos = Anext[pos]
        end

        local oldImplLower = self.implColLower[col]
        local oldImplUpper = self.implColUpper[col]
        self.implColLower[col] = self.implColLower[col] - constant
        self.implColUpper[col] = self.implColUpper[col] - constant

        pos = self.colhead[col]
        while pos ~= -1 do
            impliedRowBounds:updatedImplVarLower(Arow[pos], col, Avalue[pos], oldImplLower, self.colLowerSource[col])
            impliedRowBounds:updatedImplVarUpper(Arow[pos], col, Avalue[pos], oldImplUpper, self.colUpperSource[col])
            pos = Anext[pos]
        end
    end

    -- now apply the scaling, which does not change the contributions to the
    -- implied row bounds, but requires adjusting the implied bounds of the
    -- columns dual constraint
    self.impliedDualRowBounds:sumScaled(col, scale)

    local boundScale = 1.0 / scale
    model.col_lower_[col] = model.col_lower_[col] * boundScale
    model.col_upper_[col] = model.col_upper_[col] * boundScale
    self.implColLower[col] = self.implColLower[col] * boundScale
    self.implColUpper[col] = self.implColUpper[col] * boundScale

    if scale < 0 then
        model.col_lower_[col], model.col_upper_[col] = model.col_upper_[col], model.col_lower_[col]
        self.implColLower[col], self.implColUpper[col] = self.implColUpper[col], self.implColLower[col]
        self.colLowerSource[col], self.colUpperSource[col] = self.colUpperSource[col], self.colLowerSource[col]
    end

    model.offset_ = model.offset_ + model.col_cost_[col] * constant
    model.col_cost_[col] = model.col_cost_[col] * scale

    local coliter = self.colhead[col]
    while coliter ~= -1 do
        local val = Avalue[coliter]
        Avalue[coliter] = Avalue[coliter] * scale
        local row = Arow[coliter]
        local rowConstant = val * constant
        if model.row_lower_[row] ~= -kHighsInf then model.row_lower_[row] = model.row_lower_[row] - rowConstant end
        if model.row_upper_[row] ~= kHighsInf then model.row_upper_[row] = model.row_upper_[row] - rowConstant end
        coliter = Anext[coliter]
    end

    -- finally, use utility methods for rounding scaled bounds of
    -- integer-constrained variables and updating bounds on constraint
    -- activities accordingly. this should not be done before the preceding
    -- bound updates (scaling and swaps) and matrix updates. we rely on the
    -- integrality status being already updated to the newly scaled column by
    -- the caller, if necessary.
    if model.integrality_[col] ~= kContinuous then
        local r = self:changeColBounds(col, model.col_lower_[col], model.col_upper_[col])
        if r ~= kOk then return r end
    end

    self:markChangedCol(col)
    return kOk
end

function HPresolve:scaleRow(row, scale, integral)
    self:storeRow(row)

    self:scaleStoredRow(row, scale, integral)
end

function HPresolve:scaleStoredRow(row, scale, integral)
    local model = self.model
    model.row_upper_[row] = model.row_upper_[row] * scale
    model.row_lower_[row] = model.row_lower_[row] * scale
    self.implRowDualLower[row] = self.implRowDualLower[row] / scale
    self.implRowDualUpper[row] = self.implRowDualUpper[row] / scale
    self.rowDualLower[row] = self.rowDualLower[row] / copysign(1.0, scale)
    self.rowDualUpper[row] = self.rowDualUpper[row] / copysign(1.0, scale)

    local rowpositions, Avalue = self.rowpositions, self.Avalue
    local small_matrix_value = self.options.small_matrix_value
    for j = 0, rowpositions.n - 1 do
        Avalue[rowpositions[j]] = Avalue[rowpositions[j]] * scale
        if math_abs(Avalue[rowpositions[j]]) <= small_matrix_value then self:unlink(rowpositions[j]) end
    end

    self.impliedRowBounds:sumScaled(row, scale)
    if scale < 0 then
        self.rowDualLower[row], self.rowDualUpper[row] = self.rowDualUpper[row], self.rowDualLower[row]
        self.implRowDualLower[row], self.implRowDualUpper[row] = self.implRowDualUpper[row], self.implRowDualLower[row]
        self.rowDualLowerSource[row], self.rowDualUpperSource[row] =
            self.rowDualUpperSource[row], self.rowDualLowerSource[row]
        model.row_lower_[row], model.row_upper_[row] = model.row_upper_[row], model.row_lower_[row]
    end

    if integral then
        if model.row_upper_[row] ~= kHighsInf then
            model.row_upper_[row] = math_floor(model.row_upper_[row] + self.primal_feastol)
        end
        if model.row_lower_[row] ~= -kHighsInf then
            model.row_lower_[row] = math_ceil(model.row_lower_[row] - self.primal_feastol)
        end
    end
end

function HPresolve:toCSC(Aval, Aindex, Astart)
    -- set up the column starts using the column size array
    local colsize = self.colsize
    local numcol = colsize.n
    vecResize(Astart, numcol + 1)
    local nnz = 0
    for i = 0, numcol - 1 do
        Astart[i] = nnz
        nnz = nnz + colsize[i]
    end
    Astart[numcol] = nnz

    -- now setup the entries of the CSC matrix
    -- we reuse the colsize array to count down to zero
    -- for determining the position of each nonzero
    vecResize(Aval, nnz)
    vecResize(Aindex, nnz)
    local Avalue, Acol, Arow = self.Avalue, self.Acol, self.Arow
    local numslots = Avalue.n
    for i = 0, numslots - 1 do
        if i % 512 == 511 then H.tick() end -- (the port's yield point)
        if Avalue[i] ~= 0.0 then
            local c = Acol[i]
            local pos = Astart[c + 1] - colsize[c]
            colsize[c] = colsize[c] - 1
            Aval[pos] = Avalue[i]
            Aindex[pos] = Arow[i]
        end
    end
end

-- const bool logging_on = analysis_.logging_on_;
-- if (logging_on) analysis_.startPresolveRuleLog(rule);
local function logStart(self, rule)
    local logging_on = self.analysis_.logging_on_
    if logging_on then self.analysis_:startPresolveRuleLog(rule) end
    return logging_on
end

-- analysis_.logging_on_ = logging_on;
-- if (logging_on) analysis_.stopPresolveRuleLog(rule);
local function logStop(self, logging_on, rule)
    self.analysis_.logging_on_ = logging_on
    if logging_on then self.analysis_:stopPresolveRuleLog(rule) end
end

-- Result substitute(substcol, staycol, offset, scale, row = -1), the overload
-- of HPresolve.cpp (see the head of this file)
local substituteCol

function HPresolve:doubletonEq(postsolve_stack, row, rowType)
    local model = self.model
    local options = self.options
    local logging_on = logStart(self, H.kPresolveRuleDoubletonEquation)

    local Acol, Avalue, colsize = self.Acol, self.Avalue, self.colsize
    local nzPos1 = self.rowroot[row]
    local nzPos2 = self.ARright[nzPos1] ~= -1 and self.ARright[nzPos1] or self.ARleft[nzPos1]

    local function colAtPos1Better()
        if model.integrality_[Acol[nzPos1]] == kInteger then
            if model.integrality_[Acol[nzPos2]] == kInteger then
                -- both columns integer. For substitution choose smaller
                -- absolute coefficient value, or sparser column if values are
                -- equal
                if math_abs(Avalue[nzPos1]) < math_abs(Avalue[nzPos2]) - options.small_matrix_value then
                    return true
                elseif math_abs(Avalue[nzPos2]) < math_abs(Avalue[nzPos1]) - options.small_matrix_value then
                    return false
                elseif colsize[Acol[nzPos1]] < colsize[Acol[nzPos2]] then
                    return true
                else
                    return false
                end
            else
                -- one col is integral, substitute the continuous one
                return false
            end
        else
            if model.integrality_[Acol[nzPos2]] == kInteger then
                -- one col is integral, substitute the continuous one
                return true
            else
                -- both columns continuous the one with a larger absolute
                -- coefficient value if the difference is more than factor 2,
                -- and otherwise the one with fewer nonzeros if those are equal
                local col1Size = colsize[Acol[nzPos1]]
                if col1Size == 1 then
                    return true
                else
                    local col2Size = colsize[Acol[nzPos2]]
                    if col2Size == 1 then
                        return false
                    else
                        local abs1Val = math_abs(Avalue[nzPos1])
                        local abs2Val = math_abs(Avalue[nzPos2])
                        if col1Size ~= col2Size and stdmax(abs1Val, abs2Val) <= 2.0 * stdmin(abs1Val, abs2Val) then
                            return (col1Size < col2Size)
                        elseif abs1Val > abs2Val then
                            return true
                        else
                            return false
                        end
                    end
                end
            end
        end
    end

    local substcol, staycol, substcoef, staycoef

    if colAtPos1Better() then
        substcol = Acol[nzPos1]
        staycol = Acol[nzPos2]

        substcoef = Avalue[nzPos1]
        staycoef = Avalue[nzPos2]
    else
        substcol = Acol[nzPos2]
        staycol = Acol[nzPos1]

        substcoef = Avalue[nzPos2]
        staycoef = Avalue[nzPos1]
    end

    local rhs = model.row_upper_[row]
    if model.integrality_[substcol] == kInteger and model.integrality_[staycol] == kInteger then
        -- check integrality conditions
        local roundCoef = round(staycoef / substcoef) * substcoef
        if math_abs(roundCoef - staycoef) > options.small_matrix_value then return kOk end
        staycoef = roundCoef
        local roundRhs = round(rhs / substcoef) * substcoef
        if math_abs(rhs - roundRhs) > self.primal_feastol then return Result.kPrimalInfeasible end
        rhs = roundRhs
    end

    local oldStayLower = model.col_lower_[staycol]
    local oldStayUpper = model.col_upper_[staycol]
    local substLower = model.col_lower_[substcol]
    local substUpper = model.col_upper_[substcol]

    local stayImplLower
    local stayImplUpper
    if signbit(substcoef) ~= signbit(staycoef) then
        -- coefficients have the opposite sign, therefore the implied lower
        -- bound of the stay column is computed from the lower bound of the
        -- substituted column:
        -- staycol * staycoef + substcol * substcoef = rhs
        -- staycol = (rhs - substcol * substcoef) / staycoef
        -- staycol >= rhs / staycoef + lower(-substcoef/staycoef * substcol)
        -- lower(-substcoef/staycoef * substcol) is (-substcoef/staycoef) *
        -- substLower if (-substcoef/staycoef) is positive, i.e. if the
        -- coefficients have opposite sign
        stayImplLower = substLower == -kHighsInf and -kHighsInf or
            cdSubDivDouble(rhs, substcoef * substLower, staycoef)
        stayImplUpper = substUpper == kHighsInf and kHighsInf or
            cdSubDivDouble(rhs, substcoef * substUpper, staycoef)
    else
        stayImplLower = substUpper == kHighsInf and -kHighsInf or
            cdSubDivDouble(rhs, substcoef * substUpper, staycoef)
        stayImplUpper = substLower == -kHighsInf and kHighsInf or
            cdSubDivDouble(rhs, substcoef * substLower, staycoef)
    end

    -- possibly tighten bounds of the column that stays
    local r
    local lowerTightened = stayImplLower > oldStayLower + self.primal_feastol
    if lowerTightened then
        r = self:changeColLower(staycol, stayImplLower)
        if r ~= kOk then return r end
    end

    local upperTightened = stayImplUpper < oldStayUpper - self.primal_feastol
    if upperTightened then
        r = self:changeColUpper(staycol, stayImplUpper)
        if r ~= kOk then return r end
    end

    postsolve_stack:doubletonEquation(row, substcol, staycol, substcoef, staycoef, rhs, substLower, substUpper,
        model.col_cost_[substcol], lowerTightened, upperTightened, rowType, self:getColumnVector(substcol))

    -- finally modify matrix
    r = substituteCol(self, substcol, staycol, rhs / substcoef, -staycoef / substcoef, row)
    if r ~= kOk then return r end

    logStop(self, logging_on, H.kPresolveRuleDoubletonEquation)

    -- since a column was deleted we might have new row singletons which we
    -- immediately remove
    r = self:removeRowSingletons(postsolve_stack)
    if r ~= kOk then return r end

    return self:checkLimits(postsolve_stack)
end

function HPresolve:singletonRow(postsolve_stack, row)
    local model = self.model
    local logging_on = logStart(self, H.kPresolveRuleSingletonRow)

    -- the tree of nonzeros of this row should just contain the single nonzero
    local nzPos = self.rowroot[row]

    local col = self.Acol[nzPos]
    local val = self.Avalue[nzPos]

    -- delete row singleton nonzero directly, we have all information that we
    -- need in local variables
    self:markRowDeleted(row)
    self:unlink(nzPos)

    -- check for simple redundancy, compute tightened bounds, and check
    -- whether the bounds are equal in tolerances
    local SingletonRowResult = H.SingletonRowResult
    if not (SingletonRowResult and H.computeSingletonRowBounds) then H.notPorted("computeSingletonRowBounds") end
    local sr, lb, ub, lowerTightened, upperTightened = H.computeSingletonRowBounds(val, model.row_lower_[row],
        model.row_upper_[row], model.col_lower_[col], model.col_upper_[col], self.primal_feastol,
        self:getMaxAbsColVal(col), model.integrality_[col] ~= kContinuous)
    if sr == SingletonRowResult.kRedundant then
        postsolve_stack:redundantRow(row)
        logStop(self, logging_on, H.kPresolveRuleSingletonRow)
        return self:checkLimits(postsolve_stack)
    end
    if sr == SingletonRowResult.kPrimalInfeasible then return Result.kPrimalInfeasible end

    postsolve_stack:singletonRow(row, col, val, lowerTightened, upperTightened)

    local r
    -- just update bounds (and row activities)
    if lowerTightened then
        r = self:changeColLower(col, lb)
        if r ~= kOk then return r end
    end
    -- update bounds, or remove as fixed column directly
    if ub == lb then
        postsolve_stack:removedFixedCol(col, lb, model.col_cost_[col], self:getColumnVector(col))
        r = self:removeFixedCol(col)
        if r ~= kOk then return r end
    elseif upperTightened then
        r = self:changeColUpper(col, ub)
        if r ~= kOk then return r end
    end

    if not self.colDeleted[col] and self.colsize[col] == 0 then
        local result = self:emptyCol(postsolve_stack, col)
        logStop(self, logging_on, H.kPresolveRuleSingletonRow)
        return result
    end
    logStop(self, logging_on, H.kPresolveRuleSingletonRow)
    return self:checkLimits(postsolve_stack)
end

function HPresolve:singletonCol(postsolve_stack, col, timing)
    local model = self.model
    local allow_rule_ = self.allow_rule_
    local nzPos = self.colhead[col]
    local row = self.Arow[nzPos]
    local colCoef = self.Avalue[nzPos]
    local r

    if self.rowsize[row] == 1 then
        r = self:singletonRow(postsolve_stack, row)
        if r ~= kOk then return r end

        if not self.colDeleted[col] then return self:emptyCol(postsolve_stack, col) end
        return kOk
    end

    if allow_rule_[H.kPresolveRuleDominatedCol] then
        -- detect strong / weak domination
        -- Pass handleSingletonRows = false
        r = self:detectDominatedCol(postsolve_stack, col, false)
        if r ~= kOk then return r end
        if self.colDeleted[col] then return kOk end
    end

    -- check if variable is implied integer
    if self.mipsolver ~= nil then
        r = self:convertImpliedInteger(col, row):result()
        if r ~= kOk then return r end
    end

    -- dual fixing
    if allow_rule_[H.kPresolveRuleDualFixing] then
        local logging_on = logStart(self, H.kPresolveRuleDualFixing)
        r = self:dualFixing(postsolve_stack, col)
        if r ~= kOk then return r end
        logStop(self, logging_on, H.kPresolveRuleDualFixing)
        if self.colDeleted[col] then return kOk end
    end

    -- singleton column stuffing
    if allow_rule_[H.kPresolveRuleColStuffing] then
        local logging_on = logStart(self, H.kPresolveRuleColStuffing)
        r = self:singletonColStuffing(postsolve_stack, col)
        if r ~= kOk then return r end
        logStop(self, logging_on, H.kPresolveRuleColStuffing)
        if self.colDeleted[col] then return kOk end
    end

    -- update column implied bounds
    r = self:updateColImpliedBounds(row, col, colCoef)
    if r ~= kOk then return r end

    -- update row dual implied bounds
    if model.integrality_[col] ~= kInteger then self:updateRowDualImpliedBounds(row, col, colCoef) end
    -- now check if column is implied free within an equation and substitute
    -- the column if that is the case
    if self:isDualImpliedFree(row) and self:isImpliedFree(col) and allow_rule_[H.kPresolveRuleFreeColSubstitution] then
        if model.integrality_[col] == kInteger then
            local impliedIntegral = self:isImpliedIntegral(col)
            r = impliedIntegral:result()
            if r ~= kOk then return r end
            if not impliedIntegral:flag() then return kOk end
        end
        local logging_on = logStart(self, H.kPresolveRuleFreeColSubstitution)

        -- todo, store which side of an implied free dual variable needs to be
        -- used for substitution
        self:storeRow(row)

        self:substituteFreeCol(postsolve_stack, row, col)

        logStop(self, logging_on, H.kPresolveRuleFreeColSubstitution)
        return self:checkLimits(postsolve_stack)
    end

    if allow_rule_[H.kPresolveRuleZeroCostSingleton] then
        -- Remove if col is double-sided finite slack
        r = self:zeroCostSingleton(postsolve_stack, col)
        if r ~= kOk then return r end
    end

    return kOk
end

function HPresolve:emptyRow(postsolve_stack, row)
    -- Special case of rowPresolve for rows known to be empty
    --
    -- Check that the row is feasible
    if self.model.row_upper_[row] < -self.primal_feastol or self.model.row_lower_[row] > self.primal_feastol then
        return Result.kPrimalInfeasible
    end
    postsolve_stack:redundantRow(row)
    return self:checkLimits(postsolve_stack)
end

-- The lambdas of rowPresolve that are made on every call, as functions made
-- once, with what they capture as arguments (in rowPresolve: this, model,
-- options, primal_feastol, impliedRowBounds, postsolve_stack, logging_on;
-- none of them changes during a call).
local function rowPresolveCheckRowPrimalInfeasible(model, primal_feastol, impliedRowBounds, row)
    if impliedRowBounds:getSumLower(row) > model.row_upper_[row] + primal_feastol or
        impliedRowBounds:getSumUpper(row) < model.row_lower_[row] - primal_feastol then
        return Result.kPrimalInfeasible
    end
    return kOk
end

local function rowPresolveCheckRowDualInfeasible(self, model, options, row)
    if (self.implRowDualLower[row] > options.dual_feasibility_tolerance and model.row_lower_[row] == -kHighsInf) or
        (self.implRowDualUpper[row] < -options.dual_feasibility_tolerance and model.row_upper_[row] == kHighsInf) then
        return Result.kDualInfeasible
    end
    return kOk
end

local function rowPresolveCheckRowRedundant(self, postsolve_stack, logging_on, row)
    if self:isRedundant(row) then
        -- row is redundant
        local presolveRule = self.rowsize[row] ~= 0 and H.kPresolveRuleRedundantRow or H.kPresolveRuleEmptyRow
        if logging_on then self.analysis_:startPresolveRuleLog(presolveRule) end
        postsolve_stack:redundantRow(row)
        self:removeRow(row)
        logStop(self, logging_on, presolveRule)
        return self:checkLimits(postsolve_stack)
    end
    return kOk
end

-- lambda for computing offset
local function rowPresolveComputeOffset(model, col, val)
    return (HighsCDouble.new(model.col_upper_[col]) - HighsCDouble.new(model.col_lower_[col])) * math_abs(val)
end

local function rowPresolveDegree1Tests(self, model, primal_feastol, col, val, direction, rowActivityBound, rowBound)
    -- return if row is still feasible
    if direction * rowActivityBound >= direction * rowBound - primal_feastol then return kOk end

    -- tighten bound
    local rr
    if direction * val > 0 then
        rr = self:changeColLower(col, model.col_lower_[col] + 1.0)
    else
        rr = self:changeColUpper(col, model.col_upper_[col] - 1.0)
    end
    if rr ~= kOk then return rr end
    return kOk
end

local function rowPresolveCheckRedundantBounds(self, model, primal_feastol, col, row)
    -- check if column singleton has redundant bounds
    if self.colsize[col] ~= 1 then return kOk end
    local rr
    if model.col_cost_[col] > 0 then
        if model.col_lower_[col] > self.implColLower[col] - primal_feastol then
            rr = self:changeColLower(col, -kHighsInf)
            if rr ~= kOk then return rr end
        end
    else
        if model.col_upper_[col] < self.implColUpper[col] + primal_feastol then
            rr = self:changeColUpper(col, kHighsInf)
            if rr ~= kOk then return rr end
        end
    end
    return kOk
end

function HPresolve:rowPresolve(postsolve_stack, row)
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local small_matrix_value = options.small_matrix_value
    local impliedRowBounds = self.impliedRowBounds
    local Acol, Avalue = self.Acol, self.Avalue
    local r

    local logging_on = self.analysis_.logging_on_

    -- (the lambdas checkRowPrimalInfeasible, checkRowDualInfeasible,
    -- checkRowRedundant, computeOffset, degree1Tests and checkRedundantBounds
    -- are the rowPresolve* functions above, with what they capture as
    -- arguments: made once instead of a closure per call)

    -- check for primal infeasibility
    r = rowPresolveCheckRowPrimalInfeasible(model, primal_feastol, impliedRowBounds, row)
    if r ~= kOk then return r end

    -- check for dual infeasibility
    r = rowPresolveCheckRowDualInfeasible(self, model, options, row)
    if r ~= kOk then return r end

    -- handle special cases directly via a call to the specialized procedure
    if self.rowsize[row] == 1 then return self:singletonRow(postsolve_stack, row) end

    -- check for redundancy
    r = rowPresolveCheckRowRedundant(self, postsolve_stack, logging_on, row)
    if r ~= kOk then return r end
    if self.rowDeleted[row] then return kOk end

    if self.rowsizeInteger[row] ~= 0 or self.rowsizeImplInt[row] ~= 0 then
        -- check if setting variable to opposite bound (with respect to bound
        -- used in calculation of bounds on row activity) makes row infeasible.
        -- this is a special case of bound tightening, but only performed once
        -- for binary variables here (see Suhl, Szymanski: Supernode processing
        -- of mixed-integer models. Comput. Optim. Appl. 3(4): 317-331 (1994)).

        local visited = 0 -- (for the port's yield point: a long row)
        for pos in rowNonzeros(self, row) do
            visited = visited + 1
            if visited % 64 == 0 then H.tick() end -- (the port's yield point)
            -- get column index and coefficient
            local col = Acol[pos]
            local val = Avalue[pos]

            -- skip continuous variables and non-binary variables
            if not (model.integrality_[col] == kContinuous or model.col_upper_[col] ~= model.col_lower_[col] + 1.0) then
                -- lambda for computing offset
                -- (lambdas computeOffset and degree1Tests: rowPresolveComputeOffset,
                -- rowPresolveDegree1Tests)
                -- perform tests
                r = rowPresolveDegree1Tests(self, model, primal_feastol, col, val, 1,
                    impliedRowBounds:getSumUpperOrig(row, -rowPresolveComputeOffset(model, col, val)),
                    model.row_lower_[row])
                if r ~= kOk then return r end
                r = rowPresolveDegree1Tests(self, model, primal_feastol, col, val, -1,
                    impliedRowBounds:getSumLowerOrig(row, rowPresolveComputeOffset(model, col, val)),
                    model.row_upper_[row])
                if r ~= kOk then return r end
            end
        end
    end

    -- check for redundancy again
    r = rowPresolveCheckRowRedundant(self, postsolve_stack, logging_on, row)
    if r ~= kOk then return r end
    if self.rowDeleted[row] then return kOk end

    -- Store original bounds
    local origRowUpper = model.row_upper_[row]
    local origRowLower = model.row_lower_[row]

    -- Convert to equality constraint and record for dual postsolve
    if not self:isEquation(row) then
        if self:isImpliedEquationAtLower(row) then
            -- save source before changeRowUpper resets it
            local dualLowerSourceCol = self.rowDualLowerSource[row]
            self:changeRowUpper(row, model.row_lower_[row])
            postsolve_stack:impliedEquation(row, true, self:getRowVector(row))
            if self.mipsolver == nil then
                r = rowPresolveCheckRedundantBounds(self, model, primal_feastol, dualLowerSourceCol, row)
                if r ~= kOk then return r end
            end
        elseif self:isImpliedEquationAtUpper(row) then
            -- save source before changeRowLower resets it
            local dualUpperSourceCol = self.rowDualUpperSource[row]
            self:changeRowLower(row, model.row_upper_[row])
            postsolve_stack:impliedEquation(row, false, self:getRowVector(row))
            if self.mipsolver == nil then
                r = rowPresolveCheckRedundantBounds(self, model, primal_feastol, dualUpperSourceCol, row)
                if r ~= kOk then return r end
            end
        end
    end

    -- Get row bounds
    local rowUpper = model.row_upper_[row]
    local rowLower = model.row_lower_[row]

    -- Handle doubleton equations
    if self.rowsize[row] == 2 and rowLower == rowUpper and self.allow_rule_[H.kPresolveRuleDoubletonEquation] then
        local RowType = postsolveRowType()
        local rowType
        if origRowLower == origRowUpper then
            rowType = RowType.kEq
        elseif origRowUpper ~= kHighsInf then
            rowType = RowType.kLeq
        else
            rowType = RowType.kGeq
        end
        return self:doubletonEq(postsolve_stack, row, rowType)
    end

    -- todo: do additional single row presolve for mip here. It may assume a
    -- non-redundant and non-infeasible row when considering variable and
    -- implied bounds
    if self.rowsizeInteger[row] ~= 0 or self.rowsizeImplInt[row] ~= 0 then
        if rowLower == rowUpper then
            -- equation
            local impliedRowLower = impliedRowBounds:getSumLower(row)
            local impliedRowUpper = impliedRowBounds:getSumUpper(row)
            -- see section 3.6 "Simple probing on a single equation", Achterberg
            -- et al., Presolve Reductions in Mixed Integer Programming, INFORMS
            -- Journal on Computing 32(2):473-506.
            if impliedRowLower ~= -kHighsInf and impliedRowUpper ~= kHighsInf and
                math_abs(impliedRowLower + impliedRowUpper - 2 * rowUpper) <= small_matrix_value then
                -- simple probing on equation case
                local binCol = -1
                local binCoef = math_abs(impliedRowUpper - rowUpper)
                -- store row
                self:storeRow(row)
                local rowpositions = self.rowpositions
                for k = 0, rowpositions.n - 1 do
                    local pos = rowpositions[k]
                    local index, value = Acol[pos], Avalue[pos]
                    if math_abs(math_abs(value) - binCoef) <= small_matrix_value and
                        model.integrality_[index] == kInteger and
                        math_abs(model.col_upper_[index] - model.col_lower_[index] - 1.0) <= primal_feastol then
                        -- found a binary variable that implies all other
                        -- variables to be fixed when it sits at one of its
                        -- bounds therefore we can substitute all other
                        -- variables in the row
                        binCol = index
                        -- store the binary coefficient with its actual sign
                        binCoef = value
                        break
                    end
                end

                if binCol ~= -1 then
                    -- found binary column for substituting all other columns

                    -- Snapshot bounds as they may change when removing or
                    -- substituting a column, which would make future
                    -- substitutions invalid
                    local implVarSnapshot = vec()
                    for k = 0, rowpositions.n - 1 do
                        local col = Acol[rowpositions[k]]
                        vecPush(implVarSnapshot, {
                            first = impliedRowBounds:getImplVarLower(row, col),
                            second = impliedRowBounds:getImplVarUpper(row, col),
                        })
                    end

                    local function remDoubletonEq(col, binCol, direction, lower, upper)
                        local bound = direction >= 0 and upper or lower
                        local scale = direction * (lower - upper)
                        local offset = bound - model.col_lower_[binCol] * scale
                        postsolve_stack:doubletonEquation(-1, col, binCol, 1.0, -scale, offset, lower, upper, 0.0,
                            false, false, postsolveRowType().kEq, newSlice("HighsEmptySlice"))
                        return substituteCol(self, col, binCol, offset, scale, -1)
                    end

                    -- iterate over non-zero positions instead of iterating over
                    -- the HighsMatrixSlice (provided by HPresolve::getStoredRow)
                    -- because the latter contains pointers to Acol and Avalue
                    -- that may be invalidated if these vectors are reallocated
                    -- (see std::vector::push_back performed in
                    -- HPresolve::addToMatrix).
                    for i = 0, rowpositions.n - 1 do
                        H.tick() -- (the port's yield point)
                        local rowiter = rowpositions[i]
                        local col = Acol[rowiter]

                        -- skip binary column
                        if col ~= binCol then
                            -- Use eliminateCol rather than substituteCol to
                            -- avoid cascading clique fixings that could corrupt
                            -- this loop
                            if self.mipsolver ~= nil and self.mipsolver.mipdata_.cliquesExtracted then
                                self.presolveCliqueTable:eliminateCol(col)
                            end

                            -- get column lower and upper bounds used to compute
                            -- bounds on row activities
                            local col_lower = implVarSnapshot[i].first
                            local col_upper = implVarSnapshot[i].second

                            if model.col_lower_[col] == model.col_upper_[col] then
                                postsolve_stack:removedFixedCol(col, model.col_lower_[col], 0.0,
                                    newSlice("HighsEmptySlice"))
                                r = self:removeFixedCol(col)
                                if r ~= kOk then return r end
                            else
                                -- 1. binary coefficient is positive:
                                -- setting the binary to its upper bound
                                -- increases the minimal activity to be equal to
                                -- the row upper bound and therefore all other
                                -- variables are fixed to the bound that
                                -- contributes to the rows minimal activity,
                                -- i.e. the lower bound for a positive
                                -- coefficient
                                -- This case yields the following implications:
                                -- binCol = ub -> nonzCol = lb
                                -- binCol = lb -> nonzCol = ub
                                -- as linear equation:
                                -- nonzCol = colUb - (colUb - colLb)(binCol - binLb)
                                -- nonzCol = colUb + binLb * (colUb - colLb) -
                                -- (colUb - colLb) * binCol
                                -- 2. the opposite case yields the following
                                -- implications:
                                -- binCol = lb -> nonzCol = lb
                                -- binCol = ub -> nonzCol = ub
                                -- as linear equation:
                                -- nonzCol = colLb + (colUb - colLb)(binCol - binLb)
                                -- nonzCol =
                                --    colLb - binLb*(colUb - colLb) + (colUb - colLb)*binCol
                                r = remDoubletonEq(col, binCol,
                                    signbit(binCoef) == signbit(Avalue[rowiter]) and 1 or -1, col_lower, col_upper)
                                if r ~= kOk then return r end
                            end
                        end
                    end

                    self:removeRow(row)
                    r = self:checkLimits(postsolve_stack)
                    if r ~= kOk then return r end
                    return self:removeRowSingletons(postsolve_stack)
                end
            end

            if self.rowsizeInteger[row] + self.rowsizeImplInt[row] >= self.rowsize[row] - 1 then
                local continuousCol = -1
                local continuousCoef = 0.0
                local rowCoefsInt = vec()
                self:storeRow(row)
                local rowpositions = self.rowpositions

                for k = 0, rowpositions.n - 1 do
                    local pos = rowpositions[k]
                    if model.integrality_[Acol[pos]] == kContinuous then
                        continuousCoef = Avalue[pos]
                        continuousCol = Acol[pos]
                    else
                        vecPush(rowCoefsInt, Avalue[pos])
                    end
                end

                if continuousCoef ~= 0.0 then
                    vecPush(rowCoefsInt, rowUpper)

                    local intScale = HighsIntegers.integralScale(rowCoefsInt, small_matrix_value, small_matrix_value)

                    if intScale ~= 0 and intScale <= 1e3 then
                        local scale = 1.0 / math_abs(continuousCoef * intScale)
                        if scale ~= 1.0 then
                            r = self:transformColumn(postsolve_stack, continuousCol, scale, 0.0)
                            if r ~= kOk then return r end

                            r = self:convertImpliedInteger(continuousCol, -1, true):result()
                            if r ~= kOk then return r end

                            if intScale ~= 1.0 then self:scaleStoredRow(row, intScale, true) end
                        end
                    end
                else
                    local intScale = HighsIntegers.integralScale(rowCoefsInt, small_matrix_value, small_matrix_value)

                    if intScale ~= 0.0 and intScale <= 1e3 then
                        local rhs = rowUpper * intScale
                        if fractionality(rhs) > primal_feastol then return Result.kPrimalInfeasible end

                        rhs = round(rhs)

                        local x1Cand = -1
                        local d = 0

                        for i = 0, rowpositions.n - 1 do
                            local newgcd
                            if d == 0 then
                                newgcd = math_abs(round(intScale * Avalue[rowpositions[i]]))
                            else
                                newgcd = HighsIntegers.gcd(math_abs(round(intScale * Avalue[rowpositions[i]])), d)
                            end
                            if newgcd == 1 then
                                -- adding this variable would set the gcd to 1,
                                -- therefore it must be our candidate x1 for
                                -- substitution. If another candidate already
                                -- exists no reduction is possible except for
                                -- scaling the equation
                                if x1Cand ~= -1 then
                                    x1Cand = -1
                                    break
                                end
                                x1Cand = i
                            else
                                d = newgcd
                            end
                        end

                        if x1Cand ~= -1 then
                            local x1Pos = rowpositions[x1Cand]
                            local x1 = Acol[x1Pos]
                            local rhs2 = rhs / d
                            if fractionality(rhs2) <= self.mipsolver.mipdata_.epsilon then
                                -- the right hand side is integral, so we can
                                -- substitute x1 = d * z
                                r = self:transformColumn(postsolve_stack, x1, d, 0.0)
                                if r ~= kOk then return r end
                            else
                                -- we can substitute x1 = d * z + b, with
                                -- b = a1^-1 rhs (mod d)

                                -- first compute the modular multiplicative
                                -- inverse of a1^-1 (mod d) of a1
                                local a1 = round(intScale * Avalue[x1Pos])
                                a1 = HighsIntegers.mod(a1, d)
                                local a1Inverse = HighsIntegers.modularInverse(a1, d)

                                -- now compute b = a1^-1 rhs (mod d)
                                local b = HighsIntegers.modDouble(a1Inverse * rhs, d)

                                -- before we substitute, we check whether the
                                -- resulting variable z is fixed after rounding
                                -- its new bounds. If that is the case we
                                -- directly fix x1 instead of first substituting
                                -- with d * z + b.
                                local zLower = math_ceil((model.col_lower_[x1] - b) / d - primal_feastol)
                                local zUpper = math_floor((model.col_upper_[x1] - b) / d + primal_feastol)

                                if zLower == zUpper then
                                    -- Rounded bounds are equal
                                    --
                                    -- Adjust bounds if variable is fixed to a
                                    -- value in between its bounds
                                    local fixVal = zLower * d + b
                                    -- change bounds
                                    r = self:changeColBounds(x1, fixVal, fixVal)
                                    if r ~= kOk then return r end
                                    -- remove column
                                    postsolve_stack:removedFixedCol(x1, fixVal, model.col_cost_[x1],
                                        self:getColumnVector(x1))
                                    r = self:removeFixedCol(x1)
                                    if r ~= kOk then return r end
                                    -- rowpositions.erase(rowpositions.begin() + x1Cand)
                                    for k = x1Cand, rowpositions.n - 2 do rowpositions[k] = rowpositions[k + 1] end
                                    rowpositions.n = rowpositions.n - 1
                                else
                                    r = self:transformColumn(postsolve_stack, x1, d, b)
                                    if r ~= kOk then return r end
                                end
                            end

                            intScale = intScale / d
                        end

                        if intScale ~= 1.0 then self:scaleStoredRow(row, intScale, true) end
                    end
                end
            end
        else
            -- inequality or ranged row, first store row positions
            self:storeRow(row)
            local rowpositions = self.rowpositions

            if self.rowsize[row] == self.rowsizeInteger[row] + self.rowsizeImplInt[row] then
                local rowCoefs = vec()
                local rowIndex = vec()

                for k = 0, rowpositions.n - 1 do
                    local pos = rowpositions[k]
                    vecPush(rowCoefs, Avalue[pos])
                    vecPush(rowIndex, Acol[pos])
                end

                local intScale = HighsIntegers.integralScale(rowCoefs,
                    model.row_lower_[row] == -kHighsInf and primal_feastol or small_matrix_value,
                    model.row_upper_[row] == kHighsInf and primal_feastol or small_matrix_value)

                -- roundRhs(rhs, roundedRhs&, fractionRhs&, minRhsTightening,
                -- rhsTightened&, direction): returns roundedRhs, fractionRhs,
                -- rhsTightened
                local function roundRhs(rhs, minRhsTightening, direction)
                    -- round rhs
                    local roundedRhs = HighsCDouble.floor(rhs * direction + primal_feastol) * direction
                    -- compute fractional part
                    local fractionRhs = (rhs - roundedRhs) * direction
                    -- check if tightened
                    local rhsTightened = HighsCDouble.ge(fractionRhs, minRhsTightening - small_matrix_value)
                    return roundedRhs, fractionRhs, rhsTightened
                end

                local roundedLhs, roundedRhs, fractionLhs, fractionRhs
                local minLhsTightening, minRhsTightening, maxVal
                local lhsTightened, rhsTightened, isInfeasible

                -- checkScaleRow(row, roundedLhs&, roundedRhs&, fractionLhs&,
                -- fractionRhs&, minLhsTightening&, minRhsTightening&, maxVal&,
                -- lhsTightened&, rhsTightened&, isInfeasible&, intScale): the
                -- reference arguments are the locals above
                local function checkScaleRow(row, intScale)
                    local lhs = HighsCDouble.new(model.row_lower_[row])
                    local rhs = HighsCDouble.new(model.row_upper_[row])
                    local lhsFinite = lhs:ne(-kHighsInf)
                    local rhsFinite = rhs:ne(kHighsInf)
                    if lhsFinite then lhs = lhs * intScale end
                    if rhsFinite then rhs = rhs * intScale end
                    roundedLhs = HighsCDouble.new(-kHighsInf)
                    roundedRhs = HighsCDouble.new(kHighsInf)
                    fractionLhs = HighsCDouble.new(0.0)
                    fractionRhs = HighsCDouble.new(0.0)
                    minRhsTightening = 0.0
                    minLhsTightening = 0.0
                    maxVal = 0.0
                    lhsTightened = false
                    rhsTightened = false
                    isInfeasible = false
                    for i = 0, rowCoefs.n - 1 do
                        if i % 32 == 31 then H.tick() end -- (the port's yield point)
                        -- computed scaled coefficient
                        local scaleCoef = HighsCDouble.new(rowCoefs[i]) * intScale
                        -- round to the nearest integer
                        local intCoef = HighsCDouble.floor(scaleCoef + 0.5)
                        -- compute difference
                        local coefDelta = intCoef - scaleCoef
                        -- store integral coefficient and maximum absolute value
                        rowCoefs[i] = intCoef:double()
                        maxVal = stdmax(math_abs(rowCoefs[i]), maxVal)
                        -- get column upper bound
                        local ub = model.col_upper_[rowIndex[i]]
                        if coefDelta:lt(-small_matrix_value) then
                            -- for the >= side of the constraint a smaller
                            -- coefficient is stronger: Therefore we relax the
                            -- left hand side using the bound constraint, if the
                            -- bound is infinite, abort
                            if lhsFinite then
                                if ub == kHighsInf then return false end
                                lhs = lhs + coefDelta * ub
                            end
                            minRhsTightening = stdmax(-coefDelta:double(), minRhsTightening)
                        elseif coefDelta:gt(small_matrix_value) then
                            if rhsFinite then
                                if ub == kHighsInf then return false end
                                rhs = rhs + coefDelta * ub
                            end
                            -- the coefficient was relaxed regarding the rows
                            -- lower bound. Therefore the lower bound should be
                            -- tightened by at least this amount for the scaled
                            -- constraint to dominate the unscaled constraint be
                            -- rounded by at least this value
                            minLhsTightening = stdmax(coefDelta:double(), minLhsTightening)
                        end
                    end
                    -- round left-hand and right-hand sides
                    if lhsFinite then roundedLhs, fractionLhs, lhsTightened = roundRhs(lhs, minLhsTightening, -1) end
                    if rhsFinite then roundedRhs, fractionRhs, rhsTightened = roundRhs(rhs, minRhsTightening, 1) end
                    -- check for infeasibility
                    isInfeasible = lhsFinite and rhsFinite and HighsCDouble.lt(roundedRhs, roundedLhs - 0.5)
                    return true
                end

                local function scaleRow(row, roundedLhs, roundedRhs, scalar, checkDelta)
                    -- scale the row
                    if roundedLhs:ne(-kHighsInf) then self:changeRowLower(row, (roundedLhs / scalar):double()) end
                    if roundedRhs:ne(kHighsInf) then self:changeRowUpper(row, (roundedRhs / scalar):double()) end
                    for i = 0, rowCoefs.n - 1 do
                        if i % 32 == 31 then H.tick() end -- (the port's yield point)
                        local delta = (HighsCDouble.new(rowCoefs[i]) / scalar - Avalue[rowpositions[i]]):double()
                        if not checkDelta or math_abs(delta) > small_matrix_value then
                            self:addToMatrix(row, rowIndex[i], delta)
                        end
                    end
                end

                local function scaleRowIntVals(row, roundedLhs, roundedRhs, intScale, maxVal)
                    -- return if maximum value in scaled row or scalar are too
                    -- large
                    if maxVal > 1000.0 and intScale > 100.0 then return false end
                    -- the scale value is reasonably small, change the row
                    -- values to be integral
                    scaleRow(row, roundedLhs, roundedRhs, 1.0, false)
                    return true
                end

                if intScale ~= 0.0 then
                    if checkScaleRow(row, intScale) then
                        -- check for infeasibility
                        if isInfeasible then return Result.kPrimalInfeasible end
                        -- only accept row whose sides were tightened
                        local rangedOrEquationRow = lhsTightened and rhsTightened
                        if rangedOrEquationRow or (lhsTightened and model.row_upper_[row] == kHighsInf) or
                            (rhsTightened and model.row_lower_[row] == -kHighsInf) then
                            -- check if constraint can be scaled to integral
                            -- values
                            if not scaleRowIntVals(row, roundedLhs, roundedRhs, intScale, maxVal) then
                                if rangedOrEquationRow then
                                    -- ranged or equation row
                                    -- scale value is large, just tighten the
                                    -- sides
                                    roundedLhs = roundedLhs / intScale
                                    roundedRhs = roundedRhs / intScale
                                    if roundedRhs:lt(model.row_upper_[row] - primal_feastol) then
                                        self:changeRowUpper(row, roundedRhs:double())
                                    end
                                    if roundedLhs:gt(model.row_lower_[row] + primal_feastol) then
                                        self:changeRowLower(row, roundedLhs:double())
                                    end
                                elseif (rhsTightened and fractionRhs:lt(minRhsTightening - primal_feastol)) or
                                    (lhsTightened and fractionLhs:lt(minLhsTightening - primal_feastol)) then
                                    -- <= or >= inequality
                                    -- scale value is large, so we scale back
                                    -- the altered constraint the scaled back
                                    -- constraint must be stronger than the
                                    -- original constraint for this to make
                                    -- sense with is checked with the condition
                                    -- above
                                    scaleRow(row, roundedLhs, roundedRhs, intScale, true)
                                end
                            end
                        end
                    end
                elseif not self:isRanged(row) then
                    -- Chvatal-Gomory strengthening
                    -- See section 3.4 "Chvatal-Gomory strengthening of
                    -- inequalities", Achterberg et al., Presolve Reductions in
                    -- Mixed Integer Programming, INFORMS Journal on Computing
                    -- 32(2):473-506.
                    local maxDynamism = 1e5
                    local roundedRowCoefs = H.vecNew(self.rowsize[row], 0)
                    -- std::set<double> scalars = {1.0}
                    local scalarSet = { [1.0] = true }

                    -- lambda for reformulating row to only contain variables
                    -- with lower bounds of zero (if possible); rhs is changed
                    -- in place, returns ok, minAbsCoef, maxAbsCoef, dynamism
                    local function complementOrShift(direction, rhs)
                        local minAbsCoef = kHighsInf
                        local maxAbsCoef = 0.0
                        for i = 0, rowCoefs.n - 1 do
                            -- get column index and (absolute) coefficient
                            local col = rowIndex[i]
                            local val = direction * rowCoefs[i]
                            local absval = math_abs(val)
                            -- compute minimum and maximum absolute coefficients
                            -- along the way
                            minAbsCoef = stdmin(minAbsCoef, absval)
                            maxAbsCoef = stdmax(maxAbsCoef, absval)
                            if val < 0.0 and model.col_upper_[col] ~= kHighsInf then
                                -- complement
                                rhs:sub(HighsCDouble.new(model.col_upper_[col]) * val)
                            elseif val > 0.0 and model.col_lower_[col] ~= -kHighsInf then
                                -- shift
                                rhs:sub(HighsCDouble.new(model.col_lower_[col]) * val)
                            else
                                -- unbounded variable; cannot shift or
                                -- complement!
                                return false, minAbsCoef, maxAbsCoef, 0.0
                            end
                        end
                        return true, minAbsCoef, maxAbsCoef, maxAbsCoef / minAbsCoef
                    end

                    -- undo shifting and complementation (roundedRhs in place)
                    local function undoComplementOrShift(direction, roundedRhs)
                        for i = 0, rowCoefs.n - 1 do
                            local col = rowIndex[i]
                            local val = direction * rowCoefs[i]
                            if val < 0.0 and model.col_upper_[col] ~= kHighsInf then
                                -- uncomplement
                                roundedRowCoefs[i] = -roundedRowCoefs[i]
                                roundedRhs:add(HighsCDouble.new(model.col_upper_[col]) * roundedRowCoefs[i])
                            elseif val > 0.0 and model.col_lower_[col] ~= -kHighsInf then
                                -- unshift
                                roundedRhs:add(HighsCDouble.new(model.col_lower_[col]) * roundedRowCoefs[i])
                            end
                            -- flip coefficient sign for <= inequality
                            roundedRowCoefs[i] = roundedRowCoefs[i] * direction
                        end
                        -- flip rhs sign for <= inequality
                        roundedRhs:mul(direction)
                    end

                    -- round row using given scalar: returns accept, roundedRhs
                    local function roundRow(s, rhs)
                        local accept = false
                        -- round rhs (using feasibility tolerance)
                        local scalar = HighsCDouble.new(s)
                        local roundedRhs = HighsCDouble.ceil(rhs * scalar - primal_feastol)
                        if roundedRhs:le(primal_feastol) then return false, roundedRhs end
                        local rhsRatio = rhs / roundedRhs

                        for i = 0, rowCoefs.n - 1 do
                            if i % 32 == 31 then H.tick() end -- (the port's yield point)
                            -- coefficient sign has not been flipped for
                            -- complemented variables; take absolute value of
                            -- coefficient.
                            local absCoef = math_abs(rowCoefs[i])
                            -- round coefficient
                            roundedRowCoefs[i] = HighsCDouble.ceil(scalar * absCoef - kHighsTiny):double()
                            -- compare "normalised" coefficients, i.e.
                            -- coefficients divided by corresponding rhs.
                            local threshold = (rhsRatio * roundedRowCoefs[i]):double()
                            -- return if coefficient is weaker
                            if absCoef < threshold - small_matrix_value then return false, roundedRhs end
                            -- accept rounding if at least one coefficient is
                            -- improved
                            accept = accept or (absCoef > threshold + small_matrix_value)
                        end
                        return accept, roundedRhs
                    end

                    -- set up scalars suggested by Achterberg et al.
                    local function setScalars(minAbsCoef, maxAbsCoef)
                        for t = 1, 5 do
                            scalarSet[t / maxAbsCoef] = true
                            scalarSet[t / minAbsCoef] = true
                            scalarSet[(2 * t - 1) / (2 * minAbsCoef)] = true
                        end
                    end

                    -- try different scalars and return if an improving one was
                    -- found: returns the flag and roundedRhs
                    local function rowCanBeTightened(rhs, roundedRhs)
                        local scalars = {}
                        for s in pairs(scalarSet) do scalars[#scalars + 1] = s end
                        table.sort(scalars)
                        for k = 1, #scalars do
                            H.tick() -- (the port's yield point)
                            local accept
                            accept, roundedRhs = roundRow(scalars[k], rhs)
                            if accept then return true, roundedRhs end
                        end
                        return false, roundedRhs
                    end

                    -- replace the model row by the rounded one
                    local function updateRow(row, direction, roundedRhs)
                        if direction < 0 then
                            self:changeRowUpper(row, roundedRhs:double())
                        else
                            self:changeRowLower(row, roundedRhs:double())
                        end
                        for i = 0, rowCoefs.n - 1 do
                            local delta = (HighsCDouble.new(roundedRowCoefs[i]) - rowCoefs[i]):double()
                            if math_abs(delta) > small_matrix_value then self:addToMatrix(row, rowIndex[i], delta) end
                        end
                    end

                    -- convert to >= inequality
                    -- direction = -1: <= constraint, direction = 1: >= constraint
                    local direction = model.row_upper_[row] ~= kHighsInf and -1 or 1
                    -- get rhs
                    local rhs = HighsCDouble.new(direction < 0 and -model.row_upper_[row] or model.row_lower_[row])

                    -- initialise
                    local roundedRhsCG = HighsCDouble.new(0.0)

                    -- complement or shift variables to have lower bounds of zero
                    local ok, minAbsCoef, maxAbsCoef, dynamism = complementOrShift(direction, rhs)
                    if ok then
                        -- identify scalars for row
                        if dynamism <= maxDynamism then setScalars(minAbsCoef, maxAbsCoef) end
                        -- find a scalar that produces improved coefficients
                        local tightened
                        tightened, roundedRhsCG = rowCanBeTightened(rhs, roundedRhsCG)
                        if tightened then
                            -- undo complementation and shifting
                            undoComplementOrShift(direction, roundedRhsCG)
                            -- replace row by rounded one
                            updateRow(row, direction, roundedRhsCG)
                        end
                    end
                end
            end

            -- check for redundancy again
            r = rowPresolveCheckRowRedundant(self, postsolve_stack, logging_on, row)
            if r ~= kOk then return r end
            if self.rowDeleted[row] then return kOk end

            -- strengthenCoefs(rhs&, direction, maxAbsCoefValue): rhs (a
            -- HighsCDouble) is changed in place
            local function strengthenCoefs(rhs, direction, maxAbsCoefValue)
                -- iterate over non-zero positions instead of iterating over the
                -- HighsMatrixSlice (provided by HPresolve::getStoredRow)
                -- because the latter contains pointers to Acol and Avalue that
                -- may be invalidated if these vectors are reallocated (see
                -- std::vector::push_back performed in HPresolve::addToMatrix).
                for k = 0, rowpositions.n - 1 do
                    local rowiter = rowpositions[k]
                    -- get column index and coefficient
                    local col = Acol[rowiter]
                    local val = direction * Avalue[rowiter]

                    -- get lower and upper bounds
                    local col_lower = impliedRowBounds:getImplVarLower(row, col)
                    local col_upper = impliedRowBounds:getImplVarUpper(row, col)

                    -- skip continuous variables
                    if model.integrality_[col] ~= kContinuous then
                        if HighsCDouble.gt(val, maxAbsCoefValue + primal_feastol) then
                            -- new matrix coefficient is direction *
                            -- maxAbsCoefValue; subtract existing matrix
                            -- coefficient to get delta
                            local delta = (maxAbsCoefValue - val) * direction
                            self:addToMatrix(row, col, delta:double())
                            rhs:add(delta * col_upper)
                        elseif HighsCDouble.lt(val, -maxAbsCoefValue - primal_feastol) then
                            -- new matrix coefficient is (-direction) *
                            -- maxAbsCoefValue; subtract existing matrix
                            -- coefficient to get delta
                            local delta = (maxAbsCoefValue + val) * (-direction)
                            self:addToMatrix(row, col, delta:double())
                            rhs:add(delta * col_lower)
                        end
                    end
                end
            end

            if model.row_lower_[row] == -kHighsInf then
                -- <= constraint: try to strengthen coefficients
                local impliedRowUpper = impliedRowBounds:getSumUpper(row)
                if impliedRowUpper ~= kHighsInf then
                    local rhs = HighsCDouble.new(model.row_upper_[row])
                    strengthenCoefs(rhs, 1, HighsCDouble.new(impliedRowUpper) - model.row_upper_[row])
                    self:changeRowUpper(row, rhs:double())
                end
            end

            if model.row_upper_[row] == kHighsInf then
                -- >= constraint: try to strengthen coefficients
                local impliedRowLower = impliedRowBounds:getSumLower(row)
                if impliedRowLower ~= -kHighsInf then
                    local rhs = HighsCDouble.new(model.row_lower_[row])
                    strengthenCoefs(rhs, -1, -HighsCDouble.new(impliedRowLower) + model.row_lower_[row])
                    self:changeRowLower(row, rhs:double())
                end
            end
        end
    end -- if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {

    local function checkForcingRow(row, direction, rowSide, impliedRowBound, dynamism, rowType)
        -- 1. direction =  1 (>=): forcing row if upper bound on constraint
        --                         activity is equal to row's lower bound
        -- 2. direction = -1 (<=): forcing row if lower bound on constraint
        --                         activity is equal to row's upper bound
        -- scale tolerance using dynamism (ratio between absolute largest and
        -- smallest coefficients)
        if direction * rowSide == -kHighsInf or direction * impliedRowBound == kHighsInf or
            HighsCDouble.abs(HighsCDouble.new(rowSide) - HighsCDouble.new(impliedRowBound)):gt(
                stdmax((HighsCDouble.new(primal_feastol) / dynamism):double(), kDoubleEpsilon)) then
            return kOk
        end

        -- get stored row
        local rowpositions = self.rowpositions

        local nfixings = 0
        for k = 0, rowpositions.n - 1 do
            local pos = rowpositions[k]
            local index = Acol[pos]
            if direction * Avalue[pos] > 0 then
                if model.col_upper_[index] <= self.implColUpper[index] then nfixings = nfixings + 1 end
            else
                if model.col_lower_[index] >= self.implColLower[index] then nfixings = nfixings + 1 end
            end
        end

        if nfixings ~= self.rowsize[row] then return kOk end

        if logging_on then self.analysis_:startPresolveRuleLog(H.kPresolveRuleForcingRow) end
        postsolve_stack:forcingRow(row, self:getStoredRow(), rowSide, rowType)
        -- already mark the row as deleted, since otherwise it would be
        -- registered as changed/singleton in the process of fixing and
        -- removing the contained columns
        self:markRowDeleted(row)
        local rr
        for k = 0, rowpositions.n - 1 do
            local pos = rowpositions[k]
            if direction * Avalue[pos] > 0 then
                -- the upper bound of the column is as tight as the implied
                -- upper bound or comes from this row, which means it is not
                -- used in the rows implied bounds. Therefore we can fix the
                -- variable at its upper bound.
                rr = self:fixColToUpper(postsolve_stack, Acol[pos])
                if rr ~= kOk then return rr end
            else
                rr = self:fixColToLower(postsolve_stack, Acol[pos])
                if rr ~= kOk then return rr end
            end
        end
        -- now the row might be empty, but not necessarily because the implied
        -- column bounds might be implied by other rows in which case we
        -- cannot fix the column
        postsolve_stack:redundantRow(row)
        -- Row removal accounted for above

        -- if there are any new row singletons, also remove them immediately
        rr = self:removeRowSingletons(postsolve_stack)
        if rr ~= kOk then return rr end
        logStop(self, logging_on, H.kPresolveRuleForcingRow)
        return self:checkLimits(postsolve_stack)
    end

    if self.allow_rule_[H.kPresolveRuleForcingRow] then
        -- Allow rule to consider forcing rows

        -- store row and compute dynamism
        self:storeRow(row)
        local dynamism = dynamismOfPositions(Avalue, self.rowpositions)
        local RowType = postsolveRowType()

        -- >= inequality
        r = checkForcingRow(row, 1, model.row_lower_[row], impliedRowBounds:getSumUpperOrig(row), dynamism,
            RowType.kGeq)
        if r ~= kOk then return r end
        if self.rowDeleted[row] then return kOk end

        -- <= inequality
        r = checkForcingRow(row, -1, model.row_upper_[row], impliedRowBounds:getSumLowerOrig(row), dynamism,
            RowType.kLeq)
        if r ~= kOk then return r end
        if self.rowDeleted[row] then return kOk end
    end

    -- update implied bounds of all columns in given row
    r = self:updateColImpliedBounds(row)
    if r ~= kOk then return r end

    -- extract variable bound constraints
    self:extractVarBounds(row)

    return self:checkLimits(postsolve_stack)
end

function HPresolve:emptyCol(postsolve_stack, col)
    local model = self.model
    local logging_on = logStart(self, H.kPresolveRuleEmptyCol)
    if (model.col_cost_[col] > 0 and model.col_lower_[col] == -kHighsInf) or
        (model.col_cost_[col] < 0 and model.col_upper_[col] == kHighsInf) then
        if math_abs(model.col_cost_[col]) <= self.options.dual_feasibility_tolerance then
            model.col_cost_[col] = 0
        else
            return Result.kDualInfeasible
        end
    end

    local r
    if model.col_cost_[col] > 0 then
        r = self:fixColToLower(postsolve_stack, col)
    elseif model.col_cost_[col] < 0 or math_abs(model.col_upper_[col]) < math_abs(model.col_lower_[col]) then
        r = self:fixColToUpper(postsolve_stack, col)
    elseif model.col_lower_[col] ~= -kHighsInf then
        r = self:fixColToLower(postsolve_stack, col)
    else
        r = self:fixColToZero(postsolve_stack, col)
    end
    if r ~= kOk then return r end

    logStop(self, logging_on, H.kPresolveRuleEmptyCol)
    return self:checkLimits(postsolve_stack)
end

-- the lambda modifyImpliedRowDualBound of colPresolve (lambda for changing
-- implied row dual), with what it captures (this, model) as arguments
local function colPresolveModifyImpliedRowDualBound(self, model, col, row, direction, isBoundImplied, numInf)
    if isBoundImplied and row ~= -1 and numInf == 1 and direction * model.col_cost_[col] >= 0 and
        not self:isRanged(row) then
        local nzPos = self:findNonzero(row, col)

        if model.integrality_[col] ~= kInteger or
            (self.rowsizeInteger[row] == self.rowsize[row] and
                self:rowCoefficientsIntegral(row, 1.0 / self.Avalue[nzPos])) then
            if direction * self.Avalue[nzPos] > 0 then
                self:changeImplRowDualLower(row, 0.0, col)
            else
                self:changeImplRowDualUpper(row, 0.0, col)
            end
        end
    end
end

function HPresolve:colPresolve(postsolve_stack, col, timing)
    local model = self.model
    local allow_rule_ = self.allow_rule_

    -- check bounds
    local r, isFixed = self:checkColBounds(col)
    if r ~= kOk then return r end
    if isFixed then
        -- remove fixed column
        postsolve_stack:removedFixedCol(col, model.col_lower_[col], model.col_cost_[col], self:getColumnVector(col))
        r = self:removeFixedCol(col)
        if r ~= kOk then return r end
        return self:checkLimits(postsolve_stack)
    end
    local size = self.colsize[col]
    if size == 0 then
        return self:emptyCol(postsolve_stack, col)
    elseif size == 1 then
        return self:singletonCol(postsolve_stack, col, timing)
    end

    if allow_rule_[H.kPresolveRuleDominatedCol] then
        -- detect strong / weak domination
        r = self:detectDominatedCol(postsolve_stack, col)
        if r ~= kOk then return r end
        if self.colDeleted[col] then return kOk end
    end

    -- column is not (weakly) dominated

    -- integer columns cannot be used to tighten bounds on dual multipliers
    if self.mipsolver ~= nil then
        -- (the lambda modifyImpliedRowDualBound is colPresolveModifyImpliedRowDualBound
        -- above, with what it captures as arguments)

        -- if there is an infinite or redundant column lower bound, the reduced
        -- cost of the column must not be positive (i.e. <= 0; the upper bound
        -- on the reduced cost is zero).
        colPresolveModifyImpliedRowDualBound(self, model, col, self.colLowerSource[col], 1, self:isLowerImplied(col),
            self.impliedDualRowBounds:getNumInfSumUpperOrig(col))

        -- if there is an infinite or redundant column upper bound, the reduced
        -- cost of the column must not be negative (i.e. >= 0; the lower bound
        -- on the reduced cost is zero).
        colPresolveModifyImpliedRowDualBound(self, model, col, self.colUpperSource[col], -1, self:isUpperImplied(col),
            self.impliedDualRowBounds:getNumInfSumLowerOrig(col))

        -- check if variable is implied integer
        r = self:convertImpliedInteger(col):result()
        if r ~= kOk then return r end

        -- shift "binary" variables to have a lower bound of zero
        if model.integrality_[col] ~= kContinuous and model.col_lower_[col] ~= 0.0 and
            (model.col_lower_[col] ~= -kHighsInf or model.col_upper_[col] ~= kHighsInf) and
            model.col_upper_[col] - model.col_lower_[col] > 0.5 and model.col_upper_[col] - model.col_lower_[col] < 1.5 then
            -- substitute with the bound that is smaller in magnitude and only
            -- substitute if bound is not large for an integer
            if math_abs(model.col_upper_[col]) > math_abs(model.col_lower_[col]) then
                if math_abs(model.col_lower_[col]) < 1000.5 then
                    r = self:transformColumn(postsolve_stack, col, 1.0, model.col_lower_[col])
                    if r ~= kOk then return r end
                end
            else
                if math_abs(model.col_upper_[col]) < 1000.5 then
                    r = self:transformColumn(postsolve_stack, col, -1.0, model.col_upper_[col])
                    if r ~= kOk then return r end
                end
            end
        end
    end

    -- dual fixing
    if allow_rule_[H.kPresolveRuleDualFixing] then
        local logging_on = logStart(self, H.kPresolveRuleDualFixing)
        r = self:dualFixing(postsolve_stack, col)
        if r ~= kOk then return r end
        logStop(self, logging_on, H.kPresolveRuleDualFixing)
        if self.colDeleted[col] then return kOk end
    end

    -- singleton column stuffing
    if allow_rule_[H.kPresolveRuleColStuffing] then
        local logging_on = logStart(self, H.kPresolveRuleColStuffing)
        r = self:singletonColStuffing(postsolve_stack, col)
        if r ~= kOk then return r end
        logStop(self, logging_on, H.kPresolveRuleColStuffing)
        if self.colDeleted[col] then return kOk end
    end

    -- update dual implied bounds of all rows in given column
    if model.integrality_[col] ~= kInteger then self:updateRowDualImpliedBounds(col) end

    return kOk
end

function HPresolve:detectDominatedCol(postsolve_stack, col, handleSingletonRows)
    if handleSingletonRows == nil then handleSingletonRows = true end
    local model = self.model
    local options = self.options
    local impliedDualRowBounds = self.impliedDualRowBounds
    -- handleSingletonRows is true by default, but set false when
    -- calling detectDominatedCol in HPresolve::singletonCol
    --
    -- get bounds on column dual
    local colDualUpper = -impliedDualRowBounds:getSumLower(col, -model.col_cost_[col])
    local colDualLower = -impliedDualRowBounds:getSumUpper(col, -model.col_cost_[col])

    -- compute dynamism
    local dynamism = dynamismOfColumn(self, col)

    local logging_on = self.analysis_.logging_on_

    local function dominatedCol(col, dualBound, bound, direction)
        -- column is (strongly) dominated if the bounds on the column dual
        -- satisfy:
        -- 1. lower bound >  dual feasibility tolerance (direction =  1) or
        -- 2. upper bound < -dual feasibility tolerance (direction = -1).
        if direction * dualBound <= options.dual_feasibility_tolerance then return kOk end
        -- cannot fix to +-infinity -> infeasible
        if direction * bound == -kHighsInf then return Result.kDualInfeasible end
        if logging_on then self.analysis_:startPresolveRuleLog(H.kPresolveRuleDominatedCol) end
        -- fix variable
        local rr
        if direction > 0 then
            rr = self:fixColToLower(postsolve_stack, col)
        else
            rr = self:fixColToUpper(postsolve_stack, col)
        end
        if rr ~= kOk then return rr end
        logStop(self, logging_on, H.kPresolveRuleDominatedCol)
        -- handle row singletons (if requested)
        if handleSingletonRows then
            rr = self:removeRowSingletons(postsolve_stack)
            if rr ~= kOk then return rr end
        end
        return self:checkLimits(postsolve_stack)
    end

    local function weaklyDominatedCol(col, dualBound, bound, otherBound, dynamism, direction)
        -- column is weakly dominated if the bounds on the column dual satisfy:
        -- 1. lower bound >= -dual feasibility tolerance (direction =  1) or
        -- 2. upper bound <=  dual feasibility tolerance (direction = -1).
        if direction * dualBound < -options.dual_feasibility_tolerance then return kOk end
        local rr
        if direction * bound ~= -kHighsInf then
            if logging_on then self.analysis_:startPresolveRuleLog(H.kPresolveRuleWeaklyDominatedCol) end
            -- fix variable
            if direction > 0 then
                rr = self:fixColToLower(postsolve_stack, col)
            else
                rr = self:fixColToUpper(postsolve_stack, col)
            end
            if rr ~= kOk then return rr end
            logStop(self, logging_on, H.kPresolveRuleWeaklyDominatedCol)
            -- handle row singletons (if requested)
            if handleSingletonRows then
                rr = self:removeRowSingletons(postsolve_stack)
                if rr ~= kOk then return rr end
            end
            return self:checkLimits(postsolve_stack)
        elseif self.allow_rule_[H.kPresolveRuleForcingCol] then
            -- check for forcing column (see Andersen and Andersen, Presolving
            -- in linear programming. Math. Program. 71, 221-245, 1995).
            -- the column's lower bound is infinite (direction = 1) or its upper
            -- bound is infinite (direction = -1).
            -- now get lower bound (direction = 1) or upper bound (direction =
            -- -1) on column dual using the original bounds on the row duals.
            local boundOnColDual
            if direction > 0 then
                boundOnColDual = -impliedDualRowBounds:getSumUpperOrig(col, -model.col_cost_[col])
            else
                boundOnColDual = -impliedDualRowBounds:getSumLowerOrig(col, -model.col_cost_[col])
            end
            if math_abs(boundOnColDual) <=
                stdmax((HighsCDouble.new(options.dual_feasibility_tolerance) / dynamism):double(), kDoubleEpsilon) then
                -- 1. column dual's upper bound is zero (since the column's
                -- lower bound is infinite) and column dual's lower bound is
                -- zero as well (direction = 1) or
                -- 2. column dual's lower bound is zero (since the column's
                -- upper bound is infinite) and column dual's upper bound is
                -- zero as well (direction = -1).
                -- thus, the column dual is zero, and we can remove the column
                -- and all its rows
                if logging_on then self.analysis_:startPresolveRuleLog(H.kPresolveRuleForcingCol) end
                postsolve_stack:forcingColumn(col, self:getColumnVector(col), model.col_cost_[col], otherBound,
                    direction < 0, model.integrality_[col] == kInteger)
                self:markColDeleted(col)
                local coliter = self.colhead[col]
                while coliter ~= -1 do
                    local row = self.Arow[coliter]
                    local rhs = direction * self.Avalue[coliter] > 0.0 and model.row_upper_[row] or
                        model.row_lower_[row]
                    coliter = self.Anext[coliter]

                    postsolve_stack:forcingColumnRemovedRow(col, row, rhs, self:getRowVector(row))
                    self:removeRow(row)
                end
                logStop(self, logging_on, H.kPresolveRuleForcingCol)
                return self:checkLimits(postsolve_stack)
            end
        end
        return kOk
    end

    -- check for dominated column
    local r = dominatedCol(col, colDualLower, model.col_lower_[col], 1)
    if r ~= kOk then return r end
    if self.colDeleted[col] then return kOk end

    r = dominatedCol(col, colDualUpper, model.col_upper_[col], -1)
    if r ~= kOk then return r end
    if self.colDeleted[col] then return kOk end

    if self.allow_rule_[H.kPresolveRuleWeaklyDominatedCol] then
        -- check for weakly dominated column
        r = weaklyDominatedCol(col, colDualLower, model.col_lower_[col], model.col_upper_[col], dynamism, 1)
        if r ~= kOk then return r end
        if self.colDeleted[col] then return kOk end

        r = weaklyDominatedCol(col, colDualUpper, model.col_upper_[col], model.col_lower_[col], dynamism, -1)
        if r ~= kOk then return r end
    end
    return kOk
end

-- lockCallback(row, hasDownLock, hasUpLock) returns true to stop
function HPresolve:computeLocks(col, considerObjective, lockCallback)
    -- if the callback returns true, we stop examining the locks
    if considerObjective then
        -- consider objective function
        if self.model.col_cost_[col] < 0 then
            -- downlock
            if lockCallback(-1, true, false) then return end
        elseif self.model.col_cost_[col] > 0 then
            -- uplock
            if lockCallback(-1, false, true) then return end
        end
    end

    -- check coefficients
    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local pos = self.colhead[col]
    while pos ~= -1 do
        local index, value = Arow[pos], Avalue[pos]
        -- implied lower bound -> downlock
        local hasDownLock = self:yieldsImpliedLowerBound(index, value)
        -- implied upper bound -> uplock
        local hasUpLock = self:yieldsImpliedUpperBound(index, value)
        -- callback
        if hasDownLock or hasUpLock then
            if lockCallback(index, hasDownLock, hasUpLock) then break end
        end
        pos = Anext[pos]
    end
end

local function boundColDefaults(boundCol, boundColValue, boundColCoeffPattern)
    if boundCol == nil then boundCol = -1 end
    if boundColValue == nil then boundColValue = kHighsInf end
    if boundColCoeffPattern == nil then boundColCoeffPattern = 0 end
    return boundCol, boundColValue, boundColCoeffPattern
end

function HPresolve:computeImpliedLowerBound(col, boundCol, boundColValue, boundColCoeffPattern)
    boundCol, boundColValue, boundColCoeffPattern = boundColDefaults(boundCol, boundColValue, boundColCoeffPattern)
    local lowerBound = self:computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, true)
    return lowerBound
end

function HPresolve:computeImpliedUpperBound(col, boundCol, boundColValue, boundColCoeffPattern)
    boundCol, boundColValue, boundColCoeffPattern = boundColDefaults(boundCol, boundColValue, boundColCoeffPattern)
    local _, upperBound = self:computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, false, true)
    return upperBound
end

function HPresolve:computeWorstCaseLowerBound(col, boundCol, boundColValue, boundColCoeffPattern)
    boundCol, boundColValue, boundColCoeffPattern = boundColDefaults(boundCol, boundColValue, boundColCoeffPattern)
    local _, _, lowerBound = self:computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, false, false,
        true)
    return lowerBound
end

function HPresolve:computeWorstCaseUpperBound(col, boundCol, boundColValue, boundColCoeffPattern)
    boundCol, boundColValue, boundColCoeffPattern = boundColDefaults(boundCol, boundColValue, boundColCoeffPattern)
    local _, _, _, upperBound = self:computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, false, false,
        false, true)
    return upperBound
end

function HPresolve:checkOriginalModelBounds()
    -- Perform integer rounding of bounds on integer variables and check
    -- for trivial bound violations. Only called in HPresolve::presolve,
    -- and before the call to HPresolveInitialSweep::run and
    -- HPresolve::initialRowAndColPresolve
    local model = self.model
    local is_mip = self.mipsolver ~= nil
    for iCol = 0, model.num_col_ - 1 do
        if is_mip and model.integrality_[iCol] ~= kContinuous then
            -- Perform integer rounding of bounds on integer variables
            model.col_lower_[iCol] = math_ceil(model.col_lower_[iCol] - self.primal_feastol)
            model.col_upper_[iCol] = math_floor(model.col_upper_[iCol] + self.primal_feastol)
        end
        -- Check for trivial primal infeasibility
        if model.col_lower_[iCol] > model.col_upper_[iCol] then return Result.kPrimalInfeasible end
    end
    -- Check for trivial primal infeasibility in rows
    for iRow = 0, model.num_row_ - 1 do
        if model.row_lower_[iRow] > model.row_upper_[iRow] then return Result.kPrimalInfeasible end
    end
    return kOk
end

function HPresolve:initialRowAndColPresolve(postsolve_stack)
    local model = self.model
    -- Lambda for a full scan over the rows
    local function presolveRows()
        for row = 0, model.num_row_ - 1 do
            if row % 16 == 15 then H.tick() end -- (the port's yield point)
            if not self.rowDeleted[row] then
                local r = self:rowPresolve(postsolve_stack, row)
                if r ~= kOk then return r end
                self.changedRowFlag[row] = false
            end
        end
        return kOk
    end

    -- Lambda for a full scan over the cols
    local function presolveCols()
        local timing = self.analysis_.analyse_presolve_time_
        for col = 0, model.num_col_ - 1 do
            if col % 16 == 15 then H.tick() end -- (the port's yield point)
            if not self.colDeleted[col] then
                local r = self:colPresolve(postsolve_stack, col, timing)
                if r ~= kOk then return r end
                self.changedColFlag[col] = false
            end
        end
        return kOk
    end

    local r = presolveRows()
    if r ~= kOk then return r end
    r = presolveCols()
    if r ~= kOk then return r end

    return self:checkLimits(postsolve_stack)
end

function HPresolve:fastPresolveLoop(postsolve_stack)
    local r
    repeat
        self:storeCurrentProblemSize()

        r = self:removeRowSingletons(postsolve_stack)
        if r ~= kOk then return r end

        r = self:presolveChangedRows(postsolve_stack)
        if r ~= kOk then return r end

        r = self:removeDoubletonEquations(postsolve_stack)
        if r ~= kOk then return r end

        r = self:presolveColSingletons(postsolve_stack)
        if r ~= kOk then return r end

        r = self:presolveChangedCols(postsolve_stack)
        if r ~= kOk then return r end
    until not (self:problemSizeReduction() > 0.01)

    return kOk
end

function HPresolve:presolve(postsolve_stack)
    -- For the innermost loop the rounds are nested with an outer loop
    -- that layers the newer presolvers
    --
    --    fast presolve loop
    --        - empty, forcing and dominated rows and row singletons
    --        immediately after each forcing row
    --        - doubleton equations and row singletons immediately after each
    --        successful substitution
    --        - col singletons (can this introduce row singletons? If yes then
    --        immediately remove)
    --        - empty, dominated and weakly dominated columns
    --        - row singletons
    --        - if( !has enough changes ) stop
    -- main loop
    --    - fast presolve loop
    --    - parallel rows and columns
    --    - if (changes found) fast presolve loop
    --    - aggregator // add limit that catches many substitutions but stops
    --    when many failures, do not run exhaustively as now
    --    - if (changes found) start main loop from beginning
    --    - primal and dual matrix sparsification
    --    - if (changes found) fast presolve loop
    --    - stop
    --
    local model = self.model
    local options = self.options
    local mipsolver = self.mipsolver
    local allow_rule_ = self.allow_rule_
    local r

    local function presolveReturn()
        if mipsolver ~= nil then
            local rr = self:scaleMIP(postsolve_stack)
            if rr ~= kOk then return rr end
        end

        -- analysePresolveRuleLog() should return true - no errors
        -- Possibly report presolve log
        self.analysis_:analysePresolveRuleLog(true)
        return kOk
    end

    -- convert model to minimization problem
    if model.sense_ == H.ObjSense.kMaximize then
        for i = 0, model.num_col_ - 1 do model.col_cost_[i] = -model.col_cost_[i] end

        model.offset_ = -model.offset_
        model.sense_ = H.ObjSense.kMinimize
    end

    local silent = self:silentLog()
    local report_frequency = 10
    local current_time = timerRead(self)
    local last_report_size = model.num_col_ + model.num_row_
    local last_report_time = current_time
    if options.presolve ~= H.kHighsOffString and not silent then
        H.highsLogUser(options.log_options, H.HighsLogType.kInfo, "Presolving model\n")
        local time_str = H.highsTimeSecondToString(current_time)
        if options.timeless_log then time_str = "" end
        H.highsLogUser(options.log_options, H.HighsLogType.kInfo, "%d rows, %d cols, %d nonzeros %s\n",
            model.num_row_, model.num_col_, model:numNz(), time_str)
    end

    -- Perform integer rounding of bounds on integer variables and check
    -- for trivial bound violations - which yield
    -- Result::kPrimalInfeasible
    r = self:checkOriginalModelBounds()
    if r ~= kOk then return r end

    if options.presolve ~= H.kHighsOffString and mipsolver == nil and options.presolve_rule_test == 0 and
        allow_rule_[H.kPresolveRuleInitialSweep] then
        self.numDeletedCols = 0
        self.numDeletedRows = 0
        local logging_on = logStart(self, H.kPresolveRuleInitialSweep)
        local HPresolveInitialSweep = H.HPresolveInitialSweep
        if not HPresolveInitialSweep then H.notPorted("HPresolveInitialSweep") end
        local sweep = HPresolveInitialSweep.new(model, options, allow_rule_, self.primal_feastol)
        local sweep_result = sweep:run(postsolve_stack)
        self.numDeletedCols = sweep:numDeletedCols()
        self.numDeletedRows = sweep:numDeletedRows()
        logStop(self, logging_on, H.kPresolveRuleInitialSweep)
        if sweep_result == HPresolveInitialSweep.Result.kPrimalInfeasible then return Result.kPrimalInfeasible end
        if sweep_result == HPresolveInitialSweep.Result.kDualInfeasible then return Result.kDualInfeasible end
        -- Check that time and reduction limits have not been reached
        --
        -- NB Setting presolve_reduction_limit = 0 ensures that presolve
        -- returns after initial sweep
        r = self:checkLimits(postsolve_stack)
        if r ~= kOk then return r end
    end
    if not self:okSetupPresolveDataStructures() then
        -- Memory allocation error
        return Result.kOutOfMemory
    end

    -- initialize substitution opportunities
    self:setupSubstitutionOpportunities()

    if options.presolve ~= H.kHighsOffString then
        local function report()
            if not silent then
                local numCol = model.num_col_ - self.numDeletedCols
                local numRow = model.num_row_ - self.numDeletedRows
                local numNonz = self.Avalue.n - self.freeslots.n
                local time_str = H.highsTimeSecondToString(current_time)
                if options.timeless_log then time_str = "" end
                H.highsLogUser(options.log_options, H.HighsLogType.kInfo, "%d rows, %d cols, %d nonzeros %s\n",
                    numRow, numCol, numNonz, time_str)
            end
        end

        -- Possibly just perform a bespoke presolve rule test
        if options.presolve_rule_test ~= 0 then
            r = self:presolveRuleTest(postsolve_stack)
            if r ~= kOk then return r end
            return presolveReturn()
        end

        r = self:initialRowAndColPresolve(postsolve_stack)
        if r ~= kOk then return r end

        local numParallelRowColCalls = 0
        -- ReductionType::kEqualityRowAddition(s) has no basis postsolve,
        -- so can only be used when basis postsolve is not required - when
        -- the problem is a MIP, IPM is run without crossover, or when
        -- PDLP is used. However, if the LP is reduced to empty, the basis
        -- must not be formed in the case of IPM without crossover or PDLP
        local trySparsify = not self.may_require_basis_postsolve_
        local tryProbing = mipsolver ~= nil
        local tryFourierMotzkin = mipsolver ~= nil
        local numCliquesBeforeProbing = -1
        local domcolAfterProbingCalled = false
        local dependentEquationsCalled = mipsolver ~= nil

        local function shrinkAndReload()
            if self.shrinkProblemEnabled and
                (self.numDeletedCols >= math_floor(model.num_col_ / 2) or
                    self.numDeletedRows >= math_floor(model.num_row_ / 2)) then
                self:shrinkProblem(postsolve_stack)

                self:toCSC(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)
                self:okFromCSC(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)
            end
        end

        -- Start of main presolve loop
        --
        -- (a `continue` of the C++ loop is a `goto`-free restart: the body is a
        -- function whose return value says whether to go round again)
        local function mainLoopBody()
            -- returns "continue", "break" or a Result to return
            local current_size = model.num_col_ - self.numDeletedCols + model.num_row_ - self.numDeletedRows
            if options.output_flag then
                current_time = timerRead(self)
                if current_size < 0.85 * last_report_size or current_time > last_report_time + report_frequency then
                    last_report_size = current_size
                    last_report_time = current_time
                    report()
                end
            end

            r = self:fastPresolveLoop(postsolve_stack)
            if r ~= kOk then return r end

            self:storeCurrentProblemSize()

            -- when presolving after a restart the clique table and
            -- implication structure may contain substitutions which we apply
            -- directly before running the aggregator as they might lose
            -- validity otherwise
            if mipsolver ~= nil then
                local numDelCol = 0
                r, numDelCol = self:applyConflictGraphSubstitutions(postsolve_stack, numDelCol)
                if r ~= kOk then return r end
            end

            local numColsEliminatedFourierMotzkin = 0
            if tryFourierMotzkin and allow_rule_[H.kPresolveRuleFourierMotzkin] then
                r, numColsEliminatedFourierMotzkin = self:fourierMotzkin(postsolve_stack,
                    numColsEliminatedFourierMotzkin)
                if r ~= kOk then return r end
                tryFourierMotzkin = false
            end

            if self:reducedToEmpty() then return "break" end

            if allow_rule_[H.kPresolveRuleAggregator] then
                r = self:aggregator(postsolve_stack)
                if r ~= kOk then return r end
            end

            if self:problemSizeReduction() > 0.05 then return "continue" end

            if trySparsify and allow_rule_[H.kPresolveRuleSparsify] then
                local numNz = self:numNonzeros()
                r = self:sparsify(postsolve_stack)
                if r ~= kOk then return r end
                -- With no nonzeros left C++ computes 0 / 0, a NaN, and its
                -- `nzReduction > 0` is false; the game's Lua does not compare a
                -- NaN reliably, so that case is decided here without one.
                local nzReduction = numNz ~= 0 and 100.0 * (1.0 - (self:numNonzeros() / numNz)) or 0

                if nzReduction > 0 then
                    r = self:fastPresolveLoop(postsolve_stack)
                    if r ~= kOk then return r end
                end
                trySparsify = false
            end

            if allow_rule_[H.kPresolveRuleParallelRowsAndCols] and numParallelRowColCalls < 5 then
                shrinkAndReload()
                self:storeCurrentProblemSize()
                r = self:detectParallelRowsAndCols(postsolve_stack)
                if r ~= kOk then return r end
                numParallelRowColCalls = numParallelRowColCalls + 1
                if self:problemSizeReduction() > 0.05 then return "continue" end
            end

            r = self:fastPresolveLoop(postsolve_stack)
            if r ~= kOk then return r end

            if mipsolver ~= nil then
                local num_strengthened = -1
                r, num_strengthened = self:strengthenInequalities(postsolve_stack, num_strengthened)
                if r ~= kOk then return r end
            end

            r = self:fastPresolveLoop(postsolve_stack)
            if r ~= kOk then return r end

            if mipsolver ~= nil and numCliquesBeforeProbing == -1 then
                numCliquesBeforeProbing = mipsolver.mipdata_.cliquetable:numCliques()
                self:storeCurrentProblemSize()
                r = self:dominatedColumns(postsolve_stack)
                if r ~= kOk then return r end
                if self:problemSizeReduction() > 0.0 then
                    r = self:fastPresolveLoop(postsolve_stack)
                    if r ~= kOk then return r end
                end
                if self:problemSizeReduction() > 0.05 then return "continue" end
            end

            -- enumerate solutions
            if mipsolver ~= nil and allow_rule_[H.kPresolveRuleEnumeration] then
                self:storeCurrentProblemSize()
                r = self:enumerateSolutions(postsolve_stack)
                if r ~= kOk then return r end
                if self:problemSizeReduction() > 0.05 then return "continue" end
            end

            if tryProbing and allow_rule_[H.kPresolveRuleProbing] then
                r = self:detectImpliedIntegers()
                if r ~= kOk then return r end
                self:storeCurrentProblemSize()
                r = self:runProbing(postsolve_stack)
                if r ~= kOk then return r end
                tryProbing = self.probingContingent > self.numProbed and
                    (self:problemSizeReduction() > 1.0 or self.probingEarlyAbort)
                trySparsify = true
                if self:problemSizeReduction() > 0.05 or tryProbing then return "continue" end
                r = self:fastPresolveLoop(postsolve_stack)
                if r ~= kOk then return r end
            end

            if not dependentEquationsCalled then
                shrinkAndReload()
                self:storeCurrentProblemSize()
                if allow_rule_[H.kPresolveRuleDependentEquations] then
                    r = self:removeDependentEquations(postsolve_stack)
                    if r ~= kOk then return r end
                    dependentEquationsCalled = true
                end
                if allow_rule_[H.kPresolveRuleDependentFreeCols] then
                    r = self:removeDependentFreeCols(postsolve_stack)
                    if r ~= kOk then return r end
                end
                if self:problemSizeReduction() > 0.05 then return "continue" end
            end

            if mipsolver ~= nil and mipsolver.mipdata_.cliquetable:numCliques() > numCliquesBeforeProbing and
                not domcolAfterProbingCalled then
                domcolAfterProbingCalled = true
                self:storeCurrentProblemSize()
                r = self:dominatedColumns(postsolve_stack)
                if r ~= kOk then return r end
                if self:problemSizeReduction() > 0.0 then
                    r = self:fastPresolveLoop(postsolve_stack)
                    if r ~= kOk then return r end
                end
                if self:problemSizeReduction() > 0.05 then return "continue" end
            end

            return "break"
        end

        while true do
            local step = mainLoopBody()
            if step == "break" then break end
            if step ~= "continue" then return step end
        end

        if not self:reducedToEmpty() then report() end
    else
        H.highsLogUser(options.log_options, H.HighsLogType.kInfo, "\nPresolve is switched off\n")
    end

    return presolveReturn()
end

-- (no HighsTimer: the run's cancellation through H.tick(), and the time limit
-- against the wall clock from setInput when H.getWallTime is there)
function HPresolve:checkTimeLimit()
    if H.tick() then return Result.kStopped end
    local options = self.options
    if options.time_limit < kHighsInf and H.getWallTime and self.wall_start_ and
        H.getWallTime() - self.wall_start_ >= options.time_limit then
        return Result.kStopped
    end
    return kOk
end

function HPresolve:checkLimits(postsolve_stack)
    local numreductions = postsolve_stack:numReductions()

    local debug_report = false
    local check_col = self:debugGetCheckCol()
    local check_row = self:debugGetCheckRow()
    local col_bound_change = false
    local row_bound_change = false
    local model = self.model
    if check_col >= 0 or check_row >= 0 then
        if check_col >= 0 then
            col_bound_change = numreductions == 1 or
                postsolve_stack.debug_prev_col_lower ~= model.col_lower_[check_col] or
                postsolve_stack.debug_prev_col_upper ~= model.col_upper_[check_col]
            postsolve_stack.debug_prev_col_lower = model.col_lower_[check_col]
            postsolve_stack.debug_prev_col_upper = model.col_upper_[check_col]
        end
        if check_row >= 0 then
            row_bound_change = numreductions == 1 or
                postsolve_stack.debug_prev_row_lower ~= model.row_lower_[check_row] or
                postsolve_stack.debug_prev_row_upper ~= model.row_upper_[check_row]
            postsolve_stack.debug_prev_row_lower = model.row_lower_[check_row]
            postsolve_stack.debug_prev_row_upper = model.row_upper_[check_row]
        end
        debug_report = numreductions > postsolve_stack.debug_prev_numreductions
    end
    -- (the reports are printed in the C++; here only the count is kept)
    if (check_col >= 0 and col_bound_change and debug_report) or (check_row >= 0 and row_bound_change and debug_report) then
        postsolve_stack.debug_prev_numreductions = numreductions
    end

    if bit.band(numreductions, 1023) == 0 then
        local r = self:checkTimeLimit()
        if r ~= kOk then return r end
    end

    -- Record the value of numreductions so that the next call with an
    -- increase in numreductions can be identified
    self.last_reduction_ = numreductions
    return numreductions >= self.reductionLimit and Result.kStopped or kOk
end

function HPresolve:storeCurrentProblemSize()
    H.tick() -- (the port's yield point: between presolve's steps)
    self.oldNumCol = self.model.num_col_ - self.numDeletedCols
    self.oldNumRow = self.model.num_row_ - self.numDeletedRows
end

function HPresolve:problemSizeReduction()
    -- In C++ a model reduced to nothing gives 0 / 0 here, a NaN: std::max
    -- returns its first argument when a comparison with a NaN is false, and
    -- every caller's `> limit` is then false too. The game's Lua does not
    -- compare a NaN as IEEE 754 says (seen in game on 2026-11-24: the loop of
    -- fastPresolveLoop never ended), so no NaN is made or compared here: 0
    -- stands for the NaN, which gives every caller the same answer.
    H.tick() -- (the port's yield point: between presolve's steps)
    local oldNumRow, oldNumCol = self.oldNumRow, self.oldNumCol
    if oldNumRow == 0 then return 0 end
    local rowReduction = 100.0 * (oldNumRow - (self.model.num_row_ - self.numDeletedRows)) / oldNumRow
    if oldNumCol == 0 then return rowReduction end
    local colReduction = 100.0 * (oldNumCol - (self.model.num_col_ - self.numDeletedCols)) / oldNumCol

    if rowReduction < colReduction then return colReduction end
    return rowReduction
end

-- computeColBounds(col, boundCol = -1, boundColValue = -kHighsInf,
-- boundColCoeffPattern = 0, wantLower, wantUpper, wantWorstCaseLower,
-- wantWorstCaseUpper): returns lowerBound, upperBound, worstCaseLowerBound,
-- worstCaseUpperBound (nil for those not asked for)
function HPresolve:computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, wantLower, wantUpper,
                                    wantWorstCaseLower, wantWorstCaseUpper)
    if boundCol == nil then boundCol = -1 end
    if boundColValue == nil then boundColValue = -kHighsInf end
    if boundColCoeffPattern == nil then boundColCoeffPattern = 0 end
    local model = self.model
    local primal_feastol = self.primal_feastol
    local impliedRowBounds = self.impliedRowBounds

    -- return if nothing to do
    if not wantLower and not wantUpper and not wantWorstCaseLower and not wantWorstCaseUpper then return end

    -- lambda for skipping non-zeros
    local function skipNonZero(row, val)
        local lowerRequested = wantLower or wantWorstCaseLower
        local upperRequested = wantUpper or wantWorstCaseUpper
        local hasLower = self:yieldsImpliedLowerBound(row, val)
        local hasUpper = self:yieldsImpliedUpperBound(row, val)
        return ((not upperRequested and lowerRequested and not hasLower) or
            (not lowerRequested and upperRequested and not hasUpper) or
            (upperRequested and lowerRequested and not hasLower and not hasUpper))
    end

    -- struct nonZeros { row, jval, kval }
    local nzs = vec()

    local function storeTriplet(row, jval, kval)
        -- are coefficients required to have the same or opposite signs?
        -- otherColCoeffPattern =  0: accept any coefficient pair
        -- otherColCoeffPattern =  1: accept coefficients with same signs
        -- otherColCoeffPattern = -1: accept coefficients with opposite signs
        if boundColCoeffPattern ~= 0 and signbit(jval) ~= signbit(boundColCoeffPattern * kval) then return end
        vecPush(nzs, { row = row, jval = jval, kval = kval })
    end

    -- store triplets (row, nonzero, nonzero) in a vector to speed up bound
    -- computation
    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    if boundCol ~= -1 then
        if self.colsize[col] < self.colsize[boundCol] then
            local pos = self.colhead[col]
            while pos ~= -1 do
                -- skip non-zero if it does not yield requested bounds
                if not skipNonZero(Arow[pos], Avalue[pos]) then
                    local nzPos = self:findNonzero(Arow[pos], boundCol)
                    if nzPos ~= -1 then storeTriplet(Arow[pos], Avalue[pos], Avalue[nzPos]) end
                end
                pos = Anext[pos]
            end
        else
            local pos = self.colhead[boundCol]
            while pos ~= -1 do
                local nzPos = self:findNonzero(Arow[pos], col)
                -- skip non-zero if it does not yield requested bounds
                if nzPos ~= -1 and not skipNonZero(Arow[pos], Avalue[nzPos]) then
                    storeTriplet(Arow[pos], Avalue[nzPos], Avalue[pos])
                end
                pos = Anext[pos]
            end
        end
    else
        local pos = self.colhead[col]
        while pos ~= -1 do
            -- skip non-zero if it does not yield requested bounds
            if not skipNonZero(Arow[pos], Avalue[pos]) then
                vecPush(nzs, { row = Arow[pos], jval = Avalue[pos], kval = -kHighsInf })
            end
            pos = Anext[pos]
        end
    end

    -- initialise bounds
    local lowerBound = wantLower and -kHighsInf or nil
    local upperBound = wantUpper and kHighsInf or nil
    local worstCaseLowerBound = wantWorstCaseLower and -kHighsInf or nil
    local worstCaseUpperBound = wantWorstCaseUpper and kHighsInf or nil

    -- lambda for actual bound computation
    local function computeBound(triplet, rhs, direction, isLowerBound, isWorstCaseBound)
        local residual
        if (direction > 0 and not isWorstCaseBound) or (direction < 0 and isWorstCaseBound) then
            if isWorstCaseBound then
                residual = impliedRowBounds:getResidualSumLower(triplet.row, col, triplet.jval, boundCol, triplet.kval,
                    boundColValue)
            else
                residual = impliedRowBounds:getResidualSumLowerOrig(triplet.row, col, triplet.jval, boundCol,
                    triplet.kval, boundColValue)
            end
            if residual == -kHighsInf then return copysign(kHighsInf, triplet.jval) end
        else
            if isWorstCaseBound then
                residual = impliedRowBounds:getResidualSumUpper(triplet.row, col, triplet.jval, boundCol, triplet.kval,
                    boundColValue)
            else
                residual = impliedRowBounds:getResidualSumUpperOrig(triplet.row, col, triplet.jval, boundCol,
                    triplet.kval, boundColValue)
            end
            if residual == kHighsInf then return -copysign(kHighsInf, triplet.jval) end
        end
        local bound = cdSubDivDouble(rhs, residual, triplet.jval) -- ((CD(rhs) - residual) / triplet.jval):double()
        -- round bounds on integer columns. implied bounds hold for every
        -- feasible solution, so rounding them with the primal feasibility
        -- tolerance is safe. worst-case bounds are values at which the row is
        -- satisfied for any values of the other columns, and the column may be
        -- fixed to them. moving the column past such a bound by delta can
        -- violate the row by |jval| * delta, so the tolerance is divided by
        -- |jval| to keep the violation within the primal feasibility
        -- tolerance.
        if model.integrality_[col] ~= kContinuous then
            local tol = isWorstCaseBound and primal_feastol / stdmax(1.0, math_abs(triplet.jval)) or primal_feastol
            bound = isLowerBound and math_ceil(bound - tol) or math_floor(bound + tol)
        end
        return bound
    end

    -- lambda for updating tightest bounds
    local function updateBounds(triplet, rhs, direction)
        if direction * rhs == kHighsInf then return end
        if direction * triplet.jval < 0 then
            -- lower bounds
            if wantLower then
                lowerBound = stdmax(lowerBound, computeBound(triplet, rhs, direction, true, false))
            end
            if wantWorstCaseLower and worstCaseLowerBound ~= kHighsInf then
                worstCaseLowerBound = stdmax(worstCaseLowerBound, computeBound(triplet, rhs, direction, true, true))
            end
        else
            -- upper bounds
            if wantUpper then
                upperBound = stdmin(upperBound, computeBound(triplet, rhs, direction, false, false))
            end
            if wantWorstCaseUpper and worstCaseUpperBound ~= -kHighsInf then
                worstCaseUpperBound = stdmin(worstCaseUpperBound, computeBound(triplet, rhs, direction, false, true))
            end
        end
    end

    -- compute bounds
    for i = 0, nzs.n - 1 do
        local triplet = nzs[i]
        -- compute bounds using right-hand side (direction = 1) and left-hand
        -- side (direction = -1)
        updateBounds(triplet, model.row_upper_[triplet.row], 1)
        updateBounds(triplet, model.row_lower_[triplet.row], -1)
    end
    return lowerBound, upperBound, worstCaseLowerBound, worstCaseUpperBound
end

function HPresolve:silentLog()
    return self.mipsolver ~= nil and self.mipsolver.mipdata_.numRestarts > 0
end

function HPresolve:moveCutsToPool(postsolve_stack)
    local mipsolver = self.mipsolver
    if mipsolver == nil then return end
    local model = self.model
    local cutinds = vec()
    local cutvals = vec()
    local numcuts = 0
    local cutRows = postsolve_stack:getCutRows()
    for k = 0, cutRows.n - 1 do
        local i = cutRows[k]
        numcuts = numcuts + 1
        self:storeRow(i)
        vecClear(cutinds)
        vecClear(cutvals)
        local rowpositions = self.rowpositions
        for kk = 0, rowpositions.n - 1 do
            local j = rowpositions[kk]
            vecPush(cutinds, self.Acol[j])
            vecPush(cutvals, self.Avalue[j])
        end

        if mipsolver ~= nil then
            mipsolver.mipdata_:getCutPool():addCut(mipsolver, cutinds, cutvals, cutinds.n, model.row_upper_[i],
                self.rowsizeInteger[i] + self.rowsizeImplInt[i] == self.rowsize[i] and
                self:rowCoefficientsIntegral(i, 1.0), true, false, false)
        end

        self:markRowDeleted(i)
        for kk = 0, rowpositions.n - 1 do self:unlink(rowpositions[kk]) end
    end

    if numcuts == 0 then return end

    -- Compact deleted cut rows. shrinkProblem must not be used here
    -- because it replaces the cutpool with a new empty one, destroying
    -- the cuts that were just added above.
    local oldNumRow = model.num_row_
    local newRowIndex = H.vecNew(oldNumRow, 0)
    local newNumRow = 0
    for i = 0, oldNumRow - 1 do
        if self.rowDeleted[i] then
            newRowIndex[i] = -1
        else
            newRowIndex[i] = newNumRow
            newNumRow = newNumRow + 1
        end
    end
    model.num_row_ = newNumRow

    for i = 0, oldNumRow - 1 do
        if not (newRowIndex[i] == -1 or newRowIndex[i] == i) then
            model.row_lower_[newRowIndex[i]] = model.row_lower_[i]
            model.row_upper_[newRowIndex[i]] = model.row_upper_[i]
        end
    end
    vecResize(model.row_lower_, model.num_row_)
    vecResize(model.row_upper_, model.num_row_)
    vecResize(model.row_names_, model.num_row_, "")

    local Avalue, Arow = self.Avalue, self.Arow
    for i = 0, Avalue.n - 1 do
        if Avalue[i] ~= 0 then Arow[i] = newRowIndex[Arow[i]] end
    end

    mipsolver.mipdata_.implications:reindexRows(model.num_row_, newRowIndex)
end

function HPresolve:run(postsolve_stack)
    local HighsPresolveStatus = H.HighsPresolveStatus
    local HighsModelStatus = H.HighsModelStatus
    local model = self.model
    self.presolve_status_ = HighsPresolveStatus.kNotSet
    self.shrinkProblemEnabled = true
    postsolve_stack.debug_prev_numreductions = 0
    postsolve_stack.debug_prev_col_lower = 0
    postsolve_stack.debug_prev_col_upper = 0
    postsolve_stack.debug_prev_row_lower = 0
    postsolve_stack.debug_prev_row_upper = 0
    -- Presolve should only be called with a model that has a non-empty
    -- constraint matrix unless it has no rows

    local options = self.options
    local function reportReductions()
        if options.presolve ~= H.kHighsOffString and self.reductionLimit < kHighsSize_tInf then
            H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
                "Presolve performed %d of %d permitted reductions\n", postsolve_stack:numReductions(),
                self.reductionLimit)
        end
    end

    -- (the C++ catches exceptions here; the port runs no solver code inside
    -- pcall, so an error is not turned into Result::kException)
    local result = self:presolve(postsolve_stack)
    -- Stop any presolve rule logging that is currently running, check
    -- the presolve rule logging for errors, and analyse it
    self.analysis_:stopPresolveRuleLog()
    self.analysis_:analysePresolveRuleLog(true)
    if result == Result.kPrimalInfeasible then
        self.presolve_status_ = HighsPresolveStatus.kInfeasible
        reportReductions()
        return HighsModelStatus.kInfeasible
    elseif result == Result.kDualInfeasible then
        self.presolve_status_ = HighsPresolveStatus.kUnboundedOrInfeasible
        reportReductions()
        return HighsModelStatus.kUnboundedOrInfeasible
    elseif result == Result.kOutOfMemory then
        self.presolve_status_ = HighsPresolveStatus.kOutOfMemory
        return HighsModelStatus.kMemoryLimit
    elseif result == Result.kException then
        self.presolve_status_ = HighsPresolveStatus.kException
        return HighsModelStatus.kSolveError
    end
    -- Result::kStopped corresponds to reaching the time or reduction
    -- limit, in which case any reductions performed are retained, so
    -- complete presolve as if it had run to completion
    reportReductions()
    self:shrinkProblem(postsolve_stack)

    local mipsolver = self.mipsolver
    if mipsolver ~= nil then
        local mipdata = mipsolver.mipdata_
        mipdata.cliquetable:setMaxEntries(self:numNonzeros())
        mipdata:getDomain():addCutpool(mipdata:getCutPool())
        mipdata:getDomain():addConflictPool(mipdata:getConflictPool())

        if mipdata.numRestarts ~= 0 then self:moveCutsToPool(postsolve_stack) end
    end

    -- Possibly populate the model matrix from the presolve matrix data
    -- structure
    if self:hasPresolveDataStructures() then
        self:toCSC(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)
    end

    if model.num_col_ == 0 then
        -- Reduced to empty
        if mipsolver ~= nil then
            if model.offset_ > mipsolver.mipdata_.upper_limit then
                self.presolve_status_ = HighsPresolveStatus.kInfeasible
                return HighsModelStatus.kInfeasible
            end
            mipsolver.mipdata_.lower_bound = 0
        else
            -- An LP with no columns must have no rows, unless the reduction
            -- limit has been reached. As exposed when studying 2326
            local num_row_ok = model.num_row_ == 0 or postsolve_stack:numReductions() >= self.reductionLimit
            if not num_row_ok then
                self.presolve_status_ = HighsPresolveStatus.kNotPresolved
                return HighsModelStatus.kNotset
            end
        end
        self.presolve_status_ = HighsPresolveStatus.kReducedToEmpty
        -- Make sure that zero row activity from the columnless model is
        -- consistent with the bounds
        return self:zeroRowActivityFeasible() and HighsModelStatus.kOptimal or HighsModelStatus.kInfeasible
    elseif postsolve_stack:numReductions() > 0 then
        -- Reductions performed
        self.presolve_status_ = HighsPresolveStatus.kReduced
        -- (const bool kCheckReducedMatrix = false: the check of the reduced
        -- matrix with assessExtremeValues is never made)
    else
        -- No reductions performed
        self.presolve_status_ = HighsPresolveStatus.kNotReduced
    end

    return HighsModelStatus.kNotset
end

-- Result substitute(substcol, staycol, offset, scale, row = -1)
substituteCol = function(self, substcol, staycol, offset, scale, row)
    if row == nil then row = -1 end
    local model = self.model
    local r = self:updateCliqueTableSubstituteCol(substcol, staycol, offset, scale)
    if r ~= kOk then return r end
    self:markColDeleted(substcol)
    if row ~= -1 then self:removeRow(row) end

    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    -- Preserve explicit integrality, i.e., upgrade implied integral
    -- column if it is substituting an integral column
    if model.integrality_[substcol] == kInteger and model.integrality_[staycol] == kImplicitInteger then
        model.integrality_[staycol] = kInteger
        local pos = self.colhead[staycol]
        while pos ~= -1 do
            local index = Arow[pos]
            self.rowsizeInteger[index] = self.rowsizeInteger[index] + 1
            self.rowsizeImplInt[index] = self.rowsizeImplInt[index] - 1
            pos = Anext[pos]
        end
    end

    -- substitute the column in each row where it occurs
    local coliter = self.colhead[substcol]
    while coliter ~= -1 do
        local colrow = Arow[coliter]
        local colval = Avalue[coliter]
        -- walk to the next position before doing any modifications, because
        -- the current position will be deleted in the loop below
        local colpos = coliter
        coliter = Anext[coliter]
        self:unlink(colpos)

        -- adjust the sides
        -- -HighsCDouble.new(colval) * offset (the same value for both), on pairs
        local dhi, dlo = pairTimesNum(-colval, -zero, offset)
        addToRowLowerPair(self, colrow, dhi, dlo)
        addToRowUpperPair(self, colrow, dhi, dlo)

        self:addToMatrix(colrow, staycol, scale * colval)

        -- check if this is an equation row and it now has a different size
        self:reinsertEquation(colrow)
    end

    -- substitute column in the objective function
    if model.col_cost_[substcol] ~= 0.0 then
        model.offset_ = model.offset_ + model.col_cost_[substcol] * offset

        model.col_cost_[staycol] = model.col_cost_[staycol] + scale * model.col_cost_[substcol]

        if math_abs(model.col_cost_[staycol]) <= self.options.small_matrix_value then model.col_cost_[staycol] = 0.0 end
        model.col_cost_[substcol] = 0.0
    end

    return kOk
end

-- substitute(substcol, staycol, offset, scale [, row]) is the overload of
-- HPresolve.cpp; substitute(row, col, rhs) that of HPresolveAggregator.cpp
function HPresolve:substitute(a, b, c, d, e)
    if d == nil then
        if not self.substituteRowColRhs then H.notPorted("HPresolve::substitute(row, col, rhs)") end
        return self:substituteRowColRhs(a, b, c)
    end
    return substituteCol(self, a, b, c, d, e)
end

function HPresolve:fixColToLower(postsolve_stack, col)
    local model = self.model
    local fixval = model.col_lower_[col]
    if fixval == -kHighsInf then return Result.kDualInfeasible end

    local logging_on = logStart(self, H.kPresolveRuleFixedCol)
    postsolve_stack:fixedColAtLower(col, fixval, model.col_cost_[col], self:getColumnVector(col))
    local result = self:removeFixedCol(col, fixval)
    logStop(self, logging_on, H.kPresolveRuleFixedCol)
    return result
end

function HPresolve:fixColToUpper(postsolve_stack, col)
    local model = self.model
    local fixval = model.col_upper_[col]
    if fixval == kHighsInf then return Result.kDualInfeasible end

    local logging_on = logStart(self, H.kPresolveRuleFixedCol)
    postsolve_stack:fixedColAtUpper(col, fixval, model.col_cost_[col], self:getColumnVector(col))
    local result = self:removeFixedCol(col, fixval)
    logStop(self, logging_on, H.kPresolveRuleFixedCol)
    return result
end

function HPresolve:fixColToZero(postsolve_stack, col)
    local logging_on = logStart(self, H.kPresolveRuleFixedCol)
    postsolve_stack:fixedColAtZero(col, self.model.col_cost_[col], self:getColumnVector(col))
    local result = self:removeFixedCol(col, 0.0)
    logStop(self, logging_on, H.kPresolveRuleFixedCol)
    return result
end

function HPresolve:unlinkRow(row)
    self:storeRow(row)
    local rowpositions = self.rowpositions
    for k = 0, rowpositions.n - 1 do self:unlink(rowpositions[k]) end
end

function HPresolve:removeRow(row)
    -- first mark the row as logically deleted, so that it is not register as
    -- singleton row upon removing its nonzeros
    self:markRowDeleted(row)
    self:unlinkRow(row)
end

-- removeFixedCol(col) and removeFixedCol(col, fixval)
function HPresolve:removeFixedCol(col, fixval)
    if fixval == nil then
        local logging_on = logStart(self, H.kPresolveRuleFixedCol)
        local result = self:removeFixedCol(col, self.model.col_lower_[col])
        logStop(self, logging_on, H.kPresolveRuleFixedCol)
        return result
    end
    local model = self.model
    local r = self:updateCliqueTableFixedCol(col, fixval)
    if r ~= kOk then return r end
    -- mark the column as deleted first so that it is not registered as
    -- singleton column upon removing its non-zeros
    self:markColDeleted(col)

    local Arow, Avalue, Anext = self.Arow, self.Avalue, self.Anext
    local coliter = self.colhead[col]
    while coliter ~= -1 do
        H.tick() -- (the port's yield point)
        local colrow = Arow[coliter]
        local colval = Avalue[coliter]

        local colpos = coliter
        coliter = Anext[coliter]

        -- -HighsCDouble.new(colval) * fixval (the same value for both), on pairs
        local dhi, dlo = pairTimesNum(-colval, -zero, fixval)
        addToRowLowerPair(self, colrow, dhi, dlo)
        addToRowUpperPair(self, colrow, dhi, dlo)

        self:unlink(colpos)

        self:reinsertEquation(colrow)
    end
    model.offset_ = model.offset_ + model.col_cost_[col] * fixval
    model.col_cost_[col] = 0
    return kOk
end

function HPresolve:removeRowSingletons(postsolve_stack)
    local singletonRows = self.singletonRows
    local i = 0
    while i < self.singletonRows.n do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local row = self.singletonRows[i]
        if not (self.rowDeleted[row] or self.rowsize[row] > 1) then
            -- row presolve will delegate to rowSingleton() if the row size is 1
            -- if the singleton row has become empty it will also remove the row
            local r = self:rowPresolve(postsolve_stack, row)
            if r ~= kOk then return r end
        end
        i = i + 1
    end

    vecClear(self.singletonRows)

    return kOk
end

function HPresolve:presolveColSingletons(postsolve_stack)
    local i = 0
    while i < self.singletonColumns.n do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local col = self.singletonColumns[i]
        if not self.colDeleted[col] then
            local r = self:colPresolve(postsolve_stack, col)
            if r ~= kOk then return r end
        end
        i = i + 1
    end
    local singletonColumns = self.singletonColumns
    local k = 0
    for j = 0, singletonColumns.n - 1 do
        local col = singletonColumns[j]
        if not (self.colDeleted[col] or self.colsize[col] > 1) then
            singletonColumns[k] = col
            k = k + 1
        end
    end
    singletonColumns.n = k

    return kOk
end

function HPresolve:presolveChangedRows(postsolve_stack)
    -- changedRows.swap(changedRowIndices)
    local changedRows = self.changedRowIndices
    self.changedRowIndices = vec()
    for k = 0, changedRows.n - 1 do
        if k % 16 == 15 then H.tick() end -- (the port's yield point)
        local row = changedRows[k]
        if not self.rowDeleted[row] then
            local r = self:rowPresolve(postsolve_stack, row)
            if r ~= kOk then return r end
            self.changedRowFlag[row] = self.rowDeleted[row]
        end
    end

    return kOk
end

function HPresolve:presolveChangedCols(postsolve_stack)
    -- changedCols.swap(changedColIndices)
    local changedCols = self.changedColIndices
    self.changedColIndices = vec()
    for k = 0, changedCols.n - 1 do
        if k % 16 == 15 then H.tick() end -- (the port's yield point)
        local col = changedCols[k]
        if not self.colDeleted[col] then
            local r = self:colPresolve(postsolve_stack, col)
            if r ~= kOk then return r end
            self.changedColFlag[col] = self.colDeleted[col]
        end
    end

    return kOk
end

function HPresolve:removeDoubletonEquations(postsolve_stack)
    local equations = self.equations
    -- (positions in the H.StdPairSet stand for the iterators)
    local eq = 0
    local passes = 0 -- (passes since the last yield point)
    while eq < equations:size() do
        passes = passes + 1
        if passes % 16 == 0 then H.tick() end -- (the port's yield point)
        local first, eqrow = equations:get(eq)
        if self.rowsize[eqrow] > 2 then return kOk end
        -- rowPresolve may erase or re-key the entry of eqrow (e.g.
        -- removeFixedCol calls reinsertEquation), so continue from a copy of
        -- its key
        local r = self:rowPresolve(postsolve_stack, eqrow)
        if r ~= kOk then return r end
        -- equations.upper_bound(key): the first pair greater than the key
        eq = self.rowDeleted[eqrow] and 0 or equations:lower_bound(first, eqrow + 0.5)
    end

    return kOk
end

function HPresolve:updateCliqueTableFixedCol(col, val)
    local model = self.model
    local mipsolver = self.mipsolver
    if mipsolver == nil or not mipsolver.mipdata_.cliquesExtracted or model.integrality_[col] == kContinuous or
        (val ~= 0.0 and val ~= 1.0) then
        return kOk
    end
    local impliedFixings = vec()
    if not self.presolveCliqueTable:fixCol(col, val ~= 0, impliedFixings) then return Result.kPrimalInfeasible end

    for i = 0, impliedFixings.n - 1 do
        local fixing = impliedFixings[i]
        if not self.colDeleted[fixing.col] then
            if fixing.val < model.col_lower_[fixing.col] - self.primal_feastol or
                fixing.val > model.col_upper_[fixing.col] + self.primal_feastol then
                return Result.kPrimalInfeasible
            end
            local r = self:changeColBounds(fixing.col, fixing.val, fixing.val)
            if r ~= kOk then return r end
        end
    end
    return kOk
end

function HPresolve:updateCliqueTableSubstituteCol(substCol, stayCol, offset, scale)
    local model = self.model
    local mipsolver = self.mipsolver
    if mipsolver == nil or not mipsolver.mipdata_.cliquesExtracted then return kOk end
    local isBinary = model.integrality_[substCol] ~= kContinuous and model.integrality_[stayCol] ~= kContinuous and
        model.col_lower_[substCol] == 0.0 and model.col_lower_[stayCol] == 0.0 and model.col_upper_[substCol] == 1.0 and
        model.col_upper_[stayCol] == 1.0 and ((offset == 0.0 and scale == 1.0) or (offset == 1.0 and scale == -1.0))

    if not isBinary then return kOk end

    local replacement = H.HighsCliqueTable.CliqueVar.new(stayCol, scale == 1.0 and 1 or 0)
    local impliedFixings = vec()
    if not self.presolveCliqueTable:substituteCol(substCol, replacement, impliedFixings) then
        return Result.kPrimalInfeasible
    end

    for i = 0, impliedFixings.n - 1 do
        local v = impliedFixings[i]
        local col = v.col
        local val = v.val
        if not self.colDeleted[col] then
            if val < model.col_lower_[col] - self.primal_feastol or val > model.col_upper_[col] + self.primal_feastol then
                return Result.kPrimalInfeasible
            end
            local r = self:changeColBounds(col, val, val)
            if r ~= kOk then return r end
        end
    end
    return kOk
end

function HPresolve:zeroRowActivityFeasible()
    -- Check that zero row activity is feasible - called when reduced model
    -- has no columns to assess whether the HighsModelStatus returned is
    -- kOptimal or kInfeasible (as was required for 2326)
    local model = self.model
    for iRow = 0, model.num_row_ - 1 do
        if model.row_lower_[iRow] > self.primal_feastol or model.row_upper_[iRow] < -self.primal_feastol then
            return false
        end
    end
    return true
end

function HPresolve:debugGetCheckCol()
    local check_col_name = "" -- c37";
    local check_col = -1
    if check_col_name == "" then return check_col end
    local model = self.model
    if model.col_names_.n > 0 then
        if model.col_hash_:size() ~= model.num_col_ then model.col_hash_:form(model.col_names_) end
        local search = model.col_hash_.name2index[check_col_name]
        if search ~= nil then check_col = search end
    end
    return check_col
end

function HPresolve:debugGetCheckRow()
    local check_row_name = "" --"row_ekk_119";
    local check_row = -1
    if check_row_name == "" then return check_row end
    local model = self.model
    if model.row_names_.n > 0 then
        if model.row_hash_:size() ~= model.num_row_ then model.row_hash_:form(model.row_names_) end
        local search = model.row_hash_.name2index[check_row_name]
        if search ~= nil then check_row = search end
    end
    return check_row
end

-- #ifndef NDEBUG: prints the row; the port has no output
function HPresolve:debugPrintRow(postsolve_stack, row) end
