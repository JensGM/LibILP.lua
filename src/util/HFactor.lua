-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HFactor.h, HFactor.cpp, HFactorConst.h, HFactorRefactor.cpp,
-- HFactorExtend.cpp, HFactorUtils.cpp and HFactorDebug.{h,cpp}, HiGHS 1.16.0. MIT licence.
--
-- Basis matrix factorization, update and solves for HiGHS
--
-- Class for the following
--
-- Basis matrix factorization PBQ=LU
--
-- Update according to B'=B+(a_q-Be_p)e_p^T
--
-- Solves Bx=b (FTRAN) and B^Tx=b (BTRAN)
--
-- HFactor is initialised using HFactor:setup, which keeps the tables of the constraint matrix
-- starts, indices, values and basic column indices (where the C++ keeps pointers).
--
-- Forming PBQ=LU (INVERT) is performed using HFactor:build
--
-- Solving Bx=b (FTRAN) is performed using HFactor:ftranCall
--
-- Solving B^Tx=b (BTRAN) is performed using HFactor:btranCall
--
-- Updating the invertible representation of the basis matrix according to
-- B'=B+(a_q-Be_p)e_p^T is performed by HFactor:update. UPDATE requires vectors B^{-1}a_q and
-- B^{-T}e_q, together with the index of the pivotal row.
--
-- HFactor assumes that the basic column indices are kept up-to-date externally as basis changes
-- take place. INVERT permutes the basic column indices, since these define the order of the
-- solution values after FTRAN, and the assumed order of the RHS before BTRAN
--
-- How the port carries the C++ over:
--
--   * `local factor = H.HFactor.new()`. Members keep their names (factor.num_row, factor.basic_index,
--     factor.refactor_info_, factor.l_start, ...). What is private in C++ is not hidden here:
--     HSimplexNla is a friend of the class and sets factor.basic_index itself.
--   * Pointers into the caller's data (a_start, a_index, a_value, basic_index) are the caller's
--     tables. build() permutes basic_index in place.
--   * Overloads are told apart by their first argument, see setup, setupGeneral, setupMatrix,
--     ftranCall and btranCall.
--   * update(aq, ep, iRow, hint): `HighsInt* iRow` is the row as a number (or the vector of rows
--     when aq.next links several updates); `HighsInt* hint` is in and out, so it is passed and
--     returned: hint = factor:update(aq, ep, iRow, hint).
--   * The arguments for logging and timing (log_options, factor_timer_clock_pointer) keep their
--     places in the argument lists and are ignored: the port has no output and no timers. The
--     reports (reportLu, reportAsm, ...) and the functions of HFactorDebug.cpp, which only log,
--     do nothing.
--   * assert() is not carried over: HiGHS is built with NDEBUG, and three of its asserts forbid
--     the update methods other than Forrest-Tomlin, which the code nevertheless implements.
--   * setTimeLimit: buildKernel reads a HighsTimer to leave before the limit. If H.HighsTimer is
--     there (new(), start(), read()), it is used as in HiGHS; without it no time limit is enforced.
--   * buildKernel calls H.tick() every 100 pivots, where HiGHS looks at its clock, so that a
--     long INVERT lets the game breathe. Its result is ignored: cancelling is the caller's to see.
--   * The constants of HFactorConst.h are set on H here. RefactorInfo (declared in HStruct.h) gets
--     its clear(), which HFactorRefactor.cpp defines; if lp_data/HStruct.lua is not loaded, the
--     struct itself is made here too.
--   * Two places read something else than the C++ does, with the same result: updateMPF (the end
--     of a column of U) and rebuild (a recorded pivot that is not in its column); see there.
--
-- What is checked against HiGHS itself, see tests/ported/TestFactorDirect.lua: the order of the
-- basic variables after INVERT (also for singular, incomplete and over-complete bases), FTRAN and
-- BTRAN results, Forrest-Tomlin updates and the synthetic ticks come out exactly as in HiGHS.
local H = LibILP.highs

local HVector = H.HVector
local vec, vecResize, vecAssign, vecPush, vecClear, vecCopy =
    H.vec, H.vecResize, H.vecAssign, H.vecPush, H.vecClear, H.vecCopy
local abs, floor = math.abs, math.floor
local max, min = math.max, math.min
local stdmax, stdmin = H.stdmax, H.stdmin

-- lp_data/HConst.h (the fallbacks are HiGHS's values, for when that file is not loaded yet)
local kHighsInf = H.kHighsInf or math.huge
local kHighsTiny = H.kHighsTiny or 1e-14
local kHighsZero = H.kHighsZero or 1e-50
-- Hand-tuned (tests/bench/tuning-factor.md): in the solves, abs(x) < kHighsTiny is written
-- x < kHighsTiny and x > kMinusHighsTiny, and abs(x) > kHighsTiny is written
-- x > kHighsTiny or x < kMinusHighsTiny: the same answer for every x (for a NaN both are false
-- under IEEE comparisons and both true in the game's), without the call of math.abs.
local kMinusHighsTiny = -kHighsTiny
local kRunningAverageMultiplier = H.kRunningAverageMultiplier or 0.05
local kHighsDebugLevelMin = H.kHighsDebugLevelMin or 0
local kPivotIllegal = H.kPivotIllegal or -1
local kPivotLogical = H.kPivotLogical or 0
local kPivotUnit = H.kPivotUnit or 1
local kPivotRowSingleton = H.kPivotRowSingleton or 2
local kPivotColSingleton = H.kPivotColSingleton or 3
local kPivotMarkowitz = H.kPivotMarkowitz or 4

--
-- util/HFactorConst.h: constants for basis matrix factorization, update and solves
--

-- enum UPDATE_METHOD. It is not an enum class, so HiGHS writes its enumerators bare: they are
-- both free constants of H and fields of H.UPDATE_METHOD.
local kUpdateMethodFt = 1
local kUpdateMethodPf = 2
local kUpdateMethodMpf = 3
local kUpdateMethodApf = 4
H.UPDATE_METHOD = {
    kUpdateMethodFt = kUpdateMethodFt,
    kUpdateMethodPf = kUpdateMethodPf,
    kUpdateMethodMpf = kUpdateMethodMpf,
    kUpdateMethodApf = kUpdateMethodApf,
}
H.kUpdateMethodFt = kUpdateMethodFt
H.kUpdateMethodPf = kUpdateMethodPf
H.kUpdateMethodMpf = kUpdateMethodMpf
H.kUpdateMethodApf = kUpdateMethodApf

-- Limits and default value of pivoting threshold
local kMinPivotThreshold = 8e-4
local kDefaultPivotThreshold = 0.1
local kPivotThresholdChangeFactor = 5.0
local kMaxPivotThreshold = 0.5
H.kMinPivotThreshold = kMinPivotThreshold
H.kDefaultPivotThreshold = kDefaultPivotThreshold
H.kPivotThresholdChangeFactor = kPivotThresholdChangeFactor
H.kMaxPivotThreshold = kMaxPivotThreshold

-- Limits and default value of minimum absolute pivot
local kMinPivotTolerance = 0
local kDefaultPivotTolerance = 1e-10
local kMaxPivotTolerance = 1.0
H.kMinPivotTolerance = kMinPivotTolerance
H.kDefaultPivotTolerance = kDefaultPivotTolerance
H.kMaxPivotTolerance = kMaxPivotTolerance

-- Necessary thresholds for expected density to trigger
-- hyper-sparse TRANs,
local kHyperFtranL = 0.15
local kHyperFtranU = 0.10
local kHyperBtranL = 0.10
local kHyperBtranU = 0.15
H.kHyperFtranL = kHyperFtranL
H.kHyperFtranU = kHyperFtranU
H.kHyperBtranL = kHyperBtranL
H.kHyperBtranU = kHyperBtranU

-- Necessary threshold for RHS density to trigger hyper-sparse TRANs,
local kHyperCancel = 0.05
H.kHyperCancel = kHyperCancel

-- Threshold for result density for it to be considered as
-- hyper-sparse - only for reporting
H.kHyperResult = 0.10

-- Parameters for reinversion on synthetic clock
H.kMultiBuildSyntheticTickMu = 1.0
H.kNumericalTroubleTolerance = 1e-7
H.kMultiNumericalTroubleTolerance = 1e-7

H.kSyntheticTickReinversionMinUpdateCount = 50
H.kMultiSyntheticTickReinversionMinUpdateCount = H.kSyntheticTickReinversionMinUpdateCount

-- Constants defining the space available for dimension-related
-- identifiers like starts, and multipliers (of
-- basis_matrix_limit_size, the basis matrix limit size) for
-- fill-related identifiers like indices/values in Markowitz, and
-- update.
local kMCExtraEntriesMultiplier = 2
local kMRExtraEntriesMultiplier = 2
H.kMCExtraEntriesMultiplier = kMCExtraEntriesMultiplier
H.kMRExtraEntriesMultiplier = kMRExtraEntriesMultiplier
H.kLFactorExtraEntriesMultiplier = 3
H.kUFactorExtraVectors = 1000
H.kUFactorExtraEntriesMultiplier = 3
H.kPFFPivotEntries = 1000
H.kPFVectors = 2000
H.kPFEntriesMultiplier = 4
H.kNewLRRowsExtraNz = 100

-- enum ReportLuOption (not an enum class either)
local kReportLuJustL = 1
local kReportLuJustU = 2
local kReportLuBoth = 3
H.ReportLuOption = { kReportLuJustL = kReportLuJustL, kReportLuJustU = kReportLuJustU, kReportLuBoth = kReportLuBoth }
H.kReportLuJustL = kReportLuJustL
H.kReportLuJustU = kReportLuJustU
H.kReportLuBoth = kReportLuBoth

--
-- util/HFactor.h
--

local kBuildKernelReturnTimeout = -1
H.kBuildKernelReturnTimeout = kBuildKernelReturnTimeout

-- std::vector's copy assignment (to = from), into the table that is there
local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    to.n = n
    return to
end

-- RefactorInfo is declared in lp_data/HStruct.h, and its clear() is defined in
-- HFactorRefactor.cpp. If the port of HStruct.h has made the struct already, clear() is added to
-- it; otherwise it is made here, with HiGHS's fields.
local RefactorInfo = H.RefactorInfo or {}
H.RefactorInfo = RefactorInfo
if RefactorInfo.__index == nil then RefactorInfo.__index = RefactorInfo end
if not RefactorInfo.new then
    function RefactorInfo.new()
        return setmetatable({
            use = false,
            pivot_row = vec(),
            pivot_var = vec(),
            pivot_type = vec(),
            build_synthetic_tick = 0,
        }, RefactorInfo)
    end
end

function RefactorInfo:clear()
    self.use = false
    self.build_synthetic_tick = 0.0
    vecClear(self.pivot_var)
    vecClear(self.pivot_row)
    vecClear(self.pivot_type)
end
-- Called as a function below, so that it also works on a struct made without a metatable
local refactorInfoClear = RefactorInfo.clear

local invertible_representation_fields = {
    -- Factor L
    "l_pivot_index", "l_pivot_lookup", "l_start", "l_index", "l_value", "lr_start", "lr_index", "lr_value",
    -- Factor U
    "u_pivot_lookup", "u_pivot_index", "u_pivot_value",
    "u_start", "u_last_p", "u_index", "u_value",
    "ur_start", "ur_lastp", "ur_space", "ur_index", "ur_value",
    "pf_start", "pf_index", "pf_value", "pf_pivot_index", "pf_pivot_value",
}

local InvertibleRepresentation = {}
InvertibleRepresentation.__index = InvertibleRepresentation
H.InvertibleRepresentation = InvertibleRepresentation

function InvertibleRepresentation.new()
    local invert = setmetatable({}, InvertibleRepresentation)
    for at = 1, #invertible_representation_fields do invert[invertible_representation_fields[at]] = vec() end
    return invert
end

function InvertibleRepresentation:clear()
    for at = 1, #invertible_representation_fields do vecClear(self[invertible_representation_fields[at]]) end
end

local HFactor = {}
HFactor.__index = HFactor
H.HFactor = HFactor

function HFactor.new()
    return setmetatable({
        -- Wall clock time for INVERT
        build_realTick = 0.0,
        -- The synthetic clock for INVERT
        build_synthetic_tick = 0.0,

        -- Rank deficiency information

        -- Degree of rank deficiency in B
        rank_deficiency = 0,
        -- Rows not pivoted on
        row_with_no_pivot = vec(),
        -- (Basis matrix) columns not pivoted on
        col_with_no_pivot = vec(),
        -- Variables not pivoted on
        var_with_no_pivot = vec(),

        -- Information required to perform refactorization of the current
        -- basis
        refactor_info_ = RefactorInfo.new(),

        -- Properties of data held in HFactor.h
        basis_matrix_num_el = 0,
        invert_num_el = 0,
        kernel_dim = 0,
        kernel_num_el = 0,
        num_active_nz_ = 0,
        min_time_bound_ = 0,
        max_time_bound_ = 0,

        -- Problem size, coefficient matrix and update method
        num_row = 0,
        num_col = 0,
        num_basic = 0,
        inv_num_row = 0, -- 1.0/num_row

        a_matrix_valid = false,
        a_start = nil,
        a_index = nil,
        a_value = nil,
        basic_index = nil,
        pivot_threshold = 0.0,
        pivot_tolerance = 0.0,
        highs_debug_level = 0,
        time_limit_ = 0.0,

        use_original_HFactor_logic = false,
        debug_report_ = false,
        basis_matrix_limit_size = 0,
        update_method = 0,

        -- Internal timing
        build_timer_ = nil,

        -- Working buffer
        nwork = 0,
        iwork = vec(),
        dwork = vec(),

        -- Basis matrix
        b_var = vec(), -- Temp
        b_start = vec(),
        b_index = vec(),
        b_value = vec(),

        -- Permutation
        permute = vec(),

        -- Kernel matrix
        mc_var = vec(), -- Temp
        mc_start = vec(),
        mc_count_a = vec(),
        mc_count_n = vec(),
        mc_space = vec(),
        mc_index = vec(),
        mc_value = vec(),
        mc_min_pivot = vec(),

        -- Row wise kernel matrix
        mr_start = vec(),
        mr_count = vec(),
        mr_space = vec(),
        mr_count_before = vec(),
        mr_index = vec(),

        -- Kernel column buffer
        mwz_column_index = vec(),
        mwz_column_mark = vec(),
        mwz_column_array = vec(),

        -- Count link list
        col_link_first = vec(),
        col_link_next = vec(),
        col_link_last = vec(),

        row_link_first = vec(),
        row_link_next = vec(),
        row_link_last = vec(),

        -- Factor L
        l_pivot_lookup = vec(),
        l_pivot_index = vec(),

        l_start = vec(),
        l_index = vec(),
        l_value = vec(),
        lr_start = vec(),
        lr_index = vec(),
        lr_value = vec(),

        -- Factor U
        u_pivot_lookup = vec(),
        u_pivot_index = vec(),
        u_pivot_value = vec(),

        u_merit_x = 0, -- Only in PF and MPF
        u_total_x = 0, -- Only in PF and MPF
        u_start = vec(),
        u_last_p = vec(),
        u_index = vec(),
        u_value = vec(),
        ur_start = vec(),
        ur_lastp = vec(),
        ur_space = vec(),
        ur_index = vec(),
        ur_value = vec(),

        -- Update buffer
        pf_pivot_value = vec(),
        pf_pivot_index = vec(),
        pf_start = vec(),
        pf_index = vec(),
        pf_value = vec(),

        rhs_ = HVector.new(),
    }, HFactor)
end

-- Gets basic_index since it is private
function HFactor:getBaseIndex() return self.basic_index end

-- Gets a_start since it is private
function HFactor:getAstart() return self.a_start end

-- Gets a_index since it is private
function HFactor:getAindex() return self.a_index end

-- Gets a_value since it is private
function HFactor:getAvalue() return self.a_value end

function HFactor:setDebugReport(debug_report) self.debug_report_ = debug_report end

--
-- Local in-line functions
--

local function colInsert(self, iCol, iRow, value)
    local mc_count_a = self.mc_count_a
    local iput = self.mc_start[iCol] + mc_count_a[iCol]
    mc_count_a[iCol] = mc_count_a[iCol] + 1
    self.mc_index[iput] = iRow
    self.mc_value[iput] = value
end

local function colStoreN(self, iCol, iRow, value)
    local mc_count_n = self.mc_count_n
    mc_count_n[iCol] = mc_count_n[iCol] + 1
    local iput = self.mc_start[iCol] + self.mc_space[iCol] - mc_count_n[iCol]
    self.mc_index[iput] = iRow
    self.mc_value[iput] = value
end

local function colFixMax(self, iCol)
    local mc_value = self.mc_value
    local max_value = 0
    local start = self.mc_start[iCol]
    for k = start, start + self.mc_count_a[iCol] - 1 do
        local value = abs(mc_value[k])
        if max_value < value then max_value = value end
    end
    -- Record the minimum value for an acceptable pivot in this
    -- column. Note that it can't just be max_value * pivot_threshold,
    -- since this may be less than pivot_tolerance
    -- (kDefaultPivotTolerance = 1e-10), possibly allowing a pivot
    -- less than pivot_tolerance to be chosen rather than larger
    -- values that satisfy the tolerance.
    --
    -- Exposed by #3352 when the two entries in the pivotal column
    -- were -8.1e-11 and -1.6e-10. With mc_min_pivot[iCol] = 1.6e-11,
    -- -8.1e-11 was chosen as a pivot. However, it satisfies 8.1e-11 =
    -- abs_pivot_value < pivot_tolerance so the singular pivot is
    -- deferred.
    --
    -- When singularity is detected, zeroCol is used to zero the
    -- pivotal column, on the assumption that all entries are less
    -- than the pivot (otherwise a larger pivot should have been
    -- chosen). This triggers the original assert(abs_value <
    -- pivot_tolerance), when abs_value = 1.6e-10. This is actually
    -- conservative, since singularity should only be triggered if
    -- there is no entry in the pivotal column >= pivot_tolerance, so
    -- every pivotal column entry should be less than or equal to
    -- abs_pivot_value.
    self.mc_min_pivot[iCol] = stdmax(max_value * self.pivot_threshold, self.pivot_tolerance)
end

local function colDelete(self, iCol, iRow)
    local mc_index, mc_value, mc_count_a = self.mc_index, self.mc_value, self.mc_count_a
    local idel = self.mc_start[iCol]
    mc_count_a[iCol] = mc_count_a[iCol] - 1
    local imov = idel + mc_count_a[iCol]
    while mc_index[idel] ~= iRow do idel = idel + 1 end
    local pivot_multiplier = mc_value[idel]
    mc_index[idel] = mc_index[imov]
    mc_value[idel] = mc_value[imov]
    return pivot_multiplier
end

local function rowInsert(self, iCol, iRow)
    local mr_count = self.mr_count
    local iput = self.mr_start[iRow] + mr_count[iRow]
    mr_count[iRow] = mr_count[iRow] + 1
    self.mr_index[iput] = iCol
end

local function rowDelete(self, iCol, iRow)
    local mr_index, mr_count = self.mr_index, self.mr_count
    local idel = self.mr_start[iRow]
    mr_count[iRow] = mr_count[iRow] - 1
    local imov = idel + mr_count[iRow]
    while mr_index[idel] ~= iCol do idel = idel + 1 end
    mr_index[idel] = mr_index[imov]
end

local function clinkAdd(self, index, count)
    local col_link_first, col_link_last = self.col_link_first, self.col_link_last
    local mover = col_link_first[count]
    col_link_last[index] = -2 - count
    self.col_link_next[index] = mover
    col_link_first[count] = index
    if mover >= 0 then col_link_last[mover] = index end
end

local function clinkDel(self, index)
    local col_link_next, col_link_last = self.col_link_next, self.col_link_last
    local xlast = col_link_last[index]
    local xnext = col_link_next[index]
    if xlast >= 0 then
        col_link_next[xlast] = xnext
    else
        self.col_link_first[-xlast - 2] = xnext
    end
    if xnext >= 0 then col_link_last[xnext] = xlast end
end

local function rlinkAdd(self, index, count)
    local row_link_first, row_link_last = self.row_link_first, self.row_link_last
    local mover = row_link_first[count]
    row_link_last[index] = -2 - count
    self.row_link_next[index] = mover
    row_link_first[count] = index
    if mover >= 0 then row_link_last[mover] = index end
end

local function rlinkDel(self, index)
    local row_link_next, row_link_last = self.row_link_next, self.row_link_last
    local xlast = row_link_last[index]
    local xnext = row_link_next[index]
    if xlast >= 0 then
        row_link_next[xlast] = xnext
    else
        self.row_link_first[-xlast - 2] = xnext
    end
    if xnext >= 0 then row_link_last[xnext] = xlast end
end

HFactor.colInsert = colInsert
HFactor.colStoreN = colStoreN
HFactor.colFixMax = colFixMax
HFactor.colDelete = colDelete
HFactor.rowInsert = rowInsert
HFactor.rowDelete = rowDelete
HFactor.clinkAdd = clinkAdd
HFactor.clinkDel = clinkDel
HFactor.rlinkAdd = rlinkAdd
HFactor.rlinkDel = rlinkDel

--
-- util/HFactor.cpp
--

-- rhs_count is in and out in the C++ (a pointer): here it is passed and returned.
local function solveMatrixT(X_Start, x_end, y_start, y_end, t_index, t_value, t_pivot, rhs_count, rhs_index,
                            rhs_array)
    -- Collect by X
    local pivot_multiplier = 0
    for k = X_Start, x_end - 1 do
        pivot_multiplier = pivot_multiplier + t_value[k] * rhs_array[t_index[k]]
    end

    -- Scatter by Y
    if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
        local work_count = rhs_count

        pivot_multiplier = pivot_multiplier / t_pivot
        for k = y_start, y_end - 1 do
            local index = t_index[k]
            local value0 = rhs_array[index]
            local value1 = value0 - pivot_multiplier * t_value[k]
            if value0 == 0 then
                rhs_index[work_count] = index
                work_count = work_count + 1
            end
            rhs_array[index] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
        end

        rhs_count = work_count
    end
    return rhs_count
end

-- h_end is a pointer into an array in the C++ (&l_start[1] for L): here it is the array and the
-- offset, so that the end of entry i is h_end[i + h_end_offset]. h_pivot_value is nil where the
-- C++ passes a null pointer (for L, whose pivots are 1).
local function solveHyper(h_size, h_lookup, h_pivot_index, h_pivot_value, h_start, h_end, h_end_offset, h_index,
                          h_value, rhs)
    local rhs_count = rhs.count
    local rhs_index = rhs.index
    local rhs_array = rhs.array
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loops)

    -- Take count

    -- Build list
    local list_mark = rhs.cwork
    local list_index = rhs.iwork
    local list_stack = rhs.iwork -- &rhs->iwork[h_size]: entry i of the stack is list_stack[h_size + i]
    local list_count = 0

    local count_pivot = 0
    local count_entry = 0

    for i = 0, rhs_count - 1 do
        -- Skip touched index
        local i_trans = h_lookup[rhs_index[i]] -- XXX: this contains a bug iTran
        if not list_mark[i_trans] then -- XXX bug here
            local Hi = i_trans -- H matrix pivot index
            local Hk = h_start[Hi] -- H matrix non zero position
            local n_stack = -1 -- Usage of the stack (-1 not used)

            list_mark[Hi] = true -- Mark this as touched

            while true do
                if Hk < h_end[Hi + h_end_offset] then
                    local Hi_sub = h_lookup[h_index[Hk]]
                    Hk = Hk + 1
                    if not list_mark[Hi_sub] then -- Go to a child
                        list_mark[Hi_sub] = true -- Mark as touched
                        n_stack = n_stack + 1
                        list_stack[h_size + n_stack] = Hi -- Store current into stack
                        n_stack = n_stack + 1
                        list_stack[h_size + n_stack] = Hk
                        Hi = Hi_sub -- Replace current with child
                        Hk = h_start[Hi]
                        if Hi >= h_size then
                            count_pivot = count_pivot + 1
                            count_entry = count_entry + h_end[Hi + h_end_offset] - h_start[Hi]
                        end
                    end
                else
                    list_index[list_count] = Hi
                    list_count = list_count + 1
                    if n_stack == -1 then -- Quit on empty stack
                        break
                    end
                    Hk = list_stack[h_size + n_stack] -- Back to last in stack
                    n_stack = n_stack - 1
                    Hi = list_stack[h_size + n_stack]
                    n_stack = n_stack - 1
                end
            end
        end
    end

    rhs.synthetic_tick = rhs.synthetic_tick + count_pivot * 20 + count_entry * 10

    -- Solve with list
    if h_pivot_value == nil then
        rhs_count = 0
        for iList = list_count - 1, 0, -1 do
            local i = list_index[iList]
            list_mark[i] = false
            local pivotRow = h_pivot_index[i]
            local pivot_multiplier = rhs_array[pivotRow]
            if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
                rhs_index[rhs_count] = pivotRow
                rhs_count = rhs_count + 1
                local start = h_start[i]
                local end_ = h_end[i + h_end_offset]
                for k = start, end_ - 1 do
                    local iRow = h_index[k]
                    rhs_array[iRow] = rhs_array[iRow] - pivot_multiplier * h_value[k]
                end
            else
                rhs_array[pivotRow] = 0
            end
        end
        rhs.count = rhs_count
    else
        rhs_count = 0
        for iList = list_count - 1, 0, -1 do
            local i = list_index[iList]
            list_mark[i] = false
            local pivotRow = h_pivot_index[i]
            local pivot_multiplier = rhs_array[pivotRow]
            if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
                pivot_multiplier = pivot_multiplier / h_pivot_value[i]
                rhs_array[pivotRow] = pivot_multiplier
                rhs_index[rhs_count] = pivotRow
                rhs_count = rhs_count + 1
                local start = h_start[i]
                local end_ = h_end[i + h_end_offset]
                for k = start, end_ - 1 do
                    local iRow = h_index[k]
                    rhs_array[iRow] = rhs_array[iRow] - pivot_multiplier * h_value[k]
                end
            else
                rhs_array[pivotRow] = 0
            end
        end
        rhs.count = rhs_count
    end
end

-- Copy problem size and pointers of constraint matrix, and set
-- up space for INVERT
--
-- Copy problem size and pointers to coefficient matrix, allocate
-- working buffer for INVERT, allocate space for basis matrix, L, U
-- factor and Update buffer, allocated space for Markowitz matrices,
-- count-link-list, L factor and U factor
--
-- The two overloads, told apart by the first argument (a matrix, or the number of columns):
--
--   setup(a_matrix, basic_index, pivot_threshold = kDefaultPivotThreshold,
--         pivot_tolerance = kDefaultPivotTolerance, highs_debug_level = kHighsDebugLevelMin,
--         log_options = nil)
--   setup(num_col, num_row, a_start, a_index, a_value, basic_index,
--         pivot_threshold = kDefaultPivotThreshold, pivot_tolerance = kDefaultPivotTolerance,
--         highs_debug_level = kHighsDebugLevelMin, log_options = nil,
--         use_original_HFactor_logic = true, update_method = kUpdateMethodFt)
function HFactor:setup(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12)
    if type(a1) == "number" then
        local num_col_, num_row_, a_start_, a_index_, a_value_, basic_index_ = a1, a2, a3, a4, a5, a6
        local pivot_threshold_, pivot_tolerance_, highs_debug_level_, log_options_ = a7, a8, a9, a10
        local use_original_HFactor_logic_, update_method_ = a11, a12
        self:setupGeneral(num_col_, num_row_, num_row_, a_start_, a_index_, a_value_, basic_index_,
            pivot_threshold_, pivot_tolerance_, highs_debug_level_, log_options_, use_original_HFactor_logic_,
            update_method_)
        return
    end
    local a_matrix, basic_index = a1, a2
    local pivot_threshold, pivot_tolerance, highs_debug_level, log_options = a3, a4, a5, a6
    local basic_index_size = basic_index.n
    -- Nothing to do if basic index has no entries, and mustn't try to
    -- pass the pointer to entry 0 of a vector of size 0.
    if basic_index_size <= 0 then return end
    self:setupGeneral(a_matrix, basic_index_size, basic_index, pivot_threshold, pivot_tolerance, highs_debug_level,
        log_options)
end

-- The two overloads, told apart by the first argument (a matrix, or the number of columns):
--
--   setupGeneral(a_matrix, num_basic, basic_index, pivot_threshold = kDefaultPivotThreshold,
--                pivot_tolerance = kDefaultPivotTolerance, highs_debug_level = kHighsDebugLevelMin,
--                log_options = nil)
--   setupGeneral(num_col, num_row, num_basic, a_start, a_index, a_value, basic_index,
--                pivot_threshold = kDefaultPivotThreshold, pivot_tolerance = kDefaultPivotTolerance,
--                highs_debug_level = kHighsDebugLevelMin, log_options = nil,
--                use_original_HFactor_logic = true, update_method = kUpdateMethodFt)
function HFactor:setupGeneral(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13)
    if type(a1) ~= "number" then
        local a_matrix, num_basic, basic_index = a1, a2, a3
        local pivot_threshold, pivot_tolerance, highs_debug_level, log_options = a4, a5, a6, a7
        self:setupGeneral(a_matrix.num_col_, a_matrix.num_row_, num_basic, a_matrix.start_, a_matrix.index_,
            a_matrix.value_, basic_index, pivot_threshold, pivot_tolerance, highs_debug_level, log_options, true,
            kUpdateMethodFt)
        return
    end
    local num_col_, num_row_, num_basic_, a_start_, a_index_, a_value_, basic_index_ = a1, a2, a3, a4, a5, a6, a7
    local pivot_threshold_, pivot_tolerance_, highs_debug_level_ = a8, a9, a10
    local use_original_HFactor_logic_, update_method_ = a12, a13
    if pivot_threshold_ == nil then pivot_threshold_ = kDefaultPivotThreshold end
    if pivot_tolerance_ == nil then pivot_tolerance_ = kDefaultPivotTolerance end
    if highs_debug_level_ == nil then highs_debug_level_ = kHighsDebugLevelMin end
    if use_original_HFactor_logic_ == nil then use_original_HFactor_logic_ = true end
    if update_method_ == nil then update_method_ = kUpdateMethodFt end

    -- Copy Problem size and (pointer to) coefficient matrix
    local num_row = num_row_
    local num_col = num_col_
    local num_basic = num_basic_
    self.num_row = num_row
    self.num_col = num_col
    self.num_basic = num_basic
    self.inv_num_row = 1.0 / num_row
    self.a_matrix_valid = true
    local a_start = a_start_
    self.a_start = a_start_
    self.a_index = a_index_
    self.a_value = a_value_
    self.basic_index = basic_index_
    self.pivot_threshold = stdmax(kMinPivotThreshold, stdmin(pivot_threshold_, kMaxPivotThreshold))
    self.pivot_tolerance = stdmax(kMinPivotTolerance, stdmin(pivot_tolerance_, kMaxPivotTolerance))
    self.highs_debug_level = highs_debug_level_
    self.time_limit_ = kHighsInf
    -- (HiGHS takes a copy of the log options here)

    self.use_original_HFactor_logic = use_original_HFactor_logic_
    self.update_method = update_method_

    -- Allocate for working buffer
    local iwork = self.iwork
    vecAssign(self.dwork, num_row, 0)

    -- Find Basis matrix limit size
    local basis_matrix_limit_size = 0

    vecAssign(iwork, num_row + 1, 0)
    for i = 0, num_col - 1 do
        local count = a_start[i + 1] - a_start[i]
        iwork[count] = iwork[count] + 1
    end
    local b_max_dim = max(num_row, num_basic)
    do
        local i, counted = num_row, 0
        while i >= 0 and counted < b_max_dim do
            basis_matrix_limit_size = basis_matrix_limit_size + i * iwork[i]
            counted = counted + iwork[i]
            i = i - 1
        end
    end
    basis_matrix_limit_size = basis_matrix_limit_size + b_max_dim
    self.basis_matrix_limit_size = basis_matrix_limit_size

    -- Allocate space for basis matrix, L, U factor and Update buffer
    vecResize(self.b_var, b_max_dim)
    vecResize(self.b_start, b_max_dim + 1, 0)
    vecResize(self.b_index, basis_matrix_limit_size)
    vecResize(self.b_value, basis_matrix_limit_size)

    -- Allocate space for pivot records
    local permute_max_dim = max(num_row, num_basic)
    vecResize(self.permute, permute_max_dim)

    -- Allocate space for Markowitz matrices
    local mc_dim = num_basic
    vecResize(self.mc_var, mc_dim)
    vecResize(self.mc_start, mc_dim)
    vecResize(self.mc_count_a, mc_dim)
    vecResize(self.mc_count_n, mc_dim)
    vecResize(self.mc_space, mc_dim)
    vecResize(self.mc_min_pivot, mc_dim)
    vecResize(self.mc_index, basis_matrix_limit_size * kMCExtraEntriesMultiplier)
    vecResize(self.mc_value, basis_matrix_limit_size * kMCExtraEntriesMultiplier)

    vecResize(self.mr_start, num_row)
    vecResize(self.mr_count, num_row)
    vecResize(self.mr_space, num_row)
    vecResize(self.mr_count_before, num_row)
    vecResize(self.mr_index, basis_matrix_limit_size * kMRExtraEntriesMultiplier)

    vecAssign(self.mwz_column_mark, num_row, false)
    vecResize(self.mwz_column_index, num_row)
    vecAssign(self.mwz_column_array, num_row, 0)

    -- Allocate space for count-link-list
    local col_link_max_count = num_row
    local col_link_dim = num_basic
    vecAssign(self.col_link_first, col_link_max_count + 1, -1)
    vecResize(self.col_link_next, col_link_dim)
    vecResize(self.col_link_last, col_link_dim)

    local row_link_max_count = num_basic
    local row_link_dim = num_row
    -- Strictly not necessary, but nice if it's the right size
    vecResize(self.row_link_first, row_link_max_count + 1)
    vecAssign(self.row_link_first, row_link_max_count + 1, -1)
    vecResize(self.row_link_next, row_link_dim)
    vecResize(self.row_link_last, row_link_dim)

    -- Allocate space for L factor
    vecResize(self.l_pivot_lookup, num_row)
    -- (the rest of L, U and the update buffer is reserved in HiGHS: nothing to do for a table)

    -- Allocate space for U factor
    vecResize(self.u_pivot_lookup, num_row)

    -- Set up the local HVector for use when RHS is
    -- std::vector<double>.
    self.rhs_:setup(num_row)
    self.rhs_.count = -1
end

-- The two overloads, told apart by the number of arguments:
--
--   setupMatrix(a_start, a_index, a_value)
--   setupMatrix(a_matrix)
function HFactor:setupMatrix(a_start_, a_index_, a_value_)
    if a_index_ == nil then
        local a_matrix = a_start_
        self:setupMatrix(a_matrix.start_, a_matrix.index_, a_matrix.value_)
        return
    end
    self.a_start = a_start_
    self.a_index = a_index_
    self.a_value = a_value_
    self.a_matrix_valid = true
end

-- Form PBQ=LU for basis matrix B or report degree of rank
-- deficiency.
--
-- @return 0 if successful, otherwise rank_deficiency>0
function HFactor:build(factor_timer_clock_pointer)
    -- Set up a timer to prevent build running longer than time_limit_,
    -- which is kHighsInf by default, and only set to a finite value in
    -- HPresolve::removeDependentEquations
    local HighsTimer = H.HighsTimer
    if HighsTimer then
        local build_timer = HighsTimer.new()
        self.build_timer_ = build_timer
        build_timer:start()
    else
        self.build_timer_ = nil
    end

    -- Possibly use the refactorization information!
    if self.refactor_info_.use then
        self.rank_deficiency = self:rebuild(factor_timer_clock_pointer)
        if self.rank_deficiency == 0 then return 0 end
    end
    -- Refactoring from just the list of basic variables. Initialise the
    -- refactorization information.
    refactorInfoClear(self.refactor_info_)
    -- Start the timer
    self.build_synthetic_tick = 0
    -- Build the L, U factor
    self:buildSimple()
    local build_kernel_return = self:buildKernel()
    --
    -- build_kernel_return of kBuildKernelReturnTimeout (<0) indicates
    -- that time limit has been reached, otherwise it's the rank
    -- deficiency of the basic variables. If num_basic < num_row, then
    -- have to identify the logicals required to complete the basis by
    -- continuing as if a full-dimension set of basic variables was rank
    -- deficient.
    if build_kernel_return == kBuildKernelReturnTimeout then return kBuildKernelReturnTimeout end
    self.rank_deficiency = build_kernel_return
    local num_row, num_basic = self.num_row, self.num_basic
    local incomplete_basis = num_basic < num_row
    if self.rank_deficiency ~= 0 or incomplete_basis then
        -- Singular matrix B: reorder the basic variables so that the
        -- singular columns are in the position corresponding to the
        -- logical which replaces them
        self:buildHandleRankDeficiency()
        self:buildMarkSingC()
    end
    if incomplete_basis then
        -- Completing the factorization is not relevant if the basis
        -- matrix is incomplete, so clear any refactorization information
        -- and return
        refactorInfoClear(self.refactor_info_)
        local basic_index_rank_deficiency = self.rank_deficiency - (num_row - num_basic)
        return basic_index_rank_deficiency
    end
    -- Complete INVERT
    self:buildFinish()
    --
    -- Indicate that the refactorization information is known unless the basis was
    -- rank deficient
    if self.rank_deficiency ~= 0 then
        refactorInfoClear(self.refactor_info_)
    else
        -- Record build_synthetic_tick to use as the value of
        -- build_synthetic_tick if refactorization is performed. Not only
        -- is there no build_synthetic_tick measure for refactorization,
        -- if there were it would give an unrealistic underestimate of the
        -- cost of factorization from scratch
        self.refactor_info_.build_synthetic_tick = self.build_synthetic_tick
    end

    -- Record the number of entries in the INVERT
    self.invert_num_el = self.l_start[num_row] + self.u_last_p[num_row - 1] + num_row

    self.kernel_dim = self.kernel_dim - self.rank_deficiency
    return self.rank_deficiency
end

-- Solve Bx=b (FTRAN)
--
-- The two overloads, told apart by the first argument (an HVector has the field `array`):
--
--   ftranCall(vector, expected_density, factor_timer_clock_pointer = nil)   an HVector
--   ftranCall(vector, factor_timer_clock_pointer = nil)                     a std::vector<double>
function HFactor:ftranCall(vector, expected_density, factor_timer_clock_pointer)
    if vector.array == nil then
        -- Only have to clear the scalars of the local HVector, since the
        -- array is moved in. Set the count to -1 to indicate that indices
        -- aren't known.
        local rhs_ = self.rhs_
        rhs_:clearScalars()
        local own_array = rhs_.array
        rhs_.array = vector -- std::move(vector)
        rhs_.count = -1
        self:ftranCall(rhs_, 1)
        rhs_.array = own_array -- vector = std::move(this->rhs_.array)
        return
    end
    local use_indices = vector.count >= 0
    self:ftranL(vector, expected_density, factor_timer_clock_pointer)
    self:ftranU(vector, expected_density, factor_timer_clock_pointer)
    -- Possibly find the indices in order
    if use_indices then vector:reIndex() end
end

-- Solve B^Tx=b (BTRAN)
--
-- The two overloads, told apart by the first argument (an HVector has the field `array`):
--
--   btranCall(vector, expected_density, factor_timer_clock_pointer = nil)   an HVector
--   btranCall(vector, factor_timer_clock_pointer = nil)                     a std::vector<double>
function HFactor:btranCall(vector, expected_density, factor_timer_clock_pointer)
    if vector.array == nil then
        -- Only have to clear the scalars of the local HVector, since the
        -- array is moved in. Set the count to -1 to indicate that indices
        -- aren't known.
        local rhs_ = self.rhs_
        rhs_:clearScalars()
        local own_array = rhs_.array
        rhs_.array = vector -- std::move(vector)
        rhs_.count = -1
        self:btranCall(rhs_, 1)
        rhs_.array = own_array -- vector = std::move(this->rhs_.array)
        return
    end
    local use_indices = vector.count >= 0
    self:btranU(vector, expected_density, factor_timer_clock_pointer)
    self:btranL(vector, expected_density, factor_timer_clock_pointer)
    -- Possibly find the indices in order
    if use_indices then vector:reIndex() end
end

-- Update according to B'=B+(a_q-Be_p)e_p^T
--
--   aq    Vector B^{-1}a_q
--   ep    Vector B^{-T}e_p
--   iRow  Index of pivotal row: a number, or the vector of rows when aq.next links several updates
--   hint  Reinversion status: in and out, so it is returned
function HFactor:update(aq, ep, iRow, hint)
    -- Updating implies a change of basis. Since the refactorizaion info
    -- no longer corresponds to the current basis, it must be
    -- invalidated
    refactorInfoClear(self.refactor_info_)
    -- Special case
    if aq.next then
        self:updateCFT(aq, ep, iRow)
        return hint
    end

    local row = iRow -- *iRow
    if type(iRow) == "table" then row = iRow[0] end
    local update_method = self.update_method
    if update_method == kUpdateMethodFt then self:updateFT(aq, ep, row) end
    if update_method == kUpdateMethodPf then hint = self:updatePF(aq, row, hint) end
    if update_method == kUpdateMethodMpf then hint = self:updateMPF(aq, ep, row, hint) end
    if update_method == kUpdateMethodApf then self:updateAPF(aq, ep, row) end
    return hint
end

-- Sets pivoting threshold
function HFactor:setPivotThreshold(new_pivot_threshold)
    if new_pivot_threshold == nil then new_pivot_threshold = kDefaultPivotThreshold end
    if new_pivot_threshold < kMinPivotThreshold then return false end
    if new_pivot_threshold > kMaxPivotThreshold then return false end
    self.pivot_threshold = new_pivot_threshold
    return true
end

-- Sets a time limit
function HFactor:setTimeLimit(time_limit)
    self.time_limit_ = kHighsInf
    if time_limit < 0 then return end
    self.time_limit_ = time_limit
end

function HFactor:luClear()
    local l_start = self.l_start
    vecClear(l_start)
    vecPush(l_start, 0)
    vecClear(self.l_index)
    vecClear(self.l_value)

    vecClear(self.u_pivot_index)
    vecClear(self.u_pivot_value)
    local u_start = self.u_start
    vecClear(u_start)
    vecPush(u_start, 0)
    vecClear(self.u_index)
    vecClear(self.u_value)
end

function HFactor:buildSimple()
    --
    -- 0. Clear L and U factor
    --
    self:luClear()

    local num_row, num_col, num_basic = self.num_row, self.num_col, self.num_basic
    local a_start, a_index, a_value = self.a_start, self.a_index, self.a_value
    local basic_index = self.basic_index
    local iwork = self.iwork
    local b_var, b_start, b_index, b_value = self.b_var, self.b_start, self.b_index, self.b_value
    local permute = self.permute
    local mr_count_before = self.mr_count_before
    local l_start, l_index, l_value = self.l_start, self.l_index, self.l_value
    local u_pivot_index, u_pivot_value = self.u_pivot_index, self.u_pivot_value
    local u_start, u_index, u_value = self.u_start, self.u_index, self.u_value
    local refactor_info_ = self.refactor_info_
    local pivot_row, pivot_var, pivot_type_ = refactor_info_.pivot_row, refactor_info_.pivot_var,
        refactor_info_.pivot_type

    -- Set all values of permute to -1 so that unpermuted (rank
    -- deficient) columns can be identified
    local permute_dim = num_basic
    -- Strictly not necessary, but nice if it's the right size
    vecResize(permute, permute_dim)
    vecAssign(permute, permute_dim, -1)

    --
    -- 1. Prepare basis matrix and deal with unit columns
    --
    local BcountX = 0
    for i = 0, num_row - 1 do mr_count_before[i] = 0 end
    local nwork = 0
    -- Compile a vector iwork of the indices within basic_index of the
    -- its nwork non-unit structural columns: they will be formed into
    -- the B matrix as the kernel
    local iwork_dim = num_basic
    -- Strictly not necessary, but nice if it's the right size
    vecResize(iwork, iwork_dim + 1, 0)
    vecAssign(iwork, iwork_dim + 1, 0)
    for iCol = 0, num_basic - 1 do
        if iCol % 128 == 127 then H.tick() end -- (the port's yield point)
        local iMat = basic_index[iCol]
        local iRow = -1
        local pivot_type = kPivotIllegal
        -- Look for unit columns as pivots. If there is already a pivot
        -- corresponding to the nonzero in a unit column - evidenced by
        -- mr_count_before[iRow] being negative - then, obviously, it
        -- can't be used. However, it doesn't imply an error, or even rank
        -- deficiency now that build() is being used to determine
        -- rank. Treat it as a column to be handled in the kernel, so that
        -- any rank deficiency or singularity is detected as late as
        -- possible.
        if iMat >= num_col then
            -- 1.1 Logical column
            --
            -- Check for double pivot
            local lc_iRow = iMat - num_col
            if mr_count_before[lc_iRow] >= 0 then
                pivot_type = kPivotLogical
                iRow = lc_iRow
            else
                mr_count_before[lc_iRow] = mr_count_before[lc_iRow] + 1
                b_index[BcountX] = lc_iRow
                b_value[BcountX] = 1.0
                BcountX = BcountX + 1
                iwork[nwork] = iCol
                nwork = nwork + 1
            end
        else
            -- 1.2 Structural column
            local start = a_start[iMat]
            local count = a_start[iMat + 1] - start
            -- If this column and all subsequent columns are zero (so count
            -- is 0) then a_index[start] and a_value[start] are unassigned,
            -- so determine a unit column in two stages
            local ok_unit_col = false
            if count == 1 then
                -- Column has only one nonzero, but have to make sure that the
                -- value is 1 and that there's not already a pivot
                -- corresponding to this unit column
                ok_unit_col = a_value[start] == 1 and mr_count_before[a_index[start]] >= 0
            end
            if ok_unit_col then
                -- Don't exploit this special case in case the matrix is
                -- re-factorized after scaling has been applied, making this
                -- column non-unit.
                pivot_type = kPivotColSingleton -- ;kPivotUnit;//
                iRow = a_index[start]
            else
                for k = start, start + count - 1 do
                    local index = a_index[k]
                    mr_count_before[index] = mr_count_before[index] + 1
                    b_index[BcountX] = index
                    b_value[BcountX] = a_value[k]
                    BcountX = BcountX + 1
                end
                iwork[nwork] = iCol
                nwork = nwork + 1
            end
        end

        if iRow >= 0 then
            -- 1.3 Record unit column
            permute[iCol] = iRow
            vecPush(l_start, l_index.n)
            vecPush(u_pivot_index, iRow)
            vecPush(u_pivot_value, 1)
            vecPush(u_start, u_index.n)
            -- Was -num_row, but this is incorrect since the negation needs
            -- to be great enough so that, starting from it, the accumulated
            -- count can never reach zero
            mr_count_before[iRow] = -num_basic
            vecPush(pivot_row, iRow)
            vecPush(pivot_var, iMat)
            vecPush(pivot_type_, pivot_type)
        end
        b_start[iCol + 1] = BcountX
        b_var[iCol] = iMat
    end
    -- Record the number of elements in the basis matrix, remebering
    -- that BcountX is the number of entries in the nwork structural
    -- columns, so have to add num_row - nwork to get the entries in
    -- logical columns. In particular, if the basis matrix is an
    -- identity, BcountX = nwork = 0
    self.basis_matrix_num_el = num_row - nwork + BcountX

    -- count1 = 0;
    -- Comments: for pds-20, dfl001: 60 / 80
    -- Comments: when system is large: enlarge
    -- Comments: when system is small: decrease
    local build_synthetic_tick = self.build_synthetic_tick
    build_synthetic_tick = build_synthetic_tick + BcountX * 60 + (num_row - nwork) * 80

    --
    -- 2. Search for and deal with singletons
    --
    local t2_search = 0
    local t2_store_l = l_index.n
    local t2_store_u = u_index.n
    local t2_store_p = nwork
    while nwork > 0 do
        local nworkLast = nwork
        nwork = 0
        for i = 0, nworkLast - 1 do
            local iCol = iwork[i]
            local start = b_start[iCol]
            local end_ = b_start[iCol + 1]
            local pivot_k = -1
            local found_row_singleton = false
            local count = 0

            -- 2.1 Search for singleton
            t2_search = t2_search + end_ - start
            for k = start, end_ - 1 do
                local iRow = b_index[k]
                if mr_count_before[iRow] == 1 then
                    pivot_k = k
                    found_row_singleton = true
                    break
                end
                if mr_count_before[iRow] > 1 then
                    pivot_k = k
                    count = count + 1
                end
            end

            if found_row_singleton then
                -- 2.2 Deal with row singleton
                local pivot_multiplier = 1 / b_value[pivot_k]
                for section = 0, 1 do
                    local p0 = section == 0 and start or pivot_k + 1
                    local p1 = section == 0 and pivot_k or end_
                    for k = p0, p1 - 1 do
                        local iRow = b_index[k]
                        -- (hand-tuned: the pushes written out)
                        if mr_count_before[iRow] > 0 then
                            l_index[l_index.n] = iRow
                            l_index.n = l_index.n + 1
                            l_value[l_value.n] = b_value[k] * pivot_multiplier
                            l_value.n = l_value.n + 1
                        else
                            u_index[u_index.n] = iRow
                            u_index.n = u_index.n + 1
                            u_value[u_value.n] = b_value[k]
                            u_value.n = u_value.n + 1
                        end
                        mr_count_before[iRow] = mr_count_before[iRow] - 1
                    end
                end
                local iRow = b_index[pivot_k]
                mr_count_before[iRow] = 0
                permute[iCol] = iRow
                vecPush(l_start, l_index.n)

                vecPush(u_pivot_index, iRow)
                vecPush(u_pivot_value, b_value[pivot_k])
                vecPush(u_start, u_index.n)

                vecPush(pivot_row, iRow)
                vecPush(pivot_var, basic_index[iCol])
                vecPush(pivot_type_, kPivotRowSingleton)
            elseif count == 1 then
                -- 2.3 Deal with column singleton
                -- (hand-tuned: the pushes written out)
                local u_index_n, u_value_n = u_index.n, u_value.n
                for k = start, pivot_k - 1 do
                    u_index[u_index_n] = b_index[k]
                    u_index_n = u_index_n + 1
                    u_value[u_value_n] = b_value[k]
                    u_value_n = u_value_n + 1
                end
                for k = pivot_k + 1, end_ - 1 do
                    u_index[u_index_n] = b_index[k]
                    u_index_n = u_index_n + 1
                    u_value[u_value_n] = b_value[k]
                    u_value_n = u_value_n + 1
                end
                u_index.n, u_value.n = u_index_n, u_value_n

                local iRow = b_index[pivot_k]
                mr_count_before[iRow] = 0
                permute[iCol] = iRow
                vecPush(l_start, l_index.n)

                vecPush(u_pivot_index, iRow)
                vecPush(u_pivot_value, b_value[pivot_k])
                vecPush(u_start, u_index.n)
                vecPush(pivot_row, iRow)
                vecPush(pivot_var, basic_index[iCol])
                vecPush(pivot_type_, kPivotColSingleton)
            else
                iwork[nwork] = iCol
                nwork = nwork + 1
            end
        end

        -- No singleton found in the last pass
        if nworkLast == nwork then break end
    end
    t2_store_l = l_index.n - t2_store_l
    t2_store_u = u_index.n - t2_store_u
    t2_store_p = t2_store_p - nwork

    build_synthetic_tick = build_synthetic_tick + t2_search * 20 + (t2_store_p + t2_store_l + t2_store_u) * 80

    --
    -- 3. Prepare the kernel parts
    --
    -- 3.1 Prepare row links, row matrix spaces
    local mr_start, mr_count, mr_space, mr_index = self.mr_start, self.mr_count, self.mr_space, self.mr_index
    vecAssign(self.row_link_first, num_basic + 1, -1)
    vecAssign(mr_count, num_row, 0)
    local mr_countX = 0
    -- Determine the initial number of active nonzeros - to be updated
    -- as values are eliminated and fill-in or cancellation occur
    local num_active_nz_ = 0
    for iRow = 0, num_row - 1 do
        local count = mr_count_before[iRow]
        if count > 0 then
            -- In the active part of the kernel
            mr_start[iRow] = mr_countX
            mr_space[iRow] = count * 2
            mr_countX = mr_countX + count * 2
            rlinkAdd(self, iRow, count)
            num_active_nz_ = num_active_nz_ + count
        end
    end
    self.num_active_nz_ = num_active_nz_
    vecResize(mr_index, mr_countX)

    -- 3.2 Prepare column links, kernel matrix
    local mc_var, mc_start, mc_space = self.mc_var, self.mc_start, self.mc_space
    local mc_count_a, mc_count_n = self.mc_count_a, self.mc_count_n
    local mc_index, mc_value = self.mc_index, self.mc_value
    vecAssign(self.col_link_first, num_row + 1, -1)
    local mc_dim = num_basic
    vecClear(mc_index)
    vecClear(mc_value)
    vecAssign(mc_count_a, mc_dim, 0)
    vecAssign(mc_count_n, mc_dim, 0)
    local MCcountX = 0
    for i = 0, nwork - 1 do
        local iCol = iwork[i]
        mc_var[iCol] = b_var[iCol]
        mc_start[iCol] = MCcountX
        mc_space[iCol] = (b_start[iCol + 1] - b_start[iCol]) * 2
        MCcountX = MCcountX + mc_space[iCol]
        vecResize(mc_index, MCcountX)
        vecResize(mc_value, MCcountX)
        -- (Hand-tuned: colInsert, rowInsert and colStoreN written out in place, with the column's
        -- start, space and counts held in locals while the loop runs.)
        local col_start, col_space = mc_start[iCol], mc_space[iCol]
        local count_a, count_n = mc_count_a[iCol], mc_count_n[iCol]
        for k = b_start[iCol], b_start[iCol + 1] - 1 do
            local iRow = b_index[k]
            local value = b_value[k]
            if mr_count_before[iRow] > 0 then
                -- In the active part of the kernel
                -- colInsert(self, iCol, iRow, value)
                local iput = col_start + count_a
                count_a = count_a + 1
                mc_index[iput] = iRow
                mc_value[iput] = value
                -- rowInsert(self, iCol, iRow)
                local row_count = mr_count[iRow]
                mr_count[iRow] = row_count + 1
                mr_index[mr_start[iRow] + row_count] = iCol
            else
                -- Above the active part of the kernel
                -- colStoreN(self, iCol, iRow, value)
                count_n = count_n + 1
                local iput = col_start + col_space - count_n
                mc_index[iput] = iRow
                mc_value[iput] = value
            end
        end
        mc_count_a[iCol], mc_count_n[iCol] = count_a, count_n
        colFixMax(self, iCol)
        clinkAdd(self, iCol, mc_count_a[iCol])
    end
    build_synthetic_tick = build_synthetic_tick + (num_row + nwork + MCcountX) * 40 + mr_countX * 20
    self.build_synthetic_tick = build_synthetic_tick
    self.nwork = nwork
    -- Record the dimension and number of entries in the kernel.
    self.kernel_dim = nwork
    self.kernel_num_el = num_active_nz_
    self.min_time_bound_ = kHighsInf
    self.max_time_bound_ = 0
end

function HFactor:buildKernel()
    -- Deal with the kernel part by 'n-work' pivoting
    local num_row, num_basic = self.num_row, self.num_basic
    local basic_index = self.basic_index
    local pivot_tolerance = self.pivot_tolerance
    local permute = self.permute
    local mc_start, mc_count_a, mc_count_n, mc_space = self.mc_start, self.mc_count_a, self.mc_count_n, self.mc_space
    local mc_index, mc_value, mc_min_pivot = self.mc_index, self.mc_value, self.mc_min_pivot
    local mr_start, mr_count, mr_space = self.mr_start, self.mr_count, self.mr_space
    local mr_count_before, mr_index = self.mr_count_before, self.mr_index
    local mwz_column_index, mwz_column_mark, mwz_column_array =
        self.mwz_column_index, self.mwz_column_mark, self.mwz_column_array
    local col_link_first, col_link_next, col_link_last = self.col_link_first, self.col_link_next, self.col_link_last
    local row_link_first, row_link_next, row_link_last = self.row_link_first, self.row_link_next, self.row_link_last
    local l_start, l_index, l_value = self.l_start, self.l_index, self.l_value
    local u_pivot_index, u_pivot_value = self.u_pivot_index, self.u_pivot_value
    local u_start, u_index, u_value = self.u_start, self.u_index, self.u_value
    local refactor_info_ = self.refactor_info_
    local pivot_row, pivot_var, pivot_type_ = refactor_info_.pivot_row, refactor_info_.pivot_var,
        refactor_info_.pivot_type
    -- The members nwork and num_active_nz_ are held in locals here, and stored on the way out
    local nwork = self.nwork
    local num_active_nz_ = self.num_active_nz_

    local fake_search = 0
    local fake_fill = 0
    local fake_eliminate = 0

    local search_k = 0

    -- Normally this->time_limit_ is kHighsInf, but if there is a finite
    -- time limit, it implies that buildKernel can bail out. This is
    -- (currently) used only with the dependent equations rule in
    -- presolve
    --
    -- ToDo This bail-out is non-deterministic, but the pseudo-clock
    -- model for INVERT can be used to make it deterministic
    --
    -- (Without a timer there is nothing to compare the limit with: see the head of this file.)
    local build_timer_ = self.build_timer_
    local check_for_timeout = self.time_limit_ < kHighsInf and build_timer_ ~= nil
    -- To know when to bail out of buildKernel a model of how long
    -- buildKernel will take is needed
    --
    -- If a pivot is deferred, nwork is increased to force another loop,
    -- so have to count the number of deferred pivots to know how many
    -- iterations might be needed
    local num_defer_pivot = 0
    -- Initial timer frequency: may be reduced if iterations get slow
    local max_timer_frequency = 1000
    local timer_frequency = 100
    -- Need to maintain an averate iteration time
    local previous_iteration_time = build_timer_ and build_timer_:read() or 0
    local average_iteration_time = 0
    -- Need to maintain an average rate of change of the number of
    -- active nonzeros - in order to predict when it will go to zero
    local previous_num_active_nz = num_active_nz_
    local average_num_active_nz_change_rate = 0
    -- Very occasionally, vectors of indices and values have to be moved
    -- in order to be resized, in which caes the cost of an iteration is
    -- abnormally high and needs to be excluded from the average
    -- calculation, so record when it happens
    --
    -- (A table does not tell when it moves, so this stays false.)
    local resize_data_shift = false
    -- Parameters for the running average claculation
    local mu0, mu1

    -- Work out the parameters for the running average claculation
    local function runningAverageMu()
        mu0 = (1.0 * timer_frequency) / (10.0 * max_timer_frequency)
        mu1 = 1.0 - mu0
    end

    runningAverageMu()
    while true do
        -- while (nwork-- > 0)
        local more = nwork > 0
        nwork = nwork - 1
        if not more then break end
        -- Let the game breathe where HiGHS looks at its clock
        if search_k > 0 and search_k % 100 == 0 then H.tick() end
        -- Determine whether to return due to (expecting to) exceed the
        -- time limit
        if check_for_timeout and search_k > 0 and search_k % timer_frequency == 0 then
            -- Get the current iteration time, and update the running
            -- average (if there has been no data shift on resize)
            local current_time = build_timer_:read()
            local time_difference = current_time - previous_iteration_time
            previous_iteration_time = current_time
            local iteration_time = time_difference / (1.0 * timer_frequency)
            if not resize_data_shift then
                average_iteration_time = mu1 * average_iteration_time + mu0 * iteration_time
                -- Determine whether to reduce the timer frequency
                if timer_frequency > 1 and time_difference > self.time_limit_ / 1e1 then
                    timer_frequency = max(1, floor(timer_frequency / 10))
                    runningAverageMu()
                end
            end
            -- Determine the current rate of change of the number of active
            -- nonzeros
            local num_active_nz_change_rate = (num_active_nz_ - previous_num_active_nz) / timer_frequency
            previous_num_active_nz = num_active_nz_
            average_num_active_nz_change_rate = mu1 * average_num_active_nz_change_rate +
                mu0 * num_active_nz_change_rate

            -- Get an estimate of the number of iterations left, based on
            -- the bound and the average rate of change of the number of
            -- active nonzeros (if negative)
            local iterations_left = self.kernel_dim - search_k + num_defer_pivot + 1
            if average_num_active_nz_change_rate < -1 then
                local active_nz_iterations_left = floor(-num_active_nz_ / average_num_active_nz_change_rate)
                iterations_left = min(active_nz_iterations_left, iterations_left)
            end
            local remaining_time_bound = average_iteration_time * iterations_left
            local total_time_bound = current_time + remaining_time_bound
            -- Update the record of bounds on total time - for logging in
            -- presolve
            self.min_time_bound_ = stdmin(total_time_bound, self.min_time_bound_)
            self.max_time_bound_ = stdmax(total_time_bound, self.max_time_bound_)
            -- Bail out if current or expected time exceeds the limit
            if current_time > self.time_limit_ or total_time_bound > self.time_limit_ then
                self.nwork = nwork
                self.num_active_nz_ = num_active_nz_
                return kBuildKernelReturnTimeout
            end
            -- Clear the record of vectors of indices and values having to
            -- be moved in order to be resized
            resize_data_shift = false
        end
        --
        -- 1. Search for the pivot
        --
        local jColPivot = -1
        local iRowPivot = -1
        -- 1.1. Setup search merits
        local searchLimit = min(nwork, 8)
        local searchCount = 0

        local merit_limit = 1.0 * num_basic * num_row
        local merit_pivot = merit_limit

        search_k = search_k + 1
        -- 1.2. Search for local singletons
        local foundPivot = false
        if not foundPivot and col_link_first[1] ~= -1 then
            -- Not yet found a pivot and there is at least one column
            -- singleton
            jColPivot = col_link_first[1]
            iRowPivot = mc_index[mc_start[jColPivot]]
            foundPivot = true
        end
        if not foundPivot and row_link_first[1] ~= -1 then
            iRowPivot = row_link_first[1]
            jColPivot = mr_index[mr_start[iRowPivot]]
            foundPivot = true
        end
        -- 1.3. Major search loop
        --
        -- Row count can be more than the number of rows if num_basic >
        -- num_row
        local max_count = max(num_row, num_basic)
        local count = 2
        while not foundPivot and count <= max_count do
            -- Column count cannot exceed the number of rows
            if count <= num_row then
                -- 1.3.1 Search for columns
                local j = col_link_first[count]
                while j ~= -1 do
                    local min_pivot = mc_min_pivot[j]
                    local minus_min_pivot = -min_pivot
                    local start = mc_start[j]
                    local end_ = start + mc_count_a[j]
                    for k = start, end_ - 1 do
                        -- abs(mc_value[k]) >= min_pivot (hand-tuned: without the call of math.abs)
                        local value = mc_value[k]
                        if value >= min_pivot or value <= minus_min_pivot then
                            local i = mc_index[k]
                            local row_count = mr_count[i]
                            local merit_local = 1.0 * (count - 1) * (row_count - 1)
                            if merit_pivot > merit_local then
                                merit_pivot = merit_local
                                jColPivot = j
                                iRowPivot = i
                                foundPivot = foundPivot or (row_count < count)
                            end
                        end
                    end

                    local searched = searchCount
                    searchCount = searchCount + 1
                    if searched >= searchLimit and merit_pivot < merit_limit then foundPivot = true end
                    if foundPivot then break end

                    fake_search = fake_search + count
                    j = col_link_next[j]
                end
            end

            -- Row count cannot exceed the number of basic variables
            if count <= num_basic then
                -- 1.3.2 Search for rows
                local i = row_link_first[count]
                while i ~= -1 do
                    local start = mr_start[i]
                    local end_ = start + mr_count[i]
                    for k = start, end_ - 1 do
                        local j = mr_index[k]
                        local column_count = mc_count_a[j]
                        local merit_local = 1.0 * (count - 1) * (column_count - 1)
                        if merit_local < merit_pivot then
                            local ifind = mc_start[j]
                            while mc_index[ifind] ~= i do ifind = ifind + 1 end
                            if abs(mc_value[ifind]) >= mc_min_pivot[j] then
                                merit_pivot = merit_local
                                jColPivot = j
                                iRowPivot = i
                                foundPivot = foundPivot or (column_count <= count)
                            end
                        end
                    end
                    local searched = searchCount
                    searchCount = searchCount + 1
                    if searched >= searchLimit and merit_pivot < merit_limit then foundPivot = true end
                    if foundPivot then break end
                    i = row_link_next[i]
                end

                fake_search = fake_search + count
            end
            count = count + 1
        end
        -- 1.4. If we found nothing: tell singular
        if iRowPivot < 0 then
            -- To detect the absence of a pivot, it should be sufficient
            -- that iRowPivot is (still) -1, but add sanity asserts that
            -- jColPivot is (still) -1 and foundPivot is false
            self.rank_deficiency = nwork + 1
            self.nwork = nwork
            self.num_active_nz_ = num_active_nz_
            return self.rank_deficiency
        end
        --
        -- 2. Elimination other elements by the pivot
        --
        -- 2.1. Delete the pivot
        --
        -- Remove the pivot row index from the pivotal column of the
        -- col-wise matrix. Also decreases the column count
        --
        -- One active nonzero is lost
        num_active_nz_ = num_active_nz_ - 1
        local pivot_multiplier = colDelete(self, jColPivot, iRowPivot)
        -- Remove the pivot column index from the pivotal row of the
        -- row-wise matrix. Also decreases the row count
        rowDelete(self, jColPivot, iRowPivot)
        -- Remove the pivotal column from the linked list of columns
        -- containing it
        clinkDel(self, jColPivot)
        -- Remove the pivotal row from the linked list of rows containing
        -- it
        rlinkDel(self, iRowPivot)
        if abs(pivot_multiplier) < pivot_tolerance then
            -- Matrix is singular, but defer return since other valid pivots
            -- may exist.
            num_defer_pivot = num_defer_pivot + 1
            if mr_count[iRowPivot] == 0 then
                -- The pivot corresponds to a singleton row. Entry is zeroed,
                -- and do no more since there may be other valid entries in
                -- the pivotal column
                --
                -- Add the pivotal column to the linked list of columns with
                -- its new count
                clinkAdd(self, jColPivot, mc_count_a[jColPivot])
            else
                -- Otherwise, other entries in the pivotal column will be
                -- smaller than the pivot, so zero the column
                self:zeroCol(jColPivot, pivot_multiplier)
                -- Add the pivotal row to the linked list of rows with its new
                -- count
                rlinkAdd(self, iRowPivot, mr_count[iRowPivot])
            end
            -- No pivot found, so have to increment nwork
            nwork = nwork + 1
            -- (continue)
        else
            permute[jColPivot] = iRowPivot

            vecPush(pivot_row, iRowPivot)
            vecPush(pivot_var, basic_index[jColPivot])
            vecPush(pivot_type_, kPivotMarkowitz)

            -- 2.2. Store active pivot column to L
            local start_A = mc_start[jColPivot]
            local end_A = start_A + mc_count_a[jColPivot]
            local mwz_column_count = 0
            -- (Hand-tuned, here and down to 2.6: the pushes and the local helpers colDelete,
            -- colStoreN, colInsert, colFixMax, rowDelete, rowInsert and the link updates are
            -- written out in place, with the sizes of l_index, l_value, u_index and u_value held
            -- in locals while their loops run.)
            local l_index_n, l_value_n = l_index.n, l_value.n
            for k = start_A, end_A - 1 do
                local iRow = mc_index[k]
                local value = mc_value[k] / pivot_multiplier
                mwz_column_index[mwz_column_count] = iRow
                mwz_column_count = mwz_column_count + 1
                mwz_column_array[iRow] = value
                mwz_column_mark[iRow] = true
                l_index[l_index_n] = iRow
                l_index_n = l_index_n + 1
                l_value[l_value_n] = value
                l_value_n = l_value_n + 1
                local row_count = mr_count[iRow]
                mr_count_before[iRow] = row_count
                -- rowDelete(self, jColPivot, iRow)
                local idel = mr_start[iRow]
                row_count = row_count - 1
                mr_count[iRow] = row_count
                local imov = idel + row_count
                while mr_index[idel] ~= jColPivot do idel = idel + 1 end
                mr_index[idel] = mr_index[imov]
            end
            l_index.n, l_value.n = l_index_n, l_value_n
            -- One active entry is lost for each entry in the pivotal column
            num_active_nz_ = num_active_nz_ - (end_A - start_A)
            vecPush(l_start, l_index.n)
            fake_fill = fake_fill + 2 * mc_count_a[jColPivot]

            -- 2.3. Store non active pivot column to U
            local end_N = start_A + mc_space[jColPivot]
            local start_N = end_N - mc_count_n[jColPivot]
            local u_index_n, u_value_n = u_index.n, u_value.n
            for i = start_N, end_N - 1 do
                u_index[u_index_n] = mc_index[i]
                u_index_n = u_index_n + 1
                u_value[u_value_n] = mc_value[i]
                u_value_n = u_value_n + 1
            end
            u_index.n, u_value.n = u_index_n, u_value_n
            vecPush(u_pivot_index, iRowPivot)
            vecPush(u_pivot_value, pivot_multiplier)
            vecPush(u_start, u_index.n)
            fake_fill = fake_fill + end_N - start_N

            -- 2.4. Loop over pivot row to eliminate other column
            local row_start = mr_start[iRowPivot]
            local row_end = row_start + mr_count[iRowPivot]
            for row_k = row_start, row_end - 1 do
                -- 2.4.1. My pointer
                local iCol = mr_index[row_k]
                local my_count = mc_count_a[iCol]
                local my_start = mc_start[iCol]
                local my_end = my_start + my_count - 1
                -- local my_pivot = colDelete(self, iCol, iRowPivot)
                local my_pivot
                do
                    local idel = my_start
                    local count_a = my_count - 1
                    mc_count_a[iCol] = count_a
                    local imov = idel + count_a
                    while mc_index[idel] ~= iRowPivot do idel = idel + 1 end
                    my_pivot = mc_value[idel]
                    mc_index[idel] = mc_index[imov]
                    mc_value[idel] = mc_value[imov]
                end
                -- colStoreN(self, iCol, iRowPivot, my_pivot)
                do
                    local count_n = mc_count_n[iCol] + 1
                    mc_count_n[iCol] = count_n
                    local iput = my_start + mc_space[iCol] - count_n
                    mc_index[iput] = iRowPivot
                    mc_value[iput] = my_pivot
                end
                -- One active entry is lost for each entry in the pivotal row
                num_active_nz_ = num_active_nz_ - 1

                -- 2.4.2. Elimination on the overlapping part
                local nFillin = mwz_column_count
                local nCancel = 0
                for my_k = my_start, my_end - 1 do
                    local iRow = mc_index[my_k]
                    local value = mc_value[my_k]
                    if mwz_column_mark[iRow] then
                        mwz_column_mark[iRow] = false
                        nFillin = nFillin - 1
                        value = value - my_pivot * mwz_column_array[iRow]
                        if value < kHighsTiny and value > kMinusHighsTiny then
                            value = 0
                            nCancel = nCancel + 1
                        end
                        mc_value[my_k] = value
                    end
                end
                -- One active entry is lost for each instance of cancellation
                num_active_nz_ = num_active_nz_ - nCancel
                fake_eliminate = fake_eliminate + mwz_column_count
                fake_eliminate = fake_eliminate + nFillin * 2

                -- 2.4.3. Remove cancellation gaps
                if nCancel > 0 then
                    local new_end = my_start
                    for my_k = my_start, my_end - 1 do
                        if mc_value[my_k] ~= 0 then
                            mc_index[new_end] = mc_index[my_k]
                            mc_value[new_end] = mc_value[my_k]
                            new_end = new_end + 1
                        else
                            -- rowDelete(self, iCol, mc_index[my_k])
                            local iRow = mc_index[my_k]
                            local idel = mr_start[iRow]
                            local row_count = mr_count[iRow] - 1
                            mr_count[iRow] = row_count
                            local imov = idel + row_count
                            while mr_index[idel] ~= iCol do idel = idel + 1 end
                            mr_index[idel] = mr_index[imov]
                        end
                    end
                    mc_count_a[iCol] = new_end - my_start
                end

                -- 2.4.4. Insert fill-in
                if nFillin > 0 then
                    -- 2.4.4.1 Check column size
                    if mc_count_a[iCol] + mc_count_n[iCol] + nFillin > mc_space[iCol] then
                        -- p1&2=active, p3&4=non active, p5=new p1, p7=new p3
                        local p1 = mc_start[iCol]
                        local p2 = p1 + mc_count_a[iCol]
                        local p3 = p1 + mc_space[iCol] - mc_count_n[iCol]
                        local p4 = p1 + mc_space[iCol]
                        mc_space[iCol] = mc_space[iCol] + max(mc_space[iCol], nFillin)
                        local p5 = mc_index.n
                        mc_start[iCol] = p5
                        local p7 = p5 + mc_space[iCol] - mc_count_n[iCol]
                        vecResize(mc_index, p5 + mc_space[iCol])
                        vecResize(mc_value, p5 + mc_space[iCol])
                        for k = 0, p2 - p1 - 1 do
                            mc_index[p5 + k] = mc_index[p1 + k]
                            mc_value[p5 + k] = mc_value[p1 + k]
                        end
                        for k = 0, p4 - p3 - 1 do
                            mc_index[p7 + k] = mc_index[p3 + k]
                            mc_value[p7 + k] = mc_value[p3 + k]
                        end
                    end

                    -- 2.4.4.2 Fill into column copy
                    local col_start = mc_start[iCol]
                    local col_count = mc_count_a[iCol]
                    for i = 0, mwz_column_count - 1 do
                        local iRow = mwz_column_index[i]
                        if mwz_column_mark[iRow] then
                            -- colInsert(self, iCol, iRow, -my_pivot * mwz_column_array[iRow])
                            local iput = col_start + col_count
                            col_count = col_count + 1
                            mc_index[iput] = iRow
                            mc_value[iput] = -my_pivot * mwz_column_array[iRow]
                            -- One active entry is gained for each instance of fill-in
                            num_active_nz_ = num_active_nz_ + 1
                        end
                    end
                    mc_count_a[iCol] = col_count

                    -- 2.4.4.3 Fill into the row copy
                    for i = 0, mwz_column_count - 1 do
                        local iRow = mwz_column_index[i]
                        if mwz_column_mark[iRow] then
                            -- Expand row space
                            local row_count = mr_count[iRow]
                            if row_count == mr_space[iRow] then
                                local p1 = mr_start[iRow]
                                local p2 = p1 + row_count
                                local p3 = mr_index.n
                                mr_start[iRow] = p3
                                mr_space[iRow] = mr_space[iRow] * 2
                                vecResize(mr_index, p3 + mr_space[iRow])
                                for k = 0, p2 - p1 - 1 do
                                    mr_index[p3 + k] = mr_index[p1 + k]
                                end
                            end
                            -- rowInsert(self, iCol, iRow)
                            mr_index[mr_start[iRow] + row_count] = iCol
                            mr_count[iRow] = row_count + 1
                        end
                    end
                end

                -- 2.4.5. Reset pivot column mark
                for i = 0, mwz_column_count - 1 do
                    mwz_column_mark[mwz_column_index[i]] = true
                end

                -- 2.4.6. Fix max value and link list
                local new_count = mc_count_a[iCol]
                -- colFixMax(self, iCol)
                do
                    local max_value = 0
                    local start = mc_start[iCol]
                    for k = start, start + new_count - 1 do
                        local value = abs(mc_value[k])
                        if max_value < value then max_value = value end
                    end
                    mc_min_pivot[iCol] = stdmax(max_value * self.pivot_threshold, self.pivot_tolerance)
                end
                if my_count ~= new_count then
                    -- clinkDel(self, iCol)
                    local xlast = col_link_last[iCol]
                    local xnext = col_link_next[iCol]
                    if xlast >= 0 then
                        col_link_next[xlast] = xnext
                    else
                        col_link_first[-xlast - 2] = xnext
                    end
                    if xnext >= 0 then col_link_last[xnext] = xlast end
                    -- clinkAdd(self, iCol, new_count)
                    local mover = col_link_first[new_count]
                    col_link_last[iCol] = -2 - new_count
                    col_link_next[iCol] = mover
                    col_link_first[new_count] = iCol
                    if mover >= 0 then col_link_last[mover] = iCol end
                end
            end

            -- 2.5. Clear pivot column buffer
            for i = 0, mwz_column_count - 1 do
                mwz_column_mark[mwz_column_index[i]] = false
            end

            -- 2.6. Correct row links for the remain active part
            for i = start_A, end_A - 1 do
                local iRow = mc_index[i]
                local row_count = mr_count[iRow]
                if mr_count_before[iRow] ~= row_count then
                    -- rlinkDel(self, iRow)
                    local xlast = row_link_last[iRow]
                    local xnext = row_link_next[iRow]
                    if xlast >= 0 then
                        row_link_next[xlast] = xnext
                    else
                        row_link_first[-xlast - 2] = xnext
                    end
                    if xnext >= 0 then row_link_last[xnext] = xlast end
                    -- rlinkAdd(self, iRow, row_count)
                    local mover = row_link_first[row_count]
                    row_link_last[iRow] = -2 - row_count
                    row_link_next[iRow] = mover
                    row_link_first[row_count] = iRow
                    if mover >= 0 then row_link_last[mover] = iRow end
                end
            end
        end
        -- End of loop while(nwork-- > 0)
        -- Final execution has nwork = 0
    end
    self.build_synthetic_tick = self.build_synthetic_tick + fake_search * 20 + fake_fill * 160 + fake_eliminate * 80
    self.nwork = nwork
    self.num_active_nz_ = num_active_nz_
    self.rank_deficiency = 0
    return self.rank_deficiency
end

function HFactor:buildHandleRankDeficiency()
    -- iwork can now be used as workspace: use it to accumulate the new
    -- basic_index. iwork is set to -1 and basic_index is permuted into it.
    -- Indices of iwork corresponding to missing indices in permute
    -- remain -1. Hence the -1's become markers for the logicals which
    -- will replace singular columns. Once basic_index[i] is read, it can
    -- be used to pack up the entries in basic_index which are not
    -- permuted anywhere - and so will be singular columns.
    --
    -- On entry, rank_deficiency is the rank deficiency of basic_index, which is
    --
    -- * Less than the rank deficiency of the basis matrix if num_basic < num_row
    --
    --
    local num_row, num_basic = self.num_row, self.num_basic
    local basic_index = self.basic_index
    local iwork, permute = self.iwork, self.permute
    local row_with_no_pivot, col_with_no_pivot = self.row_with_no_pivot, self.col_with_no_pivot
    local l_start, l_index = self.l_start, self.l_index
    local u_pivot_index, u_pivot_value, u_start, u_index = self.u_pivot_index, self.u_pivot_value, self.u_start,
        self.u_index
    if num_basic < num_row then
        self.rank_deficiency = self.rank_deficiency + num_row - num_basic
    end
    local rank_deficiency = self.rank_deficiency
    vecResize(row_with_no_pivot, rank_deficiency)
    vecResize(col_with_no_pivot, rank_deficiency)
    local lc_rank_deficiency = 0
    if num_basic < num_row then
        -- iwork still has to be used to indicate the rows with no pivots,
        -- so resize it
        vecResize(iwork, num_row)
    elseif num_basic > num_row then
        -- iwork only has to be used to indicate the rows with no pivots,
        -- so resize it
        vecResize(iwork, num_basic)
    end
    -- ToDo: surely this is neater as iwork.assign(num_row, -1);
    for i = 0, num_row - 1 do iwork[i] = -1 end
    for i = 0, num_basic - 1 do
        local perm_i = permute[i]
        if perm_i >= 0 then
            iwork[perm_i] = basic_index[i]
        else
            col_with_no_pivot[lc_rank_deficiency] = i
            lc_rank_deficiency = lc_rank_deficiency + 1
        end
    end
    if num_basic < num_row then
        -- Resize permute and complete iwork and col_with_no_pivot with
        -- fictitious indices and entries of basic_index
        vecResize(permute, num_row)
        for i = num_basic, num_row - 1 do
            col_with_no_pivot[lc_rank_deficiency] = i
            lc_rank_deficiency = lc_rank_deficiency + 1
            permute[i] = -1
        end
    end
    lc_rank_deficiency = 0
    for i = 0, num_row - 1 do
        if iwork[i] < 0 then
            -- Record the rows with no pivots in row_with_no_pivot and indicate them
            -- within iwork by storing the negation of one more than their
            -- rank deficiency counter [since we can't have -0].
            row_with_no_pivot[lc_rank_deficiency] = i
            iwork[i] = -(lc_rank_deficiency + 1)
            lc_rank_deficiency = lc_rank_deficiency + 1
        end
    end
    if num_row < num_basic then
        -- Record fictitious rows with no pivots for the excess basic
        -- variables so that permute will be constructed as a permutation
        -- of all entries in basic_index
        for i = num_row, num_basic - 1 do
            row_with_no_pivot[lc_rank_deficiency] = i
            iwork[i] = -(lc_rank_deficiency + 1)
            lc_rank_deficiency = lc_rank_deficiency + 1
        end
    end
    local row_rank_deficiency = rank_deficiency - max(num_basic - num_row, 0)
    -- Complete the permutation using the indices of rows with no pivot,
    -- the last max(num_basic-num_row, 0) of which will be fictitious
    for k = 0, rank_deficiency - 1 do
        local iRow = row_with_no_pivot[k]
        local iCol = col_with_no_pivot[k]
        permute[iCol] = iRow
        if k < row_rank_deficiency then
            -- Only correct the factorization for the true rows
            vecPush(l_start, l_index.n)
            vecPush(u_pivot_index, iRow)
            vecPush(u_pivot_value, 1)
            vecPush(u_start, u_index.n)
        end
    end
end

function HFactor:buildMarkSingC()
    -- Singular matrix B: reorder the basic variables so that the
    -- singular columns are in the position corresponding to the
    -- logical which replaces them
    local num_row, num_col, num_basic = self.num_row, self.num_col, self.num_basic
    local basic_index = self.basic_index
    local iwork = self.iwork
    local rank_deficiency = self.rank_deficiency
    local row_with_no_pivot, col_with_no_pivot = self.row_with_no_pivot, self.col_with_no_pivot
    local var_with_no_pivot = self.var_with_no_pivot

    vecResize(var_with_no_pivot, rank_deficiency)
    for k = 0, rank_deficiency - 1 do
        local ASMrow = row_with_no_pivot[k]
        local ASMcol = col_with_no_pivot[k]
        -- Store negation of 1+ASMcol so that removing column 0 can be
        -- identified!
        iwork[ASMrow] = -(ASMcol + 1)
        -- Only update basic_index for the true entries
        if ASMcol < num_basic then
            -- Record the variable in basic_index that had no pivot, and
            -- replace it with the logical
            var_with_no_pivot[k] = basic_index[ASMcol]
            basic_index[ASMcol] = num_col + ASMrow
        elseif num_basic < num_row then
            -- Record an illegal variable when there's no index to displace
            var_with_no_pivot[k] = -1
        end
    end
end

function HFactor:buildFinish()
    -- Must only be called in the case where there are at least as many basic
    -- variables as rows
    local num_row, num_basic = self.num_row, self.num_basic
    local basic_index = self.basic_index
    local iwork, permute = self.iwork, self.permute
    local l_pivot_index, l_pivot_lookup = self.l_pivot_index, self.l_pivot_lookup
    local l_start, l_index, l_value = self.l_start, self.l_index, self.l_value
    local lr_start, lr_index, lr_value = self.lr_start, self.lr_index, self.lr_value
    local u_pivot_lookup, u_pivot_index = self.u_pivot_lookup, self.u_pivot_index
    local u_start, u_last_p, u_index, u_value = self.u_start, self.u_last_p, self.u_index, self.u_value
    local ur_start, ur_lastp, ur_space = self.ur_start, self.ur_lastp, self.ur_space
    local ur_index, ur_value = self.ur_index, self.ur_value
    local update_method = self.update_method

    -- The look up table
    for i = 0, num_row - 1 do u_pivot_lookup[u_pivot_index[i]] = i end
    vecSet(l_pivot_index, u_pivot_index)
    vecSet(l_pivot_lookup, u_pivot_lookup)

    -- LR space
    local LcountX = l_index.n
    vecResize(lr_index, LcountX)
    vecResize(lr_value, LcountX)

    -- LR pointer
    vecAssign(iwork, num_row, 0)
    for k = 0, LcountX - 1 do
        local at = l_pivot_lookup[l_index[k]]
        iwork[at] = iwork[at] + 1
    end

    vecAssign(lr_start, num_row + 1, 0)
    for i = 1, num_row do
        lr_start[i] = lr_start[i - 1] + iwork[i - 1]
    end

    -- LR elements
    -- iwork.assign(&lr_start[0], &lr_start[num_row])
    for i = 0, num_row - 1 do iwork[i] = lr_start[i] end
    iwork.n = num_row
    for i = 0, num_row - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        local index = l_pivot_index[i]
        for k = l_start[i], l_start[i + 1] - 1 do
            local iRow = l_pivot_lookup[l_index[k]]
            local i_put = iwork[iRow]
            iwork[iRow] = i_put + 1
            lr_index[i_put] = index
            lr_value[i_put] = l_value[k]
        end
    end

    -- U pointer
    vecPush(u_start, 0)
    -- u_last_p.assign(&u_start[1], &u_start[num_row + 1])
    for i = 0, num_row - 1 do u_last_p[i] = u_start[i + 1] end
    u_last_p.n = num_row
    vecResize(u_start, num_row)

    -- UR space
    local u_countX = u_index.n
    local ur_stuff_size = update_method == kUpdateMethodFt and 5 or 0
    local ur_count_size = u_countX + ur_stuff_size * num_row
    vecResize(ur_index, ur_count_size)
    vecResize(ur_value, ur_count_size)

    -- UR pointer
    --
    -- NB ur_lastp just being used as temporary storage here
    vecAssign(ur_start, num_row + 1, 0)
    vecAssign(ur_lastp, num_row, 0)
    vecAssign(ur_space, num_row, ur_stuff_size)
    for k = 0, u_countX - 1 do
        local at = u_pivot_lookup[u_index[k]]
        ur_lastp[at] = ur_lastp[at] + 1
    end
    for i = 1, num_row do
        ur_start[i] = ur_start[i - 1] + ur_lastp[i - 1] + ur_stuff_size
    end
    vecResize(ur_start, num_row)

    -- UR element
    --
    -- NB ur_lastp initialised here!
    vecSet(ur_lastp, ur_start)
    for i = 0, num_row - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        local index = u_pivot_index[i]
        for k = u_start[i], u_last_p[i] - 1 do
            local iRow = u_pivot_lookup[u_index[k]]
            local i_put = ur_lastp[iRow]
            ur_lastp[iRow] = i_put + 1
            ur_index[i_put] = index
            ur_value[i_put] = u_value[k]
        end
    end

    -- Re-factor merit
    self.u_merit_x = floor(num_row + (LcountX + u_countX) * 1.5)
    self.u_total_x = u_countX
    if update_method == kUpdateMethodPf then self.u_merit_x = num_row + u_countX * 4 end
    if update_method == kUpdateMethodMpf then self.u_merit_x = num_row + u_countX * 3 end

    -- Clear update buffer
    vecClear(self.pf_pivot_value)
    vecClear(self.pf_pivot_index)
    local pf_start = self.pf_start
    vecClear(pf_start)
    vecPush(pf_start, 0)
    vecClear(self.pf_index)
    vecClear(self.pf_value)

    if not self.refactor_info_.use then
        -- Finally, if not calling buildFinish after refactorizing,
        -- permute the basic variables
        -- iwork.assign(basic_index, basic_index + num_basic)
        for i = 0, num_basic - 1 do iwork[i] = basic_index[i] end
        iwork.n = num_basic
        for i = 0, num_basic - 1 do basic_index[permute[i]] = iwork[i] end
        -- If there are more basic variables than rows, basic_index
        -- should have been permuted so that its last num_basic-num_row
        -- entries are logicals
        --
        -- Add cost of buildFinish to build_synthetic_tick
        self.build_synthetic_tick = self.build_synthetic_tick + num_row * 80 + (LcountX + u_countX) * 60
    end
end

function HFactor:zeroCol(jCol, pivot_multiplier)
    local mc_count_a = self.mc_count_a
    local mc_index = self.mc_index
    local mr_count = self.mr_count
    local a_count = mc_count_a[jCol]
    local a_start = self.mc_start[jCol]
    local a_end = a_start + a_count
    for iEl = a_start, a_end - 1 do
        local iRow = mc_index[iEl]
        -- Remove the column index from this row of the row-wise
        -- matrix. Also decreases the row count
        rowDelete(self, jCol, iRow)
        -- Remove this row from the linked list of rows containing it
        rlinkDel(self, iRow)
        -- Add the this row to the linked list of rows with this reduced
        -- count
        rlinkAdd(self, iRow, mr_count[iRow])
        -- Was assert(abs_value < pivot_tolerance), but this is
        -- conservative, since zeroCol is only used when singularity is
        -- detected as a consequence of |pivot_multiplier| <
        -- pivot_tolerance
    end
    -- Remove the column from the linked list of columns containing it
    clinkDel(self, jCol)
    -- Zero the counts of the active and inactive sections of the column
    mc_count_a[jCol] = 0
    self.mc_count_n[jCol] = 0
end

function HFactor:ftranL(rhs, expected_density, factor_timer_clock_pointer)
    if self.update_method == kUpdateMethodApf then
        rhs:tight()
        rhs:pack()
        self:ftranAPF(rhs)
        rhs:tight()
    end

    -- Determine style of solve
    local num_row = self.num_row
    local current_density = 1.0 * rhs.count * self.inv_num_row
    local sparse_solve = rhs.count < 0 or current_density > kHyperCancel or expected_density > kHyperFtranL
    if sparse_solve then
        -- Alias to RHS
        local rhs_index = rhs.index
        local rhs_array = rhs.array
        -- Alias to factor L
        local l_pivot_index = self.l_pivot_index
        local l_start = self.l_start
        local l_index = self.l_index
        local l_value = self.l_value
        local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
        -- Local accumulation of RHS count
        local rhs_count = 0
        -- Transform
        for i = 0, num_row - 1 do
            local pivotRow = l_pivot_index[i]
            local pivot_multiplier = rhs_array[pivotRow]
            if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
                rhs_index[rhs_count] = pivotRow
                rhs_count = rhs_count + 1
                local start = l_start[i]
                local end_ = l_start[i + 1]
                for k = start, end_ - 1 do
                    local iRow = l_index[k]
                    rhs_array[iRow] = rhs_array[iRow] - pivot_multiplier * l_value[k]
                end
            else
                rhs_array[pivotRow] = 0
            end
        end
        -- Save the count
        rhs.count = rhs_count
    else
        -- Hyper-sparse solve
        solveHyper(num_row, self.l_pivot_lookup, self.l_pivot_index, nil, self.l_start, self.l_start, 1,
            self.l_index, self.l_value, rhs)
    end
end

function HFactor:btranL(rhs, expected_density, factor_timer_clock_pointer)
    -- Determine style of solve
    local num_row = self.num_row
    local current_density = 1.0 * rhs.count * self.inv_num_row
    local sparse_solve = rhs.count < 0 or current_density > kHyperCancel or expected_density > kHyperBtranL
    if sparse_solve then
        -- Alias to RHS
        local rhs_index = rhs.index
        local rhs_array = rhs.array
        -- Alias to factor L
        local l_pivot_index = self.l_pivot_index
        local lr_start = self.lr_start
        local lr_index = self.lr_index
        local lr_value = self.lr_value
        local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
        -- Local accumulation of RHS count
        local rhs_count = 0
        -- Transform
        for i = num_row - 1, 0, -1 do
            local pivotRow = l_pivot_index[i]
            local pivot_multiplier = rhs_array[pivotRow]
            if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
                rhs_index[rhs_count] = pivotRow
                rhs_count = rhs_count + 1
                rhs_array[pivotRow] = pivot_multiplier
                local start = lr_start[i]
                local end_ = lr_start[i + 1]
                for k = start, end_ - 1 do
                    local iRow = lr_index[k]
                    rhs_array[iRow] = rhs_array[iRow] - pivot_multiplier * lr_value[k]
                end
            else
                rhs_array[pivotRow] = 0
            end
        end
        -- Save the count
        rhs.count = rhs_count
    else
        -- Hyper-sparse solve
        solveHyper(num_row, self.l_pivot_lookup, self.l_pivot_index, nil, self.lr_start, self.lr_start, 1,
            self.lr_index, self.lr_value, rhs)
    end

    if self.update_method == kUpdateMethodApf then
        self:btranAPF(rhs)
        rhs:tight()
        rhs:pack()
    end
end

function HFactor:ftranU(rhs, expected_density, factor_timer_clock_pointer)
    local update_method = self.update_method
    -- The update part
    if update_method == kUpdateMethodFt then
        self:ftranFT(rhs)
        rhs:tight()
        rhs:pack()
    elseif update_method == kUpdateMethodMpf then
        self:ftranMPF(rhs)
        rhs:tight()
        rhs:pack()
    end

    -- The regular part
    --
    -- Determine style of solve
    local num_row = self.num_row
    local current_density = 1.0 * rhs.count * self.inv_num_row
    local sparse_solve = rhs.count < 0 or current_density > kHyperCancel or expected_density > kHyperFtranU
    if sparse_solve then
        -- Alias to non constant
        local rhs_synthetic_tick = 0
        -- Alias to RHS
        local rhs_index = rhs.index
        local rhs_array = rhs.array
        -- Alias to factor U
        local u_pivot_index = self.u_pivot_index
        local u_pivot_value = self.u_pivot_value
        local u_start = self.u_start
        local u_end = self.u_last_p
        local u_index = self.u_index
        local u_value = self.u_value
        local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
        -- Local accumulation of RHS count
        local rhs_count = 0
        -- Transform
        local u_pivot_count = u_pivot_index.n
        for i_logic = u_pivot_count - 1, 0, -1 do
            -- Skip void
            local pivotRow = u_pivot_index[i_logic]
            if pivotRow ~= -1 then
                -- Normal part
                local pivot_multiplier = rhs_array[pivotRow]
                if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
                    pivot_multiplier = pivot_multiplier / u_pivot_value[i_logic]
                    rhs_index[rhs_count] = pivotRow
                    rhs_count = rhs_count + 1
                    rhs_array[pivotRow] = pivot_multiplier
                    local start = u_start[i_logic]
                    local end_ = u_end[i_logic]
                    if i_logic >= num_row then
                        rhs_synthetic_tick = rhs_synthetic_tick + (end_ - start)
                    end
                    for k = start, end_ - 1 do
                        local iRow = u_index[k]
                        rhs_array[iRow] = rhs_array[iRow] - pivot_multiplier * u_value[k]
                    end
                else
                    rhs_array[pivotRow] = 0
                end
            end
        end
        -- Save the count
        rhs.count = rhs_count
        rhs.synthetic_tick = rhs.synthetic_tick + rhs_synthetic_tick * 15 + (u_pivot_count - num_row) * 10
    else
        solveHyper(num_row, self.u_pivot_lookup, self.u_pivot_index, self.u_pivot_value, self.u_start,
            self.u_last_p, 0, self.u_index, self.u_value, rhs)
    end
    if update_method == kUpdateMethodPf then
        self:ftranPF(rhs)
        rhs:tight()
        rhs:pack()
    end
end

function HFactor:btranU(rhs, expected_density, factor_timer_clock_pointer)
    local update_method = self.update_method
    if update_method == kUpdateMethodPf then
        self:btranPF(rhs)
    end

    -- The regular part
    --
    -- Determine style of solve
    local num_row = self.num_row
    local current_density = 1.0 * rhs.count * self.inv_num_row
    local sparse_solve = rhs.count < 0 or current_density > kHyperCancel or expected_density > kHyperBtranU
    if sparse_solve then
        -- Alias to non constant
        local rhs_synthetic_tick = 0
        -- Alias to RHS
        local rhs_array = rhs.array
        local rhs_index = rhs.index
        -- Alias to factor U
        local u_pivot_index = self.u_pivot_index
        local u_pivot_value = self.u_pivot_value
        local ur_start = self.ur_start
        local ur_end = self.ur_lastp
        local ur_index = self.ur_index
        local ur_value = self.ur_value
        local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
        -- Local accumulation of RHS count
        local rhs_count = 0
        -- Transform
        local u_pivot_count = u_pivot_index.n
        for i_logic = 0, u_pivot_count - 1 do
            -- Skip void
            local pivotRow = u_pivot_index[i_logic]
            if pivotRow ~= -1 then
                -- Normal part
                local pivot_multiplier = rhs_array[pivotRow]
                if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
                    pivot_multiplier = pivot_multiplier / u_pivot_value[i_logic]
                    rhs_index[rhs_count] = pivotRow
                    rhs_count = rhs_count + 1
                    rhs_array[pivotRow] = pivot_multiplier
                    local start = ur_start[i_logic]
                    local end_ = ur_end[i_logic]
                    if i_logic >= num_row then
                        rhs_synthetic_tick = rhs_synthetic_tick + (end_ - start)
                    end
                    for k = start, end_ - 1 do
                        local iRow = ur_index[k]
                        rhs_array[iRow] = rhs_array[iRow] - pivot_multiplier * ur_value[k]
                    end
                else
                    rhs_array[pivotRow] = 0
                end
            end
        end
        -- Save the count
        rhs.count = rhs_count
        rhs.synthetic_tick = rhs.synthetic_tick + rhs_synthetic_tick * 15 + (u_pivot_count - num_row) * 10
    else
        solveHyper(num_row, self.u_pivot_lookup, self.u_pivot_index, self.u_pivot_value, self.ur_start,
            self.ur_lastp, 0, self.ur_index, self.ur_value, rhs)
    end

    -- The update part
    if update_method == kUpdateMethodFt then
        rhs:tight()
        rhs:pack()
        self:btranFT(rhs)
        rhs:tight()
    end
    if update_method == kUpdateMethodMpf then
        rhs:tight()
        rhs:pack()
        self:btranMPF(rhs)
        rhs:tight()
    end
end

function HFactor:ftranFT(vector)
    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array
    -- Alias to PF buffer
    local pf_pivot_index = self.pf_pivot_index
    local pf_pivot_count = pf_pivot_index.n
    local pf_start = self.pf_start
    local pf_index = self.pf_index
    local pf_value = self.pf_value
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
    for i = 0, pf_pivot_count - 1 do
        local iRow = pf_pivot_index[i]
        local value0 = rhs_array[iRow]
        local value1 = value0
        local start = pf_start[i]
        local end_ = pf_start[i + 1]
        for k = start, end_ - 1 do
            value1 = value1 - rhs_array[pf_index[k]] * pf_value[k]
        end
        -- This would skip the situation where they are both zeros
        if value0 ~= 0 or value1 ~= 0 then
            if value0 == 0 then
                rhs_index[rhs_count] = iRow
                rhs_count = rhs_count + 1
            end
            rhs_array[iRow] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
        end
    end
    -- Save count back
    vector.count = rhs_count
    vector.synthetic_tick = vector.synthetic_tick + pf_pivot_count * 20 + pf_start[pf_pivot_count] * 5
    if floor(pf_start[pf_pivot_count] / (pf_pivot_count + 1)) < 5 then
        vector.synthetic_tick = vector.synthetic_tick + pf_start[pf_pivot_count] * 5
    end
end

function HFactor:btranFT(vector)
    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array
    -- Alias to PF buffer
    local pf_pivot_index = self.pf_pivot_index
    local pf_pivot_count = pf_pivot_index.n
    local pf_start = self.pf_start
    local pf_index = self.pf_index
    local pf_value = self.pf_value
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
    -- Apply row ETA backward
    local rhs_synthetic_tick = 0
    for i = pf_pivot_count - 1, 0, -1 do
        local pivotRow = pf_pivot_index[i]
        local pivot_multiplier = rhs_array[pivotRow]
        if pivot_multiplier ~= 0 then
            local start = pf_start[i]
            local end_ = pf_start[i + 1]
            rhs_synthetic_tick = rhs_synthetic_tick + (end_ - start)
            for k = start, end_ - 1 do
                local iRow = pf_index[k]
                local value0 = rhs_array[iRow]
                local value1 = value0 - pivot_multiplier * pf_value[k]
                if value0 == 0 then
                    rhs_index[rhs_count] = iRow
                    rhs_count = rhs_count + 1
                end
                rhs_array[iRow] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
            end
        end
    end
    vector.synthetic_tick = vector.synthetic_tick + rhs_synthetic_tick * 15 + pf_pivot_count * 10
    -- Save count back
    vector.count = rhs_count
end

function HFactor:ftranPF(vector)
    -- Alias to PF buffer
    local pf_pivot_index = self.pf_pivot_index
    local pf_pivot_count = pf_pivot_index.n
    local pf_pivot_value = self.pf_pivot_value
    local pf_start = self.pf_start
    local pf_index = self.pf_index
    local pf_value = self.pf_value

    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array

    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)
    -- Forwardly
    for i = 0, pf_pivot_count - 1 do
        local pivotRow = pf_pivot_index[i]
        local pivot_multiplier = rhs_array[pivotRow]
        if pivot_multiplier > kHighsTiny or pivot_multiplier < kMinusHighsTiny then
            pivot_multiplier = pivot_multiplier / pf_pivot_value[i]
            rhs_array[pivotRow] = pivot_multiplier
            for k = pf_start[i], pf_start[i + 1] - 1 do
                local index = pf_index[k]
                local value0 = rhs_array[index]
                local value1 = value0 - pivot_multiplier * pf_value[k]
                if value0 == 0 then
                    rhs_index[rhs_count] = index
                    rhs_count = rhs_count + 1
                end
                rhs_array[index] = (value1 < kHighsTiny and value1 > kMinusHighsTiny) and kHighsZero or value1
            end
        end
    end

    -- Save count
    vector.count = rhs_count
end

function HFactor:btranPF(vector)
    -- Alias to PF buffer
    local pf_pivot_index = self.pf_pivot_index
    local pf_pivot_count = pf_pivot_index.n
    local pf_pivot_value = self.pf_pivot_value
    local pf_start = self.pf_start
    local pf_index = self.pf_index
    local pf_value = self.pf_value

    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array

    -- Backwardly
    for i = pf_pivot_count - 1, 0, -1 do
        local pivotRow = pf_pivot_index[i]
        local pivot_multiplier = rhs_array[pivotRow]
        for k = pf_start[i], pf_start[i + 1] - 1 do
            pivot_multiplier = pivot_multiplier - pf_value[k] * rhs_array[pf_index[k]]
        end
        pivot_multiplier = pivot_multiplier / pf_pivot_value[i]

        if rhs_array[pivotRow] == 0 then
            rhs_index[rhs_count] = pivotRow
            rhs_count = rhs_count + 1
        end
        rhs_array[pivotRow] = (pivot_multiplier < kHighsTiny and pivot_multiplier > kMinusHighsTiny) and 1e-100 or
            pivot_multiplier
    end

    -- Save count
    vector.count = rhs_count
end

function HFactor:ftranMPF(vector)
    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array
    local pf_start, pf_index, pf_value = self.pf_start, self.pf_index, self.pf_value
    local pf_pivot_value = self.pf_pivot_value

    -- Forwardly
    local pf_pivot_count = pf_pivot_value.n
    for i = 0, pf_pivot_count - 1 do
        rhs_count = solveMatrixT(pf_start[i * 2 + 1], pf_start[i * 2 + 2], pf_start[i * 2], pf_start[i * 2 + 1],
            pf_index, pf_value, pf_pivot_value[i], rhs_count, rhs_index, rhs_array)
    end

    -- Remove cancellation
    vector.count = rhs_count
end

function HFactor:btranMPF(vector)
    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array
    local pf_start, pf_index, pf_value = self.pf_start, self.pf_index, self.pf_value
    local pf_pivot_value = self.pf_pivot_value

    -- Backwardly
    for i = pf_pivot_value.n - 1, 0, -1 do
        rhs_count = solveMatrixT(pf_start[i * 2], pf_start[i * 2 + 1], pf_start[i * 2 + 1], pf_start[i * 2 + 2],
            pf_index, pf_value, pf_pivot_value[i], rhs_count, rhs_index, rhs_array)
    end

    -- Remove cancellation
    vector.count = rhs_count
end

function HFactor:ftranAPF(vector)
    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array
    local pf_start, pf_index, pf_value = self.pf_start, self.pf_index, self.pf_value
    local pf_pivot_value = self.pf_pivot_value

    -- Backwardly
    local pf_pivot_count = pf_pivot_value.n
    for i = pf_pivot_count - 1, 0, -1 do
        rhs_count = solveMatrixT(pf_start[i * 2 + 1], pf_start[i * 2 + 2], pf_start[i * 2], pf_start[i * 2 + 1],
            pf_index, pf_value, pf_pivot_value[i], rhs_count, rhs_index, rhs_array)
    end

    -- Remove cancellation
    vector.count = rhs_count
end

function HFactor:btranAPF(vector)
    -- Alias to non constant
    local rhs_count = vector.count
    local rhs_index = vector.index
    local rhs_array = vector.array
    local pf_start, pf_index, pf_value = self.pf_start, self.pf_index, self.pf_value
    local pf_pivot_value = self.pf_pivot_value

    -- Forwardly
    local pf_pivot_count = pf_pivot_value.n
    for i = 0, pf_pivot_count - 1 do
        rhs_count = solveMatrixT(pf_start[i * 2], pf_start[i * 2 + 1], pf_start[i * 2 + 1], pf_start[i * 2 + 2],
            pf_index, pf_value, pf_pivot_value[i], rhs_count, rhs_index, rhs_array)
    end
    vector.count = rhs_count
end

-- iRow is the array of the pivotal rows of the linked updates (a vector, zero-based)
function HFactor:updateCFT(aq, ep, iRow)
    --
    -- In the major update loop, the prefix
    --
    -- c(p) = current working pivot
    -- p(p) = previous pivot  (0 =< pp < cp)
    --
    local iwork, dwork = self.iwork, self.dwork
    local u_pivot_lookup, u_pivot_index, u_pivot_value = self.u_pivot_lookup, self.u_pivot_index, self.u_pivot_value
    local u_start, u_last_p, u_index, u_value = self.u_start, self.u_last_p, self.u_index, self.u_value
    local ur_start, ur_lastp, ur_space = self.ur_start, self.ur_lastp, self.ur_space
    local ur_index, ur_value = self.ur_index, self.ur_value
    local pf_pivot_index, pf_start, pf_index, pf_value = self.pf_pivot_index, self.pf_start, self.pf_index,
        self.pf_value

    local num_update = 0
    do
        local vec_ = aq
        while vec_ do
            num_update = num_update + 1
            vec_ = vec_.next
        end
    end

    local aq_work = {}
    local ep_work = {}

    for i = 0, num_update - 1 do
        aq_work[i] = aq
        ep_work[i] = ep
        aq = aq.next
        ep = ep.next
    end

    -- Pivot related buffers
    local pf_np0 = pf_pivot_index.n
    local p_logic = {}
    local p_value = {}
    local p_alpha = {}
    for cp = 0, num_update - 1 do
        local c_row = iRow[cp]
        local i_logic = u_pivot_lookup[c_row]
        p_logic[cp] = i_logic
        p_value[cp] = u_pivot_value[i_logic]
        p_alpha[cp] = aq_work[cp].array[c_row]
    end

    -- Temporary U pointers
    local t_start = {}
    local t_pivot = {}
    t_start[0] = u_index.n

    -- Logically sorted previous row_ep: the pairs (p_logic, cp), as two arrays
    local sorted_pp_first = {}
    local sorted_pp_second = {}
    local sorted_pp_size = 0

    -- Major update loop
    for cp = 0, num_update - 1 do
        -- 1. Expand partial FTRAN result to buffer
        vecClear(iwork)
        local aq_cp = aq_work[cp]
        for i = 0, aq_cp.packCount - 1 do
            local index = aq_cp.packIndex[i]
            local value = aq_cp.packValue[i]
            vecPush(iwork, index)
            dwork[index] = value
        end

        -- 2. Update partial FTRAN result by recent FT matrix
        for pp = 0, cp - 1 do
            local p_row = iRow[pp]
            local value = dwork[p_row]
            local pf_pp = pp + pf_np0
            for i = pf_start[pf_pp], pf_start[pf_pp + 1] - 1 do
                value = value - dwork[pf_index[i]] * pf_value[i]
            end
            vecPush(iwork, p_row) -- OK to duplicate
            dwork[p_row] = value
        end

        -- 3. Store the partial FTRAN result to matrix U
        local ppaq = dwork[iRow[cp]] -- pivot of the partial aq
        dwork[iRow[cp]] = 0
        local u_countX = t_start[cp]
        local u_startX = u_countX
        for at = 0, iwork.n - 1 do
            local index = iwork[at]
            local value = dwork[index]
            dwork[index] = 0 -- This effectively removes all duplication
            if abs(value) > kHighsTiny then
                vecPush(u_index, index)
                vecPush(u_value, value)
            end
        end
        u_countX = u_index.n
        t_start[cp + 1] = u_countX
        t_pivot[cp] = p_value[cp] * p_alpha[cp]

        -- 4. Expand partial BTRAN result to buffer
        vecClear(iwork)
        local ep_cp = ep_work[cp]
        for i = 0, ep_cp.packCount - 1 do
            local index = ep_cp.packIndex[i]
            local value = ep_cp.packValue[i]
            vecPush(iwork, index)
            dwork[index] = value
        end

        -- 5. Delete logical later rows (in logical order)
        for isort = 0, cp - 1 do
            local pp = sorted_pp_second[isort]
            local p_row = iRow[pp]
            local multiplier = -p_value[pp] * dwork[p_row]
            if abs(dwork[p_row]) > kHighsTiny then
                local ep_pp = ep_work[pp]
                for i = 0, ep_pp.packCount - 1 do
                    local index = ep_pp.packIndex[i]
                    local value = ep_pp.packValue[i]
                    vecPush(iwork, index)
                    dwork[index] = dwork[index] + value * multiplier
                end
            end
            dwork[p_row] = 0 -- Force to be 0
        end

        -- 6. Update partial BTRAN result by recent U columns
        for pp = 0, cp - 1 do
            local kpivot = iRow[pp]
            local value = dwork[kpivot]
            for k = t_start[pp], t_start[pp + 1] - 1 do
                value = value - dwork[u_index[k]] * u_value[k]
            end
            value = value / t_pivot[pp]
            vecPush(iwork, kpivot)
            dwork[kpivot] = value -- Again OK to duplicate
        end

        -- 6.x compute current alpha
        local thex = 0
        for k = u_startX, u_countX - 1 do
            local index = u_index[k]
            local value = u_value[k]
            thex = thex + dwork[index] * value
        end
        t_pivot[cp] = ppaq + thex * p_value[cp]

        -- 7. Store BTRAN result to FT elimination, update logic helper
        dwork[iRow[cp]] = 0
        local pivot_multiplier = -p_value[cp]
        for at = 0, iwork.n - 1 do
            local index = iwork[at]
            local value = dwork[index]
            dwork[index] = 0
            if abs(value) > kHighsTiny then
                vecPush(pf_index, index)
                vecPush(pf_value, value * pivot_multiplier)
            end
        end
        vecPush(pf_pivot_index, iRow[cp])
        self.u_total_x = self.u_total_x + pf_index.n - pf_start[pf_start.n - 1]
        vecPush(pf_start, pf_index.n)

        -- 8. Update the sorted ep
        -- sorted_pp.push_back(make_pair(p_logic[cp], cp)); pdqsort(sorted_pp.begin(), sorted_pp.end()):
        -- the list is in order but for the new pair, which is put in its place
        do
            local first, second = p_logic[cp], cp
            local at = sorted_pp_size
            while at > 0 and (sorted_pp_first[at - 1] > first or
                    (sorted_pp_first[at - 1] == first and sorted_pp_second[at - 1] > second)) do
                sorted_pp_first[at] = sorted_pp_first[at - 1]
                sorted_pp_second[at] = sorted_pp_second[at - 1]
                at = at - 1
            end
            sorted_pp_first[at] = first
            sorted_pp_second[at] = second
            sorted_pp_size = sorted_pp_size + 1
        end
    end

    -- Now modify the U matrix
    for cp = 0, num_update - 1 do
        -- 1. Delete pivotal row from U
        local cIndex = iRow[cp]
        local cLogic = p_logic[cp]
        self.u_total_x = self.u_total_x - (ur_lastp[cLogic] - ur_start[cLogic])
        for k = ur_start[cLogic], ur_lastp[cLogic] - 1 do
            -- Find the pivotal position
            local i_logic = u_pivot_lookup[ur_index[k]]
            local i_find = u_start[i_logic]
            local i_last = u_last_p[i_logic] - 1
            u_last_p[i_logic] = i_last
            while i_find <= i_last do
                if u_index[i_find] == cIndex then break end
                i_find = i_find + 1
            end
            -- Put last to find, and delete last
            u_index[i_find] = u_index[i_last]
            u_value[i_find] = u_value[i_last]
        end

        -- 2. Delete pivotal column from UR
        self.u_total_x = self.u_total_x - (u_last_p[cLogic] - u_start[cLogic])
        for k = u_start[cLogic], u_last_p[cLogic] - 1 do
            -- Find the pivotal position
            local i_logic = u_pivot_lookup[u_index[k]]
            local i_find = ur_start[i_logic]
            local i_last = ur_lastp[i_logic] - 1
            ur_lastp[i_logic] = i_last
            while i_find <= i_last do
                if ur_index[i_find] == cIndex then break end
                i_find = i_find + 1
            end
            -- Put last to find, and delete last
            ur_space[i_logic] = ur_space[i_logic] + 1
            ur_index[i_find] = ur_index[i_last]
            ur_value[i_find] = ur_value[i_last]
        end

        -- 3. Insert the (stored) partial FTRAN to the row matrix
        local u_startX = t_start[cp]
        local u_endX = t_start[cp + 1]
        self.u_total_x = self.u_total_x + u_endX - u_startX
        -- Store column as UR elements
        for k = u_startX, u_endX - 1 do
            -- Which ETA file
            local i_logic = u_pivot_lookup[u_index[k]]

            -- Move row to the end if necessary
            if ur_space[i_logic] == 0 then
                -- Make pointers
                local row_start = ur_start[i_logic]
                local row_count = ur_lastp[i_logic] - row_start
                local new_start = ur_index.n
                local new_space = floor(row_count * 1.1 + 5)

                -- Check matrix UR
                vecResize(ur_index, new_start + new_space)
                vecResize(ur_value, new_start + new_space)

                -- Move elements
                local i_from = row_start
                local i_to = new_start
                for at = 0, row_count - 1 do
                    ur_index[i_to + at] = ur_index[i_from + at]
                    ur_value[i_to + at] = ur_value[i_from + at]
                end

                -- Save new pointers
                ur_start[i_logic] = new_start
                ur_lastp[i_logic] = new_start + row_count
                ur_space[i_logic] = new_space - row_count
            end

            -- Put into the next available space
            ur_space[i_logic] = ur_space[i_logic] - 1
            local i_put = ur_lastp[i_logic]
            ur_lastp[i_logic] = i_put + 1
            ur_index[i_put] = cIndex
            ur_value[i_put] = u_value[k]
        end

        -- 4. Save pointers
        vecPush(u_start, u_startX)
        vecPush(u_last_p, u_endX)

        vecPush(ur_start, ur_start[cLogic])
        vecPush(ur_lastp, ur_start[cLogic])
        vecPush(ur_space, ur_space[cLogic] + ur_lastp[cLogic] - ur_start[cLogic])

        u_pivot_lookup[cIndex] = u_pivot_index.n
        u_pivot_index[cLogic] = -1
        vecPush(u_pivot_index, cIndex)
        vecPush(u_pivot_value, t_pivot[cp])
    end

    --    // See if we want refactor
    --    if (u_total_x > u_merit_x && pf_pivot_index.size() > 100)
    --        *hint = 1;
end

function HFactor:updateFT(aq, ep, iRow)
    local u_pivot_lookup, u_pivot_index, u_pivot_value = self.u_pivot_lookup, self.u_pivot_index, self.u_pivot_value
    local u_start, u_last_p, u_index, u_value = self.u_start, self.u_last_p, self.u_index, self.u_value
    local ur_start, ur_lastp, ur_space = self.ur_start, self.ur_lastp, self.ur_space
    local ur_index, ur_value = self.ur_index, self.ur_value
    local pf_pivot_index, pf_start, pf_index, pf_value = self.pf_pivot_index, self.pf_start, self.pf_index,
        self.pf_value

    -- Store pivot
    local p_logic = u_pivot_lookup[iRow]
    local pivot = u_pivot_value[p_logic]
    local alpha = aq.array[iRow]
    u_pivot_index[p_logic] = -1

    -- Delete pivotal row from U
    for k = ur_start[p_logic], ur_lastp[p_logic] - 1 do
        -- Find the pivotal position
        local i_logic = u_pivot_lookup[ur_index[k]]
        local i_find = u_start[i_logic]
        local i_last = u_last_p[i_logic] - 1
        u_last_p[i_logic] = i_last
        while i_find <= i_last do
            if u_index[i_find] == iRow then break end
            i_find = i_find + 1
        end
        -- Put last to find, and delete last
        u_index[i_find] = u_index[i_last]
        u_value[i_find] = u_value[i_last]
    end

    -- Delete pivotal column from UR
    for k = u_start[p_logic], u_last_p[p_logic] - 1 do
        -- Find the pivotal position
        local i_logic = u_pivot_lookup[u_index[k]]
        local i_find = ur_start[i_logic]
        local i_last = ur_lastp[i_logic] - 1
        ur_lastp[i_logic] = i_last
        while i_find <= i_last do
            if ur_index[i_find] == iRow then break end
            i_find = i_find + 1
        end
        -- Put last to find, and delete last
        ur_space[i_logic] = ur_space[i_logic] + 1
        ur_index[i_find] = ur_index[i_last]
        ur_value[i_find] = ur_value[i_last]
    end

    -- Store column to U
    vecPush(u_start, u_index.n)
    local packIndex, packValue = aq.packIndex, aq.packValue
    -- (hand-tuned: the pushes written out, here and for the R matrix below)
    local u_index_n, u_value_n = u_index.n, u_value.n
    for i = 0, aq.packCount - 1 do
        local index = packIndex[i]
        if index ~= iRow then
            u_index[u_index_n] = index
            u_index_n = u_index_n + 1
            u_value[u_value_n] = packValue[i]
            u_value_n = u_value_n + 1
        end
    end
    u_index.n, u_value.n = u_index_n, u_value_n
    vecPush(u_last_p, u_index.n)
    local u_startX = u_start[u_start.n - 1]
    local u_endX = u_last_p[u_last_p.n - 1]
    self.u_total_x = self.u_total_x + u_endX - u_startX + 1

    -- Store column as UR elements
    for k = u_startX, u_endX - 1 do
        -- Which ETA file
        local i_logic = u_pivot_lookup[u_index[k]]

        -- Move row to the end if necessary
        if ur_space[i_logic] == 0 then
            -- Make pointers
            local row_start = ur_start[i_logic]
            local row_count = ur_lastp[i_logic] - row_start
            local new_start = ur_index.n
            local new_space = floor(row_count * 1.1 + 5)

            -- Check matrix UR
            vecResize(ur_index, new_start + new_space)
            vecResize(ur_value, new_start + new_space)

            -- Move elements
            local i_from = row_start
            local i_to = new_start
            for at = 0, row_count - 1 do
                ur_index[i_to + at] = ur_index[i_from + at]
                ur_value[i_to + at] = ur_value[i_from + at]
            end

            -- Save new pointers
            ur_start[i_logic] = new_start
            ur_lastp[i_logic] = new_start + row_count
            ur_space[i_logic] = new_space - row_count
        end

        -- Put into the next available space
        ur_space[i_logic] = ur_space[i_logic] - 1
        local i_put = ur_lastp[i_logic]
        ur_lastp[i_logic] = i_put + 1
        ur_index[i_put] = iRow
        ur_value[i_put] = u_value[k]
    end

    -- Store UR pointers
    vecPush(ur_start, ur_start[p_logic])
    vecPush(ur_lastp, ur_start[p_logic])
    vecPush(ur_space, ur_space[p_logic] + ur_lastp[p_logic] - ur_start[p_logic])

    -- Update pivot count
    u_pivot_lookup[iRow] = u_pivot_index.n
    vecPush(u_pivot_index, iRow)
    vecPush(u_pivot_value, pivot * alpha)

    -- Store row_ep as R matrix
    packIndex, packValue = ep.packIndex, ep.packValue
    local pf_index_n, pf_value_n = pf_index.n, pf_value.n
    for i = 0, ep.packCount - 1 do
        local index = packIndex[i]
        if index ~= iRow then
            pf_index[pf_index_n] = index
            pf_index_n = pf_index_n + 1
            pf_value[pf_value_n] = -packValue[i] * pivot
            pf_value_n = pf_value_n + 1
        end
    end
    pf_index.n, pf_value.n = pf_index_n, pf_value_n
    self.u_total_x = self.u_total_x + pf_index.n - pf_start[pf_start.n - 1]

    -- Store R matrix pivot
    vecPush(pf_pivot_index, iRow)
    vecPush(pf_start, pf_index.n)

    -- Update total countX
    self.u_total_x = self.u_total_x - (u_last_p[p_logic] - u_start[p_logic])
    self.u_total_x = self.u_total_x - (ur_lastp[p_logic] - ur_start[p_logic])

    --    // See if we want refactor
    --    if (u_total_x > u_merit_x && pf_pivot_index.size() > 100)
    --        *hint = 1;
end

-- Returns hint (in and out in the C++)
function HFactor:updatePF(aq, iRow, hint)
    local pf_index, pf_value = self.pf_index, self.pf_value
    -- Check space
    local column_count = aq.packCount
    local variable_index = aq.packIndex
    local columnArray = aq.packValue

    -- Copy the pivotal column
    for i = 0, column_count - 1 do
        local index = variable_index[i]
        local value = columnArray[i]
        if index ~= iRow then
            vecPush(pf_index, index)
            vecPush(pf_value, value)
        end
    end

    -- Save pivot
    vecPush(self.pf_pivot_index, iRow)
    vecPush(self.pf_pivot_value, aq.array[iRow])
    vecPush(self.pf_start, pf_index.n)

    -- Check refactor
    self.u_total_x = self.u_total_x + aq.packCount
    if self.u_total_x > self.u_merit_x then hint = 1 end
    return hint
end

-- Returns hint (in and out in the C++)
function HFactor:updateMPF(aq, ep, iRow, hint)
    local pf_start, pf_index, pf_value = self.pf_start, self.pf_index, self.pf_value
    local u_index, u_value = self.u_index, self.u_value
    -- Store elements
    for i = 0, aq.packCount - 1 do
        vecPush(pf_index, aq.packIndex[i])
        vecPush(pf_value, aq.packValue[i])
    end
    local p_logic = self.u_pivot_lookup[iRow]
    local u_startX = self.u_start[p_logic]
    -- The original reads u_start[p_logic + 1] for the end of the column. For the last pivot that is
    -- one past the end of u_start (buildFinish cuts it to num_row entries), where the memory still
    -- holds the end of U. u_last_p[p_logic] is that same number for every pivot: this update
    -- method leaves U as INVERT made it.
    local u_endX = self.u_last_p[p_logic]
    for k = u_startX, u_endX - 1 do
        vecPush(pf_index, u_index[k])
        vecPush(pf_value, -u_value[k])
    end
    vecPush(pf_index, iRow)
    vecPush(pf_value, -self.u_pivot_value[p_logic])
    vecPush(pf_start, pf_index.n)

    for i = 0, ep.packCount - 1 do
        vecPush(pf_index, ep.packIndex[i])
        vecPush(pf_value, ep.packValue[i])
    end
    vecPush(pf_start, pf_index.n)

    -- Store pivot
    vecPush(self.pf_pivot_value, aq.array[iRow])

    -- Refactor or not
    self.u_total_x = self.u_total_x + aq.packCount + ep.packCount
    if self.u_total_x > self.u_merit_x then hint = 1 end
    return hint
end

function HFactor:updateAPF(aq, ep, iRow)
    local pf_start, pf_index, pf_value = self.pf_start, self.pf_index, self.pf_value
    local num_col = self.num_col
    local a_start, a_index, a_value = self.a_start, self.a_index, self.a_value
    -- Store elements
    for i = 0, aq.packCount - 1 do
        vecPush(pf_index, aq.packIndex[i])
        vecPush(pf_value, aq.packValue[i])
    end

    local variable_out = self.basic_index[iRow]
    if variable_out >= num_col then
        vecPush(pf_index, variable_out - num_col)
        vecPush(pf_value, -1)
    else
        for k = a_start[variable_out], a_start[variable_out + 1] - 1 do
            vecPush(pf_index, a_index[k])
            vecPush(pf_value, -a_value[k])
        end
    end
    vecPush(pf_start, pf_index.n)

    for i = 0, ep.packCount - 1 do
        vecPush(pf_index, ep.packIndex[i])
        vecPush(pf_value, ep.packValue[i])
    end
    vecPush(pf_start, pf_index.n)

    -- Store pivot
    vecPush(self.pf_pivot_value, aq.array[iRow])
end

function HFactor:getInvert()
    local invert = InvertibleRepresentation.new()
    for at = 1, #invertible_representation_fields do
        local field = invertible_representation_fields[at]
        invert[field] = vecCopy(self[field])
    end
    return invert
end

function HFactor:setInvert(invert)
    for at = 1, #invertible_representation_fields do
        local field = invertible_representation_fields[at]
        vecSet(self[field], invert[field])
    end
end

--
-- util/HFactorRefactor.cpp
--

-- Rebuild using refactor information
function HFactor:rebuild(factor_timer_clock_pointer)
    -- Check that the refactorization information should be used
    --
    -- 0. Clear L and U factor
    --
    self:luClear()

    local num_row, num_col = self.num_row, self.num_col
    local a_start, a_index, a_value = self.a_start, self.a_index, self.a_value
    local basic_index = self.basic_index
    local pivot_tolerance = self.pivot_tolerance
    local l_start, l_index, l_value = self.l_start, self.l_index, self.l_value
    local l_pivot_index, l_pivot_lookup = self.l_pivot_index, self.l_pivot_lookup
    local u_pivot_index, u_pivot_value = self.u_pivot_index, self.u_pivot_value
    local u_start, u_index, u_value = self.u_start, self.u_index, self.u_value
    local refactor_info_ = self.refactor_info_
    local pivot_row_, pivot_var_, pivot_type_ = refactor_info_.pivot_row, refactor_info_.pivot_var,
        refactor_info_.pivot_type

    self.nwork = 0
    self.basis_matrix_num_el = 0
    local stage = num_row
    local rank_deficiency = 0
    local has_pivot = {}
    for i = 0, num_row - 1 do has_pivot[i] = false end
    -- Take build_synthetic_tick from the refactor info so that this
    -- refactorization doesn't look unrealistically cheap.
    self.build_synthetic_tick = refactor_info_.build_synthetic_tick
    -- Check that the refactorization info has been set up
    for iK = 0, num_row - 1 do
        local iRow = pivot_row_[iK]
        local iVar = pivot_var_[iK]
        local pivot_type = pivot_type_[iK]
        local markowitz = false

        if pivot_type == kPivotLogical or pivot_type == kPivotUnit then
            if pivot_type == kPivotLogical then
                --
                -- 1.1 Logical column
                self.basis_matrix_num_el = self.basis_matrix_num_el + 1
            elseif pivot_type == kPivotUnit then
                --
                -- 1.2 (Structural) unit column
                self.basis_matrix_num_el = self.basis_matrix_num_el + 1
            end
            -- 1.3 Record unit column
            vecPush(l_start, l_index.n)
            vecPush(u_pivot_index, iRow)
            vecPush(u_pivot_value, 1)
            vecPush(u_start, u_index.n)
        elseif pivot_type == kPivotRowSingleton or pivot_type == kPivotColSingleton then
            --
            -- Row or column singleton
            local start = a_start[iVar]
            local end_ = a_start[iVar + 1]
            -- Find where the pivot is
            local pivot_k = -1
            for k = start, end_ - 1 do
                if a_index[k] == iRow then
                    pivot_k = k
                    break
                end
            end
            -- Check that the pivot isn't too small. Shouldn't happen since
            -- this is refactorization
            --
            -- (If the recorded pivot is not in the column at all, the C++ reads a_value[-1]: here
            -- that counts as a pivot that is too small.)
            local abs_pivot = pivot_k >= 0 and abs(a_value[pivot_k]) or 0
            if pivot_k < 0 or abs_pivot < pivot_tolerance then
                rank_deficiency = self.nwork + 1
                return rank_deficiency
            end
            if pivot_type == kPivotRowSingleton then
                --
                -- 2.2 Deal with row singleton
                local pivot_multiplier = 1 / a_value[pivot_k]
                for section = 0, 1 do
                    local p0 = section == 0 and start or pivot_k + 1
                    local p1 = section == 0 and pivot_k or end_
                    for k = p0, p1 - 1 do
                        local local_iRow = a_index[k]
                        if not has_pivot[local_iRow] then
                            vecPush(l_index, local_iRow)
                            vecPush(l_value, a_value[k] * pivot_multiplier)
                        else
                            vecPush(u_index, local_iRow)
                            vecPush(u_value, a_value[k])
                        end
                    end
                end
                vecPush(l_start, l_index.n)
                vecPush(u_pivot_index, iRow)
                vecPush(u_pivot_value, a_value[pivot_k])
                vecPush(u_start, u_index.n)
            else
                --
                -- 2.3 Deal with column singleton
                for k = start, pivot_k - 1 do
                    vecPush(u_index, a_index[k])
                    vecPush(u_value, a_value[k])
                end
                for k = pivot_k + 1, end_ - 1 do
                    vecPush(u_index, a_index[k])
                    vecPush(u_value, a_value[k])
                end
                vecPush(l_start, l_index.n)
                vecPush(u_pivot_index, iRow)
                vecPush(u_pivot_value, a_value[pivot_k])
                vecPush(u_start, u_index.n)
            end
        else
            -- pivot_type == kPivotMarkowitz
            stage = iK
            markowitz = true
        end
        if markowitz then break end
        basic_index[iRow] = iVar
        has_pivot[iRow] = true
    end
    if stage < num_row then
        -- Handle the remaining Markowitz pivots
        --
        -- First of all complete the L factor with identity columns so
        -- that FtranL counts the RHS entries in rows that don't yet have
        -- pivots by running to completion. In the hyper-sparse code,
        -- these will HOPEFULLY be skipped
        --
        -- There are already l_start entries for the first stage rows, but
        -- l_pivot_index is not assigned, as u_pivot_index gets copied into it
        vecResize(l_start, num_row + 1)
        for iK = stage, num_row - 1 do l_start[iK + 1] = l_start[iK] end
        vecResize(l_pivot_index, num_row)
        for iK = 0, num_row - 1 do l_pivot_index[iK] = pivot_row_[iK] end
        -- To do hyper-sparse FtranL operations, have to set up l_pivot_lookup.
        vecResize(l_pivot_lookup, num_row)
        for iRow = 0, num_row - 1 do
            l_pivot_lookup[l_pivot_index[iRow]] = iRow
        end
        -- Need to know whether to consider matrix entries for FtranL
        -- operation. Initially these correspond to all the rows without
        -- pivots
        local not_in_bump = {}
        for i = 0, num_row - 1 do not_in_bump[i] = has_pivot[i] end
        -- Monitor density of FtranL result to possibly switch from exploiting
        -- hyper-sparsity
        local expected_density = 0.0
        -- Initialise a HVector in which the L and U entries of the
        -- pivotal column will be formed
        local column = HVector.new()
        column:setup(num_row)
        local column_index, column_array = column.index, column.array
        for iK = stage, num_row - 1 do
            local iRow = pivot_row_[iK]
            local iVar = pivot_var_[iK]
            -- Set up the column for the FtranL. It contains the matrix
            -- entries in rows without pivots, and the remaining entries
            -- start forming the U column
            column:clear()
            local start = a_start[iVar]
            local end_ = a_start[iVar + 1]
            for iEl = start, end_ - 1 do
                local local_iRow = a_index[iEl]
                if not_in_bump[local_iRow] then
                    vecPush(u_index, local_iRow)
                    vecPush(u_value, a_value[iEl])
                else
                    column_index[column.count] = local_iRow
                    column.count = column.count + 1
                    column_array[local_iRow] = a_value[iEl]
                end
            end
            -- Perform FtranL, but don't time it!
            self:ftranL(column, expected_density)
            -- Update the running average density
            local local_density = (1.0 * column.count) / num_row
            expected_density = kRunningAverageMultiplier * local_density +
                (1 - kRunningAverageMultiplier) * expected_density
            -- Strip out small values
            column:tight()
            -- Now form the column of L
            --
            -- Find the pivot
            local pivot_k = -1
            start = 0
            end_ = column.count
            for k = start, end_ - 1 do
                if column_index[k] == iRow then
                    pivot_k = k
                    break
                end
            end
            -- Check that the pivot isn't too small. Shouldn't happen since
            -- this is refactorization
            local abs_pivot = abs(column_array[iRow])
            if abs_pivot < pivot_tolerance then
                rank_deficiency = num_row - iK
                return rank_deficiency
            end
            local pivot_multiplier = 1 / column_array[iRow]
            for section = 0, 1 do
                local p0 = section == 0 and start or pivot_k + 1
                local p1 = section == 0 and pivot_k or end_
                for k = p0, p1 - 1 do
                    local local_iRow = column_index[k]
                    if not has_pivot[local_iRow] then
                        vecPush(l_index, local_iRow)
                        vecPush(l_value, column_array[local_iRow] * pivot_multiplier)
                    else
                        vecPush(u_index, local_iRow)
                        vecPush(u_value, column_array[local_iRow])
                    end
                end
            end
            l_start[iK + 1] = l_index.n
            vecPush(u_pivot_index, iRow)
            vecPush(u_pivot_value, column_array[iRow])
            vecPush(u_start, u_index.n)
            basic_index[iRow] = iVar
            has_pivot[iRow] = true
        end
    end
    self:buildFinish()
    return 0
end

--
-- util/HFactorExtend.cpp
--

-- Updates instance with respect to new columns in the
-- constraint matrix (assuming columns are nonbasic)
function HFactor:addCols(num_new_col)
    self:invalidAMatrixAction()
    self.num_col = self.num_col + num_new_col
end

-- Updates instance with respect to nonbasic columns in the
-- constraint matrix being deleted
function HFactor:deleteNonbasicCols(num_deleted_col)
    self:invalidAMatrixAction()
    self.num_col = self.num_col - num_deleted_col
end

-- Updates instance with respect to new rows in the
-- constraint matrix (assuming slacks are basic)
--
-- HiGHS never gets here (kExtendInvertWhenAddingRows is false, and the function asserts that it
-- is true), and the function is not finished there: it still prints its progress (dropped here),
-- and it puts each new entry of L into the column whose position in l_start is the index of the
-- entry's pivotal row, which is the right column only where INVERT pivoted on row i in its step i.
-- So BTRAN (which uses the row-wise copy) is right afterwards, FTRAN in general is not. The port
-- follows the original.
--
-- It needs HighsSparseMatrix (H.HighsSparseMatrix, H.MatrixFormat), which it reads when called,
-- since that file is not needed for anything else here.
function HFactor:addRows(ar_matrix)
    self:invalidAMatrixAction()
    local num_row, num_col = self.num_row, self.num_col
    local basic_index = self.basic_index
    local num_new_row = ar_matrix.num_row_
    local new_num_row = num_row + num_new_row

    -- Need to know where (if) a column is basic
    local in_basis = {}
    for iCol = 0, num_col - 1 do in_basis[iCol] = -1 end
    for iRow = 0, num_row - 1 do
        local iVar = basic_index[iRow]
        if iVar < num_col then in_basis[iVar] = iRow end
    end

    -- Create a row-wise sparse matrix containing the new rows of the L
    -- matrix - so that a column-wise version can be created (after
    -- inserting the rows into the LR matrix) allowing the cew column
    -- entries to be inserted efficiently into the L matrix
    local new_lr_rows = H.HighsSparseMatrix.new()
    new_lr_rows.format_ = H.MatrixFormat.kRowwise
    new_lr_rows.num_col_ = num_row
    local expected_density = 0.0
    local rhs = HVector.new()
    rhs:setup(num_row)
    local lr_start, lr_index, lr_value = self.lr_start, self.lr_index, self.lr_value
    for inewRow = 0, num_new_row - 1 do
        -- Prepare RHS for system U^T.v = r
        rhs:clear()
        rhs.packFlag = true
        for iEl = ar_matrix.start_[inewRow], ar_matrix.start_[inewRow + 1] - 1 do
            local iCol = ar_matrix.index_[iEl]
            local basis_index = in_basis[iCol]
            if basis_index >= 0 then
                rhs.array[basis_index] = ar_matrix.value_[iEl]
                rhs.index[rhs.count] = basis_index
                rhs.count = rhs.count + 1
            end
        end
        -- Solve U^T.v = r
        self:btranU(rhs, expected_density)
        local local_density = (1.0 * rhs.count) / num_row
        expected_density = kRunningAverageMultiplier * local_density +
            (1 - kRunningAverageMultiplier) * expected_density
        rhs:tight()
        --
        -- Append v to the matrix containing the new rows of L
        local rhs_num_nz = rhs.count
        for iX = 0, rhs_num_nz - 1 do
            local iCol = rhs.index[iX]
            vecPush(new_lr_rows.index_, iCol)
            vecPush(new_lr_rows.value_, rhs.array[iCol])
        end
        vecPush(new_lr_rows.start_, new_lr_rows.index_.n)
        new_lr_rows.num_row_ = new_lr_rows.num_row_ + 1

        --
        -- Append v to the L matrix
        for iX = 0, rhs_num_nz - 1 do
            local iCol = rhs.index[iX]
            vecPush(lr_index, iCol)
            vecPush(lr_value, rhs.array[iCol])
        end
        vecPush(lr_start, lr_index.n)
    end
    -- Now create a column-wise copy of the new rows
    local new_lr_cols = new_lr_rows:getColwise()

    --
    -- Insert the column-wise copy into the L matrix
    --
    -- Add pivot indices for the new columns
    local l_pivot_index, l_pivot_lookup = self.l_pivot_index, self.l_pivot_lookup
    local l_start, l_index, l_value = self.l_start, self.l_index, self.l_value
    vecResize(l_pivot_index, new_num_row)
    for iCol = num_row, new_num_row - 1 do l_pivot_index[iCol] = iCol end
    --
    -- Add starts for the identity columns
    local l_matrix_new_num_nz = lr_index.n
    vecResize(l_start, new_num_row + 1)
    local to_el = l_matrix_new_num_nz
    for iCol = num_row + 1, new_num_row do l_start[iCol] = l_matrix_new_num_nz end
    --
    -- Insert the new entries, remembering to offset the index values by
    -- num_row, since new_lr_cols only has the new rows
    vecResize(l_index, l_matrix_new_num_nz)
    vecResize(l_value, l_matrix_new_num_nz)
    for iCol = num_row - 1, 0, -1 do
        local from_el = l_start[iCol + 1]
        l_start[iCol + 1] = to_el
        for iEl = new_lr_cols.start_[iCol + 1] - 1, new_lr_cols.start_[iCol], -1 do
            to_el = to_el - 1
            l_index[to_el] = num_row + new_lr_cols.index_[iEl]
            l_value[to_el] = new_lr_cols.value_[iEl]
        end
        for iEl = from_el - 1, l_start[iCol], -1 do
            to_el = to_el - 1
            l_index[to_el] = l_index[iEl]
            l_value[to_el] = l_value[iEl]
        end
    end
    vecResize(l_pivot_lookup, new_num_row)
    for iRow = num_row, new_num_row - 1 do l_pivot_lookup[l_pivot_index[iRow]] = iRow end
    -- Now update the U matrix with identity rows and columns
    -- Allocate space for U factor
    --
    -- Now add pivots corresponding to identity columns in U. The use of
    -- most arrays in U is self-evident, except for U(R)lastp, which is
    -- (one more than) the end of the index/value array that's applied
    -- in the *tranU. Here it needs to be equal to the start since there
    -- are no non-pivotal entries
    --
    local u_pivot_lookup, u_pivot_index, u_pivot_value = self.u_pivot_lookup, self.u_pivot_index, self.u_pivot_value
    local u_start, u_last_p, u_index = self.u_start, self.u_last_p, self.u_index
    local ur_start, ur_lastp, ur_space = self.ur_start, self.ur_lastp, self.ur_space
    local ur_index, ur_value = self.ur_index, self.ur_value

    local u_countX = u_index.n
    local u_pivot_lookup_offset = u_pivot_index.n - num_row
    for iRow = num_row, new_num_row - 1 do
        vecPush(u_pivot_lookup, u_pivot_lookup_offset + iRow)
        vecPush(u_pivot_index, iRow)
        vecPush(u_pivot_value, 1)
        vecPush(u_start, u_countX)
        vecPush(u_last_p, u_countX)
    end

    -- Now, to extend UR
    --
    -- UR space
    --
    -- Borrowing names from buildFinish()
    local ur_stuff_size = self.update_method == kUpdateMethodFt and 5 or 0
    local ur_size = ur_index.n
    local ur_count_size = ur_size + ur_stuff_size * num_new_row
    vecResize(ur_index, ur_count_size)
    vecResize(ur_value, ur_count_size)

    -- Need to refer to just the new UR vectors
    local ur_cur_num_vec = ur_start.n
    local ur_new_num_vec = ur_cur_num_vec + num_new_row
    -- UR pointer
    --
    -- Allow space to the start of new rows, including the start for the
    -- fictitious ur_new_num_vec'th row
    vecResize(ur_start, ur_new_num_vec + 1)
    for iRow = ur_cur_num_vec + 1, ur_new_num_vec do
        ur_start[iRow] = ur_size
    end
    -- NB ur_temp plays the role of ur_lastp when it could be used as
    -- temporary storage in buildFinish()
    local ur_temp = {}
    for iRow = 0, ur_new_num_vec - 1 do ur_temp[iRow] = 0 end
    --
    -- ur_space has its new entries assigned (to ur_stuff_size) as in
    -- buildFinish()
    vecResize(ur_space, ur_new_num_vec)
    for iRow = ur_cur_num_vec, ur_new_num_vec - 1 do ur_space[iRow] = ur_stuff_size end
    -- Compute ur_temp exactly as in buildFinish()
    for k = 0, u_countX - 1 do
        local at = u_pivot_lookup[u_index[k]]
        ur_temp[at] = ur_temp[at] + 1
    end
    local iStart = ur_size
    ur_start[ur_cur_num_vec] = iStart
    for iRow = ur_cur_num_vec + 1, ur_new_num_vec do
        local gap = ur_temp[iRow - 1] + ur_stuff_size
        ur_start[iRow] = iStart + gap
        iStart = iStart + gap
    end
    -- Lose the start for the fictitious ur_new_num_vec'th row
    vecResize(ur_start, ur_new_num_vec)
    -- Resize ur_lastp and initialise its new entries to be the ur_start
    -- values since the rows are empty
    vecResize(ur_lastp, ur_new_num_vec)
    for iRow = ur_cur_num_vec, ur_new_num_vec - 1 do ur_lastp[iRow] = ur_start[iRow] end
    --
    -- Increase the number of rows in HFactor
    self.num_row = self.num_row + num_new_row
end

--
-- util/HFactorUtils.cpp
--

-- Action to take when pointers to the A matrix are no longer valid
function HFactor:invalidAMatrixAction()
    self.a_matrix_valid = false
    refactorInfoClear(self.refactor_info_)
end

-- These print the factors, the active submatrix and vectors in HiGHS: the port has no output.
function HFactor:reportLu(l_u_or_both, full) end

function HFactor:reportIntVector(name, entry) end

function HFactor:reportDoubleVector(name, entry) end

function HFactor:reportAsm() end
