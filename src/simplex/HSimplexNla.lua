-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HSimplexNla.h, HSimplexNla.cpp, HSimplexNlaFreeze.cpp,
-- HSimplexNlaProductForm.cpp and HSimplexNlaDebug.cpp, HiGHS 1.16.0. MIT licence.
--
-- Interface to HFactor allowing non-HFactor updates, NLA-only scaling and shifting of NLA
-- analysis below simplex level.
--
-- How the port carries the C++ over:
--
--   * `local nla = H.HSimplexNla.new()`. Members keep their names: lp_, scale_, basic_index_,
--     options_, timer_, analysis_, factor_, report_, build_synthetic_tick_, update_,
--     simplex_iterate_. Everything is private in the C++ with HEkk, HEkkDual and HEkkPrimal as
--     friends; nothing is hidden here.
--   * The pointers are the tables themselves: lp_ is the HighsLp, scale_ its scale_ table (nil for
--     NULL), basic_index_ the vector of the basic variables (SimplexBasis.basicIndex_), which the
--     factor permutes in place. A pointer to the scale of an LP is only as good as that table: code
--     that gives an LP another scale_ table has to call setLpAndScalePointers again, as HiGHS does
--     whenever the LP has moved.
--   * setPointers(for_lp, factor_a_matrix, basic_index, options, timer, analysis): nil where the
--     C++ passes NULL (the default), and then that pointer is left as it is.
--   * update(aq, ep, iRow, hint): `HighsInt* iRow` is the row as a number; `HighsInt* hint` is in
--     and out, so it is passed and returned: hint = nla:update(aq, ep, iRow, hint).
--     ProductFormUpdate:update(aq, iRow) returns the hint, as in C++.
--   * sparseLoopStyle(count, dim) returns use_indices, to_entry (HighsInt& to_entry).
--   * debugReportInvertSolutionError has two overloads, told apart by the first argument: a string
--     (source, transposed, solve_error_norm, residual_error_norm, force) or a boolean
--     (transposed, true_solution, solution, residual, force).
--   * The arguments for timing (factor_timer_clock_pointer) keep their places and are passed on
--     to HFactor, which ignores them. The reports (reportArray, reportVector, reportArraySparse,
--     reportPackValue) do nothing: the port has no output.
local H = LibILP.highs

local HVector = H.HVector
local HFactor = H.HFactor
local vec, vecPush, vecClear, vecCopy = H.vec, H.vecPush, H.vecClear, H.vecCopy
local abs, sqrt = math.abs, math.sqrt
local stdmax = H.stdmax

local HighsDebugStatus = H.HighsDebugStatus
local kHighsTiny = H.kHighsTiny
local kHighsDebugLevelCheap = H.kHighsDebugLevelCheap
local kHighsDebugLevelCostly = H.kHighsDebugLevelCostly
local kHighsDebugLevelExpensive = H.kHighsDebugLevelExpensive
local kRebuildReasonNo = H.kRebuildReasonNo
local kRebuildReasonUpdateLimitReached = H.kRebuildReasonUpdateLimitReached
local kRebuildReasonPossiblySingularBasis = H.kRebuildReasonPossiblySingularBasis

H.kReportItemLimit = 25
local kDensityForIndexing = 0.4
H.kDensityForIndexing = kDensityForIndexing

--
-- HSimplexNlaProductForm.cpp: product form update methods for simplex NLA
--

local kProductFormExtraEntries = 1000
local kProductFormMaxUpdates = 50
local kProductFormPivotTolerance = 1e-8
H.kProductFormExtraEntries = kProductFormExtraEntries
H.kProductFormMaxUpdates = kProductFormMaxUpdates
H.kProductFormPivotTolerance = kProductFormPivotTolerance

local ProductFormUpdate = {}
ProductFormUpdate.__index = ProductFormUpdate
H.ProductFormUpdate = ProductFormUpdate

function ProductFormUpdate.new()
    return setmetatable({
        valid_ = false,
        num_row_ = 0,
        update_count_ = 0,
        pivot_index_ = vec(),
        pivot_value_ = vec(),
        start_ = vec(),
        index_ = vec(),
        value_ = vec(),
    }, ProductFormUpdate)
end

function ProductFormUpdate:clear()
    self.valid_ = false
    self.num_row_ = 0
    self.update_count_ = 0
    vecClear(self.pivot_index_)
    vecClear(self.pivot_value_)
    vecClear(self.start_)
    vecClear(self.index_)
    vecClear(self.value_)
end

function ProductFormUpdate:setup(num_row, expected_density)
    self.valid_ = true
    self.num_row_ = num_row
    self.update_count_ = 0
    vecPush(self.start_, 0)
    -- (HiGHS reserves space for the entries here: nothing to do for a table)
end

function ProductFormUpdate:update(aq, pivot_row)
    if self.update_count_ >= kProductFormMaxUpdates then return kRebuildReasonUpdateLimitReached end
    local aq_array, aq_index = aq.array, aq.index
    local pivot = aq_array[pivot_row]
    if abs(pivot) < kProductFormPivotTolerance then return kRebuildReasonPossiblySingularBasis end
    vecPush(self.pivot_index_, pivot_row)
    vecPush(self.pivot_value_, pivot)
    local index_, value_ = self.index_, self.value_
    for iX = 0, aq.count - 1 do
        local iRow = aq_index[iX]
        if iRow ~= pivot_row then
            vecPush(index_, iRow)
            vecPush(value_, aq_array[iRow])
        end
    end
    vecPush(self.start_, index_.n)
    self.update_count_ = self.update_count_ + 1
    return kRebuildReasonNo
end

function ProductFormUpdate:btran(rhs)
    if not self.valid_ then return end
    local rhs_array, rhs_index = rhs.array, rhs.index
    local start_, index_, value_ = self.start_, self.index_, self.value_
    local pivot_index_, pivot_value_ = self.pivot_index_, self.pivot_value_
    for iX = self.update_count_ - 1, 0, -1 do
        local pivot_index = pivot_index_[iX]
        local pivot_value = rhs_array[pivot_index]
        for iEl = start_[iX], start_[iX + 1] - 1 do
            pivot_value = pivot_value - value_[iEl] * rhs_array[index_[iEl]]
        end
        pivot_value = pivot_value / pivot_value_[iX]
        if rhs_array[pivot_index] == 0 then
            rhs_index[rhs.count] = pivot_index
            rhs.count = rhs.count + 1
        end
        rhs_array[pivot_index] = (abs(pivot_value) < kHighsTiny) and 1e-100 or pivot_value
    end
end

function ProductFormUpdate:ftran(rhs)
    if not self.valid_ then return end
    -- Use the zeroed rhs.cwork to record whether a row is in the index
    -- list. If RHS fill-in occurs in a row, then we have to add it to
    -- the list. We're not tracking cancellation, so we don't need to
    -- know where a row appears in the list
    local in_index = rhs.cwork
    local rhs_array, rhs_index = rhs.array, rhs.index
    for iX = 0, rhs.count - 1 do in_index[rhs_index[iX]] = true end

    local start_, index_, value_ = self.start_, self.index_, self.value_
    local pivot_index_, pivot_value_ = self.pivot_index_, self.pivot_value_
    for iX = 0, self.update_count_ - 1 do
        local pivot_index = pivot_index_[iX]
        local pivot_value = rhs_array[pivot_index]
        if abs(pivot_value) > kHighsTiny then
            pivot_value = pivot_value / pivot_value_[iX]
            rhs_array[pivot_index] = pivot_value
            for iEl = start_[iX], start_[iX + 1] - 1 do
                local iRow = index_[iEl]
                rhs_array[iRow] = rhs_array[iRow] - pivot_value * value_[iEl]
                if not in_index[iRow] then
                    in_index[iRow] = true
                    rhs_index[rhs.count] = iRow
                    rhs.count = rhs.count + 1
                end
            end
        else
            rhs_array[pivot_index] = 0
        end
    end
    -- Reset the in_index entries used to point into the index list
    for iX = 0, rhs.count - 1 do in_index[rhs_index[iX]] = false end
end

--
-- HSimplexNlaFreeze.cpp
--

local SimplexIterate = {}
SimplexIterate.__index = SimplexIterate
H.SimplexIterate = SimplexIterate

function SimplexIterate.new()
    return setmetatable({
        valid_ = false,
        basis_ = H.SimplexBasis.new(),
        invert_ = H.InvertibleRepresentation.new(),
        dual_edge_weight_ = vec(),
    }, SimplexIterate)
end

function SimplexIterate:clear()
    self.valid_ = false
    self.basis_:clear()
    self.invert_:clear()
    vecClear(self.dual_edge_weight_)
end

--
-- HSimplexNla.cpp
--

local HSimplexNla = {}
HSimplexNla.__index = HSimplexNla
H.HSimplexNla = HSimplexNla

function HSimplexNla.new()
    return setmetatable({
        -- Pointers:
        lp_ = nil,
        scale_ = nil,
        basic_index_ = nil,
        options_ = nil,
        timer_ = nil,
        analysis_ = nil,

        -- Class data members
        factor_ = HFactor.new(),

        report_ = false,

        build_synthetic_tick_ = 0,

        update_ = ProductFormUpdate.new(),

        -- Simplex iterate data
        simplex_iterate_ = SimplexIterate.new(),
    }, HSimplexNla)
end

function HSimplexNla:setup(lp, basic_index, options, timer, analysis, factor_a_matrix, factor_pivot_threshold)
    self:setLpAndScalePointers(lp)
    self.basic_index_ = basic_index
    self.options_ = options
    self.timer_ = timer
    self.analysis_ = analysis
    self.report_ = false
    self.factor_:setupGeneral(self.lp_.num_col_, self.lp_.num_row_, self.lp_.num_row_, factor_a_matrix.start_,
        factor_a_matrix.index_, factor_a_matrix.value_, self.basic_index_, factor_pivot_threshold,
        self.options_.factor_pivot_tolerance, self.options_.highs_debug_level, self.options_.log_options)
end

function HSimplexNla:setLpAndScalePointers(for_lp)
    self.lp_ = for_lp
    self.scale_ = nil
    if for_lp.scale_.has_scaling and not for_lp.is_scaled_ then self.scale_ = for_lp.scale_ end
end

function HSimplexNla:setBasicIndexPointers(basic_index)
    self.basic_index_ = basic_index
    self.factor_.basic_index = basic_index
end

function HSimplexNla:setPointers(for_lp, factor_a_matrix, basic_index, options, timer, analysis)
    self:setLpAndScalePointers(for_lp)
    if factor_a_matrix then self.factor_:setupMatrix(factor_a_matrix) end
    if basic_index then self.basic_index_ = basic_index end
    if options then self.options_ = options end
    if timer then self.timer_ = timer end
    if analysis then self.analysis_ = analysis end
end

function HSimplexNla:clear()
    self.lp_ = nil
    self.scale_ = nil
    self.basic_index_ = nil
    self.options_ = nil
    self.timer_ = nil
    self.analysis_ = nil
    self.report_ = false
    self.build_synthetic_tick_ = 0
end

function HSimplexNla:invert()
    -- (no factor timer clock: the port has no timers)
    local factor_timer_clock_pointer = nil
    local rank_deficiency = self.factor_:build(factor_timer_clock_pointer)
    -- Must not have timed out
    self.build_synthetic_tick_ = self.factor_.build_synthetic_tick
    return rank_deficiency
end

function HSimplexNla:btran(rhs, expected_density, factor_timer_clock_pointer)
    self:applyBasisMatrixColScale(rhs)
    self:btranInScaledSpace(rhs, expected_density, factor_timer_clock_pointer)
    self:applyBasisMatrixRowScale(rhs)
end

function HSimplexNla:ftran(rhs, expected_density, factor_timer_clock_pointer)
    self:applyBasisMatrixRowScale(rhs)
    self:ftranInScaledSpace(rhs, expected_density, factor_timer_clock_pointer)
    self:applyBasisMatrixColScale(rhs)
end

function HSimplexNla:btranInScaledSpace(rhs, expected_density, factor_timer_clock_pointer)
    self.factor_:btranCall(rhs, expected_density, factor_timer_clock_pointer)
end

function HSimplexNla:ftranInScaledSpace(rhs, expected_density, factor_timer_clock_pointer)
    self.factor_:ftranCall(rhs, expected_density, factor_timer_clock_pointer)
end

function HSimplexNla:update(aq, ep, iRow, hint)
    self.factor_.refactor_info_:clear()
    if not self.update_.valid_ then
        hint = self.factor_:update(aq, ep, iRow, hint)
    else
        hint = self.update_:update(aq, iRow)
    end
    return hint
end

function HSimplexNla:rowEp2NormInScaledSpace(iRow, row_ep)
    local scale_ = self.scale_
    if scale_ == nil then return row_ep:norm2() end
    local row_scale = scale_.row
    -- Get the 2-norm of row_ep in the scaled space
    --
    -- Determine the scaling that was applied to the unit RHS before
    -- scaled BTRAN. This must be unapplied to all components of the
    -- result.
    local col_scale_value = self:basicColScaleFactor(iRow)
    -- Now compute the 2-norm of row_ep in the scaled space, unapplying
    -- the scaling that was applied after BTRAN
    local row_ep_2norm = 0
    local use_row_indices, to_entry = self:sparseLoopStyle(row_ep.count, self.lp_.num_row_)
    local row_ep_index, row_ep_array = row_ep.index, row_ep.array
    for iEntry = 0, to_entry - 1 do
        local lc_iRow = use_row_indices and row_ep_index[iEntry] or iEntry
        local value_in_scaled_space = row_ep_array[lc_iRow] / (row_scale[lc_iRow] * col_scale_value)
        row_ep_2norm = row_ep_2norm + value_in_scaled_space * value_in_scaled_space
    end
    return row_ep_2norm
end

function HSimplexNla:transformForUpdate(aq, ep, variable_in, row_out)
    if self.scale_ == nil then return end
    -- For (\hat)aq, UPDATE needs packValue and array[row_out] to
    -- correspond to \bar{B}^{-1}(R.aq.cq), but CB.\bar{B}^{-1}(R.aq)
    -- has been computed.
    --
    -- Hence packValue and array[row_out] need to be scaled by cq;
    --
    -- array[row_out] has to be unscaled by the corresponding entry of
    -- CB
    local cq_scale_factor = self:variableScaleFactor(variable_in)

    local aq_packValue = aq.packValue
    for ix = 0, aq.packCount - 1 do aq_packValue[ix] = aq_packValue[ix] * cq_scale_factor end
    --
    -- Now focus on the pivot value, aq->array[row_out]
    -- First scale by cq
    local aq_array = aq.array
    aq_array[row_out] = aq_array[row_out] * cq_scale_factor
    --
    -- Also have to unscale by cp
    local cp_scale_factor = self:basicColScaleFactor(row_out)
    aq_array[row_out] = aq_array[row_out] / cp_scale_factor
    -- For (\hat)ep, UPDATE needs packValue to correspond to
    -- \bar{B}^{-T}ep, but R.\bar{B}^{-T}(CB.ep) has been computed.
    --
    -- Hence packValue needs to be unscaled by cp
    local ep_packValue = ep.packValue
    for ix = 0, ep.packCount - 1 do ep_packValue[ix] = ep_packValue[ix] / cp_scale_factor end
end

function HSimplexNla:variableScaleFactor(iVar)
    local scale_ = self.scale_
    if scale_ == nil then return 1.0 end
    local num_col = self.lp_.num_col_
    if iVar < num_col then return scale_.col[iVar] end
    return 1.0 / scale_.row[iVar - num_col]
end

function HSimplexNla:basicColScaleFactor(iCol)
    if self.scale_ == nil then return 1.0 end
    return self:variableScaleFactor(self.basic_index_[iCol])
end

function HSimplexNla:pivotInScaledSpace(aq, variable_in, row_out)
    return aq.array[row_out] * self:variableScaleFactor(variable_in) /
        self:variableScaleFactor(self.basic_index_[row_out])
end

function HSimplexNla:setPivotThreshold(new_pivot_threshold) self.factor_:setPivotThreshold(new_pivot_threshold) end

function HSimplexNla:passLpPointer(lp) self.lp_ = lp end

function HSimplexNla:passScalePointer(scale) self.scale_ = scale end

function HSimplexNla:applyBasisMatrixRowScale(rhs)
    local scale_ = self.scale_
    if scale_ == nil then return end
    local row_scale = scale_.row
    local use_row_indices, to_entry = self:sparseLoopStyle(rhs.count, self.lp_.num_row_)
    local rhs_index, rhs_array = rhs.index, rhs.array
    for iEntry = 0, to_entry - 1 do
        local iRow = use_row_indices and rhs_index[iEntry] or iEntry
        rhs_array[iRow] = rhs_array[iRow] * row_scale[iRow]
    end
end

function HSimplexNla:applyBasisMatrixColScale(rhs)
    local scale_ = self.scale_
    if scale_ == nil then return end
    local col_scale = scale_.col
    local row_scale = scale_.row
    local num_col = self.lp_.num_col_
    local basic_index_ = self.basic_index_
    local use_row_indices, to_entry = self:sparseLoopStyle(rhs.count, self.lp_.num_row_)
    local rhs_index, rhs_array = rhs.index, rhs.array
    for iEntry = 0, to_entry - 1 do
        local iCol = use_row_indices and rhs_index[iEntry] or iEntry
        local iVar = basic_index_[iCol]
        if iVar < num_col then
            rhs_array[iCol] = rhs_array[iCol] * col_scale[iVar]
        else
            rhs_array[iCol] = rhs_array[iCol] / row_scale[iVar - num_col]
        end
    end
end

function HSimplexNla:unapplyBasisMatrixRowScale(rhs)
    local scale_ = self.scale_
    if scale_ == nil then return end
    local row_scale = scale_.row
    local use_row_indices, to_entry = self:sparseLoopStyle(rhs.count, self.lp_.num_row_)
    local rhs_index, rhs_array = rhs.index, rhs.array
    for iEntry = 0, to_entry - 1 do
        local iRow = use_row_indices and rhs_index[iEntry] or iEntry
        rhs_array[iRow] = rhs_array[iRow] / row_scale[iRow]
    end
end

function HSimplexNla:addCols(updated_lp)
    -- Adding columns is easy, since they are nonbasic
    --
    -- Set the pointers for the LP and scaling. The pointer to the
    -- vector of basic variables isn't updated, since it hasn't been
    -- resized. The HFactor matrix isn't needed until reinversion has to
    -- be performed
    self:setLpAndScalePointers(updated_lp)
end

function HSimplexNla:addRows(updated_lp, basic_index, scaled_ar_matrix)
    -- Adding rows is not so easy, since their slacks are basic
    --
    -- Set the pointers for the LP, scaling and basic variables. The
    -- HFactor matrix isn't needed until reinversion has to be performed
    self:setLpAndScalePointers(updated_lp)
    self.basic_index_ = basic_index
    self.factor_.basic_index = basic_index
    self.factor_:addRows(scaled_ar_matrix)
end

function HSimplexNla:sparseLoopStyle(count, dim)
    -- Parameter to decide whether to use just the values in a HVector, or
    -- use the indices of their nonzeros
    local use_indices = count >= 0 and count < kDensityForIndexing * dim
    if use_indices then return true, count end
    return false, dim
end

-- Reports: no output in the port
function HSimplexNla:reportArray(message, offset, vector, force) end

function HSimplexNla:reportVector(message, num_index, vector_value, vector_index, force) end

function HSimplexNla:reportArraySparse(message, offset, vector, force) end

function HSimplexNla:reportPackValue(message, vector, force) end

function HSimplexNla:debugCheckData(message)
    local options_ = self.options_
    if options_.highs_debug_level < kHighsDebugLevelCheap then return HighsDebugStatus.kOk end
    local lp_ = self.lp_
    local scale_ = self.scale_
    local check_lp = lp_
    local factor_ = self.factor_
    local factor_Astart = factor_:getAstart()
    local factor_Aindex = factor_:getAindex()
    local factor_Avalue = factor_:getAvalue()

    if scale_ == nil then
        -- (the factor must hold the vectors of the LP's matrix themselves)
        local error0_found = factor_Astart ~= lp_.a_matrix_.start_
        local error1_found = factor_Aindex ~= lp_.a_matrix_.index_
        local error2_found = factor_Avalue ~= lp_.a_matrix_.value_
        local error_found = error0_found or error1_found or error2_found
        if error_found then return HighsDebugStatus.kLogicalError end
    else
        check_lp = lp_:copy()
        check_lp:applyScale()
    end
    local check_start = check_lp.a_matrix_.start_
    for iCol = 0, check_lp.num_col_ do
        if check_start[iCol] ~= factor_Astart[iCol] then return HighsDebugStatus.kLogicalError end
    end
    local nnz = check_lp:numNz()
    local check_index = check_lp.a_matrix_.index_
    for iEl = 0, nnz - 1 do
        if check_index[iEl] ~= factor_Aindex[iEl] then return HighsDebugStatus.kLogicalError end
    end
    local check_value = check_lp.a_matrix_.value_
    for iEl = 0, nnz - 1 do
        if check_value[iEl] ~= factor_Avalue[iEl] then return HighsDebugStatus.kLogicalError end
    end
    return HighsDebugStatus.kOk
end

--
-- HSimplexNlaFreeze.cpp
--

function HSimplexNla:putInvert()
    self.simplex_iterate_.valid_ = true
    self.simplex_iterate_.invert_ = self.factor_:getInvert()
end

function HSimplexNla:getInvert() self.factor_:setInvert(self.simplex_iterate_.invert_) end

--
-- HSimplexNlaDebug.cpp: debugging code for simplex NLA
--

local kResidualLargeError = 1e-8
local kResidualExcessiveError = sqrt(kResidualLargeError)

local kSolveLargeError = 1e-8
local kSolveExcessiveError = sqrt(kSolveLargeError)

-- HVector residual = rhs: the copy is only used through its array, so the work
-- buffers of the vector are not copied
local function copyOfVector(from)
    local to = HVector.new()
    to.size = from.size
    to.count = from.count
    to.index = vecCopy(from.index)
    to.array = vecCopy(from.array)
    to.synthetic_tick = from.synthetic_tick
    to.packFlag = from.packFlag
    return to
end

function HSimplexNla:debugCheckInvert(message, alt_debug_level)
    if alt_debug_level == nil then alt_debug_level = -1 end
    -- Sometimes a value other than highs_debug_level is passed as
    -- alt_debug_level, either to force debugging, or to limit
    -- debugging. If no value is passed, then alt_debug_level = -1, and
    -- highs_debug_level is used
    local options_ = self.options_
    local use_debug_level = (alt_debug_level >= 0) and alt_debug_level or options_.highs_debug_level
    if use_debug_level < kHighsDebugLevelCostly then return HighsDebugStatus.kNotChecked end
    -- If highs_debug_level isn't being used, then indicate that it's
    -- being forced, and also force reporting of OK errors
    local force = alt_debug_level > options_.highs_debug_level

    local return_status = HighsDebugStatus.kOk

    local lp_ = self.lp_
    local num_row = lp_.num_row_
    local num_col = lp_.num_col_
    local a_matrix_start = lp_.a_matrix_.start_
    local a_matrix_index = lp_.a_matrix_.index_
    local a_matrix_value = lp_.a_matrix_.value_
    local basic_index = self.basic_index_

    local column = HVector.new()
    local rhs = HVector.new()
    column:setup(num_row)
    rhs:setup(num_row)
    local residual
    local expected_density = 1

    -- random_ftran_test
    do
        -- Solve for a random solution
        local random = H.HighsRandom.new(1)
        -- Solve Bx=b
        column:clear()
        rhs:clear()
        column.count = -1
        local rhs_array, rhs_index, column_array = rhs.array, rhs.index, column.array
        for iRow = 0, num_row - 1 do
            rhs_index[rhs.count] = iRow
            rhs.count = rhs.count + 1
            local value = random:fraction()
            column_array[iRow] = value
            local iCol = basic_index[iRow]
            if iCol < num_col then
                for iEl = a_matrix_start[iCol], a_matrix_start[iCol + 1] - 1 do
                    local index = a_matrix_index[iEl]
                    rhs_array[index] = rhs_array[index] + value * a_matrix_value[iEl]
                end
            else
                local index = iCol - num_col
                rhs_array[index] = rhs_array[index] + value
            end
        end
        residual = copyOfVector(rhs)
        self:ftran(rhs, expected_density)

        return_status = self:debugReportInvertSolutionError(false, column, rhs, residual, force)
    end

    -- random_btran_test
    do
        -- Solve B^Tx=b
        rhs:clear()
        local rhs_array, rhs_index, column_array = rhs.array, rhs.index, column.array
        for iRow = 0, num_row - 1 do
            rhs_index[rhs.count] = iRow
            rhs.count = rhs.count + 1
            local iCol = basic_index[iRow]
            if iCol < num_col then
                for iEl = a_matrix_start[iCol], a_matrix_start[iCol + 1] - 1 do
                    rhs_array[iRow] = rhs_array[iRow] + column_array[a_matrix_index[iEl]] * a_matrix_value[iEl]
                end
            else
                rhs_array[iRow] = rhs_array[iRow] + column_array[iCol - num_col]
            end
        end
        residual = copyOfVector(rhs)
        self:btran(rhs, expected_density)

        return_status = self:debugReportInvertSolutionError(true, column, rhs, residual, force)
    end

    if use_debug_level < kHighsDebugLevelExpensive then return return_status end

    expected_density = 0
    local inverse_error_norm = 0
    local residual_error_norm = 0
    -- test_inverse_ftran
    do
        -- Solve BX=B
        for iRow = 0, num_row - 1 do
            local iCol = basic_index[iRow]
            column:clear()
            column.packFlag = true
            local column_array, column_index = column.array, column.index
            if iCol < num_col then
                for k = a_matrix_start[iCol], a_matrix_start[iCol + 1] - 1 do
                    local index = a_matrix_index[k]
                    column_array[index] = a_matrix_value[k]
                    column_index[column.count] = index
                    column.count = column.count + 1
                end
            else
                local index = iCol - num_col
                column_array[index] = 1.0
                column_index[column.count] = index
                column.count = column.count + 1
            end
            local lc_residual = copyOfVector(column)
            self:ftran(column, expected_density)
            local inverse_col_error_norm = 0
            for lc_iRow = 0, num_row - 1 do
                local ckValue = (lc_iRow == iRow) and 1 or 0
                local inverse_error = abs(column_array[lc_iRow] - ckValue)
                inverse_col_error_norm = stdmax(inverse_error, inverse_col_error_norm)
            end
            inverse_error_norm = stdmax(inverse_col_error_norm, inverse_error_norm)
            local residual_col_error_norm = self:debugInvertResidualError(false, column, lc_residual)
            residual_error_norm = stdmax(residual_col_error_norm, residual_error_norm)
        end
        return_status = self:debugReportInvertSolutionError("inverse", false, inverse_error_norm,
            residual_error_norm, force)
    end

    -- test_inverse_btran
    do
        -- Solve B^TX=B^T
        inverse_error_norm = 0
        residual_error_norm = 0
        for iRow = 0, num_row - 1 do
            column:clear()
            column.packFlag = true
            local column_array, column_index = column.array, column.index
            for iCol = 0, num_row - 1 do
                local iVar = basic_index[iCol]
                if iVar < num_col then
                    for k = a_matrix_start[iVar], a_matrix_start[iVar + 1] - 1 do
                        if a_matrix_index[k] == iRow then
                            column_array[iCol] = a_matrix_value[k]
                            break
                        end
                    end
                else
                    if iVar == num_col + iRow then column_array[iCol] = 1.0 end
                end
            end
            for iCol = 0, num_row - 1 do
                if column_array[iCol] ~= 0 then
                    column_index[column.count] = iCol
                    column.count = column.count + 1
                end
            end
            local lc_residual = copyOfVector(column)
            self:btran(column, expected_density)
            local inverse_col_error_norm = 0
            for lc_iRow = 0, num_row - 1 do
                local value = column_array[lc_iRow]
                local ckValue = (lc_iRow == iRow) and 1 or 0
                local inverse_error = abs(value - ckValue)
                inverse_col_error_norm = stdmax(inverse_error, inverse_col_error_norm)
            end
            inverse_error_norm = stdmax(inverse_col_error_norm, inverse_error_norm)
            local residual_col_error_norm = self:debugInvertResidualError(true, column, lc_residual)
            residual_error_norm = stdmax(residual_col_error_norm, residual_error_norm)
        end
        return_status = self:debugReportInvertSolutionError("inverse", true, inverse_error_norm,
            residual_error_norm, force)
    end

    return return_status
end

function HSimplexNla:debugInvertResidualError(transposed, solution, residual)
    local lp_ = self.lp_
    local num_row = lp_.num_row_
    local num_col = lp_.num_col_
    local a_matrix_start = lp_.a_matrix_.start_
    local a_matrix_index = lp_.a_matrix_.index_
    local a_matrix_value = lp_.a_matrix_.value_
    local basic_index = self.basic_index_
    local solution_array, residual_array = solution.array, residual.array

    if transposed then
        for iRow = 0, num_row - 1 do
            local iCol = basic_index[iRow]
            if iCol < num_col then
                for iEl = a_matrix_start[iCol], a_matrix_start[iCol + 1] - 1 do
                    local index = a_matrix_index[iEl]
                    local value = solution_array[index]
                    residual_array[iRow] = residual_array[iRow] - value * a_matrix_value[iEl]
                end
            else
                local index = iCol - num_col
                local value = solution_array[index]
                residual_array[iRow] = residual_array[iRow] - value
            end
        end
    else
        for iRow = 0, num_row - 1 do
            local value = solution_array[iRow]
            local iCol = basic_index[iRow]
            if iCol < num_col then
                for iEl = a_matrix_start[iCol], a_matrix_start[iCol + 1] - 1 do
                    local index = a_matrix_index[iEl]
                    residual_array[index] = residual_array[index] - value * a_matrix_value[iEl]
                end
            else
                local index = iCol - num_col
                residual_array[index] = residual_array[index] - value
            end
        end
    end

    local residual_error_norm = 0
    for iRow = 0, num_row - 1 do
        local residual_error = abs(residual_array[iRow])
        residual_error_norm = stdmax(residual_error, residual_error_norm)
    end
    return residual_error_norm
end

-- The two overloads, told apart by the first argument:
--
--   debugReportInvertSolutionError(transposed, true_solution, solution, residual, force)
--   debugReportInvertSolutionError(source, transposed, solve_error_norm, residual_error_norm, force)
function HSimplexNla:debugReportInvertSolutionError(a1, a2, a3, a4, a5)
    if type(a1) ~= "string" then
        local transposed, true_solution, solution, residual, force = a1, a2, a3, a4, a5
        local num_row = self.lp_.num_row_
        local solve_error_norm = 0
        local solution_array, true_solution_array = solution.array, true_solution.array
        for iRow = 0, num_row - 1 do
            local solve_error = abs(solution_array[iRow] - true_solution_array[iRow])
            solve_error_norm = stdmax(solve_error, solve_error_norm)
        end
        local residual_error_norm = self:debugInvertResidualError(transposed, solution, residual)

        return self:debugReportInvertSolutionError("random solution", transposed, solve_error_norm,
            residual_error_norm, force)
    end
    local residual_error_norm = a4
    local return_status = HighsDebugStatus.kOk
    -- (the size of the solve error is only reported)
    if residual_error_norm ~= 0 then
        if residual_error_norm > kResidualExcessiveError then
            return_status = HighsDebugStatus.kError
        elseif residual_error_norm > kResidualLargeError then
            return_status = HighsDebugStatus.kWarning
        end
    end
    return return_status
end
