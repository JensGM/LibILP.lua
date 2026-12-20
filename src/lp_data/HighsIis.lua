-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsIis.cpp and HighsIis.h, HiGHS 1.16.0. MIT licence.
--
-- Irreducible infeasible subsystems: the enums IisBoundStatus and IisModelStatus, the struct
-- HighsIisInfo and the class HighsIis (the trivial and row-value checks, the deletion filter of
-- compute, deduce, setLp, setStatus and the checks indexStatusOk, lpDataOk and lpOk). The
-- strategies from a dual ray and from the LP (the elasticity filter) are in the class Highs
-- (lp_data/HighsInterface.cpp: getIisInterface, elasticityFilter), which calls these methods.
--
--   local iis = H.HighsIis.new()
--   iis:copy(), iis:assign(other)        the copy constructor and the copy assignment
--   iis:compute(lp, options, callback [, basis])          basis nil for the null pointer
--   lower, upper, iis_status, search_return_status =
--       iis:processBoundRelaxation(highs, row_deletion, drop_lower, iX, lower, upper, iis_status,
--                                  search_return_status)
--       (the four C++ references are passed in and returned, in the order of the parameters)
--
-- The constants are bare in H, and also fields of their enum: H.kIisBoundStatusLower,
-- H.IisBoundStatus.kIisBoundStatusLower, H.kIisModelStatusIrreducible, H.kIisDevReport.
--
-- compute and lpOk solve LPs with a Highs object (H.Highs, read when they are called). report
-- only printed (printf): it does nothing. reportIteration and reportFinal log through
-- highsLogUser, as HiGHS does. assert is dropped.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
local HighsLogType = H.HighsLogType
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local vec, vecNew, vecAssign, vecPush, vecClear, vecCopy, vecResize =
    H.vec, H.vecNew, H.vecAssign, H.vecPush, H.vecClear, H.vecCopy, H.vecResize
local fabs = math.abs
local band = bit.band

local function enum(name, values)
    H[name] = values
    for key, value in pairs(values) do H[key] = value end
end

-- Read from H when called: io/HighsIO and the class Highs
local function highsLogUser(...) return H.highsLogUser(...) end
local function highsFormatToString(...) return H.highsFormatToString(...) end
local function newHighs()
    local Highs = H.Highs
    if Highs == nil or Highs.new == nil then H.notPorted("Highs") end
    return Highs.new()
end

-- std::min, std::max: the first argument unless the second is strictly smaller (larger)
local function min(a, b)
    if b < a then return b end
    return a
end
local function max(a, b)
    if a < b then return b end
    return a
end

-- to = from (the copy assignment of a std::vector), into the table `to`
local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    to.n = n
end

H.kIisDevReport = false
local kIisDevReport = H.kIisDevReport

enum("IisBoundStatus", {
    kIisBoundStatusDropped = -1,
    kIisBoundStatusNull = 0,
    kIisBoundStatusFree = 1,
    kIisBoundStatusLower = 2,
    kIisBoundStatusUpper = 3,
    kIisBoundStatusBoxed = 4,
})

enum("IisModelStatus", {
    kIisModelStatusFeasible = -1,
    kIisModelStatusUnknown = 0,
    kIisModelStatusTimeLimit = 1,
    kIisModelStatusReducible = 2,
    kIisModelStatusIrreducible = 3,
})

local kIisBoundStatusDropped = H.kIisBoundStatusDropped
local kIisBoundStatusNull = H.kIisBoundStatusNull
local kIisBoundStatusFree = H.kIisBoundStatusFree
local kIisBoundStatusLower = H.kIisBoundStatusLower
local kIisBoundStatusUpper = H.kIisBoundStatusUpper
local kIisBoundStatusBoxed = H.kIisBoundStatusBoxed
local kIisModelStatusFeasible = H.kIisModelStatusFeasible
local kIisModelStatusUnknown = H.kIisModelStatusUnknown
local kIisModelStatusTimeLimit = H.kIisModelStatusTimeLimit
local kIisModelStatusReducible = H.kIisModelStatusReducible
local kIisModelStatusIrreducible = H.kIisModelStatusIrreducible
local kIisStrategyMin = H.kIisStrategyMin
local kIisStrategyColPriority = H.kIisStrategyColPriority
local kIisStatusNotInConflict = H.kIisStatusNotInConflict
local kIisStatusMaybeInConflict = H.kIisStatusMaybeInConflict
local kIisStatusInConflict = H.kIisStatusInConflict

-- struct HighsIisInfo

local HighsIisInfo = {}
HighsIisInfo.__index = HighsIisInfo
H.HighsIisInfo = HighsIisInfo

function HighsIisInfo.new()
    return setmetatable({
        num_lp_solved = 0,
        sum_simplex_iteration_counts = 0,
        min_simplex_iteration_count = 0,
        max_simplex_iteration_count = 0,
        sum_simplex_times = 0.0,
        min_simplex_time = 0.0,
        max_simplex_time = 0.0,
        -- IIS logging state (persist across calls)
        iis_last_disptime = -kHighsInf,
        iis_num_disp_lines = 0,
    }, HighsIisInfo)
end

function HighsIisInfo:assign(info)
    for key, value in pairs(info) do self[key] = value end
    return self
end

function HighsIisInfo:copy() return HighsIisInfo.new():assign(self) end

function HighsIisInfo:clear()
    self.num_lp_solved = 0
    self.sum_simplex_iteration_counts = 0
    self.min_simplex_iteration_count = 0
    self.max_simplex_iteration_count = 0
    self.sum_simplex_times = 0.0
    self.min_simplex_time = 0.0
    self.max_simplex_time = 0.0
    -- Reset IIS logging state
    self.iis_last_disptime = -kHighsInf
    self.iis_num_disp_lines = 0
end

function HighsIisInfo:update(simplex_time, simplex_iterations)
    if self.num_lp_solved == 0 then
        self.min_simplex_iteration_count = kHighsIInf
        self.min_simplex_time = kHighsInf
    end
    self.num_lp_solved = self.num_lp_solved + 1
    self.sum_simplex_times = self.sum_simplex_times + simplex_time
    self.min_simplex_time = min(simplex_time, self.min_simplex_time)
    self.max_simplex_time = max(simplex_time, self.max_simplex_time)
    self.sum_simplex_iteration_counts = self.sum_simplex_iteration_counts + simplex_iterations
    self.min_simplex_iteration_count = min(simplex_iterations, self.min_simplex_iteration_count)
    self.max_simplex_iteration_count = max(simplex_iterations, self.max_simplex_iteration_count)
end

-- class HighsIis

local HighsIis = {}
HighsIis.__index = HighsIis
H.HighsIis = HighsIis

function HighsIis.new()
    return setmetatable({
        valid_ = false,
        -- (not initialised in C++ until clearData: kIisModelStatusUnknown here)
        status_ = kIisModelStatusUnknown,
        strategy_ = kIisStrategyMin,
        col_index_ = vec(),
        row_index_ = vec(),
        col_bound_ = vec(),
        row_bound_ = vec(),
        col_status_ = vec(),
        row_status_ = vec(),
        info_ = HighsIisInfo.new(),
        model_ = H.HighsModel.new(),
    }, HighsIis)
end

function HighsIis:assign(iis)
    self.valid_ = iis.valid_
    self.status_ = iis.status_
    self.strategy_ = iis.strategy_
    vecSet(self.col_index_, iis.col_index_)
    vecSet(self.row_index_, iis.row_index_)
    vecSet(self.col_bound_, iis.col_bound_)
    vecSet(self.row_bound_, iis.row_bound_)
    vecSet(self.col_status_, iis.col_status_)
    vecSet(self.row_status_, iis.row_status_)
    self.info_:assign(iis.info_)
    self.model_:assign(iis.model_)
    return self
end

function HighsIis:copy() return HighsIis.new():assign(self) end

function HighsIis:clearData()
    self.valid_ = false
    self.status_ = kIisModelStatusUnknown
    self.strategy_ = kIisStrategyMin
    vecClear(self.col_index_)
    vecClear(self.row_index_)
    vecClear(self.col_bound_)
    vecClear(self.row_bound_)
    vecClear(self.col_status_)
    vecClear(self.row_status_)
    self.model_:clear()
end

function HighsIis:clear()
    self:clearData()
    self.info_:clear()
end

function HighsIis:clearLogInfo()
    self.info_.iis_last_disptime = -kHighsInf
    self.info_.iis_num_disp_lines = 0
end

function HighsIis:invalid(lp)
    self:clear()
    vecAssign(self.col_status_, lp.num_col_, kIisStatusMaybeInConflict)
    vecAssign(self.row_status_, lp.num_row_, kIisStatusMaybeInConflict)
end

function HighsIis:iisBoundStatusToString(bound_status)
    if bound_status == kIisBoundStatusDropped then return "Dropped" end
    if bound_status == kIisBoundStatusNull then return "   Null" end
    if bound_status == kIisBoundStatusFree then return "   Free" end
    if bound_status == kIisBoundStatusLower then return "  Lower" end
    if bound_status == kIisBoundStatusUpper then return "  Upper" end
    if bound_status == kIisBoundStatusBoxed then return "  Boxed" end
    return "*****"
end

function HighsIis:iisModelStatusToString(model_status)
    if model_status == kIisModelStatusFeasible then return "Feasible" end
    if model_status == kIisModelStatusUnknown then return "Unknown" end
    if model_status == kIisModelStatusTimeLimit then return "Time limit reached" end
    if model_status == kIisModelStatusReducible then return "Reducible" end
    if model_status == kIisModelStatusIrreducible then return "Irreducible" end
    return "*****"
end

-- (prints the IIS with printf in HiGHS: dropped)
function HighsIis:report(message, lp) end

function HighsIis:reportIteration(options, iter, num_rows_remaining, force)
    local output_flag = options.log_options.output_flag
    if not output_flag then return end
    local info_ = self.info_
    local min_interval = 5.0
    local runtime = info_.sum_simplex_times
    if not force and info_.iis_last_disptime > -0.5 * kHighsInf and
        runtime - info_.iis_last_disptime < min_interval then
        return
    end
    -- Update last time only when we actually print a line
    info_.iis_last_disptime = runtime
    local gap = 17
    local w_iter = #"Iteration" + 2
    local w_rows = #"Rows" + gap
    local w_time = #"Runtime" + gap

    -- Print header every 20 lines (and on first line)
    if info_.iis_num_disp_lines % 20 == 0 then
        -- "%*s%*s%*s\n": the widths are written into the format
        highsLogUser(options.log_options, HighsLogType.kInfo,
            "%" .. w_iter .. "s%" .. w_rows .. "s%" .. w_time .. "s\n", "Iteration", "Rows", "Runtime")
    end
    info_.iis_num_disp_lines = info_.iis_num_disp_lines + 1
    local time_string = highsFormatToString("%.2fs", runtime)
    highsLogUser(options.log_options, HighsLogType.kInfo,
        "%" .. w_iter .. "d%" .. w_rows .. "d%" .. w_time .. "s\n", iter, num_rows_remaining, time_string)
end

function HighsIis:reportFinal(options)
    local output_flag = options.log_options.output_flag
    if not output_flag then return end
    local log_options = options.log_options
    -- Align colons by padding labels to the same width
    local kLabelWidth = 19
    local label = "%-" .. kLabelWidth .. "s"
    highsLogUser(log_options, HighsLogType.kInfo, "\n")
    highsLogUser(log_options, HighsLogType.kInfo, label .. " : %s\n", "IIS status",
        self:iisModelStatusToString(self.status_))
    highsLogUser(log_options, HighsLogType.kInfo, label .. " : %d\n", "Rows", self.row_index_.n)
    highsLogUser(log_options, HighsLogType.kInfo, label .. " : %d\n", "Columns", self.col_index_.n)
    highsLogUser(log_options, HighsLogType.kInfo, label .. " : %.2fs\n", "HiGHS run time",
        self.info_.sum_simplex_times)
end

function HighsIis:addCol(col, status)
    if status == nil then status = kIisBoundStatusNull end
    vecPush(self.col_index_, col)
    vecPush(self.col_bound_, status)
end

function HighsIis:addRow(row, status)
    if status == nil then status = kIisBoundStatusNull end
    vecPush(self.row_index_, row)
    vecPush(self.row_bound_, status)
end

function HighsIis:removeCol(col)
    local num_col = self.col_index_.n
    self.col_index_[col] = self.col_index_[num_col - 1]
    vecResize(self.col_index_, num_col - 1)
end

function HighsIis:removeRow(row)
    local num_row = self.row_index_.n
    self.row_index_[row] = self.row_index_[num_row - 1]
    vecResize(self.row_index_, num_row - 1)
end

function HighsIis:trivial(lp, options)
    self:clear()
    local col_priority = band(kIisStrategyColPriority, options.iis_strategy) ~= 0
    for k = 0, 1 do
        if (col_priority and k == 0) or (not col_priority and k == 1) then
            -- Loop over columns first
            for iCol = 0, lp.num_col_ - 1 do
                if lp.col_lower_[iCol] - lp.col_upper_[iCol] > 2 * options.primal_feasibility_tolerance then
                    self:addCol(iCol, kIisBoundStatusBoxed)
                    break
                end
            end
            if self.col_index_.n > 0 then break end
        else
            -- Loop over rows first
            for iRow = 0, lp.num_row_ - 1 do
                if lp.row_lower_[iRow] - lp.row_upper_[iRow] > 2 * options.primal_feasibility_tolerance then
                    self:addRow(iRow, kIisBoundStatusBoxed)
                    break
                end
            end
            if self.row_index_.n > 0 then break end
        end
    end
    local num_iis_col = self.col_index_.n
    local num_iis_row = self.row_index_.n
    -- If one is found then we've found an IIS
    if num_iis_col + num_iis_row > 0 then
        -- Should have found exactly 1
        self.valid_ = true
        self.status_ = kIisModelStatusIrreducible
        self.strategy_ = options.iis_strategy
        return true
    end
    -- Now look for empty rows that cannot have zero activity
    local count = vec()
    -- Get the row counts
    local a_matrix_ = lp.a_matrix_
    if a_matrix_:isColwise() then
        vecAssign(count, lp.num_row_, 0)
        for iCol = 0, lp.num_col_ - 1 do
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                local iRow = a_matrix_.index_[iEl]
                count[iRow] = count[iRow] + 1
            end
        end
    else
        for iRow = 0, lp.num_row_ - 1 do
            vecPush(count, a_matrix_.start_[iRow + 1] - a_matrix_.start_[iRow])
        end
    end
    for iRow = 0, lp.num_row_ - 1 do
        if count[iRow] <= 0 then
            if lp.row_lower_[iRow] > options.primal_feasibility_tolerance then
                self:addRow(iRow, kIisBoundStatusLower)
            elseif lp.row_upper_[iRow] < -options.primal_feasibility_tolerance then
                self:addRow(iRow, kIisBoundStatusUpper)
            end
            if self.row_index_.n > 0 then
                -- If one is found then we've found an IIS
                self.valid_ = true
                self.status_ = kIisModelStatusIrreducible
                self.strategy_ = options.iis_strategy
                return true
            end
        end
    end
    return false
end

function HighsIis:rowValueBounds(lp, options)
    -- Look for infeasible rows based on row value bounds
    self:clear()
    local a_matrix_ = lp.a_matrix_
    local lower_value = vec()
    local upper_value = vec()
    if a_matrix_:isColwise() then
        vecAssign(lower_value, lp.num_row_, 0)
        vecAssign(upper_value, lp.num_row_, 0)
        for iCol = 0, lp.num_col_ - 1 do
            local lower = lp.col_lower_[iCol]
            local upper = lp.col_upper_[iCol]
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                local iRow = a_matrix_.index_[iEl]
                local value = a_matrix_.value_[iEl]
                if value > 0 then
                    lower_value[iRow] = lower_value[iRow] + value * lower
                    upper_value[iRow] = upper_value[iRow] + value * upper
                else
                    lower_value[iRow] = lower_value[iRow] + value * upper
                    upper_value[iRow] = upper_value[iRow] + value * lower
                end
            end
        end
    else
        for iRow = 0, lp.num_row_ - 1 do
            local lower_row_value = 0
            local upper_row_value = 0
            for iEl = a_matrix_.start_[iRow], a_matrix_.start_[iRow + 1] - 1 do
                local iCol = a_matrix_.index_[iEl]
                local lower = lp.col_lower_[iCol]
                local upper = lp.col_upper_[iCol]
                local value = a_matrix_.value_[iEl]
                if value > 0 then
                    lower_row_value = lower_row_value + value * lower
                    upper_row_value = upper_row_value + value * upper
                else
                    lower_row_value = lower_row_value + value * upper
                    upper_row_value = upper_row_value + value * lower
                end
            end
            vecPush(lower_value, lower_row_value)
            vecPush(upper_value, upper_row_value)
        end
    end
    local below_lower = false
    local above_upper = false
    for iRow = 0, lp.num_row_ - 1 do
        below_lower = upper_value[iRow] < lp.row_lower_[iRow] - options.primal_feasibility_tolerance
        above_upper = lower_value[iRow] > lp.row_upper_[iRow] + options.primal_feasibility_tolerance
        if below_lower or above_upper then
            vecPush(self.row_index_, iRow)
            if below_lower then
                vecPush(self.row_bound_, kIisBoundStatusLower)
            else
                vecPush(self.row_bound_, kIisBoundStatusUpper)
            end
            break
        end
    end
    if self.row_index_.n == 0 then
        -- Nothing found, but IIS data still valid
        self:clear()
        self.valid_ = true
        self.status_ = kIisModelStatusUnknown
        self.strategy_ = options.iis_strategy
        return false
    end
    -- Found an infeasible row
    local iRow = self.row_index_[0]
    local row_name_string = lp.row_names_.n > 0 and "(" .. lp.row_names_[iRow] .. ")" or ""
    if below_lower then
        highsLogUser(options.log_options, HighsLogType.kInfo,
            "LP row %d %shas maximum row value of %g, below lower bound of %g\n",
            iRow, row_name_string, upper_value[iRow], lp.row_lower_[iRow])
    else
        highsLogUser(options.log_options, HighsLogType.kInfo,
            "LP row %d %shas minimum row value of %g, above upper bound of %g\n",
            iRow, row_name_string, lower_value[iRow], lp.row_upper_[iRow])
    end
    local value
    local function setColBound()
        if below_lower then
            if value > 0 then
                vecPush(self.col_bound_, kIisBoundStatusUpper)
            else
                vecPush(self.col_bound_, kIisBoundStatusLower)
            end
        else
            if value > 0 then
                vecPush(self.col_bound_, kIisBoundStatusLower)
            else
                vecPush(self.col_bound_, kIisBoundStatusUpper)
            end
        end
    end

    if a_matrix_:isColwise() then
        for iCol = 0, lp.num_col_ - 1 do
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                value = a_matrix_.value_[iEl]
                if a_matrix_.index_[iEl] == iRow and value ~= 0 then
                    vecPush(self.col_index_, iCol)
                    setColBound()
                end
            end
        end
    else
        for iEl = a_matrix_.start_[iRow], a_matrix_.start_[iRow + 1] - 1 do
            local iCol = a_matrix_.index_[iEl]
            value = a_matrix_.value_[iEl]
            if value ~= 0 then
                vecPush(self.col_index_, iCol)
                setColBound()
            end
        end
    end

    -- There must be at least one column in the IIS
    self.valid_ = true
    self.status_ = kIisModelStatusIrreducible
    self.strategy_ = options.iis_strategy
    return true
end

function HighsIis:deduce(lp, options, callback, basis)
    -- The number of infeasible rows must be positive
    -- Identify the LP corresponding to the set of infeasible rows
    local from_row = vecCopy(self.row_index_)
    local from_col = vec()
    local to_row = vec()
    vecAssign(to_row, lp.num_row_, -1)
    -- Only uses this->row_index_ to initialise from_row, so can clear
    self:clearData()
    -- ToDo Exploit the known col_index_ and row_bound_ HighsIis
    -- information
    --
    -- To get the IIS data needs the matrix to be column-wise
    local a_matrix_ = lp.a_matrix_
    -- Determine how to detect whether a row is in from_row and (then)
    -- gather information about it
    for iX = 0, from_row.n - 1 do to_row[from_row[iX]] = iX end
    -- Identify the columns (from_col) with nonzeros in the infeasible
    -- rows
    for iCol = 0, lp.num_col_ - 1 do
        local use_col = false
        for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
            use_col = use_col or to_row[a_matrix_.index_[iEl]] >= 0
        end
        if use_col then vecPush(from_col, iCol) end
    end
    local to_num_col = from_col.n
    local to_num_row = from_row.n
    local to_lp = H.HighsLp.new()
    to_lp.num_col_ = to_num_col
    to_lp.num_row_ = to_num_row
    to_lp.a_matrix_.num_col_ = to_lp.num_col_
    to_lp.a_matrix_.num_row_ = to_lp.num_row_
    local has_col_names = lp.col_names_.n > 0
    for iCol = 0, to_num_col - 1 do
        vecPush(to_lp.col_cost_, 0)
        vecPush(to_lp.col_lower_, lp.col_lower_[from_col[iCol]])
        vecPush(to_lp.col_upper_, lp.col_upper_[from_col[iCol]])
        if has_col_names then vecPush(to_lp.col_names_, lp.col_names_[from_col[iCol]]) end
        for iEl = a_matrix_.start_[from_col[iCol]], a_matrix_.start_[from_col[iCol] + 1] - 1 do
            local iRow = a_matrix_.index_[iEl]
            if to_row[iRow] >= 0 then
                vecPush(to_lp.a_matrix_.index_, to_row[iRow])
                vecPush(to_lp.a_matrix_.value_, a_matrix_.value_[iEl])
            end
        end
        vecPush(to_lp.a_matrix_.start_, to_lp.a_matrix_.index_.n)
    end
    local has_row_names = lp.row_names_.n > 0
    for iRow = 0, to_num_row - 1 do
        vecPush(to_lp.row_lower_, lp.row_lower_[from_row[iRow]])
        vecPush(to_lp.row_upper_, lp.row_upper_[from_row[iRow]])
        if has_row_names then vecPush(to_lp.row_names_, lp.row_names_[from_row[iRow]]) end
    end
    local return_status = self:compute(to_lp, options, callback)
    -- Indirect the values into the original LP
    local col_index_, row_index_ = self.col_index_, self.row_index_
    for k = 0, col_index_.n - 1 do col_index_[k] = from_col[col_index_[k]] end
    for k = 0, row_index_.n - 1 do row_index_[k] = from_row[row_index_[k]] end
    if kIisDevReport then self:report("On exit", lp) end
    return return_status
end

function HighsIis:setLp(lp)
    local iis_lp = self.model_.lp_
    iis_lp:clear()
    local iis_num_col = self.col_index_.n
    local iis_num_row = self.row_index_.n
    local a_matrix_ = lp.a_matrix_
    local iis_a_matrix_ = iis_lp.a_matrix_
    local colwise = a_matrix_:isColwise()
    -- Scatter the IIS rows (cols) into a full-length vector to identify
    -- IIS rows (cols) with LP rows (cols) according to whether the
    -- incumbent matrix is col-wise or row-wise
    local iis_row = vec()
    local iis_col = vec()
    if colwise then
        vecAssign(iis_row, lp.num_row_, -1)
        for iisRow = 0, iis_num_row - 1 do iis_row[self.row_index_[iisRow]] = iisRow end
    else
        vecAssign(iis_col, lp.num_col_, -1)
        for iisCol = 0, iis_num_col - 1 do iis_col[self.col_index_[iisCol]] = iisCol end
    end
    local bound

    local has_row_name = lp.row_names_.n > 0
    for iisRow = 0, iis_num_row - 1 do
        local iRow = self.row_index_[iisRow]
        if has_row_name then vecPush(iis_lp.row_names_, lp.row_names_[iRow]) end
        local row_bound = self.row_bound_[iisRow]
        if row_bound == kIisBoundStatusLower or row_bound == kIisBoundStatusBoxed then
            bound = lp.row_lower_[iRow]
        else
            bound = -kHighsInf
        end
        vecPush(iis_lp.row_lower_, bound)
        if row_bound == kIisBoundStatusUpper or row_bound == kIisBoundStatusBoxed then
            bound = lp.row_upper_[iRow]
        else
            bound = kHighsInf
        end
        vecPush(iis_lp.row_upper_, bound)
        if not colwise then
            for iEl = a_matrix_.start_[iRow], a_matrix_.start_[iRow + 1] - 1 do
                local iCol = a_matrix_.index_[iEl]
                local iisCol = iis_col[iCol]
                if iisCol >= 0 then
                    vecPush(iis_a_matrix_.index_, iisCol)
                    vecPush(iis_a_matrix_.value_, a_matrix_.value_[iEl])
                end
            end
            -- (HiGHS pushes no start here: the starts are pushed in the loop over the columns
            -- below, also for a row-wise matrix, which is right only for one row. Ported as it is)
        end
    end

    local has_col_name = lp.col_names_.n > 0
    for iisCol = 0, iis_num_col - 1 do
        local iCol = self.col_index_[iisCol]
        -- Costs in the IIS LP are zero since they play no role in IIS,
        -- and when dropping bounds, optimality is the only valid model
        -- status
        vecPush(iis_lp.col_cost_, 0)
        if has_col_name then vecPush(iis_lp.col_names_, lp.col_names_[iCol]) end
        local col_bound = self.col_bound_[iisCol]
        if col_bound == kIisBoundStatusLower or col_bound == kIisBoundStatusBoxed then
            bound = lp.col_lower_[iCol]
        else
            bound = -kHighsInf
        end
        vecPush(iis_lp.col_lower_, bound)
        if col_bound == kIisBoundStatusUpper or col_bound == kIisBoundStatusBoxed then
            bound = lp.col_upper_[iCol]
        else
            bound = kHighsInf
        end
        vecPush(iis_lp.col_upper_, bound)
        if colwise then
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                local iRow = a_matrix_.index_[iEl]
                local iisRow = iis_row[iRow]
                if iisRow >= 0 then
                    vecPush(iis_a_matrix_.index_, iisRow)
                    vecPush(iis_a_matrix_.value_, a_matrix_.value_[iEl])
                end
            end
        end
        vecPush(iis_a_matrix_.start_, iis_a_matrix_.index_.n)
    end
    iis_lp.num_col_ = iis_lp.col_cost_.n
    iis_lp.num_row_ = iis_lp.row_lower_.n
    -- The IIS LP matrix will have the same format as the incumbent LP
    iis_a_matrix_.format_ = a_matrix_.format_
    iis_a_matrix_.num_col_ = iis_lp.num_col_
    iis_a_matrix_.num_row_ = iis_lp.num_row_
    iis_lp.model_name_ = lp.model_name_ .. "_IIS"
end

function HighsIis:nonIsStatus()
    local is_feasible = self.status_ == kIisModelStatusFeasible
    local has_is = self.col_index_.n ~= 0 or self.row_index_.n ~= 0
    -- If the model is known to be feasible, then there should be no IS,
    -- and all columns and rows are kIisStatusNotInConflict
    --
    -- If there is an IS, then all columns and rows not in the IS are
    -- kIisStatusNotInConflict
    local default_iis_status = (is_feasible or has_is) and kIisStatusNotInConflict or kIisStatusMaybeInConflict
    return default_iis_status
end

function HighsIis:setStatus(lp)
    if not self.valid_ then return end
    local non_is_status = self:nonIsStatus()
    local in_is_status = self.status_ == kIisModelStatusIrreducible and kIisStatusInConflict or
        kIisStatusMaybeInConflict
    vecAssign(self.col_status_, lp.num_col_, non_is_status)
    vecAssign(self.row_status_, lp.num_row_, non_is_status)
    local iis_num_col = self.col_index_.n
    local iis_num_row = self.row_index_.n
    for iisCol = 0, iis_num_col - 1 do self.col_status_[self.col_index_[iisCol]] = in_is_status end
    for iisRow = 0, iis_num_row - 1 do self.row_status_[self.row_index_[iisRow]] = in_is_status end
end

function HighsIis:determineBoundStatus(lower, upper, is_row)
    local iss_bound_status = kIisBoundStatusNull
    if lower <= -kHighsInf then
        if upper >= kHighsInf then
            if is_row then
                -- Free rows can be dropped
                iss_bound_status = kIisBoundStatusDropped
            else
                -- Free columns can only be dropped if they are empty
                iss_bound_status = kIisBoundStatusFree
            end
        else
            iss_bound_status = kIisBoundStatusUpper
        end
    else
        if upper >= kHighsInf then
            iss_bound_status = kIisBoundStatusLower
        else
            -- FX or BX
            iss_bound_status = kIisBoundStatusBoxed
        end
    end
    return iss_bound_status
end

function HighsIis:compute(lp, options, callback, basis)
    local log_options = options.log_options
    local col_priority = band(kIisStrategyColPriority, options.iis_strategy) ~= 0
    local row_priority = not col_priority
    -- Initially all columns and rows are candidates for the IIS
    local num_rows = 0
    for iCol = 0, lp.num_col_ - 1 do
        local col_status = self:determineBoundStatus(lp.col_lower_[iCol], lp.col_upper_[iCol], false)
        self:addCol(iCol, col_status)
    end
    for iRow = 0, lp.num_row_ - 1 do
        local row_status = self:determineBoundStatus(lp.row_lower_[iRow], lp.row_upper_[iRow], true)
        self:addRow(iRow, row_status)
        if row_status ~= kIisBoundStatusDropped then num_rows = num_rows + 1 end
    end

    local highs = newHighs()
    highs:passOptions(options)
    highs:setOptionValue("output_flag", kIisDevReport)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("time_limit", max(options.iis_time_limit - self.info_.sum_simplex_times, 0.0))
    -- Handle the callback propagation after setting output_flag false,
    -- otherwise deprecation message for setLogCallback is echoed
    if log_options.user_log_callback or callback.active[H.kCallbackLogging] or
        callback.active[H.kCallbackSimplexInterrupt] then
        -- Setting the logging callbacks currently serves no purpose since
        -- output_flag is set to kIisDevReport which is false (unless
        -- developing) so that solves with this Highs instance are silent
        --[[
        if (log_options.user_log_callback)
          highs.setLogCallback(log_options.user_log_callback);
        --]]
        highs:setCallback(callback.user_callback, callback.user_callback_data)
        if callback.active[H.kCallbackLogging] then highs:startCallback(H.kCallbackLogging) end
        if callback.active[H.kCallbackSimplexInterrupt] then highs:startCallback(H.kCallbackSimplexInterrupt) end
    end
    local incumbent_lp = highs:getLp()
    local incumbent_basis = highs:getBasis()
    local solution = highs:getSolution()
    local info = highs:getInfo()
    local run_status = highs:passModel(lp)
    if basis then highs:setBasis(basis) end
    -- Zero the objective
    local cost = vec()
    vecAssign(cost, lp.num_col_, 0)
    run_status = highs:changeColsCost(0, lp.num_col_ - 1, cost)
    -- Solve the LP
    if basis then highs:setBasis(basis) end
    local use_sensitivity_filter = false
    local primal_phase1_dual = vec()
    local row_deletion = false
    local iX = -1
    local drop_lower = false
    -- Lambda for gathering data when solving an LP
    local function solveLp()
        local simplex_time = -highs:getRunTime()
        local simplex_iterations = -info.simplex_iteration_count
        run_status = highs:optimizeModel()
        simplex_time = simplex_time + highs:getRunTime()
        simplex_iterations = simplex_iterations + info.simplex_iteration_count
        self.info_:update(simplex_time, simplex_iterations)
        if run_status ~= HighsStatus.kOk then return run_status end
        local model_status = highs:getModelStatus()
        if use_sensitivity_filter and model_status == HighsModelStatus.kInfeasible then
            -- (printf "\nHighsIis::compute %s deletion for %d and %s bound\n" dropped)
            local _, output_flag = highs:getOptionValue("output_flag")
            highs:setOptionValue("output_flag", true)
            local _, simplex_strategy = highs:getOptionValue("simplex_strategy")
            highs:setOptionValue("simplex_strategy", H.kSimplexStrategyPrimal)
            -- Solve the LP
            run_status = highs:optimizeModel()
            if run_status ~= HighsStatus.kOk then return run_status end
            highs:writeSolution("", H.kSolutionStylePretty)
            local basic_index = highs:getBasicVariablesArray()
            local rhs = vec()
            vecAssign(rhs, lp.num_row_, 0)
            -- Get duals for nonbasic rows, and initialise duals so that basic duals
            -- are zero
            for iRow = 0, lp.num_row_ - 1 do
                local iVar = basic_index[iRow]
                local lower = iVar < lp.num_col_ and lp.col_lower_[iVar] or lp.row_lower_[iVar - lp.num_col_]
                local upper = iVar < lp.num_col_ and lp.col_upper_[iVar] or lp.row_upper_[iVar - lp.num_col_]
                local value = iVar < lp.num_col_ and solution.col_value[iVar] or
                    solution.row_value[iVar - lp.num_col_]
                if value < lower - options.primal_feasibility_tolerance then
                    rhs[iRow] = -1
                elseif value > upper + options.primal_feasibility_tolerance then
                    rhs[iRow] = 1
                end
            end
            local pi = H.HVector.new()
            pi:setup(lp.num_row_)
            highs:getBasisTransposeSolve(rhs, pi.array, nil)
            pi.count = lp.num_row_
            local reduced_costs_value = vec()
            local reduced_costs_index = vec()
            lp.a_matrix_:productTransposeQuad(reduced_costs_value, reduced_costs_index, pi)

            primal_phase1_dual = highs:getPrimalPhase1Dual()
            local num_zero_dual = 0
            for iCol = 0, lp.num_col_ - 1 do
                local status = incumbent_basis.col_status[iCol]
                local dual = primal_phase1_dual[iCol]
                if status ~= HighsBasisStatus.kBasic and fabs(dual) < options.dual_feasibility_tolerance then
                    num_zero_dual = num_zero_dual + 1
                    -- Small dual for nonbasic variable
                    -- (printf of the column, its bounds, value, status and dual dropped)
                end
            end
            for iRow = 0, lp.num_row_ - 1 do
                local status = incumbent_basis.row_status[iRow]
                local dual = primal_phase1_dual[lp.num_col_ + iRow]
                if status ~= HighsBasisStatus.kBasic and fabs(dual) < options.dual_feasibility_tolerance then
                    num_zero_dual = num_zero_dual + 1
                    -- Small dual for nonbasic variable
                    -- (printf of the row, its bounds, value, status and dual dropped)
                end
            end
            highs:setOptionValue("output_flag", output_flag)
            highs:setOptionValue("simplex_strategy", simplex_strategy)
        end

        return run_status
    end

    run_status = solveLp()
    -- If we fail to establish infeasibility, return the initial subset
    if run_status ~= HighsStatus.kOk then
        self.valid_ = true
        self.strategy_ = options.iis_strategy
        if highs:getModelStatus() == HighsModelStatus.kTimeLimit then
            self.status_ = kIisModelStatusTimeLimit
        else
            self.status_ = kIisModelStatusReducible
        end
        return HighsStatus.kWarning
    end

    local iis_status = kIisModelStatusIrreducible
    local search_return_status = HighsStatus.kOk

    -- Initial logging
    self:clearLogInfo()
    local iter = 0
    highsLogUser(log_options, HighsLogType.kInfo, "\nRunning deletion filter to identify an IIS\n")
    self:reportIteration(options, iter, num_rows, true)

    -- Pass twice: rows before columns, or columns before rows, according to
    -- row_priority
    for k = 0, 1 do
        row_deletion = (row_priority and k == 0) or (not row_priority and k == 1)
        local type = row_deletion and "Row" or "Col"
        -- Perform deletion pass
        local num_index = row_deletion and lp.num_row_ or lp.num_col_
        -- (iX is the variable of the enclosing scope, which solveLp reads, as in C++)
        iX = 0
        while iX < num_index do
            -- Get logging info
            iter = iter + 1
            local force = row_deletion and (iX == (num_index - 1))
            -- Get status
            local ix_status = row_deletion and self.row_bound_[iX] or self.col_bound_[iX]
            -- Skip if status is already free or dropped
            if ix_status == kIisBoundStatusDropped or ix_status == kIisBoundStatusFree then
                -- Possibly report
                self:reportIteration(options, iter, num_rows, force)
            else
                local lower = row_deletion and lp.row_lower_[iX] or lp.col_lower_[iX]
                local upper = row_deletion and lp.row_upper_[iX] or lp.col_upper_[iX]
                -- Record whether the upper bound has been dropped due to the lower
                -- bound being kept
                if lower > -kHighsInf and iis_status ~= kIisModelStatusTimeLimit then
                    -- Drop the lower bound temporarily
                    local drop_lower = true
                    if row_deletion then
                        run_status = highs:changeRowBounds(iX, -kHighsInf, upper)
                    else
                        run_status = highs:changeColBounds(iX, -kHighsInf, upper)
                    end
                    -- Solve the LP
                    run_status = solveLp()
                    lower, upper, iis_status, search_return_status = self:processBoundRelaxation(highs,
                        row_deletion, true, iX, lower, upper, iis_status, search_return_status)
                end
                if upper < kHighsInf and iis_status ~= kIisModelStatusTimeLimit then
                    -- Drop the upper bound temporarily
                    if row_deletion then
                        run_status = highs:changeRowBounds(iX, lower, kHighsInf)
                    else
                        run_status = highs:changeColBounds(iX, lower, kHighsInf)
                    end
                    -- Solve the LP
                    run_status = solveLp()
                    lower, upper, iis_status, search_return_status = self:processBoundRelaxation(highs,
                        row_deletion, false, iX, lower, upper, iis_status, search_return_status)
                end
                local debug_bound_change = true
                if debug_bound_change then
                    -- Check bounds have been changed correctly (by asserts, which are dropped)
                    local check_lower = vecNew(1, 0)
                    local check_upper = vecNew(1, 0)
                    local check_cost = vecNew(1, 0)
                    if row_deletion then
                        run_status = highs:getRows(iX, iX, check_lower, check_upper, nil, nil, nil)
                    else
                        run_status = highs:getCols(iX, iX, check_cost, check_lower, check_upper, nil, nil, nil)
                    end
                end
                local iss_bound_status = self:determineBoundStatus(lower, upper, row_deletion)
                if row_deletion then
                    self.row_bound_[iX] = iss_bound_status
                    if iss_bound_status == kIisBoundStatusDropped then num_rows = num_rows - 1 end
                else
                    self.col_bound_[iX] = iss_bound_status
                end
                -- Possibly report on iteration
                self:reportIteration(options, iter, num_rows, force)
                if kIisDevReport then
                    highsLogUser(log_options, HighsLogType.kInfo, "%s %d has status %s\n", type, iX,
                        self:iisBoundStatusToString(iss_bound_status))
                end
            end
            iX = iX + 1
        end
        if k ~= 1 then
            -- End of first pass: look to simplify second pass
            if kIisDevReport then self:report("End of deletion", incumbent_lp) end
            if row_deletion then
                -- Mark empty columns as dropped
                local a_matrix_ = lp.a_matrix_
                for iCol = 0, lp.num_col_ - 1 do
                    local empty_col = true
                    for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                        if self.row_bound_[a_matrix_.index_[iEl]] ~= kIisBoundStatusDropped then
                            empty_col = false
                            break
                        end
                    end
                    if empty_col then
                        if kIisDevReport then
                            highsLogUser(log_options, HighsLogType.kInfo, "Col %d has status Dropped: Empty\n", iCol)
                        end
                        self.col_bound_[iCol] = kIisBoundStatusDropped
                        run_status = highs:changeColBounds(iCol, -kHighsInf, kHighsInf)
                    end
                end
            end
            if kIisDevReport then self:report("End of pass 1", incumbent_lp) end
        end
    end
    if kIisDevReport then self:report("End of pass 2", incumbent_lp) end
    local iss_num_col = 0
    for iCol = 0, lp.num_col_ - 1 do
        if self.col_bound_[iCol] ~= kIisBoundStatusDropped then
            self.col_index_[iss_num_col] = self.col_index_[iCol]
            self.col_bound_[iss_num_col] = self.col_bound_[iCol]
            iss_num_col = iss_num_col + 1
        end
    end
    local iss_num_row = 0
    for iRow = 0, lp.num_row_ - 1 do
        if self.row_bound_[iRow] ~= kIisBoundStatusDropped then
            self.row_index_[iss_num_row] = self.row_index_[iRow]
            self.row_bound_[iss_num_row] = self.row_bound_[iRow]
            iss_num_row = iss_num_row + 1
        end
    end
    -- Return final result
    self.valid_ = true
    self.status_ = iis_status
    self.strategy_ = options.iis_strategy
    vecResize(self.col_index_, iss_num_col)
    vecResize(self.col_bound_, iss_num_col)
    vecResize(self.row_index_, iss_num_row)
    vecResize(self.row_bound_, iss_num_row)
    return search_return_status
end

function HighsIis:processBoundRelaxation(highs, row_deletion, drop_lower, iX, lower, upper, iis_status,
                                         search_return_status)
    -- Declare run_status
    local run_status
    -- Get model status
    local model_status = highs:getModelStatus()
    if model_status == HighsModelStatus.kOptimal then
        -- Now feasible, so restore the bound
        if row_deletion then
            run_status = highs:changeRowBounds(iX, lower, upper)
        else
            run_status = highs:changeColBounds(iX, lower, upper)
        end
        -- If the lower bound must be kept, then any finite upper bound
        -- must be dropped
        local apply_reciprocal_rule = drop_lower and (upper < kHighsInf)
        if apply_reciprocal_rule then
            -- Drop the upper bound permanently
            upper = kHighsInf
            if row_deletion then
                run_status = highs:changeRowBounds(iX, lower, upper)
            else
                run_status = highs:changeColBounds(iX, lower, upper)
            end
        end
        -- Since upper = kHighsInf, allow the loop to run so that
        -- bound status is set as if upper were set to kHighsInf
        -- by relaxing it and finding that the LP was still
        -- infeasible
    elseif model_status == HighsModelStatus.kInfeasible then
        -- Bound can be dropped permanently
        if drop_lower then
            lower = -kHighsInf
        else
            upper = kHighsInf
        end
    elseif model_status == HighsModelStatus.kTimeLimit then
        -- Time limit reached, so restore the bound and set iis status to
        -- kIisModelStatusTimeLimit
        if row_deletion then
            run_status = highs:changeRowBounds(iX, lower, upper)
        else
            run_status = highs:changeColBounds(iX, lower, upper)
        end
        iis_status = kIisModelStatusTimeLimit
        search_return_status = HighsStatus.kWarning
    else
        -- Unknown failure, so restore the bound and set iis status to
        -- kIisModelStatusReducible
        if row_deletion then
            run_status = highs:changeRowBounds(iX, lower, upper)
        else
            run_status = highs:changeColBounds(iX, lower, upper)
        end
        iis_status = kIisModelStatusReducible
        search_return_status = HighsStatus.kWarning
    end
    return lower, upper, iis_status, search_return_status
end

-- indexStatusOkReturn, lpDataOkReturn, lpOkReturn: inline in the header, they return their
-- argument (a place for a breakpoint)
function HighsIis:indexStatusOkReturn(return_value) return return_value end
function HighsIis:lpDataOkReturn(return_value) return return_value end
function HighsIis:lpOkReturn(return_value) return return_value end

function HighsIis:indexStatusOk(lp)
    local num_col = lp.num_col_
    local num_row = lp.num_row_
    local col_status_size_ok = self.col_status_.n == num_col
    local row_status_size_ok = self.row_status_.n == num_row
    if not col_status_size_ok then return self:indexStatusOkReturn(false) end
    if not row_status_size_ok then return self:indexStatusOkReturn(false) end
    local num_iis_col = self.col_index_.n
    local num_iis_row = self.row_index_.n
    -- Determine whether this is an IIS or just an IS
    local true_iis = false
    for iCol = 0, num_col - 1 do
        if self.col_status_[iCol] == kIisStatusInConflict then
            true_iis = true
            break
        end
    end
    if not true_iis then
        for iRow = 0, num_row - 1 do
            if self.row_status_[iRow] == kIisStatusInConflict then
                true_iis = true
                break
            end
        end
    end
    -- Now check that cols and rows in the IIS are kIisStatusInConflict
    -- or kIisStatusMaybeInConflict, according to true_iis, and that all
    -- other cols and rows are kIisStatusNotConflict
    local col_status = vecCopy(self.col_status_)
    local row_status = vecCopy(self.row_status_)
    local illegal_status = -99
    local in_status = true_iis and kIisStatusInConflict or kIisStatusMaybeInConflict
    for iX = 0, num_iis_col - 1 do
        local iCol = self.col_index_[iX]
        if self.col_status_[iCol] ~= in_status then return self:indexStatusOkReturn(false) end
        col_status[iCol] = illegal_status
    end
    for iX = 0, num_iis_row - 1 do
        local iRow = self.row_index_[iX]
        if self.row_status_[iRow] ~= in_status then return self:indexStatusOkReturn(false) end
        row_status[iRow] = illegal_status
    end
    local non_is_status = self:nonIsStatus()
    for iCol = 0, num_col - 1 do
        if col_status[iCol] > illegal_status and col_status[iCol] ~= non_is_status then
            return self:indexStatusOkReturn(false)
        end
    end
    for iRow = 0, num_row - 1 do
        if row_status[iRow] > illegal_status and row_status[iRow] ~= non_is_status then
            return self:indexStatusOkReturn(false)
        end
    end
    return self:indexStatusOkReturn(true)
end

function HighsIis:lpDataOk(lp, options)
    local iis_lp = self.model_.lp_
    local iis_num_col = self.col_index_.n
    local iis_num_row = self.row_index_.n
    if not (iis_lp.num_col_ == iis_num_col) then return self:lpDataOkReturn(false) end
    if not (iis_lp.num_row_ == iis_num_row) then return self:lpDataOkReturn(false) end

    local a_matrix_ = lp.a_matrix_
    local iis_a_matrix_ = iis_lp.a_matrix_
    local colwise = a_matrix_:isColwise()

    local illegal_index = -1
    local illegal_value = kHighsInf
    -- iis_row/col give the row/col in the IIS for each row/col in the
    -- LP, or an illegal index if the LP row/col isn't in the IIS
    local iis_row = vec()
    vecAssign(iis_row, lp.num_row_, illegal_index)
    local iis_col = vec()
    vecAssign(iis_col, lp.num_col_, illegal_index)
    local bound
    for iisRow = 0, iis_num_row - 1 do
        local iRow = self.row_index_[iisRow]
        iis_row[iRow] = iisRow
        local row_bound = self.row_bound_[iisRow]
        if row_bound == kIisBoundStatusLower or row_bound == kIisBoundStatusBoxed then
            bound = lp.row_lower_[iRow]
        else
            bound = -kHighsInf
        end
        if iis_lp.row_lower_[iisRow] ~= bound then return self:lpDataOkReturn(false) end
        if row_bound == kIisBoundStatusUpper or row_bound == kIisBoundStatusBoxed then
            bound = lp.row_upper_[iRow]
        else
            bound = kHighsInf
        end
        if iis_lp.row_upper_[iisRow] ~= bound then return self:lpDataOkReturn(false) end
    end

    -- Work through the LP columns checking the zero costs and bounds
    for iisCol = 0, iis_num_col - 1 do
        local iCol = self.col_index_[iisCol]
        iis_col[iCol] = iisCol
        if iis_lp.col_cost_[iisCol] ~= 0 then return self:lpDataOkReturn(false) end
        local col_bound = self.col_bound_[iisCol]
        if col_bound == kIisBoundStatusLower or col_bound == kIisBoundStatusBoxed then
            bound = lp.col_lower_[iCol]
        else
            bound = -kHighsInf
        end
        if iis_lp.col_lower_[iisCol] ~= bound then return self:lpDataOkReturn(false) end
        if col_bound == kIisBoundStatusUpper or col_bound == kIisBoundStatusBoxed then
            bound = lp.col_upper_[iCol]
        else
            bound = kHighsInf
        end
        if iis_lp.col_upper_[iisCol] ~= bound then return self:lpDataOkReturn(false) end
    end
    local index = vec()
    local value = vec()
    -- Work through the LP matrix, checking the matrix index/value
    if colwise then
        for iisCol = 0, iis_num_col - 1 do
            local iCol = self.col_index_[iisCol]
            -- Use index/value to scatter the IIS matrix column
            vecAssign(index, iis_num_row, illegal_index)
            vecAssign(value, iis_num_row, illegal_value)
            for iEl = iis_a_matrix_.start_[iisCol], iis_a_matrix_.start_[iisCol + 1] - 1 do
                local iisRow = iis_a_matrix_.index_[iEl]
                local iRow = self.row_index_[iisRow]
                index[iisRow] = iRow
                value[iisRow] = iis_a_matrix_.value_[iEl]
            end
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                local iRow = a_matrix_.index_[iEl]
                local iisRow = iis_row[iRow]
                if iisRow >= 0 then
                    if index[iisRow] ~= iRow then return self:lpDataOkReturn(false) end
                    if value[iisRow] ~= a_matrix_.value_[iEl] then return self:lpDataOkReturn(false) end
                    index[iisRow] = illegal_index
                    value[iisRow] = illegal_value
                end
            end
        end
    else
        for iisRow = 0, iis_num_row - 1 do
            local iRow = self.row_index_[iisRow]
            -- Use index/value to scatter the IIS matrix row
            vecAssign(index, iis_num_col, illegal_index)
            vecAssign(value, iis_num_col, illegal_value)
            for iEl = iis_a_matrix_.start_[iisRow], iis_a_matrix_.start_[iisRow + 1] - 1 do
                local iisCol = iis_a_matrix_.index_[iEl]
                local iCol = self.col_index_[iisCol]
                index[iisCol] = iCol
                value[iisCol] = iis_a_matrix_.value_[iEl]
            end
            for iEl = a_matrix_.start_[iRow], a_matrix_.start_[iRow + 1] - 1 do
                local iCol = a_matrix_.index_[iEl]
                local iisCol = iis_col[iCol]
                if iisCol >= 0 then
                    if index[iisCol] ~= iCol then return self:lpDataOkReturn(false) end
                    if value[iisCol] ~= a_matrix_.value_[iEl] then return self:lpDataOkReturn(false) end
                    index[iisCol] = illegal_index
                    value[iisCol] = illegal_value
                end
            end
        end
    end
    -- Work through the IIS LP matrix, making sure that the index/value
    -- are correct
    if colwise then
        for iisCol = 0, iis_num_col - 1 do
            local iCol = self.col_index_[iisCol]
            -- Use index/value to scatter the LP matrix column
            vecAssign(index, lp.num_row_, illegal_index)
            vecAssign(value, lp.num_row_, illegal_value)
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                local iRow = a_matrix_.index_[iEl]
                local iisRow = iis_row[iRow]
                index[iRow] = iisRow
                value[iRow] = a_matrix_.value_[iEl]
            end
            for iEl = iis_a_matrix_.start_[iisCol], iis_a_matrix_.start_[iisCol + 1] - 1 do
                local iisRow = iis_a_matrix_.index_[iEl]
                local iRow = self.row_index_[iisRow]
                if index[iRow] ~= iisRow then return self:lpDataOkReturn(false) end
                if value[iRow] ~= iis_a_matrix_.value_[iEl] then return self:lpDataOkReturn(false) end
            end
        end
    else
        for iisRow = 0, iis_num_row - 1 do
            local iRow = self.row_index_[iisRow]
            -- Use index/value to scatter the LP matrix row
            vecAssign(index, lp.num_col_, illegal_index)
            vecAssign(value, lp.num_col_, illegal_value)
            for iEl = a_matrix_.start_[iRow], a_matrix_.start_[iRow + 1] - 1 do
                local iCol = a_matrix_.index_[iEl]
                local iisCol = iis_col[iCol]
                index[iCol] = iisCol
                value[iCol] = a_matrix_.value_[iEl]
            end
            for iEl = iis_a_matrix_.start_[iisRow], iis_a_matrix_.start_[iisRow + 1] - 1 do
                local iisCol = iis_a_matrix_.index_[iEl]
                local iCol = self.col_index_[iisCol]
                if index[iCol] ~= iisCol then return self:lpDataOkReturn(false) end
                if value[iCol] ~= iis_a_matrix_.value_[iEl] then return self:lpDataOkReturn(false) end
            end
        end
    end
    return self:lpDataOkReturn(true)
end

function HighsIis:lpOk(options)
    -- Check that the IIS LP is OK (infeasible and optimal if
    -- any bound is relaxed)
    if not self.valid_ then return self:lpOkReturn(true) end
    local num_iis_col = self.col_index_.n
    local num_iis_row = self.row_index_.n
    -- If an LP has a row with inconsistent bounds, or an empty row with
    -- a positive lower bound or negative upper bound, then it is
    -- infeasible, but the IIS contains no columns
    if num_iis_col == 0 then return true end
    local log_options = options.log_options
    local iis_lp = self.model_.lp_
    local h = newHighs()
    h:passOptions(options)
    h:setOptionValue("output_flag", false)
    h:passModel(iis_lp)
    h:writeModel("")
    local status = h:optimizeModel()
    if status ~= HighsStatus.kOk or h:getModelStatus() ~= HighsModelStatus.kInfeasible then
        highsLogUser(log_options, HighsLogType.kWarning, "HighsIis: Failed to prove infeasibility for IIS LP\n")
        return self:lpOkReturn(false)
    end
    if not (self.status_ == kIisModelStatusIrreducible) then return self:lpOkReturn(true) end
    local function optimal()
        if options.log_dev_level > 0 then h:writeModel("") end
        h:optimizeModel()
        return h:getModelStatus() == HighsModelStatus.kOptimal
    end
    for iisCol = 0, num_iis_col - 1 do
        local iCol = self.col_index_[iisCol]
        if self.col_bound_[iisCol] == kIisBoundStatusLower then
            h:changeColBounds(iisCol, -kHighsInf, iis_lp.col_upper_[iisCol])
            if not optimal() then
                highsLogUser(log_options, HighsLogType.kWarning,
                    "HighsIis: IIS column %d (LP column %d): relaxing lower " ..
                    "bound of %g yield IIS LP with status %s\n",
                    iisCol, iCol, iis_lp.col_lower_[iisCol], h:modelStatusToString(h:getModelStatus()))
                return self:lpOkReturn(false)
            end
            h:changeColBounds(iisCol, iis_lp.col_lower_[iisCol], iis_lp.col_upper_[iisCol])
        end
        if self.col_bound_[iisCol] == kIisBoundStatusUpper then
            h:changeColBounds(iisCol, iis_lp.col_lower_[iisCol], kHighsInf)
            if not optimal() then
                highsLogUser(log_options, HighsLogType.kWarning,
                    "HighsIis: IIS column %d (LP column %d): relaxing upper " ..
                    "bound of %g yield IIS LP with status %s\n",
                    iisCol, iCol, iis_lp.col_upper_[iisCol], h:modelStatusToString(h:getModelStatus()))
                return self:lpOkReturn(false)
            end
            h:changeColBounds(iisCol, iis_lp.col_lower_[iisCol], iis_lp.col_upper_[iisCol])
        end
    end
    for iisRow = 0, num_iis_row - 1 do
        local iRow = self.row_index_[iisRow]
        if self.row_bound_[iisRow] == kIisBoundStatusLower then
            h:changeRowBounds(iisRow, -kHighsInf, iis_lp.row_upper_[iisRow])
            if not optimal() then
                highsLogUser(log_options, HighsLogType.kError,
                    "HighsIis: IIS row %d (LP row %d): relaxing lower bound " ..
                    "of %g yield IIS LP with status %s\n",
                    iisRow, iRow, iis_lp.row_lower_[iisRow], h:modelStatusToString(h:getModelStatus()))
                return self:lpOkReturn(false)
            end
            h:changeRowBounds(iisRow, iis_lp.row_lower_[iisRow], iis_lp.row_upper_[iisRow])
        end
        if self.row_bound_[iisRow] == kIisBoundStatusUpper then
            h:changeRowBounds(iisRow, iis_lp.row_lower_[iisRow], kHighsInf)
            if not optimal() then
                highsLogUser(log_options, HighsLogType.kError,
                    "HighsIis: IIS row %d (LP row %d): relaxing upper " ..
                    "bound of %g yield IIS LP with status %s\n",
                    iisRow, iRow, iis_lp.row_upper_[iisRow], h:modelStatusToString(h:getModelStatus()))
                return self:lpOkReturn(false)
            end
            h:changeRowBounds(iisRow, iis_lp.row_lower_[iisRow], iis_lp.row_upper_[iisRow])
        end
    end
    return self:lpOkReturn(true)
end
