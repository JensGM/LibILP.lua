-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/FilereaderLp.cpp and FilereaderLp.h, HiGHS 1.16.0. MIT licence.
--
--   local reader = H.FilereaderLp.new()
--   code = reader:readModelFromFile(options, filename, model)             FilereaderRetcode
--   code = reader:readModelFromString(options, text, model, filename)     the same, on the text of the file
--   status = reader:writeModelToFile(options, filename, model)            HighsStatus
--   status, text = reader:writeModelToString(options, model)              the same, without the file
--
-- FILE* file is a stream: anything with write(self, text) and close(self),
-- as H.fopen of io/HighsIO gives.
--
-- writeToFile(file, format, ...) takes a printf format, as string.format
-- does. The values are written by writeToFileValue, with "%+.17g" and
-- "%.17g".
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsLogType = H.HighsLogType
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local string_format, string_sub = string.format, string.sub
local table_concat = table.concat
local setmetatable = setmetatable

H.BUFFERSIZE = 561
H.LP_MAX_LINE_LENGTH = 560
H.LP_MAX_NAME_LENGTH = 255
H.LP_COMMENT_FILESTART = "File written by HiGHS .lp file handler"
local LP_MAX_LINE_LENGTH = H.LP_MAX_LINE_LENGTH
local LP_COMMENT_FILESTART = H.LP_COMMENT_FILESTART

local FilereaderLp = setmetatable({}, { __index = H.Filereader })
FilereaderLp.__index = FilereaderLp
H.FilereaderLp = FilereaderLp

-- (`new FilereaderLp()` sets linelength to zero)
function FilereaderLp.new() return setmetatable({ linelength = 0 }, FilereaderLp) end

-- fopen(filename, "w"): H.fopen of io/HighsIO, or its code where that file is not loaded
local function fopen(filename)
    if H.fopen then return H.fopen(filename, "w") end
    if not H.writeFile then return nil end
    -- as fopen, the file is there, and empty, once it is open
    if not H.writeFile(filename, "") then return nil end
    local parts = {}
    return {
        write = function(self, text) parts[#parts + 1] = text end,
        close = function(self) H.writeFile(filename, table_concat(parts)) end,
    }
end

-- A stream that keeps what is written to it
local function stringStream()
    local parts = {}
    return {
        write = function(self, text) parts[#parts + 1] = text end,
        close = function(self) end,
        str = function(self) return table_concat(parts) end,
    }
end

function FilereaderLp:readModelFromFile(options, filename, model)
    return H.readLpFile(options.log_options, filename, model)
end

function FilereaderLp:readModelFromString(options, text, model, filename)
    return H.readLpFromString(options.log_options, text, model, filename)
end

function FilereaderLp:writeToFile(file, format, ...)
    -- vsnprintf into a buffer of LP_MAX_LINE_LENGTH + 1 characters: tokenlength is the length of the
    -- whole text, of which the buffer holds LP_MAX_LINE_LENGTH characters at most
    local stringbuffer = string_format(format, ...)
    local tokenlength = #stringbuffer
    if tokenlength > LP_MAX_LINE_LENGTH then stringbuffer = string_sub(stringbuffer, 1, LP_MAX_LINE_LENGTH) end
    if self.linelength + tokenlength >= LP_MAX_LINE_LENGTH then
        file:write("\n")
        file:write(stringbuffer)
        self.linelength = tokenlength
    else
        file:write(stringbuffer)
        self.linelength = self.linelength + tokenlength
    end
end

function FilereaderLp:writeToFileLineEnd(file)
    file:write("\n")
    self.linelength = 0
end

function FilereaderLp:writeToFileValue(file, value, force_plus)
    if force_plus == nil then force_plus = true end
    -- As for writeModelAsMps
    --
    -- (the infinities and NaN as C99 prints them, whatever the C library under string.format does)
    local text
    if H.isnan(value) then
        text = force_plus and "+nan" or "nan"
    elseif value == kHighsInf then
        text = force_plus and "+inf" or "inf"
    elseif value == -kHighsInf then
        text = "-inf"
    elseif force_plus then
        text = string_format("%+.17g", value)
    else
        text = string_format("%.17g", value)
    end
    self:writeToFile(file, " %s", text)
end

function FilereaderLp:writeToFileVar(file, var_name) self:writeToFile(file, " %s", var_name) end

function FilereaderLp:writeToFileMatrixRow(file, iRow, ar_matrix, col_names)
    for iEl = ar_matrix.start_[iRow], ar_matrix.start_[iRow + 1] - 1 do
        local iCol = ar_matrix.index_[iEl]
        local coef = ar_matrix.value_[iEl]
        self:writeToFileValue(file, coef)
        self:writeToFileVar(file, col_names[iCol])
    end
end

-- writeModelToFile: with `to_string` the text goes to a string, which is returned after the status
local function writeModel(self, options, filename, model, to_string)
    local lp = model.lp_

    local ok_names = lp:okNames()
    if not ok_names then return HighsStatus.kError end

    -- Create a row-wise copy of the matrix
    local ar_matrix = lp.a_matrix_:getRowwise()
    -- ar_matrix.ensureRowwise(); is now redundant

    local file
    if to_string then
        file = stringStream()
    else
        file = fopen(filename)
    end
    if file == nil then
        H.highsLogUser(options.log_options, HighsLogType.kError, "Cannot open file %s\n", filename)
        return HighsStatus.kError
    end
    -- write comment at the start of the file
    self:writeToFile(file, "\\ %s", LP_COMMENT_FILESTART)
    self:writeToFileLineEnd(file)

    -- write objective
    self:writeToFile(file, "%s", lp.sense_ == ObjSense.kMinimize and "min" or "max")
    self:writeToFileLineEnd(file)
    self:writeToFile(file, " obj:")
    for iCol = 0, lp.num_col_ - 1 do
        local coef = lp.col_cost_[iCol]
        if coef ~= 0.0 then
            self:writeToFileValue(file, coef)
            self:writeToFileVar(file, lp.col_names_[iCol])
        end
    end
    self:writeToFile(file, " ") -- ToDo Unnecessary, but only to give empty diff
    if model:isQp() then
        self:writeToFile(file, "+ [")
        for iCol = 0, lp.num_col_ - 1 do
            for iEl = model.hessian_.start_[iCol], model.hessian_.start_[iCol + 1] - 1 do
                local iRow = model.hessian_.index_[iEl]
                if iCol <= iRow then
                    local coef = model.hessian_.value_[iEl]
                    if iCol ~= iRow then coef = coef * 2 end
                    if coef ~= 0.0 then
                        self:writeToFileValue(file, coef)
                        self:writeToFileVar(file, lp.col_names_[iCol])
                        self:writeToFile(file, " *")
                        self:writeToFileVar(file, lp.col_names_[iRow])
                    end
                end
            end
        end
        self:writeToFile(file, "  ]/2 ") -- ToDo Surely needs only to be one space
    end
    local coef = lp.offset_
    if coef ~= 0 then self:writeToFileValue(file, coef) end
    self:writeToFileLineEnd(file)

    -- write constraint section, lower & upper bounds are one constraint
    -- each
    self:writeToFile(file, "st")
    self:writeToFileLineEnd(file)
    for iRow = 0, lp.num_row_ - 1 do
        if lp.row_lower_[iRow] == lp.row_upper_[iRow] then
            -- Equality constraint
            self:writeToFileVar(file, lp.row_names_[iRow])
            self:writeToFile(file, ":")
            self:writeToFileMatrixRow(file, iRow, ar_matrix, lp.col_names_)
            self:writeToFile(file, " =")
            self:writeToFileValue(file, lp.row_lower_[iRow], true)
            self:writeToFileLineEnd(file)
        else
            -- Need to distinguish the names when writing out boxed
            -- constraint row as two single-sided constraints
            local boxed = lp.row_lower_[iRow] > -kHighsInf and lp.row_upper_[iRow] < kHighsInf
            if lp.row_lower_[iRow] > -kHighsInf then
                -- Has a lower bound
                self:writeToFileVar(file, lp.row_names_[iRow])
                if boxed then
                    self:writeToFile(file, "lo:")
                else
                    self:writeToFile(file, ":")
                end
                self:writeToFileMatrixRow(file, iRow, ar_matrix, lp.col_names_)
                self:writeToFile(file, " >=")
                self:writeToFileValue(file, lp.row_lower_[iRow], true)
                self:writeToFileLineEnd(file)
            end
            if lp.row_upper_[iRow] < kHighsInf then
                -- Has an upper bound
                self:writeToFileVar(file, lp.row_names_[iRow])
                if boxed then
                    self:writeToFile(file, "up:")
                else
                    self:writeToFile(file, ":")
                end
                self:writeToFileMatrixRow(file, iRow, ar_matrix, lp.col_names_)
                self:writeToFile(file, " <=")
                self:writeToFileValue(file, lp.row_upper_[iRow], true)
                self:writeToFileLineEnd(file)
            end
        end
    end

    -- write bounds section
    self:writeToFile(file, "bounds")
    self:writeToFileLineEnd(file)
    for iCol = 0, lp.num_col_ - 1 do
        local default_bounds = lp.col_lower_[iCol] == 0 and lp.col_upper_[iCol] == kHighsInf
        if not default_bounds then
            if lp.col_lower_[iCol] <= -kHighsInf and lp.col_upper_[iCol] >= kHighsInf then
                -- Free variable
                self:writeToFileVar(file, lp.col_names_[iCol])
                self:writeToFile(file, " free")
            elseif lp.col_lower_[iCol] == lp.col_upper_[iCol] then
                -- Fixed variable
                self:writeToFileVar(file, lp.col_names_[iCol])
                self:writeToFile(file, " =")
                self:writeToFileValue(file, lp.col_upper_[iCol], false)
            else
                -- Non-default bound
                if lp.col_lower_[iCol] ~= 0 then
                    -- Nonzero lower bound
                    self:writeToFileValue(file, lp.col_lower_[iCol], false)
                    self:writeToFile(file, " <=")
                end
                self:writeToFileVar(file, lp.col_names_[iCol])
                if lp.col_upper_[iCol] < kHighsInf then
                    -- Finite upper bound
                    self:writeToFile(file, " <=")
                    self:writeToFileValue(file, lp.col_upper_[iCol], false)
                end
            end
            self:writeToFileLineEnd(file)
        end
    end
    if lp.integrality_.n > 0 then
        -- write binary section
        self:writeToFile(file, "bin")
        self:writeToFileLineEnd(file)
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] == HighsVarType.kInteger then
                if lp.col_lower_[iCol] == 0.0 and lp.col_upper_[iCol] == 1.0 then
                    self:writeToFileVar(file, lp.col_names_[iCol])
                    self:writeToFileLineEnd(file)
                end
            end
        end

        -- write general section
        self:writeToFile(file, "gen")
        self:writeToFileLineEnd(file)
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] == HighsVarType.kInteger then
                if lp.col_lower_[iCol] ~= 0.0 or lp.col_upper_[iCol] ~= 1.0 then
                    self:writeToFileVar(file, lp.col_names_[iCol])
                    self:writeToFileLineEnd(file)
                end
            elseif lp.integrality_[iCol] == HighsVarType.kSemiInteger then
                self:writeToFileVar(file, lp.col_names_[iCol])
                self:writeToFileLineEnd(file)
            end
        end

        -- write semi section
        self:writeToFile(file, "semi")
        self:writeToFileLineEnd(file)
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or lp.integrality_[iCol] == HighsVarType.kSemiInteger then
                self:writeToFileVar(file, lp.col_names_[iCol])
                self:writeToFileLineEnd(file)
            end
        end
    end
    -- write end
    self:writeToFile(file, "end")
    self:writeToFileLineEnd(file)

    file:close()
    if to_string then return HighsStatus.kOk, file:str() end
    return HighsStatus.kOk
end

function FilereaderLp:writeModelToFile(options, filename, model)
    local status = writeModel(self, options, filename, model, false)
    return status
end

function FilereaderLp:writeModelToString(options, model) return writeModel(self, options, "", model, true) end
