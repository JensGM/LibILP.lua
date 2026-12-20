-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/HMPSIO.cpp and HMPSIO.h, HiGHS 1.16.0. MIT licence.
--
-- The fixed format MPS reader, and the MPS writer (which writes the one text
-- for fixed and for free format).
--
-- Calling conventions of this file (PORTING.md: a scalar that C++ returns
-- through a reference is returned, a vector is filled in place):
--
--   return_code, numRow, numCol, objSense, objOffset, objective_name, Qdim, cost_row_location, warning_issued =
--       H.readMps(log_options, filename, mxNumRow, mxNumCol, Astart, Aindex, Avalue, colCost, colLower, colUpper,
--                 rowLower, rowUpper, integerColumn, col_names, row_names, Qstart, Qindex, Qvalue, keep_n_rows)
--   H.readMpsFromString(log_options, text, mxNumRow, ...)     the same, on the text of the file
--
--   status = H.writeMps(log_options, filename, model_name, num_row, num_col, q_dim, sense, offset, col_cost,
--                       col_lower, col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index,
--                       q_value, integrality, objective_name, col_names, row_names, use_free_format)
--   status, text = H.writeMpsToString(log_options, model_name, ...)    the same, without the file
--
--   status = H.writeModelAsMps(options, filename, model, free_format)
--   status, text = H.writeModelAsMpsToString(options, model, free_format)
--
--   more, integerVar = H.load_mpsLine(file, integerVar, lmax, line, flag, data)
--       file   the stream: a table { text = , pos = 1, eofbit = false, failbit = false }
--       line   the buffer char line[lmax]: a table of byte values at 0 .. lmax - 1, kept by the caller
--              from one call to the next as in C++ (the reader looks at what an earlier, longer line
--              left behind a shorter one, and so does the port)
--       flag   flag[0] is a character (a string of length one, "" for '\0'), flag[1] is 0 or 1
--       data   data[0] is the value; data[1] and data[2] are names, which C++ keeps as the eight
--              bytes of a double: here strings of eight characters
--
-- The row and column indices are found from the names through
-- std::map<double, int>, keyed by those eight bytes read as a double: here
-- tables keyed by the string of eight characters. (Two different names are
-- one key in C++ only where their bytes are two forms of zero or of NaN,
-- which text is not.)
--
-- Differences from HiGHS:
--   * An empty line. std::istream::get(char*, n) fails when it reads nothing,
--     and HiGHS then tries for ever to read the same line: the fixed format
--     reader does not return. The port returns FilereaderRetcode.kParserError.
--   * The marker line. The original starts looking for the second quote of an
--     integrality marker at the index line[F3 + 8], that is at the value of a
--     character of the line (32 for a blank), and can run past the end of the
--     buffer: the port stops there and takes the line for an ordinary marker.
--   * "RHS section contains row ... line: %s": the original passes the
--     std::array of the line where printf wants a char*, and prints "(null)"
--     or worse. The port prints the line.
--   * highsLogDev calls are dropped (PORTING.md, "No output").
--
-- Read from other packages when called: findModelObjectiveName
-- (lp_data/HighsModelUtils, package 5) and the kKeepNRows constants
-- (lp_data/HighsOptions, package 5), with their code and values here for
-- where those files are not loaded. maxNameLength (lp_data/HighsModelUtils)
-- is here as a local function.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsLogType = H.HighsLogType
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local HessianFormat = H.HessianFormat
local FilereaderRetcode = H.FilereaderRetcode
local kHighsInf = H.kHighsInf
local vec, vecNew, vecPush, vecClear, vecResize, vecAssign = H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecResize,
    H.vecAssign
local string_byte, string_char, string_format = string.byte, string.char, string.format
local math_abs, math_max, math_floor = math.abs, math.max, math.floor
local table_concat = table.concat

H.MPS_ROW_TY_N = 0
H.MPS_ROW_TY_E = 1
H.MPS_ROW_TY_L = 2
H.MPS_ROW_TY_G = 3
H.field_1_start = 1
H.field_1_width = 2
H.field_2_start = 4
H.field_2_width = 8
H.field_3_start = 14
H.field_3_width = 8
H.field_4_start = 24
H.field_4_width = 12
H.field_5_start = 39
H.field_5_width = 8
H.field_6_start = 49
H.field_6_width = 12
local MPS_ROW_TY_N, MPS_ROW_TY_E, MPS_ROW_TY_L, MPS_ROW_TY_G = 0, 1, 2, 3
local field_2_start, field_2_width = 4, 8
local field_3_start, field_3_width = 14, 8
local field_5_start, field_5_width = 39, 8

-- lp_data/HighsOptions.h
local function kKeepNRowsDeleteRows() return H.kKeepNRowsDeleteRows or -1 end
local function kKeepNRowsDeleteEntries() return H.kKeepNRowsDeleteEntries or 0 end

-- HighsInt maxNameLength(const std::vector<std::string>& names), lp_data/HighsModelUtils.cpp (its
-- overload on a HighsLp is the larger of the two calls on the names of the columns and of the rows)
local function maxNameLength(names)
    local num_name = names.n
    local max_name_length = 0
    for ix = 0, num_name - 1 do max_name_length = math_max(#names[ix], max_name_length) end
    return max_name_length
end

-- std::string findModelObjectiveName(const HighsLp* lp, const HighsHessian* hessian),
-- lp_data/HighsModelUtils.cpp
local function findModelObjectiveName(lp, hessian)
    if H.findModelObjectiveName then return H.findModelObjectiveName(lp, hessian) end
    -- Return any non-trivial current objective name
    if lp.objective_name_ ~= "" then return lp.objective_name_ end

    local objective_name = ""
    -- Determine whether there is a nonzero cost vector
    local has_objective = false
    for iCol = 0, lp.num_col_ - 1 do
        if lp.col_cost_[iCol] ~= 0 then
            has_objective = true
            break
        end
    end
    if not has_objective and hessian then
        -- Zero cost vector, so only chance of an objective comes from any
        -- Hessian
        has_objective = (hessian.dim_ ~= 0)
    end
    local pass = 0
    while true do
        -- Loop until a valid name is found. Vanishingly unlikely to have
        -- to pass more than once, since check for objective name
        -- duplicating a row name is very unlikely to fail
        --
        -- So set up an appropriate name (stem)
        if has_objective then
            objective_name = "Obj"
        else
            objective_name = "NoObj"
        end
        -- If there are no row names, then the objective name is certainly
        -- OK
        if lp.row_names_.n == 0 then break end
        if pass ~= 0 then objective_name = objective_name .. string_format("%d", pass) end
        -- Ensure that the objective name doesn't clash with any row names
        local ok_objective_name = true
        for iRow = 0, lp.num_row_ - 1 do
            local trimmed_name = lp.row_names_[iRow]
            trimmed_name = H.trim(trimmed_name)
            if objective_name == trimmed_name then
                ok_objective_name = false
                break
            end
        end
        if ok_objective_name then break end
        pass = pass + 1
    end
    return objective_name
end

-- printf's %.17g, with the infinities and NaN as C99 prints them whatever
-- the C library under string.format does
local function g17(value)
    if H.isnan(value) then return "nan" end
    if value == kHighsInf then return "inf" end
    if value == -kHighsInf then return "-inf" end
    return string_format("%.17g", value)
end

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

--------------------------------------------------------------------------
-- std::istream, for what load_mpsLine does with one
--------------------------------------------------------------------------

-- file.get(line, lmax): reads up to lmax - 1 characters into the buffer, up
-- to and without the end of the line, and ends them with a '\0'. Reading
-- nothing is a failure.
local function streamGetLine(file, line, lmax)
    if file.eofbit or file.failbit then
        -- the stream is not good: nothing is read
        file.failbit = true
        line[0] = 0
        return
    end
    local text, pos = file.text, file.pos
    local count = 0
    local c = string_byte(text, pos)
    while count + 1 < lmax and c ~= nil and c ~= 10 do
        line[count] = c
        count = count + 1
        pos = pos + 1
        c = string_byte(text, pos)
    end
    if c == nil then file.eofbit = true end
    file.pos = pos
    line[count] = 0
    if count == 0 then file.failbit = true end
end

-- file.get(): reads one character
local function streamGet(file)
    if file.eofbit or file.failbit then
        file.failbit = true
        return -1
    end
    local c = string_byte(file.text, file.pos)
    if c == nil then
        file.eofbit = true
        file.failbit = true
        return -1
    end
    file.pos = file.pos + 1
    return c
end

-- strlen(line)
local function strlen(line)
    local length = 0
    while line[length] ~= 0 do length = length + 1 end
    return length
end

-- The C string that starts at line[from]
local function cString(line, from, lmax)
    local to = from
    while to < lmax and line[to] ~= 0 do to = to + 1 end
    if to == from then return "" end
    return string_char(unpack(line, from, to - 1))
end

-- std::string(&line[from], &line[from] + width), and memcpy(&data[k], &line[from], 8)
local function field(line, from, width) return string_char(unpack(line, from, from + width - 1)) end

local function isspace(c) return c == 32 or (c >= 9 and c <= 13) end

local kSpace, kStar, kQuote, kZero = 32, 42, 39, 48

local function is(line, from, word)
    for k = 1, #word do
        if line[from + k - 1] ~= string_byte(word, k) then return false end
    end
    return true
end

function H.load_mpsLine(file, integerVar, lmax, line, flag, data)
    local F1, F2, F3, F4, F5, F6 = 1, 4, 14, 24, 39, 49

    -- check the buffer
    if flag[1] ~= 0 then
        flag[1] = 0
        data[2] = field(line, F5, 8)
        data[0] = H.atof(cString(line, F6, lmax))
        return true, integerVar
    end

    -- try to read some to the line
    while true do
        -- Line input
        line[0] = 0
        streamGetLine(file, line, lmax)
        if line[0] == 0 and file.eofbit then -- nothing read and EOF
            return false, integerVar
        end
        if file.failbit then
            -- An empty line: the stream has failed, short of the end of the file, and HiGHS goes
            -- round this loop for ever. See the head of this file.
            file.empty_line = true
            return false, integerVar
        end

        -- Line trim   -- to delete tailing white spaces
        local lcnt = strlen(line) - 1
        -- if file.get() did not stop because it reached the lmax-1 limit,
        -- then because it reached a newline char (or eof); lets consume this
        -- newline (or do nothing if eof)
        if lcnt + 1 < lmax - 1 then streamGet(file) end
        while lcnt >= 0 and isspace(line[lcnt]) do lcnt = lcnt - 1 end
        if lcnt <= 0 or line[0] == kStar then
            -- continue
        else
            -- Line expand -- to get data easier
            lcnt = lcnt + 1
            while lcnt < F4 do -- For row and bound row name
                line[lcnt] = kSpace
                lcnt = lcnt + 1
            end
            if lcnt == F4 then -- For bound value
                line[lcnt] = kZero
                lcnt = lcnt + 1
            end
            line[lcnt] = 0

            -- Done with section symbol
            if line[0] ~= kSpace then
                flag[0] = string_char(line[0])
                return false, integerVar
            end

            local marker = false
            if line[F3] == kQuote then
                if is(line, F3 + 1, "MARKER") then
                    local cnter = line[F3 + 8]
                    while cnter < lmax and line[cnter] ~= kQuote do cnter = cnter + 1 end
                    if cnter < lmax then
                        if is(line, cnter + 1, "INTORG") then
                            integerVar = HighsVarType.kInteger
                        elseif is(line, cnter + 1, "INTEND") then
                            integerVar = HighsVarType.kContinuous
                        end
                    end
                    marker = true -- continue
                end
            end

            if not marker then
                -- Read major symbol & name
                flag[0] = string_char(line[F1 + 1] == kSpace and line[F1] or line[F1 + 1])
                data[1] = field(line, F2, 8)
                -- Read 1st minor name & value to output
                data[2] = field(line, F3, 8)
                data[0] = H.atof(cString(line, F4, lmax))

                -- Keep 2nd minor name & value for future
                if lcnt > F5 then flag[1] = 1 end
                break
            end
        end
    end

    return true, integerVar
end

--
-- Read file called filename. Returns 0 if OK and 1 if file can't be opened
--
local function readMpsText(log_options, text, mxNumRow, mxNumCol, Astart, Aindex, Avalue, colCost, colLower,
                           colUpper, rowLower, rowUpper, integerColumn, col_names, row_names, Qstart, Qindex, Qvalue,
                           keep_n_rows)
    if keep_n_rows == nil then keep_n_rows = 0 end
    -- Keep track of any warnings that are issued so that
    -- Highs::readModel can return HighsStatus::kWarning
    local warning_issued = false
    -- MPS file buffer
    local numRow = 0
    local numCol = 0
    local Qdim = 0
    local cost_row_location = -1
    local objOffset = 0
    local objSense = ObjSense.kMinimize
    local objective_name = ""

    -- Astart.clear() added since setting Astart.push_back(0) in
    -- setup_clearModel() messes up the MPS read
    vecClear(Astart)
    if text == nil then
        return FilereaderRetcode.kFileNotFound, numRow, numCol, objSense, objOffset, objective_name, Qdim,
            cost_row_location, warning_issued
    end
    local file = { text = text, pos = 1, eofbit = false, failbit = false }
    local function result(return_code)
        return return_code, numRow, numCol, objSense, objOffset, objective_name, Qdim, cost_row_location,
            warning_issued
    end
    -- Input buffer
    local lmax = 128
    local line = {}
    for k = 0, lmax - 1 do line[k] = 0 end
    local flag = { [0] = "", 0 }
    local data = { [0] = 0, "", "" }
    local more

    local num_alien_entries = 0
    local integerCol = HighsVarType.kContinuous

    -- Load NAME
    more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
    -- Load OBJSENSE or ROWS
    more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
    if flag[0] == "O" then
        -- Found OBJSENSE
        more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
        local sense = field(line, 2, 3)
        -- the sense must be "MAX" or "MIN"
        if sense == "MAX" then
            objSense = ObjSense.kMaximize
        elseif sense == "MIN" then
            objSense = ObjSense.kMinimize
        else
            return result(FilereaderRetcode.kParserError)
        end
        -- Load ROWS
        more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
    end

    vecClear(row_names)
    vecClear(col_names)
    local rowType = vec()
    local rowIndex = {}
    local objName = nil -- double objName = 0
    while true do
        more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
        if not more then break end
        if flag[0] == "N" and (objName == nil or keep_n_rows == kKeepNRowsDeleteRows()) then
            -- N-row: take the first as the objective and possibly ignore any others
            if objName == nil then
                objName = data[1]
                local name = field(line, 4, 8)
                objective_name = H.trim(name)
                cost_row_location = numRow
            end
        else
            if mxNumRow > 0 and numRow >= mxNumRow then return result(FilereaderRetcode.kParserError) end
            vecPush(rowType, flag[0])
            -- rowIndex is used to get the row index from a row name in the
            -- COLUMNS, RHS and RANGES section. However, if this contains a
            -- reference to a row that isn't in the ROWS section the value
            -- of rowIndex is zero. Unless the value associated with the
            -- name in rowIndex is one more than the index of the row, this
            -- return of zero leads to data relating to row 0 being
            -- over-written and (generally) corrupted.
            numRow = numRow + 1
            rowIndex[data[1]] = numRow
            local name = field(line, 4, 8)
            name = H.trim(name)
            vecPush(row_names, name)
        end
    end

    -- Load COLUMNS
    local colIndex = {}
    local lastName = nil -- double lastName = 0
    -- flag[1] is used to indicate whether there is more to read on the
    -- line - field 5 non-empty. save_flag1 is used to deduce whether
    -- the row name and value are from fields 5 and 6, or 3 and 4
    local save_flag1 = 0
    while true do
        more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
        if not more then break end
        if lastName ~= data[1] then -- New column
            if mxNumCol > 0 and numCol >= mxNumCol then return result(FilereaderRetcode.kParserError) end
            lastName = data[1]
            -- colIndex is used to get the column index from a column name
            -- in the BOUNDS section. However, if this contains a reference
            -- to a column that isn't in the COLUMNS section the value of
            -- colIndex is zero. Unless the value associated with the name
            -- in colIndex is one more than the index of the column, this
            -- return of zero leads to the bounds on column 0 being
            -- over-written and (generally) corrupted.
            numCol = numCol + 1
            colIndex[data[1]] = numCol
            vecPush(colCost, 0)
            vecPush(Astart, Aindex.n)
            vecPush(integerColumn, integerCol)
            local name = field(line, field_2_start, field_2_width)
            name = H.trim(name)
            vecPush(col_names, name)
        end
        if data[2] == objName then -- Cost
            colCost[colCost.n - 1] = data[0]
        elseif H.isnan(data[0]) or data[0] ~= 0 then -- (a NaN is != 0 in C++; the game's Lua has NaN == 0)
            local iRow = (rowIndex[data[2]] or 0) - 1
            if iRow >= 0 then
                if rowType[iRow] ~= "N" or keep_n_rows ~= kKeepNRowsDeleteEntries() then
                    vecPush(Aindex, iRow)
                    vecPush(Avalue, data[0])
                end
            else
                -- Spurious row name
                num_alien_entries = num_alien_entries + 1
            end
        end
        save_flag1 = flag[1]
    end
    vecPush(Astart, Aindex.n)

    if num_alien_entries ~= 0 then
        warning_issued = true
        H.highsLogUser(log_options, HighsLogType.kWarning,
            "COLUMNS section entries contain %8d with row not in ROWS    section: ignored\n", num_alien_entries)
    end

    -- Load RHS
    num_alien_entries = 0
    local RHS = vecNew(numRow, 0)
    save_flag1 = 0
    while true do
        more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
        if not more then break end
        if data[2] ~= objName then
            local iRow = (rowIndex[data[2]] or 0) - 1
            if iRow >= 0 then
                RHS[iRow] = data[0]
            else
                -- Spurious row name
                local name
                if save_flag1 == 0 then
                    local field_3 = field(line, field_3_start, field_3_width)
                    name = field_3
                else
                    local field_5 = field(line, field_5_start, field_5_width)
                    name = field_5
                end
                num_alien_entries = num_alien_entries + 1
                H.highsLogUser(log_options, HighsLogType.kInfo,
                    "RHS     section contains row %-8s not in ROWS    section, line: %s\n", (name:gsub("%z.*", "")),
                    cString(line, 0, lmax))
            end
        else
            -- Treat negation of a RHS entry for the N row as an objective
            -- offset. Not all MPS readers do this, so give different
            -- reported objective values for problems (eg e226)
            objOffset = -data[0] -- Objective offset
        end
        save_flag1 = flag[1]
    end
    if num_alien_entries ~= 0 then
        warning_issued = true
        H.highsLogUser(log_options, HighsLogType.kWarning,
            "RHS     section entries contain %8d with row not in ROWS    section: ignored\n", num_alien_entries)
    end

    -- Load RANGES
    num_alien_entries = 0
    vecResize(rowLower, numRow)
    vecResize(rowUpper, numRow)
    if flag[0] == "R" then
        save_flag1 = 0
        while true do
            more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
            if not more then break end
            local iRow = (rowIndex[data[2]] or 0) - 1
            if iRow >= 0 then
                if rowType[iRow] == "L" or (rowType[iRow] == "E" and data[0] < 0) then
                    rowLower[iRow] = RHS[iRow] - math_abs(data[0])
                    rowUpper[iRow] = RHS[iRow]
                else
                    rowUpper[iRow] = RHS[iRow] + math_abs(data[0])
                    rowLower[iRow] = RHS[iRow]
                end
                rowType[iRow] = "X"
            else
                -- Spurious row name
                num_alien_entries = num_alien_entries + 1
            end
            save_flag1 = flag[1]
        end
    end

    -- Setup bounds for row without 'RANGE'
    for iRow = 0, numRow - 1 do
        local row_type = rowType[iRow]
        if row_type == "L" then
            rowLower[iRow] = -kHighsInf
            rowUpper[iRow] = RHS[iRow]
        elseif row_type == "G" then
            rowLower[iRow] = RHS[iRow]
            rowUpper[iRow] = kHighsInf
        elseif row_type == "E" then
            rowLower[iRow] = RHS[iRow]
            rowUpper[iRow] = RHS[iRow]
        elseif row_type == "N" then
            rowLower[iRow] = -kHighsInf
            rowUpper[iRow] = kHighsInf
        elseif row_type == "X" then
        end
    end
    if num_alien_entries ~= 0 then
        warning_issued = true
        H.highsLogUser(log_options, HighsLogType.kWarning,
            "RANGES  section entries contain %8d with row not in ROWS    section: ignored\n", num_alien_entries)
    end

    -- Load BOUNDS
    num_alien_entries = 0
    vecAssign(colLower, numCol, 0)
    vecAssign(colUpper, numCol, kHighsInf)
    if flag[0] == "B" then
        while true do
            more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
            if not more then break end
            -- Find the column index associated with the name "data[2]". If
            -- the name is in colIndex then the value stored is the true
            -- column index plus one. Otherwise 0 will be returned.
            local iCol = (colIndex[data[2]] or 0) - 1
            if iCol >= 0 then
                local bound = flag[0]
                if bound == "O" then -- LO
                    colLower[iCol] = data[0]
                elseif bound == "I" then -- MI
                    colLower[iCol] = -kHighsInf
                elseif bound == "L" then -- PL
                    colUpper[iCol] = kHighsInf
                elseif bound == "X" then -- FX
                    colLower[iCol] = data[0]
                    colUpper[iCol] = data[0]
                elseif bound == "R" then -- FR
                    colLower[iCol] = -kHighsInf
                    colUpper[iCol] = kHighsInf
                elseif bound == "P" then -- UP
                    colUpper[iCol] = data[0]
                    if colLower[iCol] == 0 and data[0] < 0 then colLower[iCol] = -kHighsInf end
                end
            else
                num_alien_entries = num_alien_entries + 1
            end
        end
    end
    -- Load Hessian
    if flag[0] == "Q" then
        warning_issued = true
        H.highsLogUser(log_options, HighsLogType.kWarning,
            "Quadratic section: under development. Assumes QUADOBJ/QSECTION section\n")
        Qdim = numCol
        local hessian_nz = 0
        local previous_col = -1
        local has_diagonal = false
        vecClear(Qstart)
        while true do
            more, integerCol = H.load_mpsLine(file, integerCol, lmax, line, flag, data)
            if not more then break end
            local iCol0 = (colIndex[data[1]] or 0) - 1
            local iCol1 = (colIndex[data[2]] or 0) - 1
            local value = data[0]
            if iCol0 ~= previous_col then
                -- Can't handle columns out of order
                if iCol0 < previous_col then
                    return result(FilereaderRetcode.kParserError)
                elseif iCol0 > previous_col then
                    -- A previous column has entries, but not on the diagonal
                    if previous_col >= 0 and not has_diagonal then return result(FilereaderRetcode.kParserError) end
                    -- New column, so set up starts of any intermediate (empty) columns
                    for iCol = previous_col + 1, iCol0 - 1 do vecPush(Qstart, hessian_nz) end
                    vecPush(Qstart, hessian_nz)
                    previous_col = iCol0
                    has_diagonal = false
                end
            end
            -- Assumes QUADOBJ, so iCol1 cannot be less than iCol0
            if iCol1 < iCol0 then return result(FilereaderRetcode.kParserError) end
            if iCol1 == iCol0 then has_diagonal = true end
            if value ~= 0 then
                vecPush(Qindex, iCol1)
                vecPush(Qvalue, value)
                hessian_nz = hessian_nz + 1
            end
        end
        -- Hessian entries have been read, so set up starts of any remaining (empty)
        -- columns
        for iCol = previous_col + 1, numCol - 1 do vecPush(Qstart, hessian_nz) end
        vecPush(Qstart, hessian_nz)
    end
    -- Determine the number of integer variables and set bounds of [0,1]
    -- for integer variables without bounds
    local num_int = 0
    for iCol = 0, numCol - 1 do
        if integerColumn[iCol] == HighsVarType.kInteger then
            num_int = num_int + 1
            if colUpper[iCol] >= kHighsInf then colUpper[iCol] = 1 end
        end
    end
    if num_alien_entries ~= 0 then
        warning_issued = true
        H.highsLogUser(log_options, HighsLogType.kWarning,
            "BOUNDS  section entries contain %8d with col not in COLUMNS section: ignored\n", num_alien_entries)
    end
    -- If there are no integer variables then clear the integrality vector
    if num_int == 0 then vecClear(integerColumn) end
    -- (see the head of this file: where HiGHS does not return)
    if file.empty_line then return result(FilereaderRetcode.kParserError) end
    return result(FilereaderRetcode.kOk)
end

function H.readMpsFromString(log_options, text, mxNumRow, mxNumCol, Astart, Aindex, Avalue, colCost, colLower,
                             colUpper, rowLower, rowUpper, integerColumn, col_names, row_names, Qstart, Qindex,
                             Qvalue, keep_n_rows)
    return readMpsText(log_options, text or "", mxNumRow, mxNumCol, Astart, Aindex, Avalue, colCost, colLower,
        colUpper, rowLower, rowUpper, integerColumn, col_names, row_names, Qstart, Qindex, Qvalue, keep_n_rows)
end

function H.readMps(log_options, filename, mxNumRow, mxNumCol, Astart, Aindex, Avalue, colCost, colLower, colUpper,
                   rowLower, rowUpper, integerColumn, col_names, row_names, Qstart, Qindex, Qvalue, keep_n_rows)
    -- file.open(filename, std::ios::in); a file that is not open is kFileNotFound
    local text = H.readFile and H.readFile(filename) or nil
    return readMpsText(log_options, text, mxNumRow, mxNumCol, Astart, Aindex, Avalue, colCost, colLower, colUpper,
        rowLower, rowUpper, integerColumn, col_names, row_names, Qstart, Qindex, Qvalue, keep_n_rows)
end

-- static_cast<HighsInt>(value) of a double. Where the value is a NaN or does not fit the 32 bits of
-- a HighsInt, C++ leaves the result undefined: this is what the processors HiGHS is built for
-- (x86-64) give, the smallest integer.
local function toHighsInt(value)
    if H.isnan(value) or value >= 2147483648 or value <= -2147483649 then return -2147483648 end
    if value >= 0 then return math_floor(value) end
    return -math_floor(-value)
end

-- writeMps, from where the file is open
local function writeMpsToStream(file, log_options, model_name, num_row, num_col, q_dim, sense, offset, col_cost,
                                col_lower, col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index,
                                q_value, integrality, objective_name, col_names, row_names, use_free_format)
    if use_free_format == nil then use_free_format = true end
    local highs_isInfinity = H.highs_isInfinity
    local num_no_cost_zero_columns = 0
    local num_no_cost_zero_columns_in_bounds_section = 0
    -- Check that the names are no longer than 8 characters for fixed format write
    local max_name_length = math_max(maxNameLength(col_names), maxNameLength(row_names))
    if not use_free_format and max_name_length > 8 then
        H.highsLogUser(log_options, HighsLogType.kError, "Cannot write fixed MPS with names of length (up to) %d\n",
            max_name_length)
        file:close()
        return HighsStatus.kError
    end
    local r_ty = vec()
    local rhs, ranges = vec(), vec()
    local have_rhs = false
    local have_ranges = false
    local have_bounds = false
    local have_int = false
    vecResize(r_ty, num_row)
    vecAssign(rhs, num_row, 0)
    vecAssign(ranges, num_row, 0)
    for r_n = 0, num_row - 1 do
        if row_lower[r_n] == row_upper[r_n] then
            -- Equality constraint - Type E - range = 0
            r_ty[r_n] = MPS_ROW_TY_E
            rhs[r_n] = row_lower[r_n]
        elseif not highs_isInfinity(row_upper[r_n]) then
            -- Upper bounded constraint - Type L
            r_ty[r_n] = MPS_ROW_TY_L
            rhs[r_n] = row_upper[r_n]
            if not highs_isInfinity(-row_lower[r_n]) then
                -- Boxed constraint - range = u-l
                ranges[r_n] = row_upper[r_n] - row_lower[r_n]
            end
        elseif not highs_isInfinity(-row_lower[r_n]) then
            -- Lower bounded constraint - Type G
            r_ty[r_n] = MPS_ROW_TY_G
            rhs[r_n] = row_lower[r_n]
        else
            -- Free constraint - Type N
            r_ty[r_n] = MPS_ROW_TY_N
            rhs[r_n] = 0
        end
    end

    for r_n = 0, num_row - 1 do
        if rhs[r_n] ~= 0 then
            have_rhs = true
            break
        end
    end
    -- Check whether there is an objective offset - which will be defines as a RHS
    -- on the cost row
    if offset ~= 0 then have_rhs = true end
    for r_n = 0, num_row - 1 do
        if ranges[r_n] ~= 0 then
            have_ranges = true
            break
        end
    end
    have_int = false
    if integrality.n ~= 0 then
        for c_n = 0, num_col - 1 do
            if integrality[c_n] == HighsVarType.kInteger or integrality[c_n] == HighsVarType.kSemiContinuous or
                integrality[c_n] == HighsVarType.kSemiInteger then
                have_int = true
                break
            end
        end
    end
    for c_n = 0, num_col - 1 do
        if col_lower[c_n] ~= 0 then
            have_bounds = true
            break
        end
        local discrete = false
        if have_int then
            discrete = integrality[c_n] == HighsVarType.kInteger or integrality[c_n] == HighsVarType.kSemiContinuous or
                integrality[c_n] == HighsVarType.kSemiInteger
        end
        if not highs_isInfinity(col_upper[c_n]) or discrete then
            -- If the upper bound is finite, or the variable is integer or a
            -- semi-variable then there is a BOUNDS section. Integer
            -- variables with infinite upper bound are indicated as LI. All
            -- semi-variables appear in the BOUNDS section.
            have_bounds = true
            break
        end
    end

    -- Field:    1           2          3         4         5         6
    -- Columns:  2-3        5-12      15-22     25-36     40-47     50-61 Indexed
    -- from 1 Columns:  1-2        4-11      14-21     24-35     39-46     49-60
    -- Indexed from 0
    --           1         2         3         4         5         6
    -- 0123456789012345678901234567890123456789012345678901234567890
    -- x11x22222222xx33333333xx444444444444xxx55555555xx666666666666
    -- ROWS
    --  N  ENDCAP
    -- COLUMNS
    --     CFOOD01   BAGR01          .00756   BFTT01         .150768
    -- RHS
    --     RHSIDE    HCAP01            -20.   CBCAP01            -8.
    -- RANGES
    --     RANGE1    VILLKOR2            7.   VILLKOR3            7.
    -- BOUNDS
    --  LO BOUND     CFOOD01           850.
    --
    -- NB d6cube has (eg)
    -- COLUMNS
    --        1      1                   1.   4                  -1.
    --        1      5                  -1.   1151                1.
    -- Indexed from 0
    --           1         2         3         4         5         6
    -- 0123456789012345678901234567890123456789012345678901234567890
    -- x11x22222222xx33333333xx444444444444xxx55555555xx666666666666
    --
    -- In fixed format the first column name is "      1 ", and its first entry is
    -- in row "1       ".
    --
    -- The free format reader thought that it had a name of "1      1" containing
    -- spaces.

    file:write(string_format("NAME        %s\n", model_name))
    local use_objsense = true
    local use_sense = use_objsense and 1 or sense
    if sense == ObjSense.kMaximize then file:write("OBJSENSE\n  MAX\n") end
    file:write("ROWS\n")
    file:write(string_format(" N  %-8s\n", objective_name))
    for r_n = 0, num_row - 1 do
        if r_ty[r_n] == MPS_ROW_TY_E then
            file:write(string_format(" E  %-8s\n", row_names[r_n]))
        elseif r_ty[r_n] == MPS_ROW_TY_G then
            file:write(string_format(" G  %-8s\n", row_names[r_n]))
        elseif r_ty[r_n] == MPS_ROW_TY_L then
            file:write(string_format(" L  %-8s\n", row_names[r_n]))
        else
            file:write(string_format(" N  %-8s\n", row_names[r_n]))
        end
    end
    local integerFg = false
    local nIntegerMk = 0
    file:write("COLUMNS\n")

    local function noCostZeroColumn(c_n)
        if col_cost[c_n] ~= 0 then return false end
        if a_start[c_n] < a_start[c_n + 1] then return false end
        -- (a column of the Hessian without an entry: C++ reads the value that follows, the port a
        -- value or nothing)
        if q_dim > 0 and (q_value[q_start[c_n]] or 0) ~= 0 then return false end
        return true
    end

    for c_n = 0, num_col - 1 do
        if noCostZeroColumn(c_n) then
            -- Possibly skip this column as it's zero and has no cost
            num_no_cost_zero_columns = num_no_cost_zero_columns + 1
            -- Give the column a presence by writing out a zero cost
            file:write(string_format("    %-8s  %-8s  %s\n", col_names[c_n], objective_name, g17(0.0)))
        else
            if have_int then
                if integrality[c_n] == HighsVarType.kInteger and not integerFg then
                    -- Start an integer section
                    file:write(string_format("    MARK%04d  'MARKER'                 'INTORG'\n", nIntegerMk))
                    nIntegerMk = nIntegerMk + 1
                    integerFg = true
                elseif integrality[c_n] ~= HighsVarType.kInteger and integerFg then
                    -- End an integer section
                    file:write(string_format("    MARK%04d  'MARKER'                 'INTEND'\n", nIntegerMk))
                    nIntegerMk = nIntegerMk + 1
                    integerFg = false
                end
            end
            if col_cost[c_n] ~= 0 then
                local v = use_sense * col_cost[c_n]
                file:write(string_format("    %-8s  %-8s  %s\n", col_names[c_n], objective_name, g17(v)))
            end
            for el_n = a_start[c_n], a_start[c_n + 1] - 1 do
                local v = a_value[el_n]
                local r_n = a_index[el_n]
                file:write(string_format("    %-8s  %-8s  %s\n", col_names[c_n], row_names[r_n], g17(v)))
            end
        end
    end
    -- End any integer section
    if integerFg then
        file:write(string_format("    MARK%04d  'MARKER'                 'INTEND'\n", nIntegerMk))
        nIntegerMk = nIntegerMk + 1
    end
    have_rhs = true
    if have_rhs then
        file:write("RHS\n")
        if offset ~= 0 then
            -- Handle the objective offset as a RHS entry for the cost row
            local v = -use_sense * offset
            file:write(string_format("    RHS_V     %-8s  %s\n", objective_name, g17(v)))
        end
        for r_n = 0, num_row - 1 do
            local v = rhs[r_n]
            if v ~= 0 then file:write(string_format("    RHS_V     %-8s  %s\n", row_names[r_n], g17(v))) end
        end
    end
    if have_ranges then
        file:write("RANGES\n")
        for r_n = 0, num_row - 1 do
            local v = ranges[r_n]
            if v ~= 0 then file:write(string_format("    RANGE     %-8s  %s\n", row_names[r_n], g17(v))) end
        end
    end
    if have_bounds then
        file:write("BOUNDS\n")
        for c_n = 0, num_col - 1 do
            local lb = col_lower[c_n]
            local ub = col_upper[c_n]
            local discrete = false
            local semi = false
            if have_int then
                semi = integrality[c_n] == HighsVarType.kSemiContinuous or integrality[c_n] == HighsVarType.kSemiInteger
                discrete = integrality[c_n] == HighsVarType.kInteger or semi
            end
            if noCostZeroColumn(c_n) then
                -- Possibly skip this column if it's zero and has no cost
                if not highs_isInfinity(ub) or lb ~= 0 then
                    -- Column would have a bound to report
                    num_no_cost_zero_columns_in_bounds_section = num_no_cost_zero_columns_in_bounds_section + 1
                end
            end
            if lb == ub and not semi then
                -- Equal lower and upper bounds: Fixed. Not for semi-variables,
                -- since FX would lose the zero value, and the variable type
                -- is defined by SC/SI
                file:write(string_format(" FX BOUND     %-8s  %s\n", col_names[c_n], g17(lb)))
            elseif highs_isInfinity(-lb) and highs_isInfinity(ub) and not semi then
                -- Infinite lower and upper bounds: Free
                file:write(string_format(" FR BOUND     %-8s\n", col_names[c_n]))
            else
                if discrete then
                    -- Warn if writing non-integer bounds for integer or semi-integer
                    -- variables
                    if integrality[c_n] == HighsVarType.kInteger or integrality[c_n] == HighsVarType.kSemiInteger then
                        if lb > -kHighsInf then
                            local i_lb = toHighsInt(lb)
                            local dl = lb - i_lb
                            if dl ~= 0 then
                                H.highsLogUser(log_options, HighsLogType.kWarning,
                                    "Lower bound for integer or semi-integer column \"%s\" is %g: not integer\n",
                                    col_names[c_n], lb)
                            end
                        end
                        if ub < kHighsInf then
                            local i_ub = toHighsInt(ub)
                            local dl = ub - i_ub
                            if dl ~= 0 then
                                H.highsLogUser(log_options, HighsLogType.kWarning,
                                    "Upper bound for integer or semi-integer column \"%s\" is %g: not integer\n",
                                    col_names[c_n], ub)
                            end
                        end
                    end
                    if integrality[c_n] == HighsVarType.kInteger then
                        if lb == 0 and ub == 1 then
                            -- Binary
                            file:write(string_format(" BV BOUND     %-8s\n", col_names[c_n]))
                        else
                            if not highs_isInfinity(-lb) then
                                -- Finite lower bound. No need to state this if LB is
                                -- zero unless UB is infinite
                                if lb ~= 0 or highs_isInfinity(ub) then
                                    file:write(string_format(" LI BOUND     %-8s  %s\n", col_names[c_n], g17(lb)))
                                end
                            else
                                -- Infinite lower bound
                                file:write(string_format(" MI BOUND     %-8s\n", col_names[c_n]))
                            end
                            if not highs_isInfinity(ub) then
                                -- Finite upper bound
                                file:write(string_format(" UI BOUND     %-8s  %s\n", col_names[c_n], g17(ub)))
                            end
                        end
                    elseif integrality[c_n] == HighsVarType.kSemiInteger or
                        integrality[c_n] == HighsVarType.kSemiContinuous then
                        -- Have to use lb and ub to define semi-variables: lb is
                        -- naturally finite, but what if ub is infinite?
                        --
                        -- writing "inf" is fine, except for with mingw, it
                        -- appears, so use something bigger than the infinite
                        -- bounds value - since options.infinite_bound is
                        -- unavailable
                        local infinite_bound = 1e30
                        local inf_lb = lb <= -kHighsInf
                        local use_lb = inf_lb and -infinite_bound or lb
                        local inf_ub = ub >= kHighsInf
                        local use_ub = inf_ub and infinite_bound or ub
                        if inf_lb then
                            H.highsLogUser(log_options, HighsLogType.kWarning,
                                "Lower bound for semi-variable \"%s\" is %g but writing %g\n", col_names[c_n], lb,
                                use_lb)
                        end
                        if inf_ub then
                            H.highsLogUser(log_options, HighsLogType.kWarning,
                                "Upper bound for semi-variable \"%s\" is %g but writing %g\n", col_names[c_n], ub,
                                use_ub)
                        end
                        file:write(string_format(" LO BOUND     %-8s  %s\n", col_names[c_n], g17(use_lb)))
                        if integrality[c_n] == HighsVarType.kSemiInteger then
                            file:write(string_format(" SI BOUND     %-8s  %s\n", col_names[c_n], g17(use_ub)))
                        else
                            -- Semi-continuous
                            file:write(string_format(" SC BOUND     %-8s  %s\n", col_names[c_n], g17(use_ub)))
                        end
                    end
                else
                    if not highs_isInfinity(-lb) then
                        -- Lower bounded variable - default is 0
                        if lb ~= 0 then
                            file:write(string_format(" LO BOUND     %-8s  %s\n", col_names[c_n], g17(lb)))
                        end
                    else
                        -- Infinite lower bound
                        file:write(string_format(" MI BOUND     %-8s\n", col_names[c_n]))
                    end
                    if not highs_isInfinity(ub) then
                        -- Upper bounded variable
                        file:write(string_format(" UP BOUND     %-8s  %s\n", col_names[c_n], g17(ub)))
                    end
                end
            end
        end
    end
    if q_dim ~= 0 then
        -- Write out Hessian info

        -- Assumes that Hessian entries are the lower triangle column-wise
        file:write("QUADOBJ\n")
        for col = 0, q_dim - 1 do
            for el = q_start[col], q_start[col + 1] - 1 do
                local row = q_index[el]
                -- May have explicit zeroes on the diagonal
                if q_value[el] ~= 0 then
                    file:write(string_format("    %-8s  %-8s  %s\n", col_names[col], col_names[row],
                        g17(use_sense * q_value[el])))
                end
            end
        end
    end
    file:write("ENDATA\n")
    if num_no_cost_zero_columns ~= 0 then
        H.highsLogUser(log_options, HighsLogType.kInfo,
            "Model has %d zero columns with no costs: %d have finite upper bounds or nonzero lower bounds and are " ..
            "written in MPS file\n", num_no_cost_zero_columns, num_no_cost_zero_columns_in_bounds_section)
    end
    file:close()
    return HighsStatus.kOk
end

function H.writeMps(log_options, filename, model_name, num_row, num_col, q_dim, sense, offset, col_cost, col_lower,
                    col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index, q_value, integrality,
                    objective_name, col_names, row_names, use_free_format)
    local file = fopen(filename)
    if file == nil then
        H.highsLogUser(log_options, HighsLogType.kError, "Cannot open file %s\n", filename)
        return HighsStatus.kError
    end
    return writeMpsToStream(file, log_options, model_name, num_row, num_col, q_dim, sense, offset, col_cost, col_lower,
        col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index, q_value, integrality,
        objective_name, col_names, row_names, use_free_format)
end

function H.writeMpsToString(log_options, model_name, num_row, num_col, q_dim, sense, offset, col_cost, col_lower,
                            col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index, q_value,
                            integrality, objective_name, col_names, row_names, use_free_format)
    local file = stringStream()
    local status = writeMpsToStream(file, log_options, model_name, num_row, num_col, q_dim, sense, offset, col_cost,
        col_lower, col_upper, row_lower, row_upper, a_start, a_index, a_value, q_start, q_index, q_value, integrality,
        objective_name, col_names, row_names, use_free_format)
    return status, file:str()
end

-- writeModelAsMps: `filename` nil writes to a string, which is returned after the status
local function writeModelAsMps(options, filename, model, free_format)
    if free_format == nil then free_format = true end
    local warning_found = false
    local lp = model.lp_

    local ok_names = lp:okNames()
    if not ok_names then return HighsStatus.kError end

    local hessian = model.hessian_

    local max_name_length = math_max(maxNameLength(lp.col_names_), maxNameLength(lp.row_names_))
    local use_free_format = free_format
    if not free_format then
        if max_name_length > 8 then
            H.highsLogUser(options.log_options, HighsLogType.kWarning,
                "Maximum name length is %d so using free format rather than fixed format\n", max_name_length)
            use_free_format = true
            warning_found = true
        end
    end
    -- Set a local objective name, creating one if necessary
    local local_objective_name = findModelObjectiveName(lp, hessian)
    -- If there is Hessian data to write out, writeMps assumes that hessian is
    -- triangular
    -- if (hessian.dim_) assert(hessian.format_ == HessianFormat::kTriangular);

    local write_status, text
    if filename ~= nil then
        write_status = H.writeMps(options.log_options, filename, lp.model_name_, lp.num_row_, lp.num_col_, hessian.dim_,
            lp.sense_, lp.offset_, lp.col_cost_, lp.col_lower_, lp.col_upper_, lp.row_lower_, lp.row_upper_,
            lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_, hessian.start_, hessian.index_,
            hessian.value_, lp.integrality_, local_objective_name, lp.col_names_, lp.row_names_, use_free_format)
    else
        write_status, text = H.writeMpsToString(options.log_options, lp.model_name_, lp.num_row_, lp.num_col_,
            hessian.dim_, lp.sense_, lp.offset_, lp.col_cost_, lp.col_lower_, lp.col_upper_, lp.row_lower_,
            lp.row_upper_, lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_, hessian.start_,
            hessian.index_, hessian.value_, lp.integrality_, local_objective_name, lp.col_names_, lp.row_names_,
            use_free_format)
    end
    if write_status == HighsStatus.kOk and warning_found then return HighsStatus.kWarning, text end
    return write_status, text
end

function H.writeModelAsMps(options, filename, model, free_format)
    local status = writeModelAsMps(options, filename, model, free_format)
    return status
end

function H.writeModelAsMpsToString(options, model, free_format)
    return writeModelAsMps(options, nil, model, free_format)
end
