-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/HMpsFF.cpp and HMpsFF.h, HiGHS 1.16.0. MIT licence.
--
-- The free format MPS reader. free_format_parser::HMpsFF is H.HMpsFF (the
-- namespace holds this one class and is not kept).
--
-- Calling conventions of this file:
--
--   local parser = H.HMpsFF.new()
--   parser.time_limit_ = options.time_limit
--   result = parser:loadProblem(log_options, filename, model)      FreeFormatParserReturnCode
--   result = parser:loadProblemFromString(log_options, text, model)    the same, on the text of the file
--   parser.warning_issued_
--
--   std::istream& file   The stream: a table { text = , pos = 1 }, read a line at a time.
--   out-parameters       are returned after the declared value (PORTING.md):
--                          more, strline, skip = self:getMpsLine(file)
--                          key, start, end_, word = self:checkFirstWord(strline)
--                          value, is_nan = self:getValue(word, id)
--   positions in a line  count from 0, as in C++ and in util/stringutil.
--   Triplet              std::tuple<HighsInt, HighsInt, double> is { a, b, c }: std::get<0> is [1].
--   std::pair            { first = , second = } (PORTING.md).
--   rowname2idx, colname2idx   Lua tables from name to index.
--
-- Time. getWallTime() of this file reads the clock through H.getWallTime,
-- a function returning seconds that the addon or the test support may set;
-- without it no time passes (HiGHS's kNoClockCalls), and time_limit_ has no
-- effect. Where HiGHS looks at its clock, once for every line of the file,
-- the port also calls H.tick() (PORTING.md, "Cooperation"): a solve that is
-- cancelled there ends the reading as a time-out does.
--
-- highsLogDev calls are dropped (PORTING.md, "No output").
--
-- Read from other packages when called: findModelObjectiveName
-- (lp_data/HighsModelUtils, package 5), with its code here for where that
-- file is not loaded.
local H = LibILP.highs

local HighsLogType = H.HighsLogType
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local HessianFormat = H.HessianFormat
local kHighsInf = H.kHighsInf
local vec, vecNew, vecPush, vecClear, vecResize, vecAssign = H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecResize,
    H.vecAssign
local is_empty, is_end, first_word, first_word_end, trim, toupper = H.is_empty, H.is_end, H.first_word,
    H.first_word_end, H.trim, H.toupper
local string_find, string_sub, string_format = string.find, string.sub, string.format
local math_abs, math_floor = math.abs, math.floor
local setmetatable = setmetatable

H.mps_comment_chars = "*$"

H.FreeFormatParserReturnCode = {
    kSuccess = 0,
    kParserError = 1,
    kFileNotFound = 2,
    kFixedFormat = 3,
    kTimeout = 4,
}
local FreeFormatParserReturnCode = H.FreeFormatParserReturnCode

local kNoClockCalls = false

local HMpsFF = {}
HMpsFF.__index = HMpsFF
H.HMpsFF = HMpsFF

HMpsFF.Parsekey = {
    kName = 0,
    kObjsense = 1,
    kMax = 2,
    kMin = 3,
    kRows = 4,
    kCols = 5,
    kRhs = 6,
    kBounds = 7,
    kRanges = 8,
    kQsection = 9,
    kQmatrix = 10,
    kQuadobj = 11,
    kQcmatrix = 12,
    kCsection = 13,
    kDelayedrows = 14,
    kModelcuts = 15,
    kUsercuts = 16,
    kIndicators = 17,
    kSets = 18,
    kSos = 19,
    kGencons = 20,
    kPwlobj = 21,
    kPwlnam = 22,
    kPwlcon = 23,
    kNone = 24,
    kEnd = 25,
    kFail = 26,
    kComment = 27,
    kFixedFormat = 28,
    kTimeout = 29,
}
local Parsekey = HMpsFF.Parsekey

HMpsFF.Boundtype = { kLe = 0, kEq = 1, kGe = 2 } --, kFr };
local Boundtype = HMpsFF.Boundtype

-- see
-- https://docs.mosek.com/latest_kkt/capi/mps-format.html#csection-optional
HMpsFF.ConeType = { kZero = 0, kQuad = 1, kRQuad = 2, kPExp = 3, kPPow = 4, kDExp = 5, kDPow = 6 }
local ConeType = HMpsFF.ConeType

-- The keywords of checkFirstWord, but for MAX and MIN (which need only start the word)
local kKeyword = {
    NAME = Parsekey.kName,
    OBJSENSE = Parsekey.kObjsense,
    ROWS = Parsekey.kRows,
    COLUMNS = Parsekey.kCols,
    RHS = Parsekey.kRhs,
    BOUNDS = Parsekey.kBounds,
    RANGES = Parsekey.kRanges,
    QSECTION = Parsekey.kQsection,
    QMATRIX = Parsekey.kQmatrix,
    QUADOBJ = Parsekey.kQuadobj,
    QCMATRIX = Parsekey.kQcmatrix,
    CSECTION = Parsekey.kCsection,
    DELAYEDROWS = Parsekey.kDelayedrows,
    MODELCUTS = Parsekey.kModelcuts,
    USERCUTS = Parsekey.kUsercuts,
    INDICATORS = Parsekey.kIndicators,
    SETS = Parsekey.kSets,
    SOS = Parsekey.kSos,
    GENCONS = Parsekey.kGencons,
    PWLOBJ = Parsekey.kPwlobj,
    PWLNAM = Parsekey.kPwlnam,
    PWLCON = Parsekey.kPwlcon,
    ENDATA = Parsekey.kEnd,
}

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
            trimmed_name = trim(trimmed_name)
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

local function getWallTime()
    local wall_time = (kNoClockCalls or not H.getWallTime) and 0 or H.getWallTime()
    return wall_time
end
HMpsFF.getWallTime = getWallTime

-- name2idx.emplace(name, index): true if the name was not there
local function emplace(name2idx, name, index)
    if name2idx[name] ~= nil then return false end
    name2idx[name] = index
    return true
end

function HMpsFF.new()
    return setmetatable({
        time_limit_ = kHighsInf,
        warning_issued_ = false,

        start_time = 0,

        num_row = 0,
        num_col = 0,
        num_nz = 0,
        mps_name = "",

        obj_sense = ObjSense.kMinimize, -- Minimization by default
        obj_offset = 0,

        a_start = vec(),
        a_index = vec(),
        a_value = vec(),
        col_cost = vec(),
        col_lower = vec(),
        col_upper = vec(),
        row_lower = vec(),
        row_upper = vec(),

        row_names = vec(),
        col_names = vec(),

        col_integrality = vec(),

        q_dim = 0,
        q_start = vec(),
        q_index = vec(),
        q_value = vec(),

        -- Keep track of columns that are binary by default, being columns
        -- that are defined as integer by markers in the column section, or
        -- as binary by having a BV flag in the BOUNDS section, and without
        -- any LI or UI flags in the BOUNDS section
        col_binary = vec(),

        -- Record where the cost row is encountered
        cost_row_location = -1,

        -- Record whether there are duplicate row or column names, and the
        -- name and indices of the first duplicates
        has_duplicate_row_name_ = false,
        has_duplicate_col_name_ = false,
        duplicate_row_name_ = "",
        duplicate_row_name_index0_ = 0,
        duplicate_row_name_index1_ = 0,
        duplicate_col_name_ = "",
        duplicate_col_name_index0_ = 0,
        duplicate_col_name_index1_ = 0,

        -- Record whether there is a data entry in the RHS section of an MPS
        -- file for the objective or a row. Have to be class data members so
        -- that they can be used by parseName and addRhs in HMpsFF::parseRhs
        has_obj_entry_ = false,
        has_row_entry_ = vec(),

        -- how to treat variables that appear in COLUMNS section first
        -- assume them to be binary as in the original IBM interpretation
        -- or integer with default bounds
        kintegerVarsInColumnsAreBinary = true,

        objective_name = "",
        row_type = vec(),
        integer_column = vec(),

        entries = vec(),
        q_format = HessianFormat.kTriangular,
        q_entries = vec(),
        qrows_entries = vec(),
        coeffobj = vec(),

        sos_name = vec(),
        sos_type = vec(),
        sos_entries = vec(),

        cone_name = vec(),
        cone_type = vec(),
        cone_param = vec(),
        cone_entries = vec(),
        rowname2idx = {},
        colname2idx = {},

        section_args = "",
    }, HMpsFF)
end

-- The same, on the text of the file
function HMpsFF:loadProblemFromString(log_options, text, model)
    self.file_text_ = text or ""
    local result = self:loadProblem(log_options, "", model)
    self.file_text_ = nil
    return result
end

function HMpsFF:loadProblem(log_options, filename, model)
    -- Keep track of any warnings that are issued so that
    -- Highs::readModel can return HighsStatus::kWarning
    self.warning_issued_ = false
    local lp = model.lp_
    local hessian = model.hessian_
    local result = self:parse(log_options, filename)
    if result ~= FreeFormatParserReturnCode.kSuccess then return result end

    if self.qrows_entries.n ~= 0 then
        H.highsLogUser(log_options, HighsLogType.kError, "Quadratic rows not supported by HiGHS\n")
        return FreeFormatParserReturnCode.kParserError
    end
    if self.sos_entries.n ~= 0 then
        H.highsLogUser(log_options, HighsLogType.kError, "SOS not supported by HiGHS\n")
        return FreeFormatParserReturnCode.kParserError
    end
    if self.cone_entries.n ~= 0 then
        H.highsLogUser(log_options, HighsLogType.kError, "Cones not supported by HiGHS\n")
        return FreeFormatParserReturnCode.kParserError
    end
    -- Duplicate row and column names in MPS files occur if the same row
    -- name appears twice in the ROWS section, or if a column name
    -- reoccurs in the COLUMNS section after another column has been
    -- defined. They are anomalies, but are only handled by a warning in
    -- some solvers. Hence, rather than fail, HiGHS does the same.
    --
    -- If there are duplicate row (column) names, then they are treated
    -- as distinct rows (columns), so the row (column) names array is
    -- not valid. Report this for the first instance, and clear the row
    -- (column) names array.
    --
    -- Note that rowname2idx and colname2idx will return the index
    -- corresponding to the first occurrence of the name, so values for
    -- rows in the COLUMNS, RHS and RANGES sections, and columns in the
    -- BOUNDS and other sections can only be defined for the first
    -- occurrence
    if self.has_duplicate_row_name_ then
        self.warning_issued_ = true
        H.highsLogUser(log_options, HighsLogType.kWarning, "Linear constraints %d and %d have the same name \"%s\"\n",
            self.duplicate_row_name_index0_, self.duplicate_row_name_index1_, self.duplicate_row_name_)
        vecClear(self.row_names)
    end
    if self.has_duplicate_col_name_ then
        self.warning_issued_ = true
        H.highsLogUser(log_options, HighsLogType.kWarning, "Variables %d and %d have the same name \"%s\"\n",
            self.duplicate_col_name_index0_, self.duplicate_col_name_index1_, self.duplicate_col_name_)
        vecClear(self.col_names)
    end
    local col_cost = self.col_cost
    vecAssign(col_cost, self.num_col, 0)
    local coeffobj = self.coeffobj
    for k = 0, coeffobj.n - 1 do
        local i = coeffobj[k]
        col_cost[i.first] = i.second
    end
    local status = self:fillMatrix(log_options)
    if status ~= 0 then return FreeFormatParserReturnCode.kParserError end
    status = self:fillHessian(log_options)
    if status ~= 0 then return FreeFormatParserReturnCode.kParserError end

    lp.num_row_ = self.num_row
    lp.num_col_ = self.num_col

    lp.sense_ = self.obj_sense
    lp.offset_ = self.obj_offset

    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = self.a_start
    lp.a_matrix_.index_ = self.a_index
    lp.a_matrix_.value_ = self.a_value
    -- a must have at least start_[0]=0 for the fictitious column
    -- 0
    if lp.a_matrix_.start_.n == 0 then lp.a_matrix_:clear() end
    lp.col_cost_ = self.col_cost
    lp.col_lower_ = self.col_lower
    lp.col_upper_ = self.col_upper
    lp.row_lower_ = self.row_lower
    lp.row_upper_ = self.row_upper

    lp.objective_name_ = self.objective_name
    lp.row_names_ = self.row_names
    lp.col_names_ = self.col_names

    -- Only set up lp.integrality_ if non-continuous
    local is_mip = false
    local col_integrality = self.col_integrality
    for k = 0, col_integrality.n - 1 do
        local var_type = col_integrality[k]
        if var_type ~= HighsVarType.kContinuous then
            is_mip = true
            break
        end
    end
    if is_mip then lp.integrality_ = col_integrality end

    hessian.dim_ = self.q_dim
    hessian.format_ = self.q_format
    hessian.start_ = self.q_start
    hessian.index_ = self.q_index
    hessian.value_ = self.q_value
    -- hessian must have at least start_[0]=0 for the fictitious column
    -- 0
    if hessian.start_.n == 0 then hessian:clear() end

    -- (the vectors were moved from: the parser's are empty again)
    self.a_start, self.a_index, self.a_value = vec(), vec(), vec()
    self.col_cost, self.col_lower, self.col_upper = vec(), vec(), vec()
    self.row_lower, self.row_upper = vec(), vec()
    self.row_names, self.col_names = vec(), vec()
    if is_mip then self.col_integrality = vec() end
    self.q_start, self.q_index, self.q_value = vec(), vec(), vec()

    -- Set the objective name, creating one if necessary
    lp.objective_name_ = findModelObjectiveName(lp, hessian)
    lp.cost_row_location_ = self.cost_row_location

    return FreeFormatParserReturnCode.kSuccess
end

function HMpsFF:fillMatrix(log_options)
    local entries = self.entries
    local num_nz, num_col = self.num_nz, self.num_col
    local a_start, a_index, a_value = self.a_start, self.a_index, self.a_value
    local num_entries = entries.n
    if num_entries ~= num_nz then return 1 end

    vecResize(a_value, num_nz)
    vecResize(a_index, num_nz)
    vecAssign(a_start, num_col + 1, 0)
    -- Nothing to do if there are no entries in the matrix
    if num_entries == 0 then return 0 end

    local newColIndex = entries[0][1]

    for k = 0, num_nz - 1 do
        a_value[k] = entries[k][3]
        a_index[k] = entries[k][2]

        if entries[k][1] ~= newColIndex then
            local nEmptyCols = entries[k][1] - newColIndex
            newColIndex = entries[k][1]
            if newColIndex >= num_col then return 1 end

            a_start[newColIndex] = k
            for i = 1, nEmptyCols - 1 do a_start[newColIndex - i] = k end
        end
    end

    for col = newColIndex + 1, num_col do a_start[col] = num_nz end

    for i = 0, num_col - 1 do
        if a_start[i] > a_start[i + 1] then
            H.highsLogUser(log_options, HighsLogType.kError, "Non-monotonic starts in MPS file reader\n")
            return 1
        end
    end

    return 0
end

function HMpsFF:fillHessian(log_options)
    local q_entries = self.q_entries
    local num_col = self.num_col
    local num_entries = q_entries.n
    if num_entries == 0 then
        self.q_dim = 0
        return 0
    else
        self.q_dim = num_col
    end
    local q_dim = self.q_dim
    local q_start, q_index, q_value = self.q_start, self.q_index, self.q_value

    vecResize(q_start, q_dim + 1)
    vecResize(q_index, num_entries)
    vecResize(q_value, num_entries)

    -- Use q_length to determine the number of entries in each column,
    -- and then as workspace to point to the next entry to be filled in
    -- each column
    local q_length = vecNew(q_dim, 0)

    for iEl = 0, num_entries - 1 do
        local iCol = q_entries[iEl][2]
        q_length[iCol] = q_length[iCol] + 1
    end
    q_start[0] = 0
    for iCol = 0, num_col - 1 do
        q_start[iCol + 1] = q_start[iCol] + q_length[iCol]
        q_length[iCol] = q_start[iCol]
    end

    for iEl = 0, num_entries - 1 do
        local iRow = q_entries[iEl][1]
        local iCol = q_entries[iEl][2]
        local value = q_entries[iEl][3]
        q_index[q_length[iCol]] = iRow
        q_value[q_length[iCol]] = value
        q_length[iCol] = q_length[iCol] + 1
    end
    self.q_format = HessianFormat.kSquare
    return 0
end

function HMpsFF:timeout()
    -- (the port's own: a cancelled solve ends the reading)
    if H.tick() then return true end
    return self.time_limit_ > 0 and getWallTime() - self.start_time > self.time_limit_
end

-- std::getline(file, strline): the line, without its '\n', or nil at the end of the file
local function getline(file)
    local text, pos = file.text, file.pos
    if pos > #text then return nil end
    local newline = string_find(text, "\n", pos, true)
    if newline then
        file.pos = newline + 1
        return string_sub(text, pos, newline - 1)
    end
    file.pos = #text + 1
    return string_sub(text, pos)
end

-- bool getMpsLine(std::istream& file, std::string& strline, bool& skip): returns more, strline, skip
function HMpsFF:getMpsLine(file)
    local remove_trailing_comments = false
    local skip = false
    local strline = getline(file)
    if strline == nil then return false, "", skip end
    if is_empty(strline) or string_sub(strline, 1, 1) == "*" then
        skip = true
    else
        if remove_trailing_comments then
            -- Remove any trailing comment
            local p = string_find(strline, "[*$]")
            if p ~= nil then
                -- A comment character has been found, so erase from it to the end
                -- of the line and check whether the line is now empty
                strline = string_sub(strline, 1, p - 1)
                skip = is_empty(strline)
                if skip then return true, strline, skip end
            end
        end
        strline = trim(strline)
        skip = is_empty(strline)
    end
    return true, strline, skip
end

function HMpsFF:parse(log_options, filename)
    local keyword = Parsekey.kNone

    -- f.open(filename.c_str(), std::ios::in): the text of the file, or nil where it does not open
    local text = self.file_text_
    if text == nil then text = H.readFile and H.readFile(filename) or nil end
    if text ~= nil then
        local f = { text = text, pos = 1 }
        self.start_time = getWallTime()
        self.num_row = 0
        self.num_col = 0
        self.num_nz = 0
        self.cost_row_location = -1
        -- Indicate that no duplicate rows or columns have been found
        self.has_duplicate_row_name_ = false
        self.has_duplicate_col_name_ = false
        -- parsing loop
        while keyword ~= Parsekey.kFail and keyword ~= Parsekey.kEnd and keyword ~= Parsekey.kTimeout do
            if self:cannotParseSection(log_options, keyword) then return FreeFormatParserReturnCode.kParserError end
            if keyword == Parsekey.kObjsense then
                keyword = self:parseObjsense(log_options, f)
            elseif keyword == Parsekey.kRows then
                keyword = self:parseRows(log_options, f)
            elseif keyword == Parsekey.kCols then
                keyword = self:parseCols(log_options, f)
            elseif keyword == Parsekey.kRhs then
                keyword = self:parseRhs(log_options, f)
            elseif keyword == Parsekey.kBounds then
                keyword = self:parseBounds(log_options, f)
            elseif keyword == Parsekey.kRanges then
                keyword = self:parseRanges(log_options, f)
            elseif keyword == Parsekey.kQmatrix or keyword == Parsekey.kQuadobj then
                keyword = self:parseHessian(log_options, f, keyword)
            elseif keyword == Parsekey.kQsection or keyword == Parsekey.kQcmatrix then
                keyword = self:parseQuadRows(log_options, f, keyword)
            elseif keyword == Parsekey.kCsection then
                keyword = self:parseCones(log_options, f)
            elseif keyword == Parsekey.kSets or keyword == Parsekey.kSos then
                keyword = self:parseSos(log_options, f, keyword)
            elseif keyword == Parsekey.kFail then
                return FreeFormatParserReturnCode.kParserError
            elseif keyword == Parsekey.kFixedFormat then
                return FreeFormatParserReturnCode.kFixedFormat
            else
                keyword = self:parseDefault(log_options, f)
            end
        end

        -- Assign bounds to columns that remain binary by default
        local col_binary, col_lower, col_upper = self.col_binary, self.col_lower, self.col_upper
        for colidx = 0, self.num_col - 1 do
            if col_binary[colidx] then
                col_lower[colidx] = 0.0
                col_upper[colidx] = 1.0
            end
        end

        if keyword == Parsekey.kFail then return FreeFormatParserReturnCode.kParserError end
    else
        return FreeFormatParserReturnCode.kFileNotFound
    end

    if keyword == Parsekey.kTimeout then return FreeFormatParserReturnCode.kTimeout end

    return FreeFormatParserReturnCode.kSuccess
end

local kCannotParse = {
    [Parsekey.kDelayedrows] = "MPS file reader cannot parse DELAYEDROWS section\n",
    [Parsekey.kModelcuts] = "MPS file reader cannot parse MODELCUTS section\n",
    [Parsekey.kUsercuts] = "MPS file reader cannot parse USERCUTS section\n",
    [Parsekey.kIndicators] = "MPS file reader cannot parse INDICATORS section\n",
    [Parsekey.kGencons] = "MPS file reader cannot parse GENCONS section\n",
    [Parsekey.kPwlobj] = "MPS file reader cannot parse PWLOBJ section\n",
    [Parsekey.kPwlnam] = "MPS file reader cannot parse PWLNAM section\n",
    [Parsekey.kPwlcon] = "MPS file reader cannot parse PWLCON section\n",
}

function HMpsFF:cannotParseSection(log_options, keyword)
    -- Identify the sections that cannot be parsed
    local message = kCannotParse[keyword]
    if message == nil then return false end
    H.highsLogUser(log_options, HighsLogType.kError, message)
    return true
end

-- Assuming string is not empty.
--
-- HMpsFF::Parsekey checkFirstWord(std::string& strline, size_t& start, size_t& end, std::string& word):
-- returns key, start, end, word
function HMpsFF:checkFirstWord(strline)
    local start, end_, word
    -- start = strline.find_first_not_of(' ');
    start = string_find(strline, "[^ ]")
    -- (a line of blanks only, which the callers do not pass: npos in C++, and the first character is
    -- then read at npos + 1, that is at 0)
    start = start and start - 1 or -1
    if (start + 1 == #strline) or is_empty(string_sub(strline, start + 2, start + 2)) then
        end_ = start + 1
        word = string_sub(strline, start + 1, start + 1)
        return Parsekey.kNone, start, end_, word
    end

    end_ = first_word_end(strline, start + 1)

    word = string_sub(strline, start + 1, end_)

    -- Create an upper-case version of WORD, so that keywords are
    -- read as if they were in lower or mixed case
    local upper_word = word
    upper_word = toupper(upper_word)

    -- store rest of strline for keywords that have arguments
    if upper_word == "QCMATRIX" or upper_word == "QSECTION" or upper_word == "CSECTION" then
        self.section_args = string_sub(strline, end_ + 1)
    end

    local key

    if upper_word == "NAME" then
        key = Parsekey.kName
    elseif upper_word == "OBJSENSE" then
        key = Parsekey.kObjsense
    elseif string_sub(upper_word, 1, 3) == "MAX" then
        key = Parsekey.kMax
    elseif string_sub(upper_word, 1, 3) == "MIN" then
        key = Parsekey.kMin
    else
        key = kKeyword[upper_word]
        if key == nil then return Parsekey.kNone, start, end_, word end
    end
    -- Can have keywords used as column names or names of RHS, BOUND,
    -- RANGES etc, so assume this if there are non-blanks after the
    -- apparent keyword. Only cases that don't work are NAME, OBJSENSE,
    -- QCMATRIX, QSECTION, and CSECTION since they can be followed by text
    if key == Parsekey.kName or key == Parsekey.kObjsense or key == Parsekey.kQcmatrix or key == Parsekey.kQsection or
        key == Parsekey.kCsection then
        return key, start, end_, word
    end

    if is_end(strline, end_) then return key, start, end_, word end

    return Parsekey.kNone, start, end_, word
end

-- Get index of column from column name, possibly adding new column
-- if no index is found
function HMpsFF:getColIdx(colname, add_if_new)
    if add_if_new == nil then add_if_new = true end
    -- look up column name
    local mit = self.colname2idx[colname]
    if mit ~= nil then return mit end

    if not add_if_new then return -1 end
    -- add new continuous column with default bounds
    self.colname2idx[colname] = self.num_col
    self.num_col = self.num_col + 1
    vecPush(self.col_names, colname)
    vecPush(self.col_integrality, HighsVarType.kContinuous)
    vecPush(self.col_binary, false)
    vecPush(self.col_lower, 0.0)
    vecPush(self.col_upper, kHighsInf)

    return self.num_col - 1
end

function HMpsFF:parseDefault(log_options, file)
    local more, strline, skip = self:getMpsLine(file)
    if more then
        if skip then return Parsekey.kComment end
        if self:timeout() then return Parsekey.kTimeout end

        local key, s, e, word = self:checkFirstWord(strline)
        if key == Parsekey.kName then
            -- Save name of the MPS file
            if e < #strline then self.mps_name = first_word(strline, e) end
            return Parsekey.kNone
        end

        if key == Parsekey.kObjsense then
            -- Look for Gurobi-style definition of MAX/MIN on OBJSENSE line
            if e < #strline then
                local sense = first_word(strline, e)
                -- Convert to upper case
                sense = toupper(sense)
                if sense == "MAX" then
                    -- Found MAX sense on OBJSENSE line
                    self.obj_sense = ObjSense.kMaximize
                elseif sense == "MIN" then
                    -- Found MIN sense on OBJSENSE line
                    self.obj_sense = ObjSense.kMinimize
                end
                -- Don't return HMpsFF::Parsekey::kNone; in case there's a
                -- redefinition of OBJSENSE on the "proper" line. If there's
                -- no such line, the ROWS keyword is read OK
            end
        end

        return key
    end
    return Parsekey.kFail
end

function HMpsFF:parseObjsense(log_options, file)
    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key = self:checkFirstWord(strline)

            -- Interpret key being MAX or MIN
            if key == Parsekey.kMax then
                self.obj_sense = ObjSense.kMaximize
            elseif key == Parsekey.kMin then
                self.obj_sense = ObjSense.kMinimize
            else
                -- start of new section?
                if key ~= Parsekey.kNone then return key end
            end
        end
    end
    return Parsekey.kFail
end

function HMpsFF:parseRows(log_options, file)
    local hasobj = false
    -- Assign a default objective name
    self.objective_name = "Objective"

    local row_lower, row_upper, row_type, row_names = self.row_lower, self.row_upper, self.row_type, self.row_names
    local rowname2idx = self.rowname2idx
    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local isobj = false
            local isFreeRow = false

            local key, start, end_, word = self:checkFirstWord(strline)

            -- start of new section?
            if key ~= Parsekey.kNone then
                if not hasobj then
                    self.warning_issued_ = true
                    H.highsLogUser(log_options, HighsLogType.kWarning, "No objective row found\n")
                    emplace(rowname2idx, "artificial_empty_objective", -1)
                end
                return key
            end

            local first = string_sub(strline, start + 1, start + 1)
            if first == "G" then
                vecPush(row_lower, 0.0)
                vecPush(row_upper, kHighsInf)
                vecPush(row_type, Boundtype.kGe)
            elseif first == "E" then
                vecPush(row_lower, 0.0)
                vecPush(row_upper, 0.0)
                vecPush(row_type, Boundtype.kEq)
            elseif first == "L" then
                vecPush(row_lower, -kHighsInf)
                vecPush(row_upper, 0.0)
                vecPush(row_type, Boundtype.kLe)
            elseif first == "N" then
                if not hasobj then
                    isobj = true
                    hasobj = true
                    self.cost_row_location = self.num_row
                else
                    isFreeRow = true
                end
            else
                local unidentified = string_sub(strline, start + 1)
                unidentified = trim(unidentified)
                H.highsLogUser(log_options, HighsLogType.kError,
                    "Entry \"%s\" in ROWS section of MPS file is unidentified\n", unidentified)
                return Parsekey.kFail
            end

            local rowname = first_word(strline, start + 1)
            local rowname_end = first_word_end(strline, start + 1)

            -- Detect if file is in fixed format.
            if not is_end(strline, rowname_end) then
                local name = string_sub(strline, start + 2)
                name = trim(name)
                if #name > 8 then
                    return Parsekey.kFail
                else
                    return Parsekey.kFixedFormat
                end
            end

            -- Do not add to matrix if row is free.
            if isFreeRow then
                emplace(rowname2idx, rowname, -2)
            else
                -- so in rowname2idx -1 is the objective, -2 is all the free rows
                local index
                if isobj then
                    index = -1
                else
                    index = self.num_row
                    self.num_row = self.num_row + 1
                end
                local inserted = emplace(rowname2idx, rowname, index)
                -- ret is a pair consisting of an iterator to the inserted
                -- element (or the already-existing element if no insertion
                -- happened) and a bool denoting whether the insertion took place

                -- Else is enough here because all free rows are ignored.
                if not isobj then
                    vecPush(row_names, rowname)
                else
                    self.objective_name = rowname
                end

                if not inserted then
                    -- Duplicate row name
                    if not self.has_duplicate_row_name_ then
                        -- This is the first so record it
                        self.has_duplicate_row_name_ = true
                        local mit = rowname2idx[rowname]
                        self.duplicate_row_name_ = rowname
                        self.duplicate_row_name_index0_ = mit
                        self.duplicate_row_name_index1_ = self.num_row - 1
                    end
                end
            end
        end
    end

    -- Hard to imagine how the following lines are executed
    H.highsLogUser(log_options, HighsLogType.kError, "Anomalous exit when parsing BOUNDS section of MPS file\n")
    -- assert(1 == 0);
    -- Update num_row in case there is free rows. They won't be added to the
    -- constraint matrix.
    self.num_row = row_lower.n
    return Parsekey.kFail
end

function HMpsFF:parseCols(log_options, file)
    local colname = ""
    local rowidx
    local integral_cols = false
    local num_row = self.num_row
    local rowname2idx, colname2idx = self.rowname2idx, self.colname2idx
    local coeffobj, entries = self.coeffobj, self.entries
    -- Define the scattered value vector, index vector and count
    local col_value = vecNew(num_row, 0)
    local col_index = vecNew(num_row, 0)
    local col_count = 0
    local col_cost = 0

    local function parseName(name)
        local mit = rowname2idx[name]

        rowidx = mit

        if rowidx >= 0 then self.num_nz = self.num_nz + 1 end
    end

    -- Record the nonzeros in any previous column
    local function recordColumn()
        if self.num_col ~= 0 then
            -- (a NaN is != 0 in C++; tested first, as the game's Lua has NaN == 0)
            if H.isnan(col_cost) or col_cost ~= 0 then
                vecPush(coeffobj, { first = self.num_col - 1, second = col_cost })
                col_cost = 0
            end
            for iEl = 0, col_count - 1 do
                local iRow = col_index[iEl]
                vecPush(entries, { self.num_col - 1, iRow, col_value[iRow] })
                col_value[iRow] = 0
            end
            col_count = 0
        end
    end

    local num_ignored_row_name = 0
    local report_ignored_row_name_frequency = 1
    local num_ignored_duplicate_cost_nz = 0
    local report_ignored_duplicate_cost_nz_frequency = 1
    local num_ignored_duplicate_matrix_nz = 0
    local report_ignored_duplicate_matrix_nz_frequency = 1

    -- The handling of one entry (a row name and a coefficient) of a line, which the original has
    -- twice: `objective_row` is the name the message gives the objective row, which is the row name
    -- of the entry for the first and objective_name for the second.
    local function addEntry(marker, value, objective_row)
        parseName(marker) -- rowidx set and num_nz incremented
        if rowidx >= 0 then
            if col_value[rowidx] ~= 0 then
                -- Ignore duplicate entry
                self.num_nz = self.num_nz - 1
                num_ignored_duplicate_matrix_nz = num_ignored_duplicate_matrix_nz + 1
                if num_ignored_duplicate_matrix_nz % report_ignored_duplicate_matrix_nz_frequency == 0 then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "Column \"%s\" has duplicate nonzero %g in row \"%s\": ignored\n", colname, value, marker)
                    report_ignored_duplicate_matrix_nz_frequency = report_ignored_duplicate_matrix_nz_frequency * 2
                end
            else
                col_value[rowidx] = value
                col_index[col_count] = rowidx
                col_count = col_count + 1
            end
        elseif rowidx == -1 then
            -- Ignore duplicate entry
            if H.isnan(col_cost) or col_cost ~= 0 then
                num_ignored_duplicate_cost_nz = num_ignored_duplicate_cost_nz + 1
                if num_ignored_duplicate_cost_nz % report_ignored_duplicate_cost_nz_frequency == 0 then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "Column \"%s\" has duplicate nonzero %g in objective row \"%s\": ignored\n", colname, value,
                        objective_row)
                    report_ignored_duplicate_cost_nz_frequency = report_ignored_duplicate_cost_nz_frequency * 2
                end
            else
                col_cost = value
            end
        end
    end

    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, start, end_, word = self:checkFirstWord(strline)

            -- start of new section?
            if key ~= Parsekey.kNone then
                recordColumn()

                self.warning_issued_ = num_ignored_row_name > 0 or num_ignored_duplicate_cost_nz > 0 or
                    num_ignored_duplicate_matrix_nz > 0
                if self.warning_issued_ then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "COLUMNS section: ignored %d undefined rows %d duplicate cost values and %d duplicate matrix " ..
                        "values\n", num_ignored_row_name, num_ignored_duplicate_cost_nz, num_ignored_duplicate_matrix_nz)
                end
                return key
            end

            -- check for integrality marker
            local marker = first_word(strline, end_)
            local end_marker = first_word_end(strline, end_)

            if marker == "'MARKER'" then
                marker = first_word(strline, end_marker)

                if (integral_cols and marker ~= "'INTEND'") or (not integral_cols and marker ~= "'INTORG'") then
                    H.highsLogUser(log_options, HighsLogType.kError,
                        "Integrality marker error in COLUMNS section of MPS file\n")
                    return Parsekey.kFail
                end
                integral_cols = not integral_cols
                -- continue
            else
                -- Detect whether the file is in fixed format with spaces in
                -- names, even if there are no known examples!
                --
                -- end_marker should be the end index of the row name:
                --
                -- If the names are at least 8 characters, end_marker should be
                -- more than 13 minus the 4 whitespaces we have trimmed from the
                -- start so more than 9
                --
                -- However, free format MPS can have names with only one character
                -- (pyomo.mps). Have to distinguish this from 8-character names
                -- with spaces. Best bet is to see whether "marker" is in the set
                -- of row names. If it is, then assume that the names are short
                if end_marker < 9 then
                    local mit = rowname2idx[marker]
                    if mit == nil then
                        -- marker is not a row name, so continue to look at name
                        local name = string_sub(strline, 1, 10)
                        -- Delete trailing spaces
                        name = trim(name)
                        if #name > 8 then
                            H.highsLogUser(log_options, HighsLogType.kError,
                                "Row name \"%s\" with spaces exceeds fixed format name length of 8\n", name)
                            return Parsekey.kFail
                        else
                            self.warning_issued_ = true
                            H.highsLogUser(log_options, HighsLogType.kWarning,
                                "Row name \"%s\" with spaces has length %d, so assume fixed format\n", name, #name)
                            return Parsekey.kFixedFormat
                        end
                    end
                end

                -- Test for new column
                if not (word == colname) then
                    -- Record the nonzeros in any previous column
                    recordColumn()
                    colname = word
                    local inserted = emplace(colname2idx, colname, self.num_col)
                    self.num_col = self.num_col + 1
                    vecPush(self.col_names, colname)
                    if not inserted then
                        -- Duplicate col name
                        if not self.has_duplicate_col_name_ then
                            -- This is the first so record it
                            self.has_duplicate_col_name_ = true
                            local mit = colname2idx[colname]
                            self.duplicate_col_name_ = colname
                            self.duplicate_col_name_index0_ = mit
                            self.duplicate_col_name_index1_ = self.num_col - 1
                        end
                    end

                    -- Mark the column as integer, according to whether
                    -- the integral_cols flag is set
                    vecPush(self.col_integrality, integral_cols and HighsVarType.kInteger or HighsVarType.kContinuous)
                    -- Mark the column as binary as well
                    vecPush(self.col_binary, integral_cols and self.kintegerVarsInColumnsAreBinary)

                    -- initialize with default bounds
                    vecPush(self.col_lower, 0.0)
                    vecPush(self.col_upper, kHighsInf)
                end

                -- here marker is the row name and end marks its end
                word = ""
                word = first_word(strline, end_marker)
                end_ = first_word_end(strline, end_marker)

                if word == "" then
                    marker = trim(marker)
                    H.highsLogUser(log_options, HighsLogType.kError, "No coefficient given for column \"%s\"\n", marker)
                    return Parsekey.kFail
                end

                local mit = rowname2idx[marker]
                if mit == nil then
                    num_ignored_row_name = num_ignored_row_name + 1
                    if num_ignored_row_name % report_ignored_row_name_frequency == 0 then
                        H.highsLogUser(log_options, HighsLogType.kWarning,
                            "Row name \"%s\" in COLUMNS section is not defined: ignored\n", marker)
                        report_ignored_row_name_frequency = report_ignored_row_name_frequency * 2
                    end
                else
                    local value, is_nan = self:getValue(word) -- atof(word.c_str());
                    if is_nan then
                        H.highsLogUser(log_options, HighsLogType.kError, "Coefficient for column \"%s\" is NaN\n", marker)
                        return Parsekey.kFail
                    end
                    -- (C++'s `if (value)`: a NaN counts as nonzero; tested
                    -- first, as the game's Lua has NaN == 0)
                    if H.isnan(value) or value ~= 0 then addEntry(marker, value, marker) end
                end

                if not is_end(strline, end_) then
                    -- parse second coefficient
                    marker = first_word(strline, end_)
                    if word == "" then
                        marker = trim(marker)
                        H.highsLogUser(log_options, HighsLogType.kError, "No coefficient given for column \"%s\"\n",
                            marker)
                        return Parsekey.kFail
                    end
                    end_marker = first_word_end(strline, end_)

                    -- here marker is the row name and end marks its end
                    word = ""
                    end_marker = end_marker + 1
                    word = first_word(strline, end_marker)
                    end_ = first_word_end(strline, end_marker)

                    local mit2 = rowname2idx[marker]
                    if mit2 == nil then
                        num_ignored_row_name = num_ignored_row_name + 1
                        if num_ignored_row_name % report_ignored_row_name_frequency == 0 then
                            H.highsLogUser(log_options, HighsLogType.kWarning,
                                "Row name \"%s\" in COLUMNS section is not defined: ignored\n", marker)
                            report_ignored_row_name_frequency = report_ignored_row_name_frequency * 2
                        end
                        -- continue
                    else
                        local value, is_nan = self:getValue(word) -- atof(word.c_str());
                        if is_nan then
                            H.highsLogUser(log_options, HighsLogType.kError, "Coefficient for column \"%s\" is NaN\n",
                                marker)
                            return Parsekey.kFail
                        end
                        if H.isnan(value) or value ~= 0 then addEntry(marker, value, self.objective_name) end
                    end
                end
            end
        end
    end

    return Parsekey.kFail
end

function HMpsFF:parseRhs(log_options, file)
    local rowname2idx = self.rowname2idx
    local row_type, row_lower, row_upper = self.row_type, self.row_lower, self.row_upper

    -- parseName(name, rowidx, has_entry): returns rowidx, has_entry
    local function parseName(name)
        local mit = rowname2idx[name]

        local rowidx = mit
        local has_entry

        if rowidx > -1 then
            has_entry = self.has_row_entry_[rowidx]
        else
            has_entry = self.has_obj_entry_
        end
        return rowidx, has_entry
    end

    local function addRhs(val, rowidx)
        if rowidx > -1 then
            if row_type[rowidx] == Boundtype.kEq or row_type[rowidx] == Boundtype.kLe then row_upper[rowidx] = val end
            if row_type[rowidx] == Boundtype.kEq or row_type[rowidx] == Boundtype.kGe then row_lower[rowidx] = val end
            self.has_row_entry_[rowidx] = true
        else
            -- objective shift
            self.obj_offset = -val
            self.has_obj_entry_ = true
        end
    end

    -- Initialise tracking for duplicate entries
    vecAssign(self.has_row_entry_, self.num_row, false)
    self.has_obj_entry_ = false
    local has_entry = false

    local num_ignored_row_name = 0
    local report_ignored_row_name_frequency = 1
    local num_ignored_duplicate_rhs = 0
    local report_ignored_duplicate_rhs_frequency = 1
    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, begin, end_, word = self:checkFirstWord(strline)

            -- start of new section?
            if key ~= Parsekey.kNone and key ~= Parsekey.kRhs then
                self.warning_issued_ = num_ignored_row_name > 0 or num_ignored_duplicate_rhs > 0
                if self.warning_issued_ then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "RHS section: ignored %d undefined rows and %d duplicate values\n", num_ignored_row_name,
                        num_ignored_duplicate_rhs)
                end
                return key
            end

            -- Ignore lack of name for SIF format;
            -- we know we have this case when "word" is a row name
            if (key == Parsekey.kNone) and (key ~= Parsekey.kRhs) and (rowname2idx[word] ~= nil) then end_ = begin end

            local rowidx

            local marker = first_word(strline, end_)
            local end_marker = first_word_end(strline, end_)

            -- here marker is the row name and end marks its end
            word = ""
            word = first_word(strline, end_marker)
            end_ = first_word_end(strline, end_marker)

            if word == "" then
                marker = trim(marker)
                H.highsLogUser(log_options, HighsLogType.kError, "No bound given for row \"%s\"\n", marker)
                return Parsekey.kFail
            end

            local mit = rowname2idx[marker]

            -- SIF format sometimes has the name of the MPS file
            -- prepended to the RHS entry; remove it here if
            -- that's the case. "word" will then hold the marker,
            -- so also get new "word" and "end" values
            if mit == nil then
                if marker == self.mps_name then
                    marker = word
                    end_marker = end_
                    word = ""
                    word = first_word(strline, end_marker)
                    end_ = first_word_end(strline, end_marker)
                    if word == "" then
                        marker = trim(marker)
                        H.highsLogUser(log_options, HighsLogType.kError, "No bound given for SIF row \"%s\"\n", marker)
                        return Parsekey.kFail
                    end
                    mit = rowname2idx[marker]
                end
            end

            if mit == nil then
                num_ignored_row_name = num_ignored_row_name + 1
                if num_ignored_row_name % report_ignored_row_name_frequency == 0 then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "Row name \"%s\" in RHS section is not defined: ignored\n", marker)
                    report_ignored_row_name_frequency = report_ignored_row_name_frequency * 2
                end
            else
                local value, is_nan = self:getValue(word) -- atof(word.c_str());
                rowidx, has_entry = parseName(marker)
                if has_entry then
                    num_ignored_duplicate_rhs = num_ignored_duplicate_rhs + 1
                    if num_ignored_duplicate_rhs % report_ignored_duplicate_rhs_frequency == 0 then
                        H.highsLogUser(log_options, HighsLogType.kWarning,
                            "Row name \"%s\" in RHS section has duplicate value %g: ignored\n", marker, value)
                        report_ignored_duplicate_rhs_frequency = report_ignored_duplicate_rhs_frequency * 2
                    end
                else
                    if is_nan then
                        H.highsLogUser(log_options, HighsLogType.kError, "RHS for row \"%s\" is NaN\n", marker)
                        return Parsekey.kFail
                    end
                    addRhs(value, rowidx)
                end
            end

            if not is_end(strline, end_) then
                -- parse second coefficient
                marker = first_word(strline, end_)
                if word == "" then
                    marker = trim(marker)
                    H.highsLogUser(log_options, HighsLogType.kError, "No coefficient given for rhs of row \"%s\"\n",
                        marker)
                    return Parsekey.kFail
                end
                end_marker = first_word_end(strline, end_)

                -- here marker is the row name and end marks its end
                word = ""
                end_marker = end_marker + 1
                word = first_word(strline, end_marker)
                end_ = first_word_end(strline, end_marker)

                local mit2 = rowname2idx[marker]
                if mit2 == nil then
                    num_ignored_row_name = num_ignored_row_name + 1
                    if num_ignored_row_name % report_ignored_row_name_frequency == 0 then
                        H.highsLogUser(log_options, HighsLogType.kWarning,
                            "Row name \"%s\" in RHS section is not defined: ignored\n", marker)
                        report_ignored_row_name_frequency = report_ignored_row_name_frequency * 2
                    end
                    -- continue
                else
                    rowidx, has_entry = parseName(marker)
                    local value, is_nan = self:getValue(word) -- atof(word.c_str());
                    if has_entry then
                        num_ignored_duplicate_rhs = num_ignored_duplicate_rhs + 1
                        if num_ignored_duplicate_rhs % report_ignored_duplicate_rhs_frequency == 0 then
                            H.highsLogUser(log_options, HighsLogType.kWarning,
                                "Row name \"%s\" in RHS section has duplicate value %g: ignored\n", marker, value)
                            report_ignored_duplicate_rhs_frequency = report_ignored_duplicate_rhs_frequency * 2
                        end
                    else
                        if is_nan then
                            H.highsLogUser(log_options, HighsLogType.kError, "RHS for row \"%s\" is NaN\n", marker)
                            return Parsekey.kFail
                        end
                        addRhs(value, rowidx)
                    end
                end
            end
        end
    end

    return Parsekey.kFail
end

-- static_cast<HighsInt>(value) of a double. Where the value is a NaN or does not fit the 32 bits of
-- a HighsInt, C++ leaves the result undefined: this is what the processors HiGHS is built for
-- (x86-64) give, the smallest integer.
local function toHighsInt(value)
    if H.isnan(value) or value >= 2147483648 or value <= -2147483649 then return -2147483648 end
    if value >= 0 then return math_floor(value) end
    return -math_floor(-value)
end

function HMpsFF:parseBounds(log_options, file)
    local num_mi = 0
    local num_pl = 0
    local num_bv = 0
    local num_li = 0
    local num_ui = 0
    local num_si = 0
    local num_sc = 0

    local has_lower = vecNew(self.num_col, false)
    local has_upper = vecNew(self.num_col, false)
    local col_lower, col_upper = self.col_lower, self.col_upper
    local col_integrality, col_binary = self.col_integrality, self.col_binary
    local colname2idx = self.colname2idx

    local num_ignored_duplicate_bound = 0
    local report_ignored_duplicate_bound_frequency = 1
    local num_fractional_integer_bound = 0
    local report_fractional_integer_bound_frequency = 1
    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, begin, end_, word = self:checkFirstWord(strline)

            -- start of new section?
            if key ~= Parsekey.kNone then
                if num_mi ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of MI entries in BOUNDS section is %d\n",
                        num_mi)
                end
                if num_pl ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of PL entries in BOUNDS section is %d\n",
                        num_pl)
                end
                if num_bv ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of BV entries in BOUNDS section is %d\n",
                        num_bv)
                end
                if num_li ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of LI entries in BOUNDS section is %d\n",
                        num_li)
                end
                if num_ui ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of UI entries in BOUNDS section is %d\n",
                        num_ui)
                end
                if num_si ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of SI entries in BOUNDS section is %d\n",
                        num_si)
                end
                if num_sc ~= 0 then
                    H.highsLogUser(log_options, HighsLogType.kInfo, "Number of SC entries in BOUNDS section is %d\n",
                        num_sc)
                end
                self.warning_issued_ = num_ignored_duplicate_bound ~= 0 or num_fractional_integer_bound > 0
                if self.warning_issued_ then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "BOUNDS section: ignored %d duplicate values and %d fractional integer bounds\n",
                        num_ignored_duplicate_bound, num_fractional_integer_bound)
                end
                return key
            end
            local is_lb = false
            local is_ub = false
            local is_integral = false
            local is_semi = false
            local is_defaultbound = false
            local bound_type = word
            if word == "UP" then -- lower bound
                is_ub = true
            elseif word == "LO" then -- upper bound
                is_lb = true
            elseif word == "FX" then -- fixed
                is_lb = true
                is_ub = true
            elseif word == "MI" then -- infinite lower bound
                is_lb = true
                is_defaultbound = true
                num_mi = num_mi + 1
            elseif word == "PL" then -- infinite upper bound (redundant)
                is_ub = true
                is_defaultbound = true
                num_pl = num_pl + 1
            elseif word == "BV" then -- binary
                is_lb = true
                is_ub = true
                is_integral = true
                is_defaultbound = true
                num_bv = num_bv + 1
            elseif word == "LI" then -- integer lower bound
                is_lb = true
                is_integral = true
                num_li = num_li + 1
            elseif word == "UI" then -- integer upper bound
                is_ub = true
                is_integral = true
                num_ui = num_ui + 1
            elseif word == "FR" then -- free variable
                is_lb = true
                is_ub = true
                is_defaultbound = true
            elseif word == "SI" then -- semi-integer variable
                is_ub = true
                is_integral = true
                is_semi = true
                num_si = num_si + 1
            elseif word == "SC" then -- semi-continuous variable
                is_ub = true
                is_semi = true
                num_sc = num_sc + 1
            else
                word = trim(word)
                H.highsLogUser(log_options, HighsLogType.kError,
                    "Entry in BOUNDS section of MPS file is of type \"%s\"\n", word)
                return Parsekey.kFail
            end

            local bound_name = first_word(strline, end_)
            local end_bound_name = first_word_end(strline, end_)

            local marker
            local end_marker
            if colname2idx[bound_name] ~= nil then
                -- SIF format might not have the bound name, so skip
                -- it here if we found the marker instead
                marker = bound_name
                end_marker = end_bound_name
            else
                -- The first word is the bound name, which should be ignored.
                marker = first_word(strline, end_bound_name)
                end_marker = first_word_end(strline, end_bound_name)
            end

            -- BOUNDS: get column index from name, without adding new column
            -- if not existing yet
            local colidx = self:getColIdx(marker, false)
            if colidx < 0 then
                -- add new column if did not exist yet
                colidx = self:getColIdx(marker, true)
                vecPush(has_lower, false)
                vecPush(has_upper, false)
            end

            -- Determine whether this entry yields a duplicate bound
            -- definition
            if (is_lb and has_lower[colidx]) or (is_ub and has_upper[colidx]) then
                num_ignored_duplicate_bound = num_ignored_duplicate_bound + 1
                if num_ignored_duplicate_bound % report_ignored_duplicate_bound_frequency == 0 then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "Column name \"%s\" in BOUNDS section has duplicate %s bound definition: ignored\n", marker,
                        is_lb and "lower" or "upper")
                    report_ignored_duplicate_bound_frequency = report_ignored_duplicate_bound_frequency * 2
                end
                -- continue
            elseif is_defaultbound then
                -- MI, PL, BV or FR
                if is_integral then
                    -- binary: BV
                    if not is_lb or not is_ub then
                        marker = trim(marker)
                        H.highsLogUser(log_options, HighsLogType.kError, "BV row %s but [is_lb, is_ub] = [%1d, %1d]\n",
                            marker, is_lb and 1 or 0, is_ub and 1 or 0)
                        return Parsekey.kFail
                    end
                    -- Mark the column as integer and binary
                    col_integrality[colidx] = HighsVarType.kInteger
                    col_binary[colidx] = true
                    col_upper[colidx] = 1.0
                else
                    -- continuous: MI, PL or FR
                    col_binary[colidx] = false
                    if is_lb then col_lower[colidx] = -kHighsInf end
                    if is_ub then col_upper[colidx] = kHighsInf end
                end
                if is_lb then has_lower[colidx] = true end
                if is_ub then has_upper[colidx] = true end
                -- continue
            else
                -- Bounds now are UP, LO, FX, LI, UI, SI or SC
                -- here marker is the col name and end marks its end
                word = ""
                word = first_word(strline, end_marker)
                end_ = first_word_end(strline, end_marker)

                if word == "" then
                    marker = trim(marker)
                    H.highsLogUser(log_options, HighsLogType.kError, "No bound given for %s row \"%s\"\n", bound_type,
                        marker)
                    return Parsekey.kFail
                end
                local value, is_nan = self:getValue(word) -- atof(word.c_str());
                if is_nan then
                    H.highsLogUser(log_options, HighsLogType.kError, "Bound for column \"%s\" is NaN\n", marker)
                    return Parsekey.kFail
                end
                if is_integral then
                    -- Must be LI, UI or SI, and value should be integer
                    local i_value = toHighsInt(value)
                    local dl = value - i_value
                    if dl ~= 0 then
                        num_fractional_integer_bound = num_fractional_integer_bound + 1
                        if num_fractional_integer_bound % report_fractional_integer_bound_frequency == 0 then
                            H.highsLogUser(log_options, HighsLogType.kWarning,
                                "Bound for LI/UI/SI column \"%s\" is %g: not integer\n", marker, value)
                            report_fractional_integer_bound_frequency = report_fractional_integer_bound_frequency * 2
                        end
                    end
                    if is_semi then
                        -- Bound marker SI defines the column as semi-integer
                        col_integrality[colidx] = HighsVarType.kSemiInteger
                    else
                        -- Bound marker LI or UI defines the column as integer
                        col_integrality[colidx] = HighsVarType.kInteger
                    end
                elseif is_semi then
                    -- Bound marker SC defines the column as semi-continuous
                    col_integrality[colidx] = HighsVarType.kSemiContinuous
                end
                -- Assign the bounds that have been read
                if is_lb then
                    col_lower[colidx] = value
                    has_lower[colidx] = true
                end
                if is_ub then
                    col_upper[colidx] = value
                    has_upper[colidx] = true
                end
                -- Column is not binary by default
                col_binary[colidx] = false
            end
        end
    end
    return Parsekey.kFail
end

function HMpsFF:parseRanges(log_options, file)
    local rowname2idx = self.rowname2idx
    local row_type, row_lower, row_upper = self.row_type, self.row_lower, self.row_upper

    local function parseName(name)
        local mit = rowname2idx[name]
        return mit
    end

    local function addRhs(val, rowidx)
        if (row_type[rowidx] == Boundtype.kEq and val < 0) or row_type[rowidx] == Boundtype.kLe then
            row_lower[rowidx] = row_upper[rowidx] - math_abs(val)
        elseif (row_type[rowidx] == Boundtype.kEq and val > 0) or row_type[rowidx] == Boundtype.kGe then
            row_upper[rowidx] = row_lower[rowidx] + math_abs(val)
        end
        self.has_row_entry_[rowidx] = true
    end

    -- Initialise tracking for duplicate entries
    vecAssign(self.has_row_entry_, self.num_row, false)

    local num_ignored_row_name = 0
    local report_ignored_row_name_frequency = 1
    local num_ignored_duplicate_range = 0
    local report_ignored_duplicate_range_frequency = 1

    -- The handling of one entry (a row name and a range) of a line, which the original has twice.
    -- Returns false where the original returns Parsekey::kFail.
    local function addEntry(marker, word)
        local mit = rowname2idx[marker]
        if mit == nil then
            num_ignored_row_name = num_ignored_row_name + 1
            if num_ignored_row_name % report_ignored_row_name_frequency == 0 then
                H.highsLogUser(log_options, HighsLogType.kWarning,
                    "Row name \"%s\" in RANGES section is not defined: ignored\n", marker)
                report_ignored_row_name_frequency = report_ignored_row_name_frequency * 2
            end
        else
            local rowidx = parseName(marker)
            if rowidx < 0 then
                num_ignored_row_name = num_ignored_row_name + 1
                if num_ignored_row_name % report_ignored_row_name_frequency == 0 then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "Row name \"%s\" in RANGES section is not valid: ignored\n", marker)
                    report_ignored_row_name_frequency = report_ignored_row_name_frequency * 2
                end
            else
                local value, is_nan = self:getValue(word) -- atof(word.c_str());
                if self.has_row_entry_[rowidx] then
                    num_ignored_duplicate_range = num_ignored_duplicate_range + 1
                    if num_ignored_duplicate_range % report_ignored_duplicate_range_frequency == 0 then
                        H.highsLogUser(log_options, HighsLogType.kWarning,
                            "Row name \"%s\" in RANGES section has duplicate value %g: ignored\n", marker, value)
                        report_ignored_duplicate_range_frequency = report_ignored_duplicate_range_frequency * 2
                    end
                else
                    if is_nan then
                        H.highsLogUser(log_options, HighsLogType.kError, "Range for row \"%s\" is NaN\n", marker)
                        return false
                    end
                    addRhs(value, rowidx)
                end
            end
        end
        return true
    end

    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, begin, end_, word = self:checkFirstWord(strline)

            if key ~= Parsekey.kNone then
                self.warning_issued_ = num_ignored_row_name > 0 or num_ignored_duplicate_range > 0
                if self.warning_issued_ then
                    H.highsLogUser(log_options, HighsLogType.kWarning,
                        "RANGES section: ignored %d undefined/illegal rows and %d duplicate values\n",
                        num_ignored_row_name, num_ignored_duplicate_range)
                end
                return key
            end

            local marker = first_word(strline, end_)
            local end_marker = first_word_end(strline, end_)

            -- here marker is the row name and end marks its end
            word = ""
            word = first_word(strline, end_marker)
            end_ = first_word_end(strline, end_marker)

            if word == "" then
                marker = trim(marker)
                H.highsLogUser(log_options, HighsLogType.kError, "No range given for row \"%s\"\n", marker)
                return Parsekey.kFail
            end

            if not addEntry(marker, word) then return Parsekey.kFail end

            if not is_end(strline, end_) then
                marker = first_word(strline, end_)
                end_marker = first_word_end(strline, end_)

                -- here marker is the row name and end marks its end
                word = ""
                word = first_word(strline, end_marker)
                end_ = first_word_end(strline, end_marker)

                if word == "" then
                    marker = trim(marker)
                    H.highsLogUser(log_options, HighsLogType.kError, "No range given for row \"%s\"\n", marker)
                    return Parsekey.kFail
                end

                if not addEntry(marker, word) then return Parsekey.kFail end

                if not is_end(strline, end_) then
                    marker = trim(marker)
                    H.highsLogUser(log_options, HighsLogType.kError,
                        "Unknown specifiers in RANGES section for row \"%s\"\n", marker)
                    return Parsekey.kFail
                end
            end
        end
    end

    return Parsekey.kFail
end

function HMpsFF:parseHessian(log_options, file, keyword)
    local section_name = keyword == Parsekey.kQuadobj and "QUADOBJ" or "QMATRIX"
    return self:parseQuadMatrix(log_options, file, section_name, self.q_entries)
end

function HMpsFF:parseQuadRows(log_options, file, keyword)
    local section_name = keyword == Parsekey.kQsection and "QSECTION" or "QCMATRIX"
    local rowidx -- index of quadratic row

    -- Get row name from section argument
    local rowname = first_word(self.section_args, 0)
    if rowname == "" then
        H.highsLogUser(log_options, HighsLogType.kError, "No row name given in argument of %s\n", section_name)
        return Parsekey.kFail
    end

    local mit = self.rowname2idx[rowname]
    -- if row of section does not exist or is free (index -2), then skip
    if mit == nil or mit == -2 then
        if mit == nil then
            self.warning_issued_ = true
            H.highsLogUser(log_options, HighsLogType.kWarning, "Row name \"%s\" in %s section is not defined: ignored\n",
                rowname, section_name)
        end
        -- read lines until start of new section
        while true do
            local more, strline, skip = self:getMpsLine(file)
            if not more then break end
            if not skip then
                if self:timeout() then return Parsekey.kTimeout end

                local key = self:checkFirstWord(strline)

                -- start of new section?
                if key ~= Parsekey.kNone then return key end
            end
        end
        return Parsekey.kFail -- unexpected end of file
    end
    rowidx = mit

    local qrows_entries = self.qrows_entries
    if rowidx >= 0 then
        -- qrows_entries.resize(num_row);
        for k = qrows_entries.n, self.num_row - 1 do qrows_entries[k] = vec() end
        qrows_entries.n = self.num_row
    end

    local qentries = (rowidx == -1 and self.q_entries or qrows_entries[rowidx])
    return self:parseQuadMatrix(log_options, file, section_name, qentries)
end

function HMpsFF:parseQuadMatrix(log_options, file, section_name, q_entries)
    -- Store all nonzeros in the section. QMATRIX/QCMATRIX should have
    -- all entries, whereas every off-diagonal QUADOBJ/QSECTION entry
    -- also defines its entry in the opposite triangle, so add this
    -- explicitly to unify the record regardless of section
    local triangular = section_name == "QUADOBJ" or section_name == "QSECTION"
    local row_name
    local coeff_name
    local end_row_name
    local end_coeff_name
    local colidx, rowidx

    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, begin, end_, col_name = self:checkFirstWord(strline)

            -- start of new section?
            if key ~= Parsekey.kNone then return key end

            -- Get the column index from the name
            colidx = self:getColIdx(col_name)

            -- Loop over the maximum of two entries per row of the file
            for entry = 0, 1 do
                -- Get the row name
                row_name = ""
                row_name = first_word(strline, end_)
                end_row_name = first_word_end(strline, end_)

                if row_name == "" then break end

                coeff_name = ""
                coeff_name = first_word(strline, end_row_name)
                end_coeff_name = first_word_end(strline, end_row_name)

                if coeff_name == "" then
                    row_name = trim(row_name)
                    col_name = trim(col_name)
                    H.highsLogUser(log_options, HighsLogType.kError,
                        "%s has no coefficient for entry \"%s\" in column \"%s\"\n", section_name, row_name, col_name)
                    return Parsekey.kFail
                end

                rowidx = self:getColIdx(row_name)

                local coeff, is_nan = self:getValue(coeff_name) -- atof(word.c_str());
                if is_nan then
                    H.highsLogUser(log_options, HighsLogType.kError,
                        "Hessian coefficient for entry \"%s\" in column \"%s\" is NaN\n", row_name, col_name)
                    return Parsekey.kFail
                end
                if coeff ~= 0 then
                    vecPush(q_entries, { rowidx, colidx, coeff })
                    -- For a triangular section (QUADOBJ/QSECTION), make a
                    -- separate record of the entry in the opposite triangle
                    if triangular and rowidx ~= colidx then vecPush(q_entries, { colidx, rowidx, coeff }) end
                end
                end_ = end_coeff_name
                -- Don't read more if end of line reached
                if end_ == #strline then break end
            end
        end
    end

    return Parsekey.kFail
end

local kConeType = {
    ZERO = ConeType.kZero,
    QUAD = ConeType.kQuad,
    RQUAD = ConeType.kRQuad,
    PEXP = ConeType.kPExp,
    PPOW = ConeType.kPPow,
    DEXP = ConeType.kDExp,
    DPOW = ConeType.kDPow,
}

function HMpsFF:parseCones(log_options, file)
    local end_ = 0
    local section_args = self.section_args

    -- first argument should be cone name
    local conename = first_word(section_args, end_)
    end_ = first_word_end(section_args, end_)

    if conename == "" then
        H.highsLogUser(log_options, HighsLogType.kError, "Cone name missing in CSECTION\n")
        return Parsekey.kFail
    end

    -- second argument is cone parameter, but is optional
    -- third argument is cone type
    local secondarg = first_word(section_args, end_)
    end_ = first_word_end(section_args, end_)

    local thirdarg = first_word(section_args, end_)
    end_ = first_word_end(section_args, end_)

    local coneparam = "0.0"
    local conetypestr
    if thirdarg == "" then
        conetypestr = secondarg
    else
        coneparam = secondarg
        conetypestr = thirdarg
    end

    if conetypestr == "" then
        self.section_args = trim(section_args)
        H.highsLogUser(log_options, HighsLogType.kError, "Cone type missing in CSECTION %s\n", self.section_args)
        return Parsekey.kFail
    end

    local conetype = kConeType[conetypestr]
    if conetype == nil then
        conetypestr = trim(conetypestr)
        H.highsLogUser(log_options, HighsLogType.kError, "Unrecognized cone type %s\n", conetypestr)
        return Parsekey.kFail
    end

    vecPush(self.cone_name, conename)
    vecPush(self.cone_type, conetype)
    vecPush(self.cone_param, H.atof(coneparam))
    vecPush(self.cone_entries, vec())

    -- now parse the cone entries: one column per line
    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, begin, _, colname = self:checkFirstWord(strline)

            if key ~= Parsekey.kNone then return key end

            -- colname -> colidx
            local colidx = self:getColIdx(colname)

            vecPush(self.cone_entries[self.cone_entries.n - 1], colidx)
        end
    end

    return Parsekey.kFail
end

function HMpsFF:parseSos(log_options, file, keyword)
    local sos_name, sos_type, sos_entries = self.sos_name, self.sos_type, self.sos_entries
    while true do
        local more, strline, skip = self:getMpsLine(file)
        if not more then break end
        if not skip then
            if self:timeout() then return Parsekey.kTimeout end

            local key, begin, end_, word = self:checkFirstWord(strline)

            if key ~= Parsekey.kNone then return key end

            if word == "S1" or word == "S2" then
                -- a new SOS is starting
                local sosname = first_word(strline, end_)

                if sosname == "" then
                    H.highsLogUser(log_options, HighsLogType.kError, "No name given for SOS\n")
                    return Parsekey.kFail
                end

                vecPush(sos_type, string_sub(word, 2, 2) == "1" and 1 or 2)
                vecPush(sos_name, sosname)
                vecPush(sos_entries, vec())
                -- continue
            else
                -- a SOS is continuing
                -- word is currently the column name and there may be a weight following
                if sos_entries.n == 0 then
                    strline = trim(strline)
                    H.highsLogUser(log_options, HighsLogType.kError, "SOS type specification missing before %s.\n",
                        strline)
                    return Parsekey.kFail
                end

                local colname

                if keyword == Parsekey.kSos then
                    -- first word is column index
                    colname = word
                else
                    -- first word is SOS name, second word is colname, third word is weight
                    -- we expect SOS definitions to be contiguous for now
                    if word ~= sos_name[sos_name.n - 1] then
                        word = trim(word)
                        H.highsLogUser(log_options, HighsLogType.kError,
                            "SOS specification for SOS %s mixed with SOS %s. This is currently not supported.\n",
                            sos_name[sos_name.n - 1], word)
                        return Parsekey.kFail
                    end
                    if is_end(strline, end_) then
                        strline = trim(strline)
                        H.highsLogUser(log_options, HighsLogType.kError,
                            "Missing variable in SOS specification line %s.\n", strline)
                        return Parsekey.kFail
                    end
                    colname = first_word(strline, end_)
                    end_ = first_word_end(strline, end_)
                end

                -- colname -> colidx
                local colidx = self:getColIdx(colname)

                -- last word is weight, allow to omit
                local weight = 0.0
                if not is_end(strline, end_) then
                    word = first_word(strline, end_)
                    local is_nan
                    weight, is_nan = self:getValue(word) -- atof(word.c_str());
                    if is_nan then
                        H.highsLogUser(log_options, HighsLogType.kError, "Weight for column \"%s\" is NaN\n", colname)
                        return Parsekey.kFail
                    end
                end

                vecPush(sos_entries[sos_entries.n - 1], { first = colidx, second = weight })
            end
        end
    end

    return Parsekey.kFail
end

function HMpsFF:allZeroed(value)
    for iRow = 0, self.num_row - 1 do
        if value[iRow] ~= 0 then return false end
    end
    return true
end

-- double getValue(const std::string& word, bool& is_nan, const HighsInt id = -1): returns value, is_nan
function HMpsFF:getValue(word, id)
    -- Lambda to replace any d or D by E
    local function dD2e(word)
        local ix = string_find(word, "D", 1, true)
        if ix ~= nil then
            word = string_sub(word, 1, ix - 1) .. "E" .. string_sub(word, ix + 1)
        else
            ix = string_find(word, "d", 1, true)
            if ix ~= nil then word = string_sub(word, 1, ix - 1) .. "E" .. string_sub(word, ix + 1) end
        end
        return word
    end

    local local_word = word
    local_word = dD2e(local_word)
    local value = H.atof(local_word)
    local is_nan = false
    --  if (std::isnan(value)) return true;
    --  // atof('nan') yields 0 with some Windows compilers, so try a string
    --  // comparison
    --  std::string lower_word = word;
    --  if (str_tolower(lower_word) == "nan") return true;
    return value, is_nan
end
