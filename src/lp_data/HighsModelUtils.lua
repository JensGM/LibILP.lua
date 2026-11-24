-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsModelUtils.cpp and HighsModelUtils.h, HiGHS 1.16.0. MIT licence.
--
-- Class-independent utilities for HiGHS: free functions, fields of H.
--
-- Calling conventions of this file:
--   FILE* file                       anything with write, as io/HighsIO.lua describes it
--   hasNamesWithSpaces(log_options, lp)                  the two overloads are told apart by the
--   hasNamesWithSpaces(log_options, col, names)          number of arguments
--   maxNameLength(lp) / maxNameLength(names)             an LP or a vector of names
--   found_space, name = replaceSpacesByUnderscores(name)                     (std::string& name is returned)
--   normaliseNames(log_options, lp [, type])                                 HighsStatus
--   status, name_prefix, name_suffix =
--       normaliseNames(log_options, column, num_name_required, name_prefix, name_suffix, names, name_hash [, type])
--   writeModelBoundSolution(file, log_options, columns, dim, lower, upper, names, have_primal, primal,
--                           have_dual, dual, have_basis, status [, integrality])   integrality a vector or nil
--   findModelObjectiveName(lp [, hessian])
--
-- analyseModelBounds only writes a report and does nothing here.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local HighsBasisStatus = H.HighsBasisStatus
local HighsModelStatus = H.HighsModelStatus
local HighsPostsolveStatus = H.HighsPostsolveStatus
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local kHighsSolutionValueToStringTolerance = H.kHighsSolutionValueToStringTolerance
local highs_isInfinity = H.highs_isInfinity
local vec, vecResize = H.vec, H.vecResize
local math_abs, math_max = math.abs, math.max
local type, string_format, string_find, string_byte, string_sub = type, string.format, string.find, string.byte,
    string.sub

-- (the two curly quotes are the bytes E2 80 98 and E2 80 99, as in the C++ source)
H.kLegalLpFileColRowNameFirstChar = "abcdefghijklmnopqrstuvwxyz" .. "ABCDEFGHIJKLMNOPQRSTUVWXYZ" .. "0123456789." ..
    "!\"#$%&(),.;?@_\226\128\152\226\128\153{}~"
H.kLegalLpFileColRowNameChar = H.kLegalLpFileColRowNameFirstChar

-- name.find_first_not_of(chars) != std::string::npos, for the two sets of characters above
local function byteSet(chars)
    local set = {}
    for position = 1, #chars do set[string_byte(chars, position)] = true end
    return set
end
local legal_first_char = byteSet(H.kLegalLpFileColRowNameFirstChar)
local legal_char = byteSet(H.kLegalLpFileColRowNameChar)

local function hasCharNotIn(name, set)
    for position = 1, #name do
        if not set[string_byte(name, position)] then return true end
    end
    return false
end

-- (only a report)
function H.analyseModelBounds(log_options, message, numBd, lower, upper) end

function H.statusToString(status, lower, upper)
    if status == HighsBasisStatus.kLower then
        if lower == upper then
            return "FX"
        else
            return "LB"
        end
    elseif status == HighsBasisStatus.kBasic then
        return "BS"
    elseif status == HighsBasisStatus.kUpper then
        if lower == upper then
            return "FX"
        else
            return "UB"
        end
    elseif status == HighsBasisStatus.kZero then
        return "FR"
    elseif status == HighsBasisStatus.kNonbasic then
        return "NB"
    end
    return ""
end

function H.typeToString(type)
    if type == HighsVarType.kContinuous then
        return "Continuous"
    elseif type == HighsVarType.kInteger then
        return "Integer   "
    elseif type == HighsVarType.kSemiContinuous then
        return "Semi-conts"
    elseif type == HighsVarType.kSemiInteger then
        return "Semi-int  "
    elseif type == HighsVarType.kImplicitInteger then
        return "ImpliedInt"
    end
    return ""
end

function H.writeModelBoundSolution(file, log_options, columns, dim, lower, upper, names, have_primal, primal,
                                   have_dual, dual, have_basis, status, integrality)
    local highsFprintfString, highsFormatToString = H.highsFprintfString, H.highsFormatToString
    local have_integrality = integrality ~= nil
    local ss
    local s = columns and "Columns\n" or "Rows\n"
    highsFprintfString(file, log_options, s)
    ss = "    Index Status        Lower        Upper       Primal         Dual"
    if have_integrality then ss = ss .. "  Type      " end
    ss = ss .. "  Name\n"
    highsFprintfString(file, log_options, ss)
    for ix = 0, dim - 1 do
        local var_status_string = have_basis and H.statusToString(status[ix], lower[ix], upper[ix]) or ""
        ss = highsFormatToString("%9d   %4s %12g %12g", ix, var_status_string, lower[ix], upper[ix])
        if have_primal then
            ss = ss .. highsFormatToString(" %12g", primal[ix])
        else
            ss = ss .. "             "
        end
        if have_dual then
            ss = ss .. highsFormatToString(" %12g", dual[ix])
        else
            ss = ss .. "             "
        end
        if have_integrality then ss = ss .. highsFormatToString("  %s", H.typeToString(integrality[ix])) end
        ss = ss .. highsFormatToString("  %-s\n", names[ix])
        highsFprintfString(file, log_options, ss)
    end
end

function H.writeModelObjective(file, log_options, model, primal_solution)
    local objective_value = model.lp_:objectiveCDoubleValue(primal_solution)
    objective_value:add(model.hessian_:objectiveCDoubleValue(primal_solution))
    H.writeObjectiveValue(file, log_options, objective_value:double())
end

function H.writeLpObjective(file, log_options, lp, primal_solution)
    local objective_value = lp:objectiveCDoubleValue(primal_solution)
    H.writeObjectiveValue(file, log_options, objective_value:double())
end

function H.writeObjectiveValue(file, log_options, objective_value)
    local obj_string = H.highsDoubleToString(objective_value, kHighsSolutionValueToStringTolerance)
    local s = H.highsFormatToString("Objective %s\n", obj_string)
    H.highsFprintfString(file, log_options, s)
end

function H.writeMipBoundGap(file, log_options, mip_dual_bound, mip_gap)
    local s = H.highsFormatToString("Objective_bound %s\n",
        H.highsDoubleToString(mip_dual_bound, kHighsSolutionValueToStringTolerance))
    H.highsFprintfString(file, log_options, s)
    s = H.highsFormatToString("MIP_rel_gap %s\n", H.highsDoubleToString(mip_gap, kHighsSolutionValueToStringTolerance))
    H.highsFprintfString(file, log_options, s)
end

function H.writePrimalSolution(file, log_options, lp, primal_solution, sparse, partial)
    if partial == nil then partial = false end
    local highsFprintfString, highsFormatToString = H.highsFprintfString, H.highsFormatToString
    -- Use when writing out the solution file (when names can be assumed
    -- to exist) and the improving solution in the MIP solver (when
    -- names cannot be assumed to exist)
    local num_nonzero_primal_value = 0
    local have_col_names = lp.col_names_.n > 0
    local sparse_or_partial = sparse or partial
    if sparse_or_partial then
        -- Determine the number of nonzero primal solution values
        for iCol = 0, lp.num_col_ - 1 do
            if primal_solution[iCol] ~= 0 then num_nonzero_primal_value = num_nonzero_primal_value + 1 end
        end
    end
    -- Indicate the number of column values to be written out, depending
    -- on whether format is sparse: either lp.num_col_ if not sparse, or
    -- the negation of the number of nonzero values, if sparse
    local ss
    local num_col_field = sparse_or_partial and -num_nonzero_primal_value or lp.num_col_
    local sparse_or_partial_string = sparse_or_partial and
        (" " .. (sparse and H.kHighsSparseString or H.kHighsPartialString)) or ""
    ss = highsFormatToString("# Columns %d%s\n", num_col_field, sparse_or_partial_string)
    highsFprintfString(file, log_options, ss)
    for ix = 0, lp.num_col_ - 1 do
        if not (sparse_or_partial and primal_solution[ix] == 0) then
            local val_string = H.highsDoubleToString(primal_solution[ix], kHighsSolutionValueToStringTolerance)
            -- Don't invent names locally: if none exist, then indicate this -
            -- so that the (sparse/partial) solution line format remains "name
            -- value (index)"
            local name = have_col_names and lp.col_names_[ix] or "NoName"
            ss = highsFormatToString("%-s %s", name, val_string)
            if sparse_or_partial then ss = ss .. highsFormatToString(" %d", ix) end
            ss = ss .. "\n"
            highsFprintfString(file, log_options, ss)
        end
    end
    if file ~= nil and file.flush then file:flush() end
end

function H.writeModelSolution(file, log_options, model, model_status, solution, info, sparse, partial)
    local highsFprintfString, highsFormatToString, highsDoubleToString = H.highsFprintfString, H.highsFormatToString,
        H.highsDoubleToString
    local lp = model.lp_
    local have_primal = solution.value_valid
    local have_dual = solution.dual_valid
    local ss
    highsFprintfString(file, log_options, "Model status\n")
    ss = highsFormatToString("%s\n", H.utilModelStatusToString(model_status))
    highsFprintfString(file, log_options, ss)
    highsFprintfString(file, log_options, "\n# Primal solution values\n")
    if not have_primal or info.primal_solution_status == H.kSolutionStatusNone then
        highsFprintfString(file, log_options, "None\n")
    else
        if info.primal_solution_status == H.kSolutionStatusFeasible then
            highsFprintfString(file, log_options, "Feasible\n")
        else
            highsFprintfString(file, log_options, "Infeasible\n")
        end
        H.writeModelObjective(file, log_options, model, solution.col_value)
        if model:isMip() and model_status == HighsModelStatus.kOptimal and info.mip_gap < kHighsInf then
            H.writeMipBoundGap(file, log_options, info.mip_dual_bound, info.mip_gap)
        end
        H.writePrimalSolution(file, log_options, model.lp_, solution.col_value, sparse, partial)
        if sparse or partial then return end
        ss = highsFormatToString("# Rows %d\n", lp.num_row_)
        highsFprintfString(file, log_options, ss)
        for ix = 0, lp.num_row_ - 1 do
            local val_string = highsDoubleToString(solution.row_value[ix], kHighsSolutionValueToStringTolerance)
            ss = highsFormatToString("%-s %s\n", lp.row_names_[ix], val_string)
            highsFprintfString(file, log_options, ss)
        end
    end
    highsFprintfString(file, log_options, "\n# Dual solution values\n")
    if not have_dual or info.dual_solution_status == H.kSolutionStatusNone then
        highsFprintfString(file, log_options, "None\n")
    else
        if info.dual_solution_status == H.kSolutionStatusFeasible then
            highsFprintfString(file, log_options, "Feasible\n")
        else
            highsFprintfString(file, log_options, "Infeasible\n")
        end
        ss = highsFormatToString("# Columns %d\n", lp.num_col_)
        highsFprintfString(file, log_options, ss)
        for ix = 0, lp.num_col_ - 1 do
            local valStr = highsDoubleToString(solution.col_dual[ix], kHighsSolutionValueToStringTolerance)
            ss = highsFormatToString("%-s %s\n", lp.col_names_[ix], valStr)
            highsFprintfString(file, log_options, ss)
        end
        ss = highsFormatToString("# Rows %d\n", lp.num_row_)
        highsFprintfString(file, log_options, ss)
        for ix = 0, lp.num_row_ - 1 do
            local val_string = highsDoubleToString(solution.row_dual[ix], kHighsSolutionValueToStringTolerance)
            ss = highsFormatToString("%-s %s\n", lp.row_names_[ix], val_string)
            highsFprintfString(file, log_options, ss)
        end
    end
end

-- bool replaceSpacesByUnderscores(std::string& name): returns found_space, name
function H.replaceSpacesByUnderscores(name)
    -- Find the first occurrence of the substring
    local found_space = string_find(name, " ", 1, true) ~= nil
    -- Iterate through the string and replace all
    -- occurrences
    if found_space then name = (name:gsub(" ", "_")) end
    return found_space, name
end

-- bool hasNamesWithSpaces(const HighsLogOptions& log_options, const HighsLp& lp);
-- bool hasNamesWithSpaces(const HighsLogOptions& log_options, const bool col,
--                         const std::vector<std::string>& names);
function H.hasNamesWithSpaces(log_options, col, names)
    if names == nil then
        local lp = col
        if H.hasNamesWithSpaces(log_options, true, lp.col_names_) then return true end
        return H.hasNamesWithSpaces(log_options, false, lp.row_names_)
    end
    local num_names_with_spaces = 0
    local num_name = names.n
    for ix = 0, num_name - 1 do
        if string_find(names[ix], " ", 1, true) ~= nil then num_names_with_spaces = num_names_with_spaces + 1 end
    end
    return num_names_with_spaces > 0
end

function H.hasIllegalNameForLpFile(names)
    local num_name = names.n
    for ix = 0, num_name - 1 do
        local name = names[ix]
        local first_character = string_sub(name, 1, 1)
        if hasCharNotIn(name, legal_char) then return true end
        if hasCharNotIn(first_character, legal_first_char) then return true end
    end
    return false
end

-- HighsInt maxNameLength(const HighsLp& lp);
-- HighsInt maxNameLength(const std::vector<std::string>& names);
function H.maxNameLength(names)
    if names.col_names_ ~= nil then
        local lp = names
        return math_max(H.maxNameLength(lp.col_names_), H.maxNameLength(lp.row_names_))
    end
    local num_name = names.n
    local max_name_length = 0
    for ix = 0, num_name - 1 do max_name_length = math_max(#names[ix], max_name_length) end
    return max_name_length
end

local normaliseNamesVector

-- HighsStatus normaliseNames(const HighsLogOptions& log_options, HighsLp& lp,
--                            HighsFileType type = HighsFileType::kMps);
-- HighsStatus normaliseNames(const HighsLogOptions& log_options, bool column, HighsInt num_name_required,
--                            std::string& name_prefix, HighsInt& name_suffix, std::vector<std::string>& names,
--                            HighsNameHash& name_hash, HighsFileType type = HighsFileType::kMps):
-- this one returns status, name_prefix, name_suffix
function H.normaliseNames(log_options, lp, type, a4, a5, a6, a7, a8)
    if lp == true or lp == false then return normaliseNamesVector(log_options, lp, type, a4, a5, a6, a7, a8) end
    if type == nil then type = H.HighsFileType.kMps end
    local call_status
    call_status, lp.col_name_prefix_, lp.col_name_suffix_ = normaliseNamesVector(log_options, true, lp.num_col_,
        lp.col_name_prefix_, lp.col_name_suffix_, lp.col_names_, lp.col_hash_, type)
    -- Retain call_status in case normaliseNames for rows returns
    -- HighsStatus::kOk
    local return_status = call_status
    call_status, lp.row_name_prefix_, lp.row_name_suffix_ = normaliseNamesVector(log_options, false, lp.num_row_,
        lp.row_name_prefix_, lp.row_name_suffix_, lp.row_names_, lp.row_hash_, type)
    if call_status ~= HighsStatus.kOk then return call_status end
    return return_status
end

normaliseNamesVector = function(log_options, column, num_name_required, name_prefix, name_suffix, names, name_hash,
                                type)
    if type == nil then type = H.HighsFileType.kMps end
    -- First look for no names being required
    if num_name_required <= 0 then return HighsStatus.kOk, name_prefix, name_suffix end
    -- First look for there being no names
    local max_name_length = H.maxNameLength(names)
    -- Keep track of whether the names are invalid
    local invalid_names = max_name_length == 0
    vecResize(names, num_name_required, "")
    local num_blank = 0
    local num_names_with_spaces = 0
    if not invalid_names then
        invalid_names = type == H.HighsFileType.kLp and H.hasIllegalNameForLpFile(names)
        if not invalid_names then
            for ix = 0, num_name_required - 1 do
                if #names[ix] == 0 then
                    -- Name is blank, so create one
                    num_blank = num_blank + 1
                    name_prefix = column and H.kHighsUniqueColNamePrefix or H.kHighsUniquerowNamePrefix
                    names[ix] = name_prefix .. string_format("%d", name_suffix)
                    name_suffix = name_suffix + 1
                elseif type == H.HighsFileType.kMps then
                    -- For MPS files, replace spaces in names by an underscore
                    local found_space
                    found_space, names[ix] = H.replaceSpacesByUnderscores(names[ix])
                    if found_space then num_names_with_spaces = num_names_with_spaces + 1 end
                end
            end
        end
    end
    -- Possibly check for duplicates
    invalid_names = invalid_names or name_hash:hasDuplicate(names)
    name_hash:clear() -- name_hash.name2index.clear()
    if not invalid_names then
        -- Names are valid
        if num_blank ~= 0 or num_names_with_spaces ~= 0 then
            -- Report on any modifications
            return HighsStatus.kWarning, name_prefix, name_suffix
        else
            -- Return OK!
            return HighsStatus.kOk, name_prefix, name_suffix
        end
    end
    -- Names are not valid, so create them using minimal prefix, and
    -- suffix starting from zero
    name_prefix = column and H.kHighsMinimalColNamePrefix or H.kHighsMinimalrowNamePrefix
    name_suffix = 0
    for ix = 0, num_name_required - 1 do
        names[ix] = name_prefix .. string_format("%d", name_suffix)
        name_suffix = name_suffix + 1
    end
    return HighsStatus.kWarning, name_prefix, name_suffix
end

function H.getFileType(filename)
    local lower_case_extension = H.getFilenameExt(filename)
    lower_case_extension = lower_case_extension:lower()
    if lower_case_extension == "mps" then
        return H.HighsFileType.kMps
    elseif lower_case_extension == "lp" then
        return H.HighsFileType.kLp
    end
    return H.HighsFileType.kMinimal
end

function H.writeSolutionFile(file, options, model, basis, solution, info, model_status, style)
    local highsFprintfString, highsFormatToString = H.highsFprintfString, H.highsFormatToString
    local have_primal = solution.value_valid
    local have_dual = solution.dual_valid
    local have_basis = basis.valid
    local lp = model.lp_
    local log_options = options.log_options
    if style == H.kSolutionStyleOldRaw then
        H.writeOldRawSolution(file, log_options, lp, basis, solution)
    elseif style == H.kSolutionStylePretty then
        local integrality = lp.integrality_.n > 0 and lp.integrality_ or nil
        H.writeModelBoundSolution(file, log_options, true, lp.num_col_, lp.col_lower_, lp.col_upper_, lp.col_names_,
            have_primal, solution.col_value, have_dual, solution.col_dual, have_basis, basis.col_status, integrality)
        H.writeModelBoundSolution(file, log_options, false, lp.num_row_, lp.row_lower_, lp.row_upper_, lp.row_names_,
            have_primal, solution.row_value, have_dual, solution.row_dual, have_basis, basis.row_status)
        highsFprintfString(file, log_options, "\n")
        local ss
        -- Log the model status
        ss = highsFormatToString("Model status: %s\n\n", H.utilModelStatusToString(model_status))
        highsFprintfString(file, log_options, ss)
        -- Log the objective value
        local obj_string = H.highsDoubleToString(info.objective_function_value, kHighsSolutionValueToStringTolerance)
        ss = highsFormatToString("Objective value: %s\n", obj_string)
        highsFprintfString(file, log_options, ss)
        if model:isMip() and model_status == HighsModelStatus.kOptimal and info.mip_gap < kHighsInf then
            -- Possibly log the MIP bounds and gap
            local mip_dual_bound_string = H.highsDoubleToString(info.mip_dual_bound,
                kHighsSolutionValueToStringTolerance)
            local mip_gap_string = H.highsGapToString(info.mip_gap)
            ss = highsFormatToString("Objective bound: %s\n", mip_dual_bound_string)
            ss = ss .. highsFormatToString("MIP rel gap: %s%%\n", mip_gap_string)
            highsFprintfString(file, log_options, ss)
        end
    elseif style == H.kSolutionStyleGlpsolRaw or style == H.kSolutionStyleGlpsolPretty then
        if model:isQp() then return end
        local raw = style == H.kSolutionStyleGlpsolRaw
        H.writeGlpsolSolution(file, options, model.lp_, basis, solution, model_status, info, raw)
    else
        -- Standard raw solution file, possibly sparse or partial => only
        -- nonzero primal values, but different flag
        local sparse = style == H.kSolutionStyleSparse
        local partial = style == H.kSolutionStylePartial
        H.writeModelSolution(file, log_options, model, model_status, solution, info, sparse, partial)
    end
end

function H.writeGlpsolCostRow(file, log_options, raw, is_mip, row_id, objective_name, objective_function_value)
    local highsFormatToString = H.highsFormatToString
    local ss
    if raw then
        local double_value = objective_function_value
        local double_string = H.highsDoubleToString(double_value, H.kGlpsolSolutionValueToStringTolerance)
        -- Last term of 0 for dual should (also) be blank when not MIP
        ss = highsFormatToString("i %d %s%s%s\n", row_id, is_mip and "" or "b ", double_string, is_mip and "" or " 0")
    else
        ss = highsFormatToString("%6d ", row_id)
        if #objective_name <= 12 then
            ss = ss .. highsFormatToString("%-12s ", objective_name)
        else
            ss = ss .. highsFormatToString("%s\n%20s", objective_name, "")
        end
        if is_mip then
            ss = ss .. highsFormatToString("   ")
        else
            ss = ss .. highsFormatToString("B  ")
        end
        ss = ss .. highsFormatToString("%13.6g %13s %13s \n", objective_function_value, "", "")
    end
    H.highsFprintfString(file, log_options, ss)
end

-- The status of a row or a column for Glpsol, as text and as a character
local function glpsolStatus(status, lower, upper)
    if status == HighsBasisStatus.kBasic then
        return "B ", "b"
    elseif status == HighsBasisStatus.kLower then
        return lower == upper and "NS" or "NL", lower == upper and "s" or "l"
    elseif status == HighsBasisStatus.kUpper then
        return lower == upper and "NS" or "NU", lower == upper and "s" or "u"
    elseif status == HighsBasisStatus.kZero then
        return "NF", "f"
    else
        return "??", "?"
    end
end

local kGlpsolHighQuality = 1e-9
local kGlpsolMediumQuality = 1e-6
local kGlpsolLowQuality = 1e-3
local kGlpsolPrintAsZero = 1e-9

-- relative_error_value <= kGlpsolHighQuality ? "High quality" : ... : wrong
local function glpsolQuality(relative_error_value, wrong)
    if relative_error_value <= kGlpsolHighQuality then
        return "High quality"
    elseif relative_error_value <= kGlpsolMediumQuality then
        return "Medium quality"
    elseif relative_error_value <= kGlpsolLowQuality then
        return "Low quality"
    end
    return wrong
end

function H.writeGlpsolSolution(file, options, lp, basis, solution, model_status, info, raw)
    local highsFprintfString, highsFormatToString, highsDoubleToString = H.highsFprintfString, H.highsFormatToString,
        H.highsDoubleToString
    local have_value = solution.value_valid
    local have_dual = solution.dual_valid
    local have_basis = basis.valid
    local log_options = options.log_options
    -- Determine number of nonzeros including the objective function
    -- and, hence, determine whether there is an objective function
    local num_nz = lp:numNz()
    for iCol = 0, lp.num_col_ - 1 do
        if lp.col_cost_[iCol] ~= 0 then num_nz = num_nz + 1 end
    end
    local empty_cost_row = num_nz == lp:numNz()
    local has_objective = not empty_cost_row
    -- Writes the solution using the GLPK raw style (defined in
    -- api/wrsol.c) or pretty style (defined in api/prsol.c)
    --
    -- When writing out the row information (and hence the number of
    -- rows and nonzeros), the case of the cost row is tricky
    -- (particularly if it's empty) if HiGHS is to be able to reproduce
    -- the (inconsistent) behaviour of Glpsol.
    --
    -- If Glpsol is run from a .mod file then the cost row is reported
    -- unless there is no objective [minimize/maximize "objname"]
    -- statement in the .mod file. In this case, the N-row in the MPS
    -- file is called "R0000000" and referred to below as being artificial.
    --
    -- However, the position of a defined cost row depends on where the
    -- objective appears in the .mod file. If Glpsol is run from a .mod
    -- file, and reads a .sol file, it must be in the right format.
    --
    -- HiGHS can't read ..mod files, so works from an MPS or LP file
    -- generated by glpsol.
    --
    -- An MPS file generated by glpsol will have the cost row in the
    -- same position as it was in the .mod file
    --
    -- An LP file generated by glpsol will have the objective defined
    -- first, so the desired position of the cost row in the .sol file
    -- is unavailable. The only option with this route is to define the
    -- cost row location "by hand" using glpsol_cost_row_location
    --
    -- If Glpsol is run from an LP or MPS file then the cost row is not
    -- reported. This behaviour is defined by setting
    -- glpsol_cost_row_location = -1;
    --
    -- This inconsistent behaviour means that it must be possible to
    -- tell HiGHS to suppress the cost row
    --
    local cost_row_option = options.glpsol_cost_row_location
    -- Define cost_row_location
    --
    -- It is indexed from 1 so that it matches the index printed on that
    -- row...
    --
    -- ... hence a location of zero means that the cost row isn't
    -- reported
    local cost_row_location = 0
    local artificial_cost_row_name = "R0000000"
    local artificial_cost_row = lp.objective_name_ == artificial_cost_row_name
    if cost_row_option <= H.kGlpsolCostRowLocationLast or cost_row_option > lp.num_row_ then
        -- Place the cost row last
        cost_row_location = lp.num_row_ + 1
    elseif cost_row_option == H.kGlpsolCostRowLocationNone then
        -- Don't report the cost row
    elseif cost_row_option == H.kGlpsolCostRowLocationNoneIfEmpty then
        -- This option allows the cost row to be omitted if it's empty.
        if empty_cost_row and artificial_cost_row then
            -- The cost row is empty and artificial, so don't report it
        else
            -- Place the cost row according to lp.cost_row_location_
            if lp.cost_row_location_ >= 0 then
                -- The cost row location is known from the MPS file. NB To
                -- index from zero whenever possible, lp.cost_row_location_ =
                -- 0 if the cost row came first
                cost_row_location = lp.cost_row_location_ + 1
            else
                -- The location isn't known from an MPS file, so place it
                -- last, giving a warning
                cost_row_location = lp.num_row_ + 1
            end
        end
    else
        -- Place the cost row according to the option value
        cost_row_location = cost_row_option
    end
    -- Despite being written in C, GLPSOL indexes rows (columns) from
    -- 1..m (1..n) with - bizarrely! - m being one more than the number
    -- of constraints if the cost vector is reported.
    local num_row = lp.num_row_
    local num_col = lp.num_col_
    -- There's one more row and more nonzeros if the cost row is
    -- reported
    local delta_num_row = cost_row_location > 0 and 1 or 0
    local glpsol_num_row = num_row + delta_num_row
    -- If the cost row isn't reported, then the number of nonzeros is
    -- just the number in the constraint matrix
    if cost_row_location <= 0 then num_nz = lp:numNz() end
    -- Record the discrete nature of the model
    local num_integer = 0
    local num_binary = 0
    local is_mip = false
    if lp.integrality_.n == lp.num_col_ then
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] ~= HighsVarType.kContinuous then
                is_mip = true
                num_integer = num_integer + 1
                if lp.col_lower_[iCol] == 0 and lp.col_upper_[iCol] == 1 then num_binary = num_binary + 1 end
            end
        end
    end
    -- Raw and pretty are the initially the same, but for the "c "
    -- prefix to raw lines
    local line_prefix = ""
    if raw then line_prefix = "c " end
    highsFprintfString(file, log_options, highsFormatToString("%s%-12s%s\n", line_prefix, "Problem:", lp.model_name_))
    highsFprintfString(file, log_options, highsFormatToString("%s%-12s%d\n", line_prefix, "Rows:", glpsol_num_row))
    local ss
    ss = highsFormatToString("%s%-12s%d", line_prefix, "Columns:", num_col)
    if not raw and is_mip then ss = ss .. highsFormatToString(" (%d integer, %d binary)", num_integer, num_binary) end
    ss = ss .. highsFormatToString("\n")
    highsFprintfString(file, log_options, ss)
    highsFprintfString(file, log_options, highsFormatToString("%s%-12s%d\n", line_prefix, "Non-zeros:", num_nz))
    -- Use model_status to define the GLPK model_status_text and
    -- solution_status_char, where the former is used to specify the
    -- model status. GLPK uses a single character to specify the
    -- solution status, and for LPs this is deduced from the primal and
    -- dual solution status. However, for MIPs, it is defined according
    -- to the model status, so only set solution_status_char for MIPs
    local model_status_text = "???"
    local solution_status_char = "?"
    if model_status == HighsModelStatus.kOptimal then
        if is_mip then
            model_status_text = "INTEGER OPTIMAL"
            solution_status_char = "o"
        else
            model_status_text = "OPTIMAL"
        end
    elseif model_status == HighsModelStatus.kInfeasible then
        if is_mip then
            model_status_text = "INTEGER EMPTY"
            solution_status_char = "n"
        else
            model_status_text = "INFEASIBLE (FINAL)"
        end
    elseif model_status == HighsModelStatus.kUnbounded then
        -- No apparent case in wrmip.c
        model_status_text = "UNBOUNDED"
        if is_mip then solution_status_char = "u" end
    else
        if info.primal_solution_status == H.kSolutionStatusFeasible then
            if is_mip then
                model_status_text = "INTEGER NON-OPTIMAL"
                solution_status_char = "f"
            else
                model_status_text = "FEASIBLE"
            end
        else
            model_status_text = "UNDEFINED"
            if is_mip then solution_status_char = "u" end
        end
    end
    highsFprintfString(file, log_options, highsFormatToString("%s%-12s%s\n", line_prefix, "Status:",
        model_status_text))
    -- If info is not valid, then cannot write more
    if not info.valid then return end
    -- Now write out the numerical information
    --
    -- Determine the objective name to write out
    local objective_name = lp.objective_name_
    -- There are row names to be written out, so there must be a
    -- non-trivial objective name
    local has_objective_name = lp.objective_name_ ~= ""
    highsFprintfString(file, log_options, highsFormatToString("%s%-12s%s%.10g (%s)\n", line_prefix, "Objective:",
        not (has_objective and has_objective_name) and "" or (objective_name .. " = "),
        has_objective and info.objective_function_value or 0,
        lp.sense_ == ObjSense.kMinimize and "MINimum" or "MAXimum"))
    -- No space after "c" on blank line!
    if raw then line_prefix = "c" end
    highsFprintfString(file, log_options, highsFormatToString("%s\n", line_prefix))
    -- Detailed lines are rather different
    if raw then
        ss = highsFormatToString("s %s %d %d ", is_mip and "mip" or "bas", glpsol_num_row, num_col)
        if is_mip then
            ss = ss .. highsFormatToString("%s", solution_status_char)
        else
            if info.primal_solution_status == H.kSolutionStatusNone then
                ss = ss .. highsFormatToString("u")
            elseif info.primal_solution_status == H.kSolutionStatusInfeasible then
                ss = ss .. highsFormatToString("i")
            elseif info.primal_solution_status == H.kSolutionStatusFeasible then
                ss = ss .. highsFormatToString("f")
            else
                ss = ss .. highsFormatToString("?")
            end
            ss = ss .. highsFormatToString(" ")
            if info.dual_solution_status == H.kSolutionStatusNone then
                ss = ss .. highsFormatToString("u")
            elseif info.dual_solution_status == H.kSolutionStatusInfeasible then
                ss = ss .. highsFormatToString("i")
            elseif info.dual_solution_status == H.kSolutionStatusFeasible then
                ss = ss .. highsFormatToString("f")
            else
                ss = ss .. highsFormatToString("?")
            end
        end
        local double_value = has_objective and info.objective_function_value or 0
        local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
        ss = ss .. highsFormatToString(" %s\n", double_string)
        highsFprintfString(file, log_options, ss)
    end
    -- GLPK puts out i 1 b 0 0 etc if there's no primal point, but
    -- that's meaningless at best, so HiGHS returns in that case
    if not have_value then return end
    if not raw then
        ss = highsFormatToString("   No.   Row name   %s   Activity     Lower bound   Upper bound",
            have_basis and "St" or "  ")
        if have_dual then ss = ss .. highsFormatToString("    Marginal") end
        ss = ss .. highsFormatToString("\n")
        highsFprintfString(file, log_options, ss)
        ss = highsFormatToString("------ ------------ %s ------------- ------------- -------------",
            have_basis and "--" or "  ")
        if have_dual then ss = ss .. highsFormatToString(" -------------") end
        ss = ss .. highsFormatToString("\n")
        highsFprintfString(file, log_options, ss)
    end
    local row_id = 0
    for iRow = 0, lp.num_row_ - 1 do
        row_id = row_id + 1
        if row_id == cost_row_location then
            H.writeGlpsolCostRow(file, log_options, raw, is_mip, row_id, objective_name, info.objective_function_value)
            row_id = row_id + 1
        end
        local skip = false
        if raw then
            ss = highsFormatToString("i %d ", row_id)
            if is_mip then
                -- Complete the line if for a MIP
                local double_value = have_value and solution.row_value[iRow] or 0
                local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
                ss = ss .. highsFormatToString("%s\n", double_string)
                highsFprintfString(file, log_options, ss)
                skip = true
            end
        else
            ss = highsFormatToString("%6d ", row_id)
            local row_name = lp.row_names_[iRow]
            if #row_name <= 12 then
                ss = ss .. highsFormatToString("%-12s ", row_name)
            else
                ss = ss .. highsFormatToString("%s\n", row_name)
                highsFprintfString(file, log_options, ss)
                ss = "                    "
            end
        end
        if not skip then
            local lower = lp.row_lower_[iRow]
            local upper = lp.row_upper_[iRow]
            local value = have_value and solution.row_value[iRow] or 0
            local dual = have_dual and solution.row_dual[iRow] or 0
            local status_text = "  "
            local status_char = ""
            if have_basis then status_text, status_char = glpsolStatus(basis.row_status[iRow], lower, upper) end
            if raw then
                ss = ss .. highsFormatToString("%s ", status_char)
                local double_value = have_value and solution.row_value[iRow] or 0
                local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
                ss = ss .. highsFormatToString("%s ", double_string)
            else
                ss = ss .. highsFormatToString("%s ", status_text)
                ss = ss .. highsFormatToString("%13.6g ", math_abs(value) <= kGlpsolPrintAsZero and 0.0 or value)
                if lower > -kHighsInf then
                    ss = ss .. highsFormatToString("%13.6g ", lower)
                else
                    ss = ss .. highsFormatToString("%13s ", "")
                end
                if lower ~= upper and upper < kHighsInf then
                    ss = ss .. highsFormatToString("%13.6g ", upper)
                else
                    ss = ss .. highsFormatToString("%13s ", lower == upper and "=" or "")
                end
            end
            if have_dual then
                if raw then
                    local double_value = solution.row_dual[iRow]
                    local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
                    ss = ss .. highsFormatToString("%s", double_string)
                else
                    -- If the row is known to be basic, don't print the dual
                    -- value. If there's no basis, row cannot be known to be basic
                    local not_basic = have_basis
                    if have_basis then not_basic = basis.row_status[iRow] ~= HighsBasisStatus.kBasic end
                    if not_basic then
                        if math_abs(dual) <= kGlpsolPrintAsZero then
                            ss = ss .. highsFormatToString("%13s", "< eps")
                        else
                            ss = ss .. highsFormatToString("%13.6g ", dual)
                        end
                    end
                end
            end
            ss = ss .. highsFormatToString("\n")
            highsFprintfString(file, log_options, ss)
        end
    end

    if cost_row_location == lp.num_row_ + 1 then
        row_id = row_id + 1
        H.writeGlpsolCostRow(file, log_options, raw, is_mip, row_id, objective_name, info.objective_function_value)
    end
    if not raw then highsFprintfString(file, log_options, "\n") end

    if not raw then
        ss = highsFormatToString("   No. Column name  %s   Activity     Lower bound   Upper bound",
            have_basis and "St" or "  ")
        if have_dual then ss = ss .. highsFormatToString("    Marginal") end
        ss = ss .. highsFormatToString("\n")
        highsFprintfString(file, log_options, ss)
        ss = highsFormatToString("------ ------------ %s ------------- ------------- -------------",
            have_basis and "--" or "  ")
        if have_dual then ss = ss .. highsFormatToString(" -------------") end
        ss = ss .. highsFormatToString("\n")
        highsFprintfString(file, log_options, ss)
    end

    if raw then line_prefix = "j " end
    for iCol = 0, lp.num_col_ - 1 do
        local skip = false
        if raw then
            ss = highsFormatToString("%s%d ", line_prefix, iCol + 1)
            if is_mip then
                local double_value = have_value and solution.col_value[iCol] or 0
                local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
                ss = ss .. highsFormatToString("%s\n", double_string)
                highsFprintfString(file, log_options, ss)
                skip = true
            end
        else
            ss = highsFormatToString("%6d ", iCol + 1)
            local col_name = lp.col_names_[iCol]
            if #col_name <= 12 then
                ss = ss .. highsFormatToString("%-12s ", col_name)
            else
                ss = ss .. highsFormatToString("%s\n", col_name)
                highsFprintfString(file, log_options, ss)
                ss = "                    "
            end
        end
        if not skip then
            local lower = lp.col_lower_[iCol]
            local upper = lp.col_upper_[iCol]
            local value = have_value and solution.col_value[iCol] or 0
            local dual = have_dual and solution.col_dual[iCol] or 0
            local status_text = "  "
            local status_char = ""
            if have_basis then
                status_text, status_char = glpsolStatus(basis.col_status[iCol], lower, upper)
            elseif is_mip then
                if lp.integrality_[iCol] ~= HighsVarType.kContinuous then status_text = "* " end
            end
            if raw then
                ss = ss .. highsFormatToString("%s ", status_char)
                local double_value = have_value and solution.col_value[iCol] or 0
                local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
                ss = ss .. highsFormatToString("%s ", double_string)
            else
                ss = ss .. highsFormatToString("%s ", status_text)
                ss = ss .. highsFormatToString("%13.6g ", math_abs(value) <= kGlpsolPrintAsZero and 0.0 or value)
                if lower > -kHighsInf then
                    ss = ss .. highsFormatToString("%13.6g ", lower)
                else
                    ss = ss .. highsFormatToString("%13s ", "")
                end
                if lower ~= upper and upper < kHighsInf then
                    ss = ss .. highsFormatToString("%13.6g ", upper)
                else
                    ss = ss .. highsFormatToString("%13s ", lower == upper and "=" or "")
                end
            end
            if have_dual then
                if raw then
                    local double_value = solution.col_dual[iCol]
                    local double_string = highsDoubleToString(double_value, kHighsSolutionValueToStringTolerance)
                    ss = ss .. highsFormatToString("%s", double_string)
                else
                    -- If the column is known to be basic, don't print the dual
                    -- value. If there's no basis, column cannot be known to be
                    -- basic
                    local not_basic = have_basis
                    if have_basis then not_basic = basis.col_status[iCol] ~= HighsBasisStatus.kBasic end
                    if not_basic then
                        if math_abs(dual) <= kGlpsolPrintAsZero then
                            ss = ss .. highsFormatToString("%13s", "< eps")
                        else
                            ss = ss .. highsFormatToString("%13.6g ", dual)
                        end
                    end
                end
            end
            ss = ss .. highsFormatToString("\n")
            highsFprintfString(file, log_options, ss)
        end
    end
    if raw then
        highsFprintfString(file, log_options, "e o f\n")
        return
    end
    local errors = H.HighsPrimalDualErrors.new()
    local local_info = H.HighsInfo.new()
    local absolute_error_index
    local absolute_error_value
    local relative_error_index
    local relative_error_value
    H.getLpKktFailures(options, lp, solution, basis, local_info, errors, true)
    highsFprintfString(file, log_options, "\n")
    if is_mip then
        highsFprintfString(file, log_options, "Integer feasibility conditions:\n")
    else
        highsFprintfString(file, log_options, "Karush-Kuhn-Tucker optimality conditions:\n")
    end
    highsFprintfString(file, log_options, "\n")
    -- Primal residual
    absolute_error_value = errors.glpsol_max_primal_residual.absolute_value
    absolute_error_index = errors.glpsol_max_primal_residual.absolute_index + 1
    relative_error_value = errors.glpsol_max_primal_residual.relative_value
    relative_error_index = errors.glpsol_max_primal_residual.relative_index + 1
    if absolute_error_value == 0 then absolute_error_index = 0 end
    if relative_error_value == 0 then relative_error_index = 0 end
    ss = highsFormatToString("KKT.PE: max.abs.err = %.2e on row %d\n", absolute_error_value,
        absolute_error_index == 0 and 0 or absolute_error_index)
    highsFprintfString(file, log_options, ss)
    ss = highsFormatToString("        max.rel.err = %.2e on row %d\n", relative_error_value,
        absolute_error_index == 0 and 0 or relative_error_index)
    highsFprintfString(file, log_options, ss)
    ss = highsFormatToString("%8s%s\n", "", glpsolQuality(relative_error_value, "PRIMAL SOLUTION IS WRONG"))
    ss = ss .. "\n"
    highsFprintfString(file, log_options, ss)

    -- Primal infeasibility
    absolute_error_value = errors.glpsol_max_primal_infeasibility.absolute_value
    absolute_error_index = errors.glpsol_max_primal_infeasibility.absolute_index + 1
    relative_error_value = errors.glpsol_max_primal_infeasibility.relative_value
    relative_error_index = errors.glpsol_max_primal_infeasibility.relative_index + 1
    if absolute_error_value == 0 then absolute_error_index = 0 end
    if relative_error_value == 0 then relative_error_index = 0 end
    local on_col = absolute_error_index > 0 and absolute_error_index <= lp.num_col_
    ss = highsFormatToString("KKT.PB: max.abs.err = %.2e on %s %d\n", absolute_error_value,
        on_col and "column" or "row",
        absolute_error_index <= lp.num_col_ and absolute_error_index or (absolute_error_index - lp.num_col_))
    highsFprintfString(file, log_options, ss)
    on_col = relative_error_index > 0 and relative_error_index <= lp.num_col_
    ss = highsFormatToString("        max.rel.err = %.2e on %s %d\n", relative_error_value,
        on_col and "column" or "row",
        relative_error_index <= lp.num_col_ and relative_error_index or (relative_error_index - lp.num_col_))
    highsFprintfString(file, log_options, ss)
    ss = highsFormatToString("%8s%s\n", "", glpsolQuality(relative_error_value, "PRIMAL SOLUTION IS INFEASIBLE"))
    ss = ss .. "\n"
    highsFprintfString(file, log_options, ss)

    if have_dual then
        -- Dual residual
        absolute_error_value = errors.glpsol_max_dual_residual.absolute_value
        absolute_error_index = errors.glpsol_max_dual_residual.absolute_index + 1
        relative_error_value = errors.glpsol_max_dual_residual.relative_value
        relative_error_index = errors.glpsol_max_dual_residual.relative_index + 1
        if absolute_error_value == 0 then absolute_error_index = 0 end
        if relative_error_value == 0 then relative_error_index = 0 end
        ss = highsFormatToString("KKT.DE: max.abs.err = %.2e on column %d\n", absolute_error_value,
            absolute_error_index)
        ss = ss .. highsFormatToString("        max.rel.err = %.2e on column %d\n", relative_error_value,
            relative_error_index)
        ss = ss .. highsFormatToString("%8s%s\n", "", glpsolQuality(relative_error_value, "DUAL SOLUTION IS WRONG"))
        ss = ss .. "\n"
        highsFprintfString(file, log_options, ss)

        -- Dual infeasibility
        absolute_error_value = errors.glpsol_max_dual_infeasibility.absolute_value
        absolute_error_index = errors.glpsol_max_dual_infeasibility.absolute_index + 1
        relative_error_value = errors.glpsol_max_dual_infeasibility.relative_value
        relative_error_index = errors.glpsol_max_dual_infeasibility.relative_index + 1
        if absolute_error_value == 0 then absolute_error_index = 0 end
        if relative_error_value == 0 then relative_error_index = 0 end
        local on_col = absolute_error_index > 0 and absolute_error_index <= lp.num_col_
        ss = highsFormatToString("KKT.DB: max.abs.err = %.2e on %s %d\n", absolute_error_value,
            on_col and "column" or "row",
            absolute_error_index <= lp.num_col_ and absolute_error_index or (absolute_error_index - lp.num_col_))
        highsFprintfString(file, log_options, ss)
        on_col = relative_error_index > 0 and relative_error_index <= lp.num_col_
        ss = highsFormatToString("        max.rel.err = %.2e on %s %d\n", relative_error_value,
            on_col and "column" or "row",
            relative_error_index <= lp.num_col_ and relative_error_index or (relative_error_index - lp.num_col_))
        highsFprintfString(file, log_options, ss)
        ss = highsFormatToString("%8s%s\n", "", glpsolQuality(relative_error_value, "DUAL SOLUTION IS INFEASIBLE"))
        ss = ss .. "\n"
        highsFprintfString(file, log_options, ss)
    end
    highsFprintfString(file, log_options, "End of output\n")
end

function H.writeOldRawSolution(file, log_options, lp, basis, solution)
    local highsFprintfString, highsFormatToString = H.highsFprintfString, H.highsFormatToString
    local have_value = solution.value_valid
    local have_dual = solution.dual_valid
    local have_basis = basis.valid
    local use_col_value
    local use_row_value
    local use_col_dual
    local use_row_dual
    local use_col_status
    local use_row_status
    if have_value then
        use_col_value = solution.col_value
        use_row_value = solution.row_value
    end
    if have_dual then
        use_col_dual = solution.col_dual
        use_row_dual = solution.row_dual
    end
    if have_basis then
        use_col_status = basis.col_status
        use_row_status = basis.row_status
    end
    if not have_value and not have_dual and not have_basis then return end
    highsFprintfString(file, log_options, highsFormatToString(
        "%d %d : Number of columns and rows for primal or dual solution or basis\n", lp.num_col_, lp.num_row_))
    local ss
    if have_value then
        ss = highsFormatToString("T")
    else
        ss = highsFormatToString("F")
    end
    ss = ss .. highsFormatToString(" Primal solution\n")
    highsFprintfString(file, log_options, ss)
    if have_dual then
        ss = highsFormatToString("T")
    else
        ss = highsFormatToString("F")
    end
    ss = ss .. highsFormatToString(" Dual solution\n")
    highsFprintfString(file, log_options, ss)
    if have_basis then
        ss = highsFormatToString("T")
    else
        ss = highsFormatToString("F")
    end
    ss = ss .. highsFormatToString(" Basis\n")
    highsFprintfString(file, log_options, ss)
    highsFprintfString(file, log_options, "Columns\n")
    for iCol = 0, lp.num_col_ - 1 do
        ss = ""
        if have_value then ss = ss .. highsFormatToString("%.15g ", use_col_value[iCol]) end
        if have_dual then ss = ss .. highsFormatToString("%.15g ", use_col_dual[iCol]) end
        if have_basis then ss = ss .. highsFormatToString("%d", use_col_status[iCol]) end
        ss = ss .. highsFormatToString("\n")
        highsFprintfString(file, log_options, ss)
    end
    highsFprintfString(file, log_options, "Rows\n")
    for iRow = 0, lp.num_row_ - 1 do
        ss = ""
        if have_value then ss = ss .. highsFormatToString("%.15g ", use_row_value[iRow]) end
        if have_dual then ss = ss .. highsFormatToString("%.15g ", use_row_dual[iRow]) end
        if have_basis then ss = ss .. highsFormatToString("%d", use_row_status[iRow]) end
        ss = ss .. highsFormatToString("\n")
        highsFprintfString(file, log_options, ss)
    end
end

function H.checkedVarHighsNonbasicStatus(ideal_status, lower, upper)
    local checked_status
    if ideal_status == HighsBasisStatus.kLower or ideal_status == HighsBasisStatus.kZero then
        -- Looking to give status LOWER or ZERO
        if highs_isInfinity(-lower) then
            -- Lower bound is infinite
            if highs_isInfinity(upper) then
                -- Upper bound is infinite
                checked_status = HighsBasisStatus.kZero
            else
                -- Upper bound is finite
                checked_status = HighsBasisStatus.kUpper
            end
        else
            checked_status = HighsBasisStatus.kLower
        end
    else
        -- Looking to give status UPPER
        if highs_isInfinity(upper) then
            -- Upper bound is infinite
            if highs_isInfinity(-lower) then
                -- Lower bound is infinite
                checked_status = HighsBasisStatus.kZero
            else
                -- Upper bound is finite
                checked_status = HighsBasisStatus.kLower
            end
        else
            checked_status = HighsBasisStatus.kUpper
        end
    end
    return checked_status
end

-- Return a string representation of SolutionStatus
function H.utilSolutionStatusToString(solution_status)
    if solution_status == H.kSolutionStatusNone then
        return "None"
    elseif solution_status == H.kSolutionStatusInfeasible then
        return "Infeasible"
    elseif solution_status == H.kSolutionStatusFeasible then
        return "Feasible"
    else
        return "Unrecognised solution status"
    end
end

-- Return a string representation of HighsBasisStatus
function H.utilBasisStatusToString(basis_status)
    local status = H.StatusString.new()
    if basis_status == HighsBasisStatus.kLower then
        status.full_ = "At lower/fixed bound"
        status.s2_ = "LO"
    elseif basis_status == HighsBasisStatus.kBasic then
        status.full_ = "Basic"
        status.s2_ = "BS"
    elseif basis_status == HighsBasisStatus.kUpper then
        status.full_ = "At upper bound"
        status.s2_ = "UP"
    elseif basis_status == HighsBasisStatus.kZero then
        status.full_ = "Free at zero"
        status.s2_ = "ZE"
    elseif basis_status == HighsBasisStatus.kNonbasic then
        status.full_ = "Nonbasic"
        status.s2_ = "NB"
    else
        status.full_ = "Unrecognised solution status"
        status.s2_ = "??"
    end
    return status
end

-- Return a string representation of basis validity
function H.utilBasisValidityToString(basis_validity)
    if basis_validity ~= 0 then
        return "Valid"
    else
        return "Not valid"
    end
end

-- Return a string representation of HighsModelStatus.
function H.utilModelStatusToString(model_status)
    if model_status == HighsModelStatus.kNotset then
        return "Not Set"
    elseif model_status == HighsModelStatus.kLoadError then
        return "Load error"
    elseif model_status == HighsModelStatus.kModelError then
        return "Model error"
    elseif model_status == HighsModelStatus.kPresolveError then
        return "Presolve error"
    elseif model_status == HighsModelStatus.kSolveError then
        return "Solve error"
    elseif model_status == HighsModelStatus.kPostsolveError then
        return "Postsolve error"
    elseif model_status == HighsModelStatus.kModelEmpty then
        return "Empty"
    elseif model_status == HighsModelStatus.kMemoryLimit then
        return "Memory limit reached"
    elseif model_status == HighsModelStatus.kOptimal then
        return "Optimal"
    elseif model_status == HighsModelStatus.kInfeasible then
        return "Infeasible"
    elseif model_status == HighsModelStatus.kUnboundedOrInfeasible then
        return "Primal infeasible or unbounded"
    elseif model_status == HighsModelStatus.kUnbounded then
        return "Unbounded"
    elseif model_status == HighsModelStatus.kObjectiveBound then
        return "Bound on objective reached"
    elseif model_status == HighsModelStatus.kObjectiveTarget then
        return "Target for objective reached"
    elseif model_status == HighsModelStatus.kTimeLimit then
        return "Time limit reached"
    elseif model_status == HighsModelStatus.kIterationLimit then
        return "Iteration limit reached"
    elseif model_status == HighsModelStatus.kSolutionLimit then
        return "Solution limit reached"
    elseif model_status == HighsModelStatus.kInterrupt then
        return "Interrupted by user"
    elseif model_status == HighsModelStatus.kHighsInterrupt then
        return "Interrupted by HiGHS"
    elseif model_status == HighsModelStatus.kUnknown then
        return "Unknown"
    else
        return "Unrecognised HiGHS model status"
    end
end

function H.utilPresolveRuleTypeToString(rule_type)
    if rule_type == H.kPresolveRuleEmptyRow then
        return "Empty row"
    elseif rule_type == H.kPresolveRuleSingletonRow then
        return "Singleton row"
    elseif rule_type == H.kPresolveRuleRedundantRow then
        return "Redundant row"
    elseif rule_type == H.kPresolveRuleEmptyCol then
        return "Empty column"
    elseif rule_type == H.kPresolveRuleFixedCol then
        return "Fixed column"
    elseif rule_type == H.kPresolveRuleDominatedCol then
        return "Dominated column"
    elseif rule_type == H.kPresolveRuleForcingRow then
        return "Forcing row"
    elseif rule_type == H.kPresolveRuleForcingCol then
        return "Forcing column"
    elseif rule_type == H.kPresolveRuleFreeColSubstitution then
        return "Free column substitution"
    elseif rule_type == H.kPresolveRuleDoubletonEquation then
        return "Doubleton equation"
    elseif rule_type == H.kPresolveRuleDependentEquations then
        return "Dependent equations"
    elseif rule_type == H.kPresolveRuleDependentFreeCols then
        return "Dependent free columns"
    elseif rule_type == H.kPresolveRuleAggregator then
        return "Aggregator"
    elseif rule_type == H.kPresolveRuleParallelRowsAndCols then
        return "Parallel rows and columns"
    elseif rule_type == H.kPresolveRuleSparsify then
        return "Sparsify"
    elseif rule_type == H.kPresolveRuleProbing then
        return "Probing"
    elseif rule_type == H.kPresolveRuleEnumeration then
        return "Enumeration"
    elseif rule_type == H.kPresolveRuleDualFixing then
        return "Dual fixing"
    elseif rule_type == H.kPresolveRuleZeroCostSingleton then
        return "Zero cost singleton"
    elseif rule_type == H.kPresolveRuleColStuffing then
        return "Column stuffing"
    elseif rule_type == H.kPresolveRuleDualFixProbing then
        return "Dual-fixing probing"
    elseif rule_type == H.kPresolveRuleInitialSweep then
        return "Initial sweep"
    elseif rule_type == H.kPresolveRuleFourierMotzkin then
        return "Fourier-Motzkin"
    elseif rule_type == H.kPresolveRuleWeaklyDominatedCol then
        return "Weakly dominated column"
    end
    return "????"
end

function H.utilPostsolveStatusToString(postsolve_status)
    if postsolve_status == HighsPostsolveStatus.kNotPresolved then
        return "Not presolved"
    elseif postsolve_status == HighsPostsolveStatus.kNoPrimalSolutionError then
        return "Primal solution error"
    elseif postsolve_status == HighsPostsolveStatus.kSolutionRecovered then
        return "Solution recovered"
    elseif postsolve_status == HighsPostsolveStatus.kBasisError then
        return "Basis error"
    else
        return "Unrecognised HiGHS postsolve status"
    end
end

-- Deduce the HighsStatus value corresponding to a HighsModelStatus value.
function H.highsStatusFromHighsModelStatus(model_status)
    if model_status == HighsModelStatus.kNotset then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kLoadError then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kModelError then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kPresolveError then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kSolveError then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kPostsolveError then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kMemoryLimit then
        return HighsStatus.kError
    elseif model_status == HighsModelStatus.kModelEmpty then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kOptimal then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kInfeasible then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kUnboundedOrInfeasible then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kUnbounded then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kObjectiveBound then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kObjectiveTarget then
        return HighsStatus.kOk
    elseif model_status == HighsModelStatus.kTimeLimit then
        return HighsStatus.kWarning
    elseif model_status == HighsModelStatus.kIterationLimit then
        return HighsStatus.kWarning
    elseif model_status == HighsModelStatus.kSolutionLimit then
        return HighsStatus.kWarning
    elseif model_status == HighsModelStatus.kInterrupt then
        return HighsStatus.kWarning
    elseif model_status == HighsModelStatus.kHighsInterrupt then
        return HighsStatus.kWarning
    elseif model_status == HighsModelStatus.kUnknown then
        return HighsStatus.kWarning
    else
        return HighsStatus.kError
    end
end

-- util/stringutil: trim(str) with the default characters "\t\n\v\f\r "
local function trim(str) return (str:gsub("^[\t\n\v\f\r ]+", ""):gsub("[\t\n\v\f\r ]+$", "")) end

function H.findModelObjectiveName(lp, hessian)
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
