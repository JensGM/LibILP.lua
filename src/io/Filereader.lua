-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/Filereader.cpp and Filereader.h, HiGHS 1.16.0. MIT licence.
--
-- Files and the game. There is no `io` in the game, so nothing here opens a
-- file. The readers read from H.readFile(path), which returns the text of
-- the file or nil, and the writers write to the stream of H.fopen(path, "w")
-- (io/HighsIO), which hands its text to H.writeFile(path, text). The test
-- support sets H.readFile and H.writeFile; where they are missing, a file
-- cannot be opened: FilereaderRetcode.kFileNotFound and HighsStatus.kError,
-- as in HiGHS.
--
-- Next to every function that takes a file name there is one that takes or
-- returns the text itself, for callers that have the text and not a file:
--
--   reader:readModelFromFile(options, filename, model)       -> FilereaderRetcode
--   reader:readModelFromString(options, text, model, filename)   -> FilereaderRetcode
--       (filename is optional: the LP reader names it in its diagnostics)
--   reader:writeModelToFile(options, filename, model)        -> HighsStatus
--   reader:writeModelToString(options, model)                -> HighsStatus, text
--
-- `Filereader` itself is abstract in C++: H.Filereader holds its static
-- method only, H.Filereader.getFilereader(log_options, filename), which
-- returns a H.FilereaderMps or a H.FilereaderLp, or nil for NULL.
--
-- Compressed files: H.ZLIB_FOUND is not set (PORTING.md), so a .gz file
-- has no reader, as in a HiGHS built without zlib.
--
-- Load order: io/FilereaderMps and io/FilereaderLp are read from H when
-- getFilereader is called, so this file can come before them.
local H = LibILP.highs

local HighsLogType = H.HighsLogType

H.FilereaderRetcode = {
    kOk = 0,
    kWarning = 1,
    kFileNotFound = 2,
    kParserError = 3,
    kNotImplemented = 4,
    kTimeout = 5,
}
local FilereaderRetcode = H.FilereaderRetcode

local Filereader = {}
Filereader.__index = Filereader
H.Filereader = Filereader

-- std::string getFilenameExt(const std::string& filename) is in io/HighsIO.cpp: this is its code,
-- for where that file is not loaded
local function getFilenameExt(filename)
    if H.getFilenameExt then return H.getFilenameExt(filename) end
    local name = filename
    local found = name:match("^.*()%.")
    if found then
        name = name:sub(found + 1)
    else
        name = ""
    end
    return name
end

function Filereader.getFilereader(log_options, filename)
    local reader
    local extension = getFilenameExt(filename)
    if extension == "gz" then
        if H.ZLIB_FOUND then
            extension = getFilenameExt(filename:sub(1, #filename - 3))
        else
            H.highsLogUser(log_options, HighsLogType.kError, "HiGHS build without zlib support. Cannot read .gz file.\n",
                filename)
            reader = nil
        end
    end
    local lower_case_extension = extension
    lower_case_extension = lower_case_extension:lower()
    if lower_case_extension == "mps" then
        reader = H.FilereaderMps.new()
    elseif lower_case_extension == "lp" then
        reader = H.FilereaderLp.new()
    else
        reader = nil
    end
    return reader
end

function H.interpretFilereaderRetcode(log_options, filename, code)
    if code == FilereaderRetcode.kOk or code == FilereaderRetcode.kWarning then
    elseif code == FilereaderRetcode.kFileNotFound then
        H.highsLogUser(log_options, HighsLogType.kError, "File %s not found\n", filename)
    elseif code == FilereaderRetcode.kParserError then
        H.highsLogUser(log_options, HighsLogType.kError, "Parser error reading %s\n", filename)
    elseif code == FilereaderRetcode.kNotImplemented then
        H.highsLogUser(log_options, HighsLogType.kError, "Parser not implemented for %s", filename)
    elseif code == FilereaderRetcode.kTimeout then
        H.highsLogUser(log_options, HighsLogType.kError, "Parser reached timeout\n", filename)
    end
end

-- name.find_last_of(chars): the position, from 0, or nil for npos
local function find_last_of(name, pattern)
    local found = name:match("^.*()" .. pattern)
    return found and found - 1 or nil
end

function H.extractModelName(filename)
    -- Extract model name
    local name = filename
    local found = find_last_of(name, "[/\\]")
    if found ~= nil and found < #name then name = name:sub(found + 2) end
    found = find_last_of(name, "%.")
    -- name.substr(found + 1): the whole name when there is no dot (npos + 1 is 0)
    if name:sub((found or -1) + 2) == "gz" then
        -- name.erase(found, name.size() - found): without a dot the name is "gz", and all of it goes
        name = name:sub(1, found or 0)
        found = find_last_of(name, "%.")
    end
    if found ~= nil and found < #name then name = name:sub(1, found) end
    return name
end
