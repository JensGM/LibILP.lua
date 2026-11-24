-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/stringutil.cpp and stringutil.h, HiGHS 1.16.0. MIT licence.
--
-- Calling conventions of this file:
--
--   std::string&   A Lua string cannot be changed in place: the functions that
--                  change their argument in C++ (tolower, toupper, ltrim,
--                  rtrim, trim) return the new string.
--                    C++   trim(name);  name = trim(name);
--                    Lua   name = H.trim(name)
--   positions      A position in a string (the `start` and `end` arguments,
--                  the result of first_word_end) counts from 0, as in C++, so
--                  that the arithmetic of the callers is the original's.
--   is_empty       The overloads on a string and on a character are one
--                  function: a character is a string of length one.
--   joinString(begin, end, separator) on a pair of iterators is
--                  joinString(vector, separator) on a vector of strings.
--   HighsTextTable<NumCols> is H.HighsTextTable.new(headers): headers and rows
--                  are vectors of NumCols strings. sortRows<Column>() is
--                  sortRows(Column).
--
-- Also here, because the readers of MPS files need it and Lua has nothing like
-- it: H.atof, the atof of the C library.
local H = LibILP.highs

local string_find, string_sub, string_byte, string_lower, string_upper = string.find, string.sub, string.byte,
    string.lower, string.upper
local tonumber = tonumber

H.kDefaultNonChars = "\t\n\v\f\r "
local kDefaultNonChars = H.kDefaultNonChars
H.kLegalIntegerCharacters = "+-0123456789eE"
H.kLegalDoubleCharacters = ".+-0123456789eE"

-- A Lua pattern for one character that is in `chars`, and one for a
-- character that is not: what find_first_of and find_first_not_of look for.
local in_class = { [kDefaultNonChars] = "[\t\n\v\f\r ]" }
local not_in_class = { [kDefaultNonChars] = "[^\t\n\v\f\r ]" }

local function classes(chars)
    local inside = in_class[chars]
    if inside == nil then
        local body = chars:gsub("[%^%]%%%-]", "%%%0")
        inside = "[" .. body .. "]"
        in_class[chars] = inside
        not_in_class[chars] = "[^" .. body .. "]"
    end
    return inside, not_in_class[chars]
end

-- str.find_first_not_of(chars, pos): the position, from 0, or nil for npos
local function find_first_not_of(str, chars, pos)
    if chars == "" then return (pos or 0) < #str and (pos or 0) or nil end
    local _, outside = classes(chars)
    local found = string_find(str, outside, (pos or 0) + 1)
    return found and found - 1 or nil
end

-- str.find_first_of(chars, pos)
local function find_first_of(str, chars, pos)
    if chars == "" then return nil end
    local inside = classes(chars)
    local found = string_find(str, inside, (pos or 0) + 1)
    return found and found - 1 or nil
end

function H.tolower(str) return string_lower(str) end

function H.toupper(str) return string_upper(str) end

function H.ltrim(str, chars)
    chars = chars or kDefaultNonChars
    -- str.erase(0, str.find_first_not_of(chars));
    local first = find_first_not_of(str, chars)
    if first == nil then return "" end
    return string_sub(str, first + 1)
end

function H.rtrim(str, chars)
    chars = chars or kDefaultNonChars
    -- str.erase(str.find_last_not_of(chars) + 1);
    if chars == "" then return str end
    local inside = classes(chars)
    local last = #str
    while last > 0 and string_find(string_sub(str, last, last), inside) do last = last - 1 end
    return string_sub(str, 1, last)
end

function H.trim(str, chars) return H.ltrim(H.rtrim(str, chars), chars) end

-- bool is_empty(char c, const std::string& chars): c is one of chars.
-- bool is_empty(std::string& str, const std::string& chars): str has nothing but chars.
function H.is_empty(str, chars)
    chars = chars or kDefaultNonChars
    local pos = find_first_not_of(str, chars)
    if pos == nil or pos == #str then return true end
    return false
end

function H.is_end(str, end_, chars)
    chars = chars or kDefaultNonChars
    local pos = find_first_not_of(str, chars, end_)
    if pos == nil or pos == #str then return true end
    return false
end

function H.first_word_end(str, start)
    local chars = "\t\n\v\f\r "
    local next_word_start = find_first_not_of(str, chars, start)
    -- (find_first_of from npos finds nothing)
    local next_word_end = next_word_start and find_first_of(str, chars, next_word_start)
    if next_word_end == nil or next_word_end > #str then return #str end
    return next_word_end
end

function H.first_word(str, start)
    -- If start is (at least) the length of str, then next_word_start is
    -- negative, so there's no word, so return ""
    if start >= #str then return "" end
    local chars = "\t\n\v\f\r "
    local next_word_start = find_first_not_of(str, chars, start)
    -- assert(next_word_start != std::string::npos): the callers pass lines that do not end in white
    -- space. Where one does, C++ throws from substr; there is no word.
    if next_word_start == nil then return "" end
    local next_word_end = find_first_of(str, chars, next_word_start)
    if next_word_end == nil then return string_sub(str, next_word_start + 1) end
    return string_sub(str, next_word_start + 1, next_word_end)
end

function H.joinString(strings, separator)
    local joined = ""
    for index = 0, strings.n - 1 do
        if joined ~= "" then joined = joined .. separator end
        joined = joined .. strings[index]
    end
    return joined
end

-- check if substring is contained in str, case insensitive
function H.is_substring_case(str, substring)
    if not str or not substring then return false end
    local substring_len = #substring
    if substring_len == 0 then return true end
    local str_len = #str
    if substring_len > str_len then return false end
    return string_find(string_lower(str), string_lower(substring), 1, true) ~= nil
end

-- simple class for rendering aligned text table
local HighsTextTable = {}
HighsTextTable.__index = HighsTextTable
H.HighsTextTable = HighsTextTable

function HighsTextTable.new(headers)
    local self = setmetatable({ headers_ = headers, widths_ = H.vec(), rows_ = H.vec() }, HighsTextTable)
    self:resetWidths()
    return self
end

function HighsTextTable:addRow(row)
    H.vecPush(self.rows_, row)
    local widths_ = self.widths_
    for i = 0, self:numColumns() - 1 do widths_[i] = math.max(widths_[i], #row[i]) end
end

function HighsTextTable:clear()
    H.vecClear(self.rows_)
    self:resetWidths()
end

function HighsTextTable:render(separator)
    if separator == nil then separator = "  " end
    local NumCols = self:numColumns()
    local widths_ = self.widths_
    local rendered_table = {}

    rendered_table[#rendered_table + 1] = self:renderRow(self.headers_, separator)
    rendered_table[#rendered_table + 1] = "\n"

    -- render separator row
    rendered_table[#rendered_table + 1] = string.rep("-", widths_[0])

    for i = 1, NumCols - 1 do
        rendered_table[#rendered_table + 1] = separator
        rendered_table[#rendered_table + 1] = string.rep("-", widths_[i])
    end

    -- render rows
    for row_index = 0, self.rows_.n - 1 do
        rendered_table[#rendered_table + 1] = "\n"
        rendered_table[#rendered_table + 1] = self:renderRow(self.rows_[row_index], separator)
    end

    return table.concat(rendered_table)
end

function HighsTextTable:numColumns() return self.headers_.n end

function HighsTextTable:numRows() return self.rows_.n end

-- template <size_t Column> void sortRows(): std::sort, which is not stable. Here the rows that
-- compare equal keep their order.
function HighsTextTable:sortRows(Column)
    local rows_ = self.rows_
    for i = 1, rows_.n - 1 do
        local row = rows_[i]
        local j = i - 1
        while j >= 0 and row[Column] < rows_[j][Column] do
            rows_[j + 1] = rows_[j]
            j = j - 1
        end
        rows_[j + 1] = row
    end
end

function HighsTextTable:resetWidths()
    local widths_ = self.widths_
    for i = 0, self:numColumns() - 1 do widths_[i] = #self.headers_[i] end
    widths_.n = self:numColumns()
end

-- (the original appends to the string `out`; here the rendered row is returned)
function HighsTextTable:renderRow(row, separator)
    local out = {}
    for i = 0, self:numColumns() - 1 do
        if i > 0 then out[#out + 1] = separator end
        out[#out + 1] = row[i]
        out[#out + 1] = string.rep(" ", self.widths_[i] - #row[i])
    end
    return table.concat(out)
end

--------------------------------------------------------------------------
-- Not from stringutil: atof of the C library (<cstdlib>), which HMPSIO.cpp
-- and HMpsFF.cpp call. The value of the longest text at the start of `str`,
-- after white space, that is a number as strtod reads one: a decimal number,
-- a hexadecimal one, "inf", "infinity" or "nan" in any case. 0 if there is
-- none.
--------------------------------------------------------------------------
local kHexDigit = {}
for digit = 0, 9 do kHexDigit[48 + digit] = digit end
for digit = 10, 15 do
    kHexDigit[65 + digit - 10] = digit
    kHexDigit[97 + digit - 10] = digit
end

function H.atof(str)
    local pos = string_find(str, "[^\t\n\v\f\r ]")
    if pos == nil then return 0.0 end
    local sign = 1
    local c = string_byte(str, pos)
    if c == 43 or c == 45 then -- + -
        if c == 45 then sign = -1 end
        pos = pos + 1
        c = string_byte(str, pos)
    end
    if c == nil then return 0.0 end
    if c == 105 or c == 73 then -- i I
        if string_lower(string_sub(str, pos, pos + 2)) == "inf" then return sign * math.huge end
        return 0.0
    end
    if c == 110 or c == 78 then -- n N
        if string_lower(string_sub(str, pos, pos + 2)) == "nan" then return 0 / 0 end
        return 0.0
    end
    local second = string_byte(str, pos + 1)
    if c == 48 and (second == 120 or second == 88) then -- 0x
        -- a hexadecimal number: digits, a point, and a binary exponent after p
        local p = pos + 2
        local value, digits, scale = 0, 0, 0
        while kHexDigit[string_byte(str, p) or 0] do
            value = value * 16 + kHexDigit[string_byte(str, p)]
            digits = digits + 1
            p = p + 1
        end
        if string_byte(str, p) == 46 then
            p = p + 1
            while kHexDigit[string_byte(str, p) or 0] do
                value = value * 16 + kHexDigit[string_byte(str, p)]
                digits = digits + 1
                scale = scale - 4
                p = p + 1
            end
        end
        -- "0x" with no digit after it is the number 0, followed by an x
        if digits == 0 then return sign * 0.0 end
        local exponent = string.match(str, "^[pP]([+-]?%d+)", p)
        if exponent then scale = scale + tonumber(exponent) end
        return sign * math.ldexp(value, scale)
    end
    local mantissa = string.match(str, "^%d+%.?%d*", pos) or string.match(str, "^%.%d+", pos)
    if mantissa == nil then return 0.0 end
    local exponent = string.match(str, "^[eE][+-]?%d+", pos + #mantissa)
    return sign * tonumber(mantissa .. (exponent or ""))
end
