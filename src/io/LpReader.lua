-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/LpReader.cpp and LpReader.h, HiGHS 1.16.0. MIT licence.
--
-- Reader for the CPLEX LP file format
--
-- The reader is a hand-written recursive-descent parser for the following
-- grammar, which is based on the CPLEX LP format and the LP reader in
-- MathOptInterface.jl. Keywords are case-insensitive. `|` separates
-- alternatives, `[x]` means x is optional and `{x}` means x is repeated zero
-- or more times.
--
--   <file>          := { <section> } "end" | <empty>
--   <section>       := <objective> | <constraints> | <bounds> | <integers>
--                    | <binaries> | <semis>
--   <objective>     := ("minimize" | "maximize") [<name>] <expression>
--   <constraints>   := "subject to" { <constraint> }
--   <bounds>        := "bounds" { <bound> }
--   <integers>      := "general" { <identifier> }
--   <binaries>      := "binary" { <identifier> }
--   <semis>         := "semi-continuous" { <identifier> }
--
--   <constraint>    := [<name>] <expression> <comparison> <number> <newline>
--   <bound>         := <identifier> "free" <newline>
--                    | <identifier> <comparison> <number> <newline>
--                    | <number> <comparison> <identifier>
--                      [<comparison> <number>] <newline>
--
--   <name>          := (<identifier> | <number>) ":"
--   <expression>    := [<signs>] <term> { <signs> <term> }
--   <term>          := <constant> [["*"] <identifier>] | <identifier>
--                    | <quadratic>
--   <quadratic>     := "[" [[<signs>] <quad-term> { <signs> <quad-term> }] "]"
--                      ["/" "2"]
--   <quad-term>     := [<constant> ["*"]] <identifier>
--                      ("^" "2" | "*" <identifier>)
--   <number>        := [<signs>] (<constant> | "inf" | "infinity")
--   <signs>         := ("+" | "-") { "+" | "-" }
--   <comparison>    := "<" | "<=" | "=<" | ">" | ">=" | "=>" | "=" | "=="
--
-- Some details are handled by the lexer and not the grammar:
--
--  - Everything from a backslash to the end of the line is a comment.
--  - An identifier is only a section keyword if it is the first token on its
--    line and it isn't followed by ":", so `end: x >= 1` is a constraint
--    named "end". The keywords that are more than one token long are
--    "subject to", "such that" and "semi-continuous", and all of their
--    tokens must be on the same line.
--  - Identifiers can contain any printable character except whitespace and
--    the operators \ : + - * / ^ < > = [ ]. They cannot start with a digit
--    or "/", or with "." followed by a digit. This is more permissive than
--    CPLEX, so that names like "...100" written by HiGHS can be read.
--  - <newline> means the next token must be on a new line, or be the end of
--    the file.
--  - The quadratic part of the objective is 0.5 x'Qx. Without the "/ 2", the
--    bracketed terms are doubled.
--
-- Some things are syntactically valid, but are not supported by HiGHS, and
-- are reported as errors: quadratic constraints, SOS constraints, and
-- indicator constraints.
--
-- For backwards compatibility, a constant on the left-hand side of a
-- constraint is ignored with a warning, rather than being moved to the
-- right-hand side.
--
-- The port:
--
--   code = H.readLpFile(log_options, filename, model)           FilereaderRetcode
--   code = H.readLpFromString(log_options, text, model, filename)
--       the same, on the text of the file; `filename` (optional) is the name in the diagnostics
--
--   * The file. The original reads the file in chunks, as the lexer needs
--     them, and reads it again for the lines of its diagnostics. The port has
--     the whole text (H.readFile), so the lexer reads bytes of that string
--     and the diagnostics take their lines from it: the chunk buffer of the
--     Lexer (fill, buf_, keep_, chunk_, eof_) is not there. A compressed file
--     is read as it is, as by a HiGHS built without zlib.
--   * `throw ParseError` is error() with a table { diagnostic = }, caught by
--     pcall in readLpFile. Nothing in the parser yields, so the pcall is not
--     in the way of a solve that is spread over frames.
--   * A Token is a table that is not changed once it is made, so the copies
--     that C++ makes of one are the same table; where the original changes a
--     copy, the port makes one.
--   * Positions (Token.pos, Diagnostic.pos) are byte offsets from 0, as in
--     the original.
--   * Out-parameters are returned: name = self:parseName() (nil where the
--     original returns false), col, var = self:parseVariable(label),
--     section, num_tokens = self:keywordAt(i).
--   * The namespace lp_reader is not kept: its Lexer and Parser are local to
--     this file, as they are to LpReader.cpp.
--   * std::sort of the Hessian entries (Parser::finish), which is not stable,
--     is a stable sort here. Entries that are equal in column and row are
--     summed in the order of the file; in HiGHS the order is that of its
--     standard library's sort, so the sum of three or more repeated quadratic
--     terms can differ in its last bit from one build of HiGHS to another,
--     and from the port.
local H = LibILP.highs

local HighsLogType = H.HighsLogType
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local HessianFormat = H.HessianFormat
local FilereaderRetcode = H.FilereaderRetcode
local kHighsInf = H.kHighsInf
local vec, vecPush, vecClear, vecAssign = H.vec, H.vecPush, H.vecClear, H.vecAssign
local string_byte, string_sub, string_find, string_format, string_lower, string_rep = string.byte, string.sub,
    string.find, string.format, string.lower, string.rep
local math_min, math_max = math.min, math.max
local setmetatable, error, pcall, tonumber, type = setmetatable, error, pcall, tonumber, type

local TokenKind = {
    kIdentifier = 0,
    kNumber = 1,
    kPlus = 2,
    kMinus = 3,
    kTimes = 4,
    kDivide = 5,
    kPower = 6,
    kOpenBracket = 7,
    kCloseBracket = 8,
    kColon = 9,
    kLess = 10,
    kGreater = 11,
    kEqual = 12,
    kImplies = 13,
    kEndOfFile = 14,
}

-- struct Token {
--   TokenKind kind = TokenKind::kEndOfFile;
--   // Location of the token as a byte offset into the file, its length in
--   // bytes, and its line number
--   size_t pos = 0;
--   size_t len = 0;
--   size_t line = 1;
--   // Whether this is the first token on its line
--   bool line_start = false;
--   // The value of a kNumber token
--   double value = 0;
-- };
local function newToken()
    return { kind = TokenKind.kEndOfFile, pos = 0, len = 0, line = 1, line_start = false, value = 0 }
end

local function copyToken(token)
    return {
        kind = token.kind,
        pos = token.pos,
        len = token.len,
        line = token.line,
        line_start = token.line_start,
        value = token.value,
    }
end

-- An error or warning about a location in the file
--
-- struct Diagnostic { std::string message; size_t pos; size_t len; size_t line; std::string label; std::string help; };

-- Thrown when the file is not valid
--
-- struct ParseError { Diagnostic diagnostic; };
local ParseError = {}

-- Only this many warnings are printed
local kMaxWarnings = 10

-- The maximum number of tokens that the parser can look ahead. The parser
-- never peeks more than four tokens ahead, so this is generous. It must be a
-- power of two.
local kMaxLookahead = 8

local function isUtf8Continuation(c)
    -- (static_cast<unsigned char>(c) & 0xC0) == 0x80
    return c ~= nil and c >= 0x80 and c < 0xC0
end

-- The number of UTF-8 characters in text[begin, end)
local function countChars(text, begin, end_)
    local count = 0
    for i = begin, end_ - 1 do
        if not isUtf8Continuation(string_byte(text, i + 1)) then count = count + 1 end
    end
    return count
end

-- Render a diagnostic in the style of rustc:
--
--   <message>
--    --> <filename>:<line>:<column>
--     |
--   2 |  obj: x y
--     |         ^ <label>
--     |
--     = help: <help>
--
-- `line` is the text of the line that the diagnostic refers to, and
-- `line_pos` is the location of the start of the line in the file.
local function renderDiagnostic(filename, line, line_pos, d)
    local line_end = #line
    local pos = math_min(d.pos - line_pos, line_end)
    local column = 1 + countChars(line, 0, pos)
    -- Show at most kContext bytes either side of the token
    local kContext = 40
    local caret_end = math_min(pos + math_min(d.len, kContext), line_end)
    while caret_end < line_end and isUtf8Continuation(string_byte(line, caret_end + 1)) do caret_end = caret_end + 1 end
    local begin = 0
    if pos > kContext then
        begin = pos - kContext
        while begin < pos and isUtf8Continuation(string_byte(line, begin + 1)) do begin = begin + 1 end
    end
    local end_ = line_end
    if line_end - caret_end > kContext then
        end_ = caret_end + kContext
        while end_ > caret_end and isUtf8Continuation(string_byte(line, end_ + 1)) do end_ = end_ - 1 end
    end
    local excerpt = string_sub(line, begin + 1, end_)
    -- for (char& c : excerpt) if (static_cast<unsigned char>(c) < 0x20) c = ' ';
    excerpt = excerpt:gsub("[%z\001-\031]", " ")
    local caret_offset = countChars(line, begin, pos)
    if begin > 0 then
        excerpt = "..." .. excerpt
        caret_offset = caret_offset + 3
    end
    if end_ < line_end then excerpt = excerpt .. "..." end
    local num_caret = math_max(1, countChars(line, pos, caret_end))
    local line_str = string_format("%d", d.line)
    local gutter = string_rep(" ", #line_str)
    local out = d.message .. "\n"
    out = out .. gutter .. "--> " .. filename .. ":" .. line_str .. ":" .. string_format("%d", column) .. "\n"
    out = out .. gutter .. " |\n"
    out = out .. line_str .. " | " .. excerpt .. "\n"
    out = out .. gutter .. " | " .. string_rep(" ", caret_offset) .. string_rep("^", num_caret) .. " " .. d.label .. "\n"
    if d.help ~= "" then
        out = out .. gutter .. " |\n"
        out = out .. gutter .. " = help: " .. d.help .. "\n"
    end
    return out
end

-- Render diagnostics that are sorted by their location, reading the lines
-- that they refer to from the file
--
-- (`text` is the text of the file, which the original opens again)
local function renderDiagnostics(filename, text, diagnostics)
    local rendered = vec()
    if diagnostics.n == 0 then return rendered end
    local file_pos = 1
    local line = ""
    local line_number = 0
    local line_pos = 0
    local next_line_pos = 0
    for k = 0, diagnostics.n - 1 do
        local d = diagnostics[k]
        while line_number < d.line do
            -- line.clear(); std::getline(*file, line);
            line = ""
            if file_pos <= #text then
                local newline = string_find(text, "\n", file_pos, true)
                if newline then
                    line = string_sub(text, file_pos, newline - 1)
                    file_pos = newline + 1
                else
                    line = string_sub(text, file_pos)
                    file_pos = #text + 1
                end
            end
            line_pos = next_line_pos
            next_line_pos = next_line_pos + #line + 1
            line_number = line_number + 1
        end
        local line_text = line
        -- text.erase(text.find_last_not_of('\r') + 1);
        local last = #line_text
        while last > 0 and string_byte(line_text, last) == 13 do last = last - 1 end
        line_text = string_sub(line_text, 1, last)
        vecPush(rendered, renderDiagnostic(filename, line_text, line_pos, d))
    end
    return rendered
end

local function isDigit(c) return c >= 48 and c <= 57 end

-- return c > 0x20 && c != 0x7F && std::strchr("\\:+-*^<>=[]", c) == nullptr;
local kOperator = {}
for _, c in ipairs({ string_byte("\\:+-*^<>=[]", 1, -1) }) do kOperator[c] = true end

local function isIdentifierChar(c) return c > 0x20 and c ~= 0x7F and not kOperator[c] end

-- Lexer::lex() checks for a number before an identifier, so this doesn't need
-- to exclude digits
local function isIdentifierStart(c) return isIdentifierChar(c) and c ~= 47 end

local Lexer = {}
Lexer.__index = Lexer

-- explicit Lexer(std::istream& in): `text` is the text of the file
function Lexer.new(text)
    return setmetatable({
        text_ = text,
        -- The location of the lexer
        pos_ = 0,
        line_ = 1,
        line_start_ = true,
        -- The end of the most recent token, where the end of the file is reported
        last_end_ = 0,
        last_line_ = 1,
        -- The tokens that have been lexed but not yet consumed, as a ring buffer of
        -- num_tokens_ tokens starting at first_token_
        tokens_ = {},
        first_token_ = 0,
        num_tokens_ = 0,
    }, Lexer)
end

-- Look at the token n places ahead, without consuming it. References stay
-- valid until the token is consumed.
function Lexer:peek(n)
    n = n or 0
    local tokens_ = self.tokens_
    while self.num_tokens_ <= n do
        tokens_[(self.first_token_ + self.num_tokens_) % kMaxLookahead] = self:lex()
        self.num_tokens_ = self.num_tokens_ + 1
    end
    return tokens_[(self.first_token_ + n) % kMaxLookahead]
end

function Lexer:next()
    local token = self:peek()
    self.first_token_ = (self.first_token_ + 1) % kMaxLookahead
    self.num_tokens_ = self.num_tokens_ - 1
    return token
end

-- The text of a token
--
-- (const char* data(const Token&) and std::string text(const Token&) are the one function)
function Lexer:text(token) return string_sub(self.text_, token.pos + 1, token.pos + token.len) end

-- The byte at `pos`, or -1 at the end of the file
function Lexer:at(pos) return string_byte(self.text_, pos + 1) or -1 end

function Lexer:lex()
    local text_ = self.text_
    -- Skip whitespace and comments
    local pos_ = self.pos_
    local c = string_byte(text_, pos_ + 1) or -1
    while c >= 0 do
        if c == 92 then -- '\\'
            while c >= 0 and c ~= 10 do
                pos_ = pos_ + 1
                c = string_byte(text_, pos_ + 1) or -1
            end
            -- continue
        else
            if c == 10 then
                self.line_ = self.line_ + 1
                self.line_start_ = true
            elseif c == 32 or c == 9 then
                -- Performance optimization: special case the most common ASCII whitespace
                -- to avoid calling std::isspace(c)
            elseif 0x21 <= c and c <= 0x7E then
                -- Performance optimization: special case ASCII characters that are not
                -- whitespace to avoid calling std::isspace(c)
                break
            elseif not (c >= 9 and c <= 13) then -- !std::isspace(c)
                break
            end
            pos_ = pos_ + 1
            c = string_byte(text_, pos_ + 1) or -1
        end
    end
    self.pos_ = pos_
    local token = newToken()
    if c < 0 then
        -- kEndOfFile
        token.pos = self.last_end_
        token.line = self.last_line_
        return token
    end
    token.pos = pos_
    token.line = self.line_
    token.line_start = self.line_start_
    self.line_start_ = false
    token.len = 1
    local next = string_byte(text_, pos_ + 2) or -1
    if isDigit(c) or (c == 46 and isDigit(next)) then
        self:lexNumber(token)
    elseif isIdentifierStart(c) then
        token.kind = TokenKind.kIdentifier
        -- while (isIdentifierChar(at(pos_ + token.len))) token.len++;
        local len = 1
        local b = string_byte(text_, pos_ + len + 1)
        while b and b > 0x20 and b ~= 0x7F and not kOperator[b] do
            len = len + 1
            b = string_byte(text_, pos_ + len + 1)
        end
        token.len = len
    elseif c == 43 then -- '+'
        token.kind = TokenKind.kPlus
    elseif c == 45 then -- '-'
        token.kind = TokenKind.kMinus
        if next == 62 then -- '>'
            token.kind = TokenKind.kImplies
            token.len = 2
        end
    elseif c == 42 then -- '*'
        token.kind = TokenKind.kTimes
    elseif c == 47 then -- '/'
        token.kind = TokenKind.kDivide
    elseif c == 94 then -- '^'
        token.kind = TokenKind.kPower
    elseif c == 91 then -- '['
        token.kind = TokenKind.kOpenBracket
    elseif c == 93 then -- ']'
        token.kind = TokenKind.kCloseBracket
    elseif c == 58 then -- ':'
        token.kind = TokenKind.kColon
    elseif c == 60 or c == 62 then
        -- <, <=, >, >=
        token.kind = c == 60 and TokenKind.kLess or TokenKind.kGreater
        if next == 61 then token.len = 2 end
    elseif c == 61 then
        -- =, ==, =<, =>
        token.kind = TokenKind.kEqual
        if next == 60 then token.kind = TokenKind.kLess end
        if next == 62 then token.kind = TokenKind.kGreater end
        if next == 61 or next == 60 or next == 62 then token.len = 2 end
    else
        -- Only control characters can get here
        local shown = string_format("0x%02X", c)
        error(setmetatable({
            diagnostic = {
                message = "unexpected control character " .. shown,
                pos = pos_,
                len = 1,
                line = self.line_,
                label = "this character is not valid in an LP file",
                help = "",
            },
        }, ParseError), 0)
    end
    self.pos_ = pos_ + token.len
    self.last_end_ = self.pos_
    self.last_line_ = self.line_
    return token
end

-- <constant> := <digits> ["." [<digits>]] [<exponent>]
--             | "." <digits> [<exponent>]
-- <exponent> := ("e" | "E") ["+" | "-"] <digits>
function Lexer:lexNumber(token)
    local end_ = self.pos_
    while isDigit(self:at(end_)) do end_ = end_ + 1 end
    if self:at(end_) == 46 then -- '.'
        end_ = end_ + 1
        while isDigit(self:at(end_)) do end_ = end_ + 1 end
    end
    local e = self:at(end_)
    if e == 101 or e == 69 then -- 'e' 'E'
        local exponent = end_ + 1
        local sign = self:at(exponent)
        if sign == 43 or sign == 45 then exponent = exponent + 1 end
        if isDigit(self:at(exponent)) then
            end_ = exponent
            while isDigit(self:at(end_)) do end_ = end_ + 1 end
        end
    end
    token.kind = TokenKind.kNumber
    token.len = end_ - self.pos_
    -- std::strtod(text(token).c_str(), nullptr)
    token.value = tonumber(self:text(token)) or H.atof(self:text(token))
end

local Section = {
    kNone = 0,
    kMinimize = 1,
    kMaximize = 2,
    kConstraints = 3,
    kBounds = 4,
    kGeneral = 5,
    kBinary = 6,
    kSemi = 7,
    kSos = 8,
    kEnd = 9,
}

-- Parses an LP file, building the model as it goes
local Parser = {}
Parser.__index = Parser

-- Parser(std::istream& in, HighsModel& model): `text` is the text of the file
function Parser.new(text, model)
    local self = setmetatable({
        lexer_ = Lexer.new(text),
        lp_ = model.lp_,
        hessian_ = model.hessian_,
        warnings_ = vec(),
        num_warnings_ = 0,

        -- col_index_ stores column indices, and hashes and compares them by the
        -- column names in lp_, so the names are not stored twice.
        --
        -- (std::unordered_set<HighsInt, NameHash, NameEqual>: a Lua table from name to column)
        col_index_ = {},

        has_integrality_ = false,
        binary_cols_ = vec(),
        -- (std::vector<HessianEntry>: three vectors, of the columns, the rows and the values)
        hessian_col_ = vec(),
        hessian_row_ = vec(),
        hessian_value_ = vec(),

        -- Whether a row has been given a name beginning kRowPrefix, and whether a
        -- row has a name beginning kRowPrefix in the file
        used_prefix_ = false,
        prefix_ok_ = true,

        -- The entries of the current row
        --
        -- (std::vector<RowEntry>: three vectors, of col, value and repeated)
        row_entry_col_ = vec(),
        row_entry_value_ = vec(),
        row_entry_repeated_ = vec(),
        row_has_constant_ = false,
        -- For each column, its position in row_entries_, or -1
        col_slot_ = vec(),
    }, Parser)
    self.lp_.a_matrix_.format_ = MatrixFormat.kRowwise
    vecAssign(self.lp_.a_matrix_.start_, 1, 0)
    return self
end

-- The first kMaxWarnings warnings, in order of their location
function Parser:warnings() return self.warnings_ end

function Parser:numWarnings() return self.num_warnings_ end

local kRowPrefix = "HiGHS_R"

function Parser:equalsIgnoreCase(token, lower)
    if token.len ~= #lower then return false end
    return string_lower(self.lexer_:text(token)) == lower
end

-- The section keywords that are one token long
local kKeywords = {
    { "minimize", Section.kMinimize },
    { "minimise", Section.kMinimize },
    { "minimum", Section.kMinimize },
    { "min", Section.kMinimize },
    { "maximize", Section.kMaximize },
    { "maximise", Section.kMaximize },
    { "maximum", Section.kMaximize },
    { "max", Section.kMaximize },
    { "st", Section.kConstraints },
    { "s.t.", Section.kConstraints },
    { "st.", Section.kConstraints },
    { "bounds", Section.kBounds },
    { "bound", Section.kBounds },
    { "general", Section.kGeneral },
    { "generals", Section.kGeneral },
    { "gen", Section.kGeneral },
    { "integer", Section.kGeneral },
    { "integers", Section.kGeneral },
    { "binary", Section.kBinary },
    { "binaries", Section.kBinary },
    { "bin", Section.kBinary },
    { "semi", Section.kSemi },
    { "semis", Section.kSemi },
    { "sos", Section.kSos },
    { "end", Section.kEnd },
}
-- (the same, for a look-up by the word in lower case: the keywords are all different, so the first
-- match of the loop over kKeywords is the only one)
local kKeywordSection = {}
for _, keyword in ipairs(kKeywords) do kKeywordSection[keyword[1]] = keyword[2] end

local function isComparison(token)
    return token.kind == TokenKind.kLess or token.kind == TokenKind.kGreater or token.kind == TokenKind.kEqual
end

local function isSign(token) return token.kind == TokenKind.kPlus or token.kind == TokenKind.kMinus end

-- If the tokens from position i are a section keyword, return the section and
-- set num_tokens to the number of tokens in the keyword
--
-- Section keywordAt(size_t i, size_t& num_tokens): returns section, num_tokens (nil where the
-- original leaves num_tokens as it was)
function Parser:keywordAt(i)
    local lexer_ = self.lexer_
    local token = lexer_:peek(i)
    if token.kind ~= TokenKind.kIdentifier or not token.line_start then return Section.kNone, nil end
    -- A keyword followed by ":" is a name
    local second = lexer_:peek(i + 1)
    if second.kind == TokenKind.kColon then return Section.kNone, nil end
    -- (no keyword is longer than ten characters)
    if token.len > 10 then return Section.kNone, 1 end
    local word = string_lower(lexer_:text(token))
    local num_tokens = 2
    if (word == "subject" and self:equalsIgnoreCase(second, "to")) or
        (word == "such" and self:equalsIgnoreCase(second, "that")) then
        return second.line_start and Section.kNone or Section.kConstraints, num_tokens
    end
    num_tokens = 3
    -- "semi-continuous", possibly with spaces, but on one line
    if word == "semi" and second.kind == TokenKind.kMinus and not second.line_start then
        local third = lexer_:peek(i + 2)
        if third.kind == TokenKind.kIdentifier and not third.line_start and self:equalsIgnoreCase(third, "continuous") then
            return Section.kSemi, num_tokens
        end
    end
    num_tokens = 1
    -- for (const auto& keyword : kKeywords) if (equalsIgnoreCase(token, keyword.first)) return keyword.second;
    local section = kKeywordSection[word]
    if section then return section, num_tokens end
    return Section.kNone, num_tokens
end

function Parser:atKeyword()
    local section = self:keywordAt(0)
    return section ~= Section.kNone
end

function Parser:atSectionEnd() return self.lexer_:peek().kind == TokenKind.kEndOfFile or self:atKeyword() end

-- static std::string quote(const char* data, size_t len): `data` is the text itself
local function quote(data)
    local len = #data
    local kMaxLength = 30
    if len <= kMaxLength then return "`" .. data .. "`" end
    len = kMaxLength
    -- Back up to the start of a UTF-8 character, unless there isn't one (the
    -- token is invalid UTF-8)
    while len > 0 and isUtf8Continuation(string_byte(data, len + 1)) do len = len - 1 end
    if len == 0 then len = kMaxLength end
    return "`" .. string_sub(data, 1, len) .. "...`"
end

function Parser:describe(token)
    if token.kind == TokenKind.kEndOfFile then return "end of file" end
    return quote(self.lexer_:text(token))
end

-- If the token would be a section keyword at the start of a line, explain
-- that keywords must start a line
function Parser:keywordHelp(token)
    if token.kind ~= TokenKind.kIdentifier or token.line_start or not self:isKeywordWord(token) then return "" end
    return "section keywords like " .. self:describe(token) .. " must be at the start of a line"
end

-- Whether the token is a section keyword, or the first word of one
function Parser:isKeywordWord(token)
    if self:equalsIgnoreCase(token, "subject") or self:equalsIgnoreCase(token, "such") then return true end
    for _, keyword in ipairs(kKeywords) do
        if self:equalsIgnoreCase(token, keyword[1]) then return true end
    end
    return false
end

-- [[noreturn]] void error(const Token& token, const std::string& message, const std::string& label,
--                         const std::string& help = "") const
function Parser:error(token, message, label, help)
    error(setmetatable({
        diagnostic = {
            message = message,
            pos = token.pos,
            len = token.len,
            line = token.line,
            label = label,
            help = help or "",
        },
    }, ParseError), 0)
end

function Parser:warning(token, message, label, help)
    local num_warnings = self.num_warnings_
    self.num_warnings_ = num_warnings + 1
    if num_warnings < kMaxWarnings then
        vecPush(self.warnings_, {
            message = message,
            pos = token.pos,
            len = token.len,
            line = token.line,
            label = label,
            help = help,
        })
    end
end

-- The index of the column named by the token, adding the column if it is new
function Parser:getColumn(token)
    local query_ = self.lexer_:text(token)
    local it = self.col_index_[query_]
    if it ~= nil then return it end
    local lp_ = self.lp_
    local col = lp_.col_names_.n
    vecPush(lp_.col_names_, query_)
    self.col_index_[query_] = col
    vecPush(lp_.col_cost_, 0)
    vecPush(lp_.col_lower_, 0)
    vecPush(lp_.col_upper_, kHighsInf)
    vecPush(lp_.integrality_, HighsVarType.kContinuous)
    vecPush(self.col_slot_, -1)
    return col
end

-- Parse the file. Throws ParseError if the file is not valid, in which
-- case the model is incomplete.
function Parser:parse()
    local lexer_, lp_ = self.lexer_, self.lp_
    -- An empty file (or one with only comments) is an empty model
    if lexer_:peek().kind == TokenKind.kEndOfFile then return end
    local have_objective = false
    local objective_line = 0
    while true do
        local token = lexer_:peek()
        local section, num_tokens = self:keywordAt(0)
        num_tokens = num_tokens or 0
        if section == Section.kNone then
            -- Each section consumes everything up to the next keyword, so we can
            -- only get here at the start or the end of the file.
            if token.kind == TokenKind.kEndOfFile then
                self:error(token, "expected `end`, found end of file", "expected `end` after this",
                    "an LP file must finish with the keyword `end`")
            end
            self:error(token, "expected a section keyword, found " .. self:describe(token),
                "expected a keyword like `minimize` or `maximize`", "an LP file must start with a section keyword")
        end
        for i = 0, num_tokens - 1 do lexer_:next() end
        if section == Section.kMinimize or section == Section.kMaximize then
            if have_objective then
                self:error(token, "the objective is defined more than once", "second objective section",
                    "the first objective section is on line " .. string_format("%d", objective_line))
            end
            have_objective = true
            objective_line = token.line
            lp_.sense_ = section == Section.kMinimize and ObjSense.kMinimize or ObjSense.kMaximize
            self:parseObjective()
        elseif section == Section.kConstraints then
            while not self:atSectionEnd() do self:parseConstraint() end
        elseif section == Section.kBounds then
            while not self:atSectionEnd() do self:parseBound() end
        elseif section == Section.kGeneral or section == Section.kBinary or section == Section.kSemi then
            self:parseVariableList(section)
        elseif section == Section.kSos then
            self:error(token, "SOS constraints are not supported by HiGHS", "SOS section")
        else
            -- Section::kEnd
            local after = lexer_:peek()
            if after.kind ~= TokenKind.kEndOfFile then
                self:error(after, "expected end of file, found " .. self:describe(after),
                    "unexpected content after `end`")
            end
            return
        end
    end
end

-- <name> := (<identifier> | <number>) ":"
--
-- bool parseName(std::string& name): returns the name, or nil for false
function Parser:parseName()
    local lexer_ = self.lexer_
    local kind = lexer_:peek(0).kind
    if (kind ~= TokenKind.kIdentifier and kind ~= TokenKind.kNumber) or lexer_:peek(1).kind ~= TokenKind.kColon then
        return nil
    end
    local name = lexer_:text(lexer_:next())
    lexer_:next() -- :
    return name
end

-- <number> := [<signs>] (<constant> | "inf" | "infinity")
function Parser:parseNumber(label)
    local lexer_ = self.lexer_
    local sign = 1
    while isSign(lexer_:peek()) do
        if lexer_:next().kind == TokenKind.kMinus then sign = -sign end
    end
    local token = lexer_:peek()
    if token.kind == TokenKind.kNumber then
        lexer_:next()
        return sign * token.value
    end
    if token.kind == TokenKind.kIdentifier and
        (self:equalsIgnoreCase(token, "inf") or self:equalsIgnoreCase(token, "infinity")) then
        lexer_:next()
        return sign * kHighsInf
    end
    self:error(token, "expected a number, found " .. self:describe(token), label, self:keywordHelp(token))
end

-- HighsInt parseVariable(const std::string& label, Token& var): returns col, var
function Parser:parseVariable(label)
    local var = self.lexer_:peek()
    if var.kind ~= TokenKind.kIdentifier or self:atKeyword() then
        self:error(var, "expected a variable, found " .. self:describe(var), label)
    end
    return self:getColumn(self.lexer_:next()), var
end

-- The next token must be on a new line
function Parser:checkNewLine(label, help)
    local token = self.lexer_:peek()
    if token.kind ~= TokenKind.kEndOfFile and not token.line_start then
        self:error(token, "expected a new line, found " .. self:describe(token), label, help)
    end
end

-- <objective> := ("minimize" | "maximize") [<name>] <expression>
function Parser:parseObjective()
    local name = self:parseName()
    if name ~= nil then self.lp_.objective_name_ = name end
    self:parseExpression(true)
end

-- <expression> := [<signs>] <term> { <signs> <term> }
--
-- In the objective, the expression ends at the next section. In a
-- constraint, it ends at the comparison operator.
function Parser:parseExpression(objective)
    local lexer_ = self.lexer_
    local first = true
    while true do
        local token = lexer_:peek()
        if token.kind == TokenKind.kEndOfFile or self:atKeyword() or (not objective and isComparison(token)) then
            return
        end
        local has_sign = false
        local sign = 1
        while isSign(lexer_:peek()) do
            if lexer_:next().kind == TokenKind.kMinus then sign = -sign end
            has_sign = true
        end
        if not first and not has_sign then
            local help = self:keywordHelp(token)
            local next = lexer_:peek(1)
            if token.kind == TokenKind.kNumber and next.kind == TokenKind.kIdentifier and
                next.pos == token.pos + token.len then
                local name = copyToken(token)
                name.len = name.len + next.len
                help = self:describe(name) .. " looks like a name, but names cannot start with a digit"
            end
            if help == "" then help = "terms in an expression must be separated by `+` or `-`" end
            self:error(token, "expected `+` or `-`, found " .. self:describe(token), "expected `+` or `-` before this",
                help)
        end
        self:parseTerm(sign, objective, token)
        first = false
    end
end

-- <term> := <constant> [["*"] <identifier>] | <identifier> | <quadratic>
--
-- `start` is the first token of the term, including any signs
function Parser:parseTerm(sign, objective, start)
    local lexer_ = self.lexer_
    local token = lexer_:peek()
    local has_sign = start.pos ~= token.pos
    if token.kind == TokenKind.kNumber then
        lexer_:next()
        local coef = sign * token.value
        local next = lexer_:peek()
        if next.kind == TokenKind.kTimes then
            lexer_:next()
            local col, var = self:parseVariable("expected a variable after `*`")
            self:addVariableTerm(col, var, coef, objective)
        elseif next.kind == TokenKind.kIdentifier and not self:atKeyword() then
            local var = lexer_:next()
            self:addVariableTerm(self:getColumn(var), var, coef, objective)
        elseif next.kind == TokenKind.kOpenBracket then
            self:error(next, "expected `+` or `-`, found `[`", "expected `+` or `-` before this",
                "a coefficient cannot multiply `[ ]`; move it inside the brackets")
        elseif objective then
            self.lp_.offset_ = self.lp_.offset_ + coef
        elseif coef ~= 0 and not self.row_has_constant_ then
            -- Ignore the constant, for backwards compatibility
            self.row_has_constant_ = true
            local constant = copyToken(start)
            constant.len = token.pos + token.len - start.pos
            self:warning(constant, "a constant on the left-hand side of a constraint is ignored",
                "this constant is ignored", "move the constant to the right-hand side")
        end
    elseif token.kind == TokenKind.kIdentifier and not self:atKeyword() then
        local var = lexer_:next()
        self:addVariableTerm(self:getColumn(var), var, sign, objective)
    elseif token.kind == TokenKind.kOpenBracket then
        if not objective then
            self:error(token, "quadratic constraints are not supported by HiGHS", "quadratic term in a constraint")
        end
        self:parseQuadratic(sign)
    else
        self:error(token, "expected a term, found " .. self:describe(token),
            has_sign and "expected a number, a variable, or `[` after the sign" or
            "expected a number, a variable, or `[`",
            token.kind == TokenKind.kIdentifier and
            (self:describe(token) .. " is a section keyword because it is at the start of a line") or "")
    end
end

function Parser:addVariableTerm(col, var, coef, objective)
    local lp_ = self.lp_
    if objective then
        lp_.col_cost_[col] = lp_.col_cost_[col] + coef
    else
        -- Sum repeated variables, warning once for each repeated variable
        local slot = self.col_slot_[col]
        if slot < 0 then
            slot = self.row_entry_col_.n
            self.col_slot_[col] = slot
            vecPush(self.row_entry_col_, col)
            vecPush(self.row_entry_value_, coef)
            vecPush(self.row_entry_repeated_, false)
        else
            if not self.row_entry_repeated_[slot] then
                self:warning(var, "variable " .. quote(lp_.col_names_[col]) .. " appears more than once in this constraint",
                    "repeated here", "the coefficients are summed")
            end
            self.row_entry_repeated_[slot] = true
            self.row_entry_value_[slot] = self.row_entry_value_[slot] + coef
        end
    end
    local next = self.lexer_:peek()
    if next.kind == TokenKind.kTimes or next.kind == TokenKind.kPower then
        self:error(next, "quadratic terms must be inside `[` and `]`",
            "unexpected " .. self:describe(next) .. " outside `[ ]`")
    end
end

-- <quadratic> := "[" [[<signs>] <quad-term> { <signs> <quad-term> }] "]"
--                ["/" "2"]
function Parser:parseQuadratic(sign)
    local lexer_ = self.lexer_
    local open = lexer_:next()
    -- The bracketed terms are q(x). With "/ 2" they are q(x) / 2 = 0.5 x'Qx,
    -- so x'Qx = q(x), otherwise x'Qx = 2 q(x). We don't know which until the
    -- end, so add the terms of 2 q(x), and halve them if there is a "/ 2".
    local first_entry = self.hessian_value_.n
    local first = true
    while lexer_:peek().kind ~= TokenKind.kCloseBracket do
        local token = lexer_:peek()
        if token.kind == TokenKind.kEndOfFile or self:atKeyword() then
            self:error(token, "expected `]`, found " .. self:describe(token), "expected `]` before this",
                "the `[` on line " .. string_format("%d", open.line) .. " is never closed")
        end
        local has_sign = false
        local term_sign = sign
        while isSign(lexer_:peek()) do
            if lexer_:next().kind == TokenKind.kMinus then term_sign = -term_sign end
            has_sign = true
        end
        if not first and not has_sign then
            self:error(token, "expected `+`, `-`, or `]`, found " .. self:describe(token),
                "expected `+` or `-` before this", "terms in an expression must be separated by `+` or `-`")
        end
        self:parseQuadraticTerm(term_sign, 2)
        first = false
    end
    lexer_:next() -- ]
    if lexer_:peek().kind == TokenKind.kDivide then
        lexer_:next()
        local two = lexer_:peek()
        if two.kind ~= TokenKind.kNumber or two.value ~= 2 then
            self:error(two, "expected `2`, found " .. self:describe(two), "expected `2` after `/`",
                "the quadratic part of the objective can only be divided by 2")
        end
        lexer_:next()
        local hessian_value_ = self.hessian_value_
        for i = first_entry, hessian_value_.n - 1 do hessian_value_[i] = hessian_value_[i] / 2 end
    end
end

-- <quad-term> := [<constant> ["*"]] <identifier>
--                ("^" "2" | "*" <identifier>)
function Parser:parseQuadraticTerm(sign, scale)
    local lexer_ = self.lexer_
    local coef = sign * scale
    if lexer_:peek().kind == TokenKind.kNumber then
        coef = coef * lexer_:next().value
        if lexer_:peek().kind == TokenKind.kTimes then lexer_:next() end
    end
    local col1 = self:parseVariable("expected a variable in this term")
    local op = lexer_:peek()
    local col2 = col1
    if op.kind == TokenKind.kPower then
        lexer_:next()
        local two = lexer_:peek()
        if two.kind ~= TokenKind.kNumber or two.value ~= 2 then
            self:error(two, "expected `2`, found " .. self:describe(two), "expected `2` after `^`",
                "only squared terms like `x ^ 2` are supported")
        end
        lexer_:next()
    elseif op.kind == TokenKind.kTimes then
        lexer_:next()
        col2 = self:parseVariable("expected a variable after `*`")
    else
        self:error(op, "expected `^` or `*`, found " .. self:describe(op), "expected `^ 2` or `* <variable>`",
            "linear terms must be outside `[` and `]`")
    end
    self:addHessianEntry(col1, col2, coef)
end

-- Add the term coef * x[col1] * x[col2] to x'Qx
function Parser:addHessianEntry(col1, col2, coef)
    local hessian_col_, hessian_row_, hessian_value_ = self.hessian_col_, self.hessian_row_, self.hessian_value_
    if col1 == col2 then
        vecPush(hessian_col_, col1)
        vecPush(hessian_row_, col1)
        vecPush(hessian_value_, coef)
    else
        vecPush(hessian_col_, col1)
        vecPush(hessian_row_, col2)
        vecPush(hessian_value_, coef / 2)
        vecPush(hessian_col_, col2)
        vecPush(hessian_row_, col1)
        vecPush(hessian_value_, coef / 2)
    end
end

-- Report constraints that are valid LP syntax, but not supported by HiGHS
function Parser:checkUnsupportedConstraint()
    local lexer_ = self.lexer_
    local token = lexer_:peek(0)
    -- <name> S1:: x1:1 x2:2
    if (token.kind == TokenKind.kIdentifier or token.kind == TokenKind.kNumber) and
        lexer_:peek(1).kind == TokenKind.kColon and lexer_:peek(2).kind == TokenKind.kColon then
        self:error(token, "SOS constraints are not supported by HiGHS", "SOS constraint")
    end
    -- z = 1 -> x + y <= 1
    if token.kind == TokenKind.kIdentifier and lexer_:peek(1).kind == TokenKind.kEqual and
        lexer_:peek(2).kind == TokenKind.kNumber and lexer_:peek(3).kind == TokenKind.kImplies then
        self:error(lexer_:peek(3), "indicator constraints are not supported by HiGHS", "indicator constraint")
    end
end

-- <constraint> := [<name>] <expression> <comparison> <number> <newline>
function Parser:parseConstraint()
    local lexer_ = self.lexer_
    self:checkUnsupportedConstraint()
    local name = self:parseName()
    if name ~= nil then self:checkUnsupportedConstraint() end
    name = name or ""
    self.row_has_constant_ = false
    self:parseExpression(false)
    local comparison = lexer_:peek()
    if not isComparison(comparison) then
        local help = ""
        if comparison.kind == TokenKind.kIdentifier then
            help = self:describe(comparison) .. " is a section keyword because it is at the start of a line"
        end
        self:error(comparison, "expected a comparison, found " .. self:describe(comparison),
            "expected `<=`, `>=`, or `=` before this", help)
    end
    lexer_:next()
    local rhs = self:parseNumber("expected the right-hand side")
    local after = lexer_:peek()
    if after.kind == TokenKind.kIdentifier and not after.line_start then
        self:error(after, "expected a new line, found " .. self:describe(after),
            "unexpected variable on the right-hand side", "move the variables to the left-hand side")
    end
    self:checkNewLine("expected the constraint to end before this",
        "a constraint ends with a comparison and a number; the next constraint must start on a new line")
    local lower = -kHighsInf
    local upper = kHighsInf
    if comparison.kind ~= TokenKind.kLess then lower = rhs end
    if comparison.kind ~= TokenKind.kGreater then upper = rhs end
    self:finishRow(name, lower, upper)
end

function Parser:finishRow(name, lower, upper)
    local lp_ = self.lp_
    local matrix = lp_.a_matrix_
    local col_slot_ = self.col_slot_
    local row_entry_col_, row_entry_value_ = self.row_entry_col_, self.row_entry_value_
    local index_, value_ = matrix.index_, matrix.value_
    for k = 0, row_entry_col_.n - 1 do
        local col, entry_value = row_entry_col_[k], row_entry_value_[k]
        col_slot_[col] = -1
        if entry_value ~= 0 then
            vecPush(index_, col)
            vecPush(value_, entry_value)
        end
    end
    vecClear(row_entry_col_)
    vecClear(row_entry_value_)
    vecClear(self.row_entry_repeated_)
    vecPush(matrix.start_, index_.n)
    -- Give an unnamed row a name, but remember if it could clash with a name
    -- in the file
    if string_sub(name, 1, #kRowPrefix) == kRowPrefix then
        self.prefix_ok_ = false
    elseif name == "" then
        name = kRowPrefix .. string_format("%d", lp_.row_names_.n)
        self.used_prefix_ = true
    end
    vecPush(lp_.row_names_, name)
    vecPush(lp_.row_lower_, lower)
    vecPush(lp_.row_upper_, upper)
end

-- <bound> := <identifier> "free" <newline>
--          | <identifier> <comparison> <number> <newline>
--          | <number> <comparison> <identifier> [<comparison> <number>]
--            <newline>
function Parser:parseBound()
    local lexer_, lp_ = self.lexer_, self.lp_
    local token = lexer_:peek()
    local infinity = self:equalsIgnoreCase(token, "inf") or self:equalsIgnoreCase(token, "infinity")
    if token.kind == TokenKind.kIdentifier and not infinity then
        -- x free | x <= 1
        local col = self:getColumn(lexer_:next())
        local op = lexer_:peek()
        if op.kind == TokenKind.kIdentifier and self:equalsIgnoreCase(op, "free") then
            lexer_:next()
            lp_.col_lower_[col] = -kHighsInf
            lp_.col_upper_[col] = kHighsInf
        elseif isComparison(op) then
            lexer_:next()
            local value = self:parseNumber("expected the value of the bound")
            if op.kind ~= TokenKind.kLess then lp_.col_lower_[col] = value end
            if op.kind ~= TokenKind.kGreater then lp_.col_upper_[col] = value end
        else
            self:error(op, "expected `free` or a comparison, found " .. self:describe(op),
                "expected `free`, `<=`, `>=`, or `=`")
        end
    else
        -- 1 <= x | 1 <= x <= 2
        if not isSign(token) and token.kind ~= TokenKind.kNumber and not infinity then
            self:error(token, "expected a bound, found " .. self:describe(token), "expected a variable or a number")
        end
        local value = self:parseNumber("expected a number")
        local op = lexer_:peek()
        if not isComparison(op) then
            self:error(op, "expected a comparison, found " .. self:describe(op), "expected `<=`, `>=`, or `=`")
        end
        lexer_:next()
        local col = self:parseVariable("expected a variable")
        local op2 = lexer_:peek()
        if isComparison(op2) then
            -- 1 <= x <= 2 | 2 >= x >= 1
            if op.kind == TokenKind.kEqual then
                self:error(op, "a bound on both sides of a variable cannot use `=`", "expected `<=` or `>=`")
            end
            if op2.kind ~= op.kind then
                self:error(op2, "the comparisons in a bound on both sides of a variable must match",
                    op.kind == TokenKind.kLess and "expected `<=`" or "expected `>=`")
            end
            lexer_:next()
            local value2 = self:parseNumber("expected the value of the bound")
            lp_.col_lower_[col] = op.kind == TokenKind.kLess and value or value2
            lp_.col_upper_[col] = op.kind == TokenKind.kLess and value2 or value
        else
            if op.kind ~= TokenKind.kGreater then lp_.col_lower_[col] = value end
            if op.kind ~= TokenKind.kLess then lp_.col_upper_[col] = value end
        end
    end
    self:checkNewLine("expected the bound to end before this", "each bound must be on its own line")
end

-- { <identifier> } in the general, binary and semi-continuous sections
function Parser:parseVariableList(section)
    local integrality_ = self.lp_.integrality_
    while not self:atSectionEnd() do
        local col = self:parseVariable("expected a variable")
        local var_type = integrality_[col]
        local semi = var_type == HighsVarType.kSemiContinuous or var_type == HighsVarType.kSemiInteger
        local integer = var_type == HighsVarType.kInteger or var_type == HighsVarType.kSemiInteger
        if section == Section.kSemi then
            var_type = integer and HighsVarType.kSemiInteger or HighsVarType.kSemiContinuous
        else
            var_type = semi and HighsVarType.kSemiInteger or HighsVarType.kInteger
            -- A binary variable has an upper bound of 1, unless the bounds section
            -- gives it one
            if section == Section.kBinary then vecPush(self.binary_cols_, col) end
        end
        integrality_[col] = var_type
        self.has_integrality_ = true
    end
end

-- std::sort(hessian_entries_.begin(), hessian_entries_.end()) with
--   col < other.col || (col == other.col && row < other.row)
-- as a stable sort (see the head of this file): returns the order of the entries
local function sortedOrder(cols, rows)
    local n = cols.n
    local order, buffer = {}, {}
    for i = 0, n - 1 do order[i] = i end
    local width = 1
    while width < n do
        local left = 0
        while left < n do
            local mid = math_min(left + width, n)
            local right = math_min(left + 2 * width, n)
            local i, j, k = left, mid, left
            while i < mid and j < right do
                local a, b = order[i], order[j]
                -- take from the right only what is less than the left
                if cols[b] < cols[a] or (cols[b] == cols[a] and rows[b] < rows[a]) then
                    buffer[k] = b
                    j = j + 1
                else
                    buffer[k] = a
                    i = i + 1
                end
                k = k + 1
            end
            while i < mid do
                buffer[k] = order[i]
                i = i + 1
                k = k + 1
            end
            while j < right do
                buffer[k] = order[j]
                j = j + 1
                k = k + 1
            end
            left = right
        end
        order, buffer = buffer, order
        width = width * 2
    end
    return order
end

-- Complete the model after parse() has succeeded
function Parser:finish(log_options)
    local lp_, hessian_ = self.lp_, self.hessian_
    local binary_cols_ = self.binary_cols_
    for k = 0, binary_cols_.n - 1 do
        local col = binary_cols_[k]
        if lp_.col_upper_[col] == kHighsInf then lp_.col_upper_[col] = 1 end
    end
    if not self.has_integrality_ then vecClear(lp_.integrality_) end

    if self.used_prefix_ and not self.prefix_ok_ then
        vecClear(lp_.row_names_)
        H.highsLogUser(log_options, HighsLogType.kWarning,
            "Cannot create row name beginning \"HiGHS_R\" due to others with same prefix: row names cleared\n")
    end

    lp_.num_col_ = lp_.col_names_.n
    lp_.num_row_ = lp_.row_lower_.n
    local matrix = lp_.a_matrix_
    matrix.num_col_ = lp_.num_col_
    matrix.num_row_ = lp_.num_row_
    matrix:ensureColwise()

    -- Sum repeated entries of the Hessian, and store it column-wise
    local hessian_col_, hessian_row_, hessian_value_ = self.hessian_col_, self.hessian_row_, self.hessian_value_
    local num_entries = hessian_value_.n
    local order = sortedOrder(hessian_col_, hessian_row_)
    hessian_:clear()
    vecClear(hessian_.start_)
    local start_, index_, value_ = hessian_.start_, hessian_.index_, hessian_.value_
    local i = 0
    while i < num_entries do
        local entry_col, entry_row = hessian_col_[order[i]], hessian_row_[order[i]]
        local value = 0
        while i < num_entries and hessian_col_[order[i]] == entry_col and hessian_row_[order[i]] == entry_row do
            value = value + hessian_value_[order[i]]
            i = i + 1
        end
        if value ~= 0 then
            while start_.n <= entry_col do vecPush(start_, index_.n) end
            vecPush(index_, entry_row)
            vecPush(value_, value)
        end
    end
    if index_.n == 0 then
        hessian_:clear()
    else
        hessian_.dim_ = lp_.num_col_
        while start_.n <= lp_.num_col_ do vecPush(start_, index_.n) end
        hessian_.format_ = HessianFormat.kSquare
    end
end

-- readLpFile, from where the file is open: `text` is its text
local function readLpText(log_options, filename, text, model)
    local parser = Parser.new(text, model)
    local ok, e = pcall(parser.parse, parser)
    if not ok then
        -- catch (const lp_reader::ParseError& e)
        if type(e) == "table" and getmetatable(e) == ParseError then
            H.highsLogUser(log_options, HighsLogType.kError, "%s",
                renderDiagnostics(filename, text, vec(e.diagnostic))[0])
            return FilereaderRetcode.kParserError
        end
        -- (anything else is not the file's fault)
        error(e, 0)
    end
    parser:finish(log_options)
    local warnings = renderDiagnostics(filename, text, parser:warnings())
    for k = 0, warnings.n - 1 do H.highsLogUser(log_options, HighsLogType.kWarning, "%s", warnings[k]) end
    if parser:numWarnings() > kMaxWarnings then
        local num_hidden = parser:numWarnings() - kMaxWarnings
        H.highsLogUser(log_options, HighsLogType.kWarning, "%d more warning%s not shown\n", num_hidden,
            num_hidden == 1 and " was" or "s were")
    end
    return parser:numWarnings() == 0 and FilereaderRetcode.kOk or FilereaderRetcode.kWarning
end

-- Read the LP file `filename` into `model`, which must be empty.
--
-- Syntax errors are reported through `log_options` as diagnostics that give
-- the location of the error in the file. Returns:
--
--  - FilereaderRetcode::kOk if the file was read without problems
--  - FilereaderRetcode::kWarning if the file was read, but something in it was
--    ignored or modified
--  - FilereaderRetcode::kFileNotFound if the file cannot be opened
--  - FilereaderRetcode::kParserError if the file is not a valid LP file, or it
--    contains something HiGHS cannot handle, in which case `model` is
--    incomplete
function H.readLpFile(log_options, filename, model)
    local text = H.readFile and H.readFile(filename) or nil
    if text == nil then return FilereaderRetcode.kFileNotFound end
    return readLpText(log_options, filename, text, model)
end

-- The same, on the text of the file. `filename` is the name that the diagnostics give.
function H.readLpFromString(log_options, text, model, filename)
    return readLpText(log_options, filename or "", text or "", model)
end
