-- Ported from check/TestLpFileFormat.cpp, HiGHS 1.16.0. MIT licence.
--
-- The files the cases write are in tests/tmp/, named after the case (the
-- original takes the name from Catch and writes to the working directory), so
-- the file name in the diagnostics is that path. The model texts are the
-- original's byte for byte, one string to a line as there; `\xHH` of C++ is
-- `\ddd` here, since Lua 5.1 has no hexadecimal escape.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf

local dev_run = false
local inf = kHighsInf

-- Write `content` to an LP file and read it with `highs`. Everything that
-- HiGHS logs while reading the file is stored in `log`.
--
-- `log` is a std::string& that the original clears and fills: here it is
-- returned after the status, so the one function stands for both overloads
-- (with and without `log`). The callback's user data, a pointer to that string
-- in the original, is a table holding it.
local function readLp(highs, filename, content)
    local file = io.open(filename, "wb")
    REQUIRE(file ~= nil)
    file:write(content)
    file:close()
    local log = { text = "" }
    highs:setOptionValue("output_flag", true)
    highs:setOptionValue("log_to_console", dev_run)
    highs:setCallback(
        function(callback_type, message, data_out, data_in, user_data)
            user_data.text = user_data.text .. message
        end,
        log)
    highs:startCallback(H.kCallbackLogging)
    local status = highs:readModel(filename)
    highs:stopCallback(H.kCallbackLogging)
    os.remove(filename)
    return status, log.text
end

-- struct DiagnosticCase { std::string name; std::string content; std::string diagnostic; }:
-- a table with those fields

TEST_CASE("lp-file-format-quad-no-space", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/qcqp.lp"
    -- HiGHS cannot handle quadratic constraints as there are in qcqp.lp
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:readModel(filename) == HighsStatus.kError)
end)

TEST_CASE("lp-file-format-errors", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-errors"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    -- Each file is invalid, and reading it logs the diagnostic
    local cases = {
        {
            name = "control-character",
            content =
                "min\n" ..
                " x\n" ..
                "\001\n" ..
                "end\n",
            diagnostic =
                "ERROR:   unexpected control character 0x01\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 |  \n" ..
                "  | ^ this character is not valid in an LP file\n",
        },
        {
            name = "missing-end",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x >= 1\n" ..
                "\n" ..
                "  \n",
            diagnostic =
                "ERROR:   expected `end`, found end of file\n" ..
                " --> " .. filename .. ":4:11\n" ..
                "  |\n" ..
                "4 |  c: x >= 1\n" ..
                "  |           ^ expected `end` after this\n" ..
                "  |\n" ..
                "  = help: an LP file must finish with the keyword `end`\n",
        },
        {
            name = "no-section-keyword",
            content =
                "x + y\n" ..
                "min\n" ..
                " x\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a section keyword, found `x`\n" ..
                " --> " .. filename .. ":1:1\n" ..
                "  |\n" ..
                "1 | x + y\n" ..
                "  | ^ expected a keyword like `minimize` or `maximize`\n" ..
                "  |\n" ..
                "  = help: an LP file must start with a section keyword\n",
        },
        {
            name = "subject-to-split",
            content =
                "subject\n" ..
                "to\n" ..
                " c: x >= 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a section keyword, found `subject`\n" ..
                " --> " .. filename .. ":1:1\n" ..
                "  |\n" ..
                "1 | subject\n" ..
                "  | ^^^^^^^ expected a keyword like `minimize` or `maximize`\n" ..
                "  |\n" ..
                "  = help: an LP file must start with a section keyword\n",
        },
        {
            name = "duplicate-objective",
            content =
                "min\n" ..
                " x\n" ..
                "max\n" ..
                " x\n" ..
                "end\n",
            diagnostic =
                "ERROR:   the objective is defined more than once\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 | max\n" ..
                "  | ^^^ second objective section\n" ..
                "  |\n" ..
                "  = help: the first objective section is on line 1\n",
        },
        {
            name = "sos-section",
            content =
                "min\n" ..
                " x\n" ..
                "sos\n" ..
                " s1: S1:: x:1 y:2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   SOS constraints are not supported by HiGHS\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 | sos\n" ..
                "  | ^^^ SOS section\n",
        },
        {
            name = "content-after-end",
            content =
                "min\n" ..
                " x\n" ..
                "end\n" ..
                "x\n",
            diagnostic =
                "ERROR:   expected end of file, found `x`\n" ..
                " --> " .. filename .. ":4:1\n" ..
                "  |\n" ..
                "4 | x\n" ..
                "  | ^ unexpected content after `end`\n",
        },
        {
            name = "missing-sign",
            content =
                "min\n" ..
                " obj: x y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x y\n" ..
                "  |         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "missing-sign-keyword",
            content = "Minimize a subject to a >= 1\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `subject`\n" ..
                " --> " .. filename .. ":1:12\n" ..
                "  |\n" ..
                "1 | Minimize a subject to a >= 1\n" ..
                "  |            ^^^^^^^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: section keywords like `subject` must be at the start of " ..
                "a line\n",
        },
        {
            name = "missing-sign-keyword-semi",
            content =
                "min\n" ..
                " obj: x semi\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `semi`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x semi\n" ..
                "  |         ^^^^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: section keywords like `semi` must be at the start of a " ..
                "line\n",
        },
        {
            name = "missing-sign-keyword-such",
            content =
                "min\n" ..
                " obj: x such that y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `such`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x such that y\n" ..
                "  |         ^^^^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: section keywords like `such` must be at the start of a " ..
                "line\n",
        },
        {
            name = "missing-sign-digit-name",
            content =
                "min\n" ..
                " obj: x + 0.2 5C0ST\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `5`\n" ..
                " --> " .. filename .. ":2:15\n" ..
                "  |\n" ..
                "2 |  obj: x + 0.2 5C0ST\n" ..
                "  |               ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: `5C0ST` looks like a name, but names cannot start with a " ..
                "digit\n",
        },
        {
            name = "missing-sign-constant",
            content =
                "min\n" ..
                " obj: 2 3 x\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `3`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: 2 3 x\n" ..
                "  |         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "coefficient-bracket",
            content =
                "min\n" ..
                " obj: x + 2 [ x * y ]\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `[`\n" ..
                " --> " .. filename .. ":2:13\n" ..
                "  |\n" ..
                "2 |  obj: x + 2 [ x * y ]\n" ..
                "  |             ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: a coefficient cannot multiply `[ ]`; move it inside the " ..
                "brackets\n",
        },
        {
            name = "expected-term",
            content =
                "min\n" ..
                " obj: >= 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a term, found `>=`\n" ..
                " --> " .. filename .. ":2:7\n" ..
                "  |\n" ..
                "2 |  obj: >= 1\n" ..
                "  |       ^^ expected a number, a variable, or `[`\n",
        },
        {
            name = "expected-term-after-sign",
            content =
                "min\n" ..
                " obj: x + :\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a term, found `:`\n" ..
                " --> " .. filename .. ":2:11\n" ..
                "  |\n" ..
                "2 |  obj: x + :\n" ..
                "  |           ^ expected a number, a variable, or `[` after the " ..
                "sign\n",
        },
        {
            name = "expected-term-keyword",
            content =
                "min\n" ..
                " obj: x +\n" ..
                "st\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a term, found `st`\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 | st\n" ..
                "  | ^^ expected a number, a variable, or `[` after the sign\n" ..
                "  |\n" ..
                "  = help: `st` is a section keyword because it is at the start of " ..
                "a line\n",
        },
        {
            name = "expected-variable-after-times",
            content =
                "min\n" ..
                " obj: 2 * 3\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `3`\n" ..
                " --> " .. filename .. ":2:11\n" ..
                "  |\n" ..
                "2 |  obj: 2 * 3\n" ..
                "  |           ^ expected a variable after `*`\n",
        },
        {
            name = "times-outside-brackets",
            content =
                "min\n" ..
                " obj: x * y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   quadratic terms must be inside `[` and `]`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x * y\n" ..
                "  |         ^ unexpected `*` outside `[ ]`\n",
        },
        {
            name = "power-outside-brackets",
            content =
                "min\n" ..
                " obj: 2 x ^ 2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   quadratic terms must be inside `[` and `]`\n" ..
                " --> " .. filename .. ":2:11\n" ..
                "  |\n" ..
                "2 |  obj: 2 x ^ 2\n" ..
                "  |           ^ unexpected `^` outside `[ ]`\n",
        },
        {
            name = "unclosed-bracket-eof",
            content =
                "min\n" ..
                " obj: [ x * y\n",
            diagnostic =
                "ERROR:   expected `]`, found end of file\n" ..
                " --> " .. filename .. ":2:14\n" ..
                "  |\n" ..
                "2 |  obj: [ x * y\n" ..
                "  |              ^ expected `]` before this\n" ..
                "  |\n" ..
                "  = help: the `[` on line 2 is never closed\n",
        },
        {
            name = "unclosed-bracket-keyword",
            content =
                "min\n" ..
                " obj: [ x * y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `]`, found `end`\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 | end\n" ..
                "  | ^^^ expected `]` before this\n" ..
                "  |\n" ..
                "  = help: the `[` on line 2 is never closed\n",
        },
        {
            name = "quadratic-missing-sign",
            content =
                "min\n" ..
                " obj: [ x ^ 2 y ^ 2 ] / 2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+`, `-`, or `]`, found `y`\n" ..
                " --> " .. filename .. ":2:15\n" ..
                "  |\n" ..
                "2 |  obj: [ x ^ 2 y ^ 2 ] / 2\n" ..
                "  |               ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "quadratic-bad-divisor",
            content =
                "min\n" ..
                " obj: [ x ^ 2 ] / 3\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `2`, found `3`\n" ..
                " --> " .. filename .. ":2:19\n" ..
                "  |\n" ..
                "2 |  obj: [ x ^ 2 ] / 3\n" ..
                "  |                   ^ expected `2` after `/`\n" ..
                "  |\n" ..
                "  = help: the quadratic part of the objective can only be divided " ..
                "by 2\n",
        },
        {
            name = "quadratic-missing-divisor",
            content =
                "min\n" ..
                " obj: [ x ^ 2 ] /\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `2`, found `end`\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 | end\n" ..
                "  | ^^^ expected `2` after `/`\n" ..
                "  |\n" ..
                "  = help: the quadratic part of the objective can only be divided " ..
                "by 2\n",
        },
        {
            name = "quadratic-bad-power",
            content =
                "min\n" ..
                " obj: [ x ^ 3 ]\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `2`, found `3`\n" ..
                " --> " .. filename .. ":2:13\n" ..
                "  |\n" ..
                "2 |  obj: [ x ^ 3 ]\n" ..
                "  |             ^ expected `2` after `^`\n" ..
                "  |\n" ..
                "  = help: only squared terms like `x ^ 2` are supported\n",
        },
        {
            name = "quadratic-missing-power",
            content =
                "min\n" ..
                " obj: [ x ^ y ]\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `2`, found `y`\n" ..
                " --> " .. filename .. ":2:13\n" ..
                "  |\n" ..
                "2 |  obj: [ x ^ y ]\n" ..
                "  |             ^ expected `2` after `^`\n" ..
                "  |\n" ..
                "  = help: only squared terms like `x ^ 2` are supported\n",
        },
        {
            name = "quadratic-linear-term",
            content =
                "min\n" ..
                " obj: [ x ]\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `^` or `*`, found `]`\n" ..
                " --> " .. filename .. ":2:11\n" ..
                "  |\n" ..
                "2 |  obj: [ x ]\n" ..
                "  |           ^ expected `^ 2` or `* <variable>`\n" ..
                "  |\n" ..
                "  = help: linear terms must be outside `[` and `]`\n",
        },
        {
            name = "quadratic-expected-variable",
            content =
                "min\n" ..
                " obj: [ 2 * 3 ]\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `3`\n" ..
                " --> " .. filename .. ":2:13\n" ..
                "  |\n" ..
                "2 |  obj: [ 2 * 3 ]\n" ..
                "  |             ^ expected a variable in this term\n",
        },
        {
            name = "quadratic-expected-variable-after-times",
            content =
                "min\n" ..
                " obj: [ x * 2 ]\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `2`\n" ..
                " --> " .. filename .. ":2:13\n" ..
                "  |\n" ..
                "2 |  obj: [ x * 2 ]\n" ..
                "  |             ^ expected a variable after `*`\n",
        },
        {
            name = "quadratic-constraint",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x + [ x * y ] >= 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   quadratic constraints are not supported by HiGHS\n" ..
                " --> " .. filename .. ":4:9\n" ..
                "  |\n" ..
                "4 |  c: x + [ x * y ] >= 1\n" ..
                "  |         ^ quadratic term in a constraint\n",
        },
        {
            name = "sos-constraint",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " S1:: x:1 y:2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   SOS constraints are not supported by HiGHS\n" ..
                " --> " .. filename .. ":4:2\n" ..
                "  |\n" ..
                "4 |  S1:: x:1 y:2\n" ..
                "  |  ^^ SOS constraint\n",
        },
        {
            name = "sos-constraint-named",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: S1:: x:1 y:2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   SOS constraints are not supported by HiGHS\n" ..
                " --> " .. filename .. ":4:5\n" ..
                "  |\n" ..
                "4 |  c: S1:: x:1 y:2\n" ..
                "  |     ^^ SOS constraint\n",
        },
        {
            name = "indicator-constraint",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: z = 1 -> x >= 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   indicator constraints are not supported by HiGHS\n" ..
                " --> " .. filename .. ":4:11\n" ..
                "  |\n" ..
                "4 |  c: z = 1 -> x >= 1\n" ..
                "  |           ^^ indicator constraint\n",
        },
        {
            name = "missing-comparison-keyword",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x\n" ..
                "bounds\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a comparison, found `bounds`\n" ..
                " --> " .. filename .. ":5:1\n" ..
                "  |\n" ..
                "5 | bounds\n" ..
                "  | ^^^^^^ expected `<=`, `>=`, or `=` before this\n" ..
                "  |\n" ..
                "  = help: `bounds` is a section keyword because it is at the start " ..
                "of a line\n",
        },
        {
            name = "missing-comparison-eof",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x\n",
            diagnostic =
                "ERROR:   expected a comparison, found end of file\n" ..
                " --> " .. filename .. ":4:6\n" ..
                "  |\n" ..
                "4 |  c: x\n" ..
                "  |      ^ expected `<=`, `>=`, or `=` before this\n",
        },
        {
            name = "missing-right-hand-side",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x >= y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a number, found `y`\n" ..
                " --> " .. filename .. ":4:10\n" ..
                "  |\n" ..
                "4 |  c: x >= y\n" ..
                "  |          ^ expected the right-hand side\n",
        },
        {
            name = "right-hand-side-keyword",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x >= end\n",
            diagnostic =
                "ERROR:   expected a number, found `end`\n" ..
                " --> " .. filename .. ":4:10\n" ..
                "  |\n" ..
                "4 |  c: x >= end\n" ..
                "  |          ^^^ expected the right-hand side\n" ..
                "  |\n" ..
                "  = help: section keywords like `end` must be at the start of a " ..
                "line\n",
        },
        {
            name = "right-hand-side-variable",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: 3 x >= 2 y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a new line, found `y`\n" ..
                " --> " .. filename .. ":4:14\n" ..
                "  |\n" ..
                "4 |  c: 3 x >= 2 y\n" ..
                "  |              ^ unexpected variable on the right-hand side\n" ..
                "  |\n" ..
                "  = help: move the variables to the left-hand side\n",
        },
        {
            name = "constraint-trailing-content",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x + y >= 1 + 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a new line, found `+`\n" ..
                " --> " .. filename .. ":4:16\n" ..
                "  |\n" ..
                "4 |  c: x + y >= 1 + 1\n" ..
                "  |                ^ expected the constraint to end before this\n" ..
                "  |\n" ..
                "  = help: a constraint ends with a comparison and a number; the " ..
                "next constraint must start on a new line\n",
        },
        {
            name = "bound-missing-comparison",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " x 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `free` or a comparison, found `1`\n" ..
                " --> " .. filename .. ":4:4\n" ..
                "  |\n" ..
                "4 |  x 1\n" ..
                "  |    ^ expected `free`, `<=`, `>=`, or `=`\n",
        },
        {
            name = "bound-bad-start",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " <= x\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a bound, found `<=`\n" ..
                " --> " .. filename .. ":4:2\n" ..
                "  |\n" ..
                "4 |  <= x\n" ..
                "  |  ^^ expected a variable or a number\n",
        },
        {
            name = "bound-number-missing-comparison",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " 1 x\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a comparison, found `x`\n" ..
                " --> " .. filename .. ":4:4\n" ..
                "  |\n" ..
                "4 |  1 x\n" ..
                "  |    ^ expected `<=`, `>=`, or `=`\n",
        },
        {
            name = "bound-expected-variable",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " 1 <= 2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `2`\n" ..
                " --> " .. filename .. ":4:7\n" ..
                "  |\n" ..
                "4 |  1 <= 2\n" ..
                "  |       ^ expected a variable\n",
        },
        {
            name = "bound-missing-value",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " x <= y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a number, found `y`\n" ..
                " --> " .. filename .. ":4:7\n" ..
                "  |\n" ..
                "4 |  x <= y\n" ..
                "  |       ^ expected the value of the bound\n",
        },
        {
            name = "bound-double-equal",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " 1 = x <= 2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   a bound on both sides of a variable cannot use `=`\n" ..
                " --> " .. filename .. ":4:4\n" ..
                "  |\n" ..
                "4 |  1 = x <= 2\n" ..
                "  |    ^ expected `<=` or `>=`\n",
        },
        {
            name = "bound-double-mismatch-less",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " 1 <= x >= 2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   the comparisons in a bound on both sides of a variable must " ..
                "match\n" ..
                " --> " .. filename .. ":4:9\n" ..
                "  |\n" ..
                "4 |  1 <= x >= 2\n" ..
                "  |         ^^ expected `<=`\n",
        },
        {
            name = "bound-double-mismatch-greater",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " 2 >= x <= 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   the comparisons in a bound on both sides of a variable must " ..
                "match\n" ..
                " --> " .. filename .. ":4:9\n" ..
                "  |\n" ..
                "4 |  2 >= x <= 1\n" ..
                "  |         ^^ expected `>=`\n",
        },
        {
            name = "bound-trailing-content",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " x <= 1 y <= 2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a new line, found `y`\n" ..
                " --> " .. filename .. ":4:9\n" ..
                "  |\n" ..
                "4 |  x <= 1 y <= 2\n" ..
                "  |         ^ expected the bound to end before this\n" ..
                "  |\n" ..
                "  = help: each bound must be on its own line\n",
        },
        {
            name = "general-not-variable",
            content =
                "min\n" ..
                " x\n" ..
                "general\n" ..
                " x 1\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `1`\n" ..
                " --> " .. filename .. ":4:4\n" ..
                "  |\n" ..
                "4 |  x 1\n" ..
                "  |    ^ expected a variable\n",
        },
        {
            name = "render-gutter",
            content =
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "\\ comment\n" ..
                "min\n" ..
                " obj: x y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                "  --> " .. filename .. ":11:9\n" ..
                "   |\n" ..
                "11 |  obj: x y\n" ..
                "   |         ^ expected `+` or `-` before this\n" ..
                "   |\n" ..
                "   = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-crlf",
            content =
                "min\r\n" ..
                " obj: x y\r\n" ..
                "end\r\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x y\n" ..
                "  |         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-tab",
            content =
                "min\n" ..
                "\tobj:\tx\ty\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x y\n" ..
                "  |         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-long-line",
            content =
                "min\n" ..
                " obj: 1 x1 + 2 x2 + 3 x3 + 4 x4 + 5 x5 + 6 x6 + 7 x7 + 8 x8 + 9 x9 + " ..
                "10 x10 + 11 x11 + 12 x12 + 13 x13 + 14 x14 y 1 z1 +  2 z2 +  3 z3 +  4 " ..
                "z4 +  5 z5 +  6 z6 +  7 z7 +  8 z8 +  9 z9 +  10 z10 +  11 z11 +  12 " ..
                "z12 +  13 z13 +  14 z14\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":2:113\n" ..
                "  |\n" ..
                "2 | ...x10 + 11 x11 + 12 x12 + 13 x13 + 14 x14 y 1 z1 +  2 z2 +  3 " ..
                "z3 +  4 z4 +  5 z5 + ...\n" ..
                "  |                                            ^ expected `+` or " ..
                "`-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-long-token",
            content =
                "min\n" ..
                " obj: x aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found " ..
                "`aaaaaaaaaaaaaaaaaaaaaaaaaaaaaa...`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa\n" ..
                "  |         ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ expected `+` " ..
                "or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-utf8",
            content =
                "min\n" ..
                " obj: caf\195\169 \195\169t\195\169\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `\195\169t\195\169`\n" ..
                " --> " .. filename .. ":2:12\n" ..
                "  |\n" ..
                "2 |  obj: caf\195\169 \195\169t\195\169\n" ..
                "  |            ^^^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-utf8-truncate",
            content =
                "min\n" ..
                " obj: x " ..
                "a\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found " ..
                "`a\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169...`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x " ..
                "a\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\n" ..
                "  |         ^^^^^^^^^^^^^^^^^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-utf8-window",
            content =
                "min\n" ..
                " obj: " ..
                "x\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169 " ..
                "y\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169 + z\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found " ..
                "`y\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169...`\n" ..
                " --> " .. filename .. ":2:39\n" ..
                "  |\n" ..
                "2 | " ..
                "..." ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169 " ..
                "y\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169 + z\n" ..
                "  |                        ^^^^^^^^^^^^^^^^^^^^^ expected `+` or " ..
                "`-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-utf8-window-left",
            content =
                "min\n" ..
                " obj: " ..
                "a\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169 + " ..
                "z\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169x y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":2:74\n" ..
                "  |\n" ..
                "2 | " ..
                "..." ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169x y\n" ..
                "  |                         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "missing-end-no-newline",
            content =
                "min\n" ..
                " x",
            diagnostic =
                "ERROR:   expected `end`, found end of file\n" ..
                " --> " .. filename .. ":2:3\n" ..
                "  |\n" ..
                "2 |  x\n" ..
                "  |   ^ expected `end` after this\n" ..
                "  |\n" ..
                "  = help: an LP file must finish with the keyword `end`\n",
        },
        -- The tokens of "semi-continuous" must be on one line
        {
            name = "semi-dash-next-line",
            content =
                "min\n" ..
                " x\n" ..
                "semi\n" ..
                "- continuous\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `-`\n" ..
                " --> " .. filename .. ":4:1\n" ..
                "  |\n" ..
                "4 | - continuous\n" ..
                "  | ^ expected a variable\n",
        },
        {
            name = "semi-continuous-next-line",
            content =
                "min\n" ..
                " x\n" ..
                "semi -\n" ..
                "continuous\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `-`\n" ..
                " --> " .. filename .. ":3:6\n" ..
                "  |\n" ..
                "3 | semi -\n" ..
                "  |      ^ expected a variable\n",
        },
        {
            name = "render-utf8-window-right",
            content =
                "min\n" ..
                " obj: x " ..
                "y\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169 + " ..
                "z\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found " ..
                "`y\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169...`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x " ..
                "y\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169..." ..
                "\n" ..
                "  |         ^^^^^^^^^^^^^^^^^^^^^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "render-gutter-crlf-eof",
            content =
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "\\ comment\r\n" ..
                "min\r\n" ..
                " obj: x\r\n",
            diagnostic =
                "ERROR:   expected `end`, found end of file\n" ..
                "  --> " .. filename .. ":11:8\n" ..
                "   |\n" ..
                "11 |  obj: x\n" ..
                "   |        ^ expected `end` after this\n" ..
                "   |\n" ..
                "   = help: an LP file must finish with the keyword `end`\n",
        },
        {
            name = "delete-character",
            content =
                "min\n" ..
                " x\127\n" ..
                "end\n",
            diagnostic =
                "ERROR:   unexpected control character 0x7F\n" ..
                " --> " .. filename .. ":2:3\n" ..
                "  |\n" ..
                "2 |  x\127\n" ..
                "  |   ^ this character is not valid in an LP file\n",
        },
        {
            name = "missing-end-after-number",
            content =
                "min\n" ..
                " obj: x + 1",
            diagnostic =
                "ERROR:   expected `end`, found end of file\n" ..
                " --> " .. filename .. ":2:12\n" ..
                "  |\n" ..
                "2 |  obj: x + 1\n" ..
                "  |            ^ expected `end` after this\n" ..
                "  |\n" ..
                "  = help: an LP file must finish with the keyword `end`\n",
        },
        {
            name = "missing-end-after-exponent",
            content =
                "min\n" ..
                " obj: x + 2e",
            diagnostic =
                "ERROR:   expected `end`, found end of file\n" ..
                " --> " .. filename .. ":2:13\n" ..
                "  |\n" ..
                "2 |  obj: x + 2e\n" ..
                "  |             ^ expected `end` after this\n" ..
                "  |\n" ..
                "  = help: an LP file must finish with the keyword `end`\n",
        },
        {
            name = "missing-sign-new-line",
            content =
                "min\n" ..
                " obj: x\n" ..
                " y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":3:2\n" ..
                "  |\n" ..
                "3 |  y\n" ..
                "  |  ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "missing-sign-constant-then-sign",
            content =
                "min\n" ..
                " obj: x 3 + y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `3`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x 3 + y\n" ..
                "  |         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
        {
            name = "expected-variable-keyword",
            content =
                "min\n" ..
                " obj: 2 *\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `end`\n" ..
                " --> " .. filename .. ":3:1\n" ..
                "  |\n" ..
                "3 | end\n" ..
                "  | ^^^ expected a variable after `*`\n",
        },
        {
            name = "right-hand-side-symbol",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x >= [\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a number, found `[`\n" ..
                " --> " .. filename .. ":4:10\n" ..
                "  |\n" ..
                "4 |  c: x >= [\n" ..
                "  |          ^ expected the right-hand side\n",
        },
        {
            name = "constraint-equal-variable",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x = y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a number, found `y`\n" ..
                " --> " .. filename .. ":4:9\n" ..
                "  |\n" ..
                "4 |  c: x = y\n" ..
                "  |         ^ expected the right-hand side\n",
        },
        {
            name = "bound-not-free",
            content =
                "min\n" ..
                " x\n" ..
                "bounds\n" ..
                " x y\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `free` or a comparison, found `y`\n" ..
                " --> " .. filename .. ":4:4\n" ..
                "  |\n" ..
                "4 |  x y\n" ..
                "  |    ^ expected `free`, `<=`, `>=`, or `=`\n",
        },
        {
            name = "semi-dash-number",
            content =
                "min\n" ..
                " x\n" ..
                "semi-2\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `-`\n" ..
                " --> " .. filename .. ":3:5\n" ..
                "  |\n" ..
                "3 | semi-2\n" ..
                "  |     ^ expected a variable\n",
        },
        {
            name = "semi-dash-other",
            content =
                "min\n" ..
                " x\n" ..
                "semi-cont\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected a variable, found `-`\n" ..
                " --> " .. filename .. ":3:5\n" ..
                "  |\n" ..
                "3 | semi-cont\n" ..
                "  |     ^ expected a variable\n",
        },
        {
            name = "render-utf8-window-right-cut",
            content =
                "min\n" ..
                " obj: x y " ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195" ..
                "\169\195\169\195\169\195\169\195\169\n" ..
                "end\n",
            diagnostic =
                "ERROR:   expected `+` or `-`, found `y`\n" ..
                " --> " .. filename .. ":2:9\n" ..
                "  |\n" ..
                "2 |  obj: x y " ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169\195\169\195\169\195\169\195\169\195\169" ..
                "\195\169\195\169\195\169...\n" ..
                "  |         ^ expected `+` or `-` before this\n" ..
                "  |\n" ..
                "  = help: terms in an expression must be separated by `+` or " ..
                "`-`\n",
        },
    }
    for _, c in ipairs(cases) do
        -- INFO(c.name) and CAPTURE(log) in the original: the message of the checks
        local highs = Highs.new()
        local status, log = readLp(highs, filename, c.content)
        REQUIRE(status == HighsStatus.kError, c.name)
        REQUIRE(log:find(c.diagnostic, 1, true) ~= nil, c.name .. ": log := " .. log)
        REQUIRE(log:find("Parser error reading " .. filename, 1, true) ~= nil, c.name .. ": log := " .. log)
    end
end)

TEST_CASE("lp-file-format-warnings", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-warnings"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    -- Each file is valid, but reading it logs warnings
    local cases = {
        {
            name = "constant",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x - 1 >= 1\n" ..
                "end\n",
            diagnostic =
                "WARNING: a constant on the left-hand side of a constraint is ignored\n" ..
                " --> " .. filename .. ":4:7\n" ..
                "  |\n" ..
                "4 |  c: x - 1 >= 1\n" ..
                "  |       ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n",
        },
        {
            name = "duplicate",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x + y + 2 x - x >= 1\n" ..
                "end\n",
            diagnostic =
                "WARNING: variable `x` appears more than once in this constraint\n" ..
                " --> " .. filename .. ":4:15\n" ..
                "  |\n" ..
                "4 |  c: x + y + 2 x - x >= 1\n" ..
                "  |               ^ repeated here\n" ..
                "  |\n" ..
                "  = help: the coefficients are summed\n",
        },
        {
            name = "eleven",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c1: x + 1 >= 1\n" ..
                " c2: x + 2 >= 2\n" ..
                " c3: x + 3 >= 3\n" ..
                " c4: x + 4 >= 4\n" ..
                " c5: x + 5 >= 5\n" ..
                " c6: x + 6 >= 6\n" ..
                " c7: x + 7 >= 7\n" ..
                " c8: x + 8 >= 8\n" ..
                " c9: x + 9 >= 9\n" ..
                " c10: x + 10 >= 10\n" ..
                " c11: x + 11 >= 11\n" ..
                "end\n",
            diagnostic =
                "WARNING: a constant on the left-hand side of a constraint is ignored\n" ..
                " --> " .. filename .. ":4:8\n" ..
                "  |\n" ..
                "4 |  c1: x + 1 >= 1\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":5:8\n" ..
                "  |\n" ..
                "5 |  c2: x + 2 >= 2\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":6:8\n" ..
                "  |\n" ..
                "6 |  c3: x + 3 >= 3\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":7:8\n" ..
                "  |\n" ..
                "7 |  c4: x + 4 >= 4\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":8:8\n" ..
                "  |\n" ..
                "8 |  c5: x + 5 >= 5\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":9:8\n" ..
                "  |\n" ..
                "9 |  c6: x + 6 >= 6\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":10:8\n" ..
                "   |\n" ..
                "10 |  c7: x + 7 >= 7\n" ..
                "   |        ^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":11:8\n" ..
                "   |\n" ..
                "11 |  c8: x + 8 >= 8\n" ..
                "   |        ^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":12:8\n" ..
                "   |\n" ..
                "12 |  c9: x + 9 >= 9\n" ..
                "   |        ^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":13:9\n" ..
                "   |\n" ..
                "13 |  c10: x + 10 >= 10\n" ..
                "   |         ^^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: 1 more warning was not shown\n",
        },
        {
            name = "twelve",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c1: x + 1 >= 1\n" ..
                " c2: x + 2 >= 2\n" ..
                " c3: x + 3 >= 3\n" ..
                " c4: x + 4 >= 4\n" ..
                " c5: x + 5 >= 5\n" ..
                " c6: x + 6 >= 6\n" ..
                " c7: x + 7 >= 7\n" ..
                " c8: x + 8 >= 8\n" ..
                " c9: x + 9 >= 9\n" ..
                " c10: x + 10 >= 10\n" ..
                " c11: x + 11 >= 11\n" ..
                " c12: x + 12 >= 12\n" ..
                "end\n",
            diagnostic =
                "WARNING: a constant on the left-hand side of a constraint is ignored\n" ..
                " --> " .. filename .. ":4:8\n" ..
                "  |\n" ..
                "4 |  c1: x + 1 >= 1\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":5:8\n" ..
                "  |\n" ..
                "5 |  c2: x + 2 >= 2\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":6:8\n" ..
                "  |\n" ..
                "6 |  c3: x + 3 >= 3\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":7:8\n" ..
                "  |\n" ..
                "7 |  c4: x + 4 >= 4\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":8:8\n" ..
                "  |\n" ..
                "8 |  c5: x + 5 >= 5\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                " --> " .. filename .. ":9:8\n" ..
                "  |\n" ..
                "9 |  c6: x + 6 >= 6\n" ..
                "  |        ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":10:8\n" ..
                "   |\n" ..
                "10 |  c7: x + 7 >= 7\n" ..
                "   |        ^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":11:8\n" ..
                "   |\n" ..
                "11 |  c8: x + 8 >= 8\n" ..
                "   |        ^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":12:8\n" ..
                "   |\n" ..
                "12 |  c9: x + 9 >= 9\n" ..
                "   |        ^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: a constant on the left-hand side of a constraint is " ..
                "ignored\n" ..
                "  --> " .. filename .. ":13:9\n" ..
                "   |\n" ..
                "13 |  c10: x + 10 >= 10\n" ..
                "   |         ^^^^ this constant is ignored\n" ..
                "   |\n" ..
                "   = help: move the constant to the right-hand side\n" ..
                "WARNING: 2 more warnings were not shown\n",
        },
        {
            name = "two-constants",
            content =
                "min\n" ..
                " x\n" ..
                "st\n" ..
                " c: x - 1 + 2 >= 1\n" ..
                "end\n",
            diagnostic =
                "WARNING: a constant on the left-hand side of a constraint is ignored\n" ..
                " --> " .. filename .. ":4:7\n" ..
                "  |\n" ..
                "4 |  c: x - 1 + 2 >= 1\n" ..
                "  |       ^^^ this constant is ignored\n" ..
                "  |\n" ..
                "  = help: move the constant to the right-hand side\n",
        },
    }
    for _, c in ipairs(cases) do
        -- INFO(c.name) and CAPTURE(log) in the original: the message of the checks
        local highs = Highs.new()
        local status, log = readLp(highs, filename, c.content)
        REQUIRE(status == HighsStatus.kWarning, c.name)
        REQUIRE(log:find(c.diagnostic, 1, true) ~= nil, c.name .. ": log := " .. log)
    end
end)

TEST_CASE("lp-file-format-warning-semantics", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-warning-semantics"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local highs = Highs.new()
    -- The constant is ignored, and the repeated variables are summed
    REQUIRE(readLp(highs, filename,
        "min\n x\nst\n c: 2 x - 1 + y + x - 2 y >= 1\nend\n") ==
        HighsStatus.kWarning)
    local lp = highs:getLp()
    REQUIRE(H.vecEqual(lp.row_lower_, H.vec(1)))
    REQUIRE(H.vecEqual(lp.a_matrix_.index_, H.vec(0, 0)))
    REQUIRE(H.vecEqual(lp.a_matrix_.value_, H.vec(3, -1)))
    -- A zero constant is not worth a warning
    REQUIRE(readLp(highs, filename, "min\n x\nst\n c: x + 0 >= 1\nend\n") ==
        HighsStatus.kOk)
end)

TEST_CASE("lp-file-format-model", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-model"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local content =
        "\\ A model that uses most of the LP file format\n" ..
        "MAXIMIZE\n" ..
        " profit: 2 x + 3.5 y - z + 1.5 x + 10 - 2.5 + .5e1 w\n" ..
        "SUBJECT TO\n" ..
        " c1: x + y < 4\n" ..
        " c2: x - y > -1\n" ..
        " 55: x + w = 2\n" ..
        " 9.9: - - y + + z =< 5\n" ..
        " c5: 2 * x + 0 z => 1\n" ..
        " x + y + z == 3\n" ..
        " c7: >= -2\n" ..
        " c8: x\n" ..
        "   + y\n" ..
        "   <=\n" ..
        "   1E1\n" ..
        "bounds\n" ..
        " x <= 10\n" ..
        " y >= -5\n" ..
        " -1 <= z <= 1\n" ..
        " 3 >= w >= 1\n" ..
        " v Free\n" ..
        " u = 4\n" ..
        " t >= -INF\n" ..
        " -infinity <= s\n" ..
        " 7 >= r\n" ..
        " 2 = q\n" ..
        " p <= +inf\n" ..
        " 2 <= sc <= 10\n" ..
        " b1 <= 5\n" ..
        "general\n" ..
        " r q\n" ..
        "binary\n" ..
        " b1 b2\n" ..
        "semi-continuous\n" ..
        " sc\n" ..
        "integers\n" ..
        " sc\n" ..
        "end\n"
    local highs = Highs.new()
    REQUIRE(readLp(highs, filename, content) == HighsStatus.kOk)
    local lp = highs:getLp()
    local num_col = 14
    REQUIRE(lp.num_col_ == num_col)
    REQUIRE(lp.num_row_ == 8)
    REQUIRE(H.vecEqual(lp.col_names_, H.vec("x", "y", "z", "w", "v",
        "u", "t", "s", "r", "q",
        "p", "sc", "b1", "b2")))
    REQUIRE(H.vecEqual(lp.row_names_, H.vec("c1", "c2", "55", "9.9",
        "c5", "HiGHS_R5", "c7",
        "c8")))
    REQUIRE(lp.objective_name_ == "profit")
    REQUIRE(lp.sense_ == ObjSense.kMaximize)
    REQUIRE(lp.offset_ == 7.5)
    local cost = H.vecNew(num_col, 0)
    cost[0] = 3.5
    cost[1] = 3.5
    cost[2] = -1
    cost[3] = 5
    REQUIRE(H.vecEqual(lp.col_cost_, cost))
    REQUIRE(H.vecEqual(lp.col_lower_, H.vec(0, -5, -1, 1, -inf, 4, -inf,
        -inf, 0, 2, 0, 2, 0, 0)))
    REQUIRE(H.vecEqual(lp.col_upper_, H.vec(10, inf, 1, 3, inf, 4, inf, inf,
        7, 2, inf, 10, 5, 1)))
    local integrality = H.vecNew(num_col, HighsVarType.kContinuous)
    integrality[8] = HighsVarType.kInteger
    integrality[9] = HighsVarType.kInteger
    integrality[11] = HighsVarType.kSemiInteger
    integrality[12] = HighsVarType.kInteger
    integrality[13] = HighsVarType.kInteger
    REQUIRE(H.vecEqual(lp.integrality_, integrality))
    REQUIRE(H.vecEqual(lp.row_lower_,
        H.vec(-inf, -1, 2, -inf, 1, 3, -2, -inf)))
    REQUIRE(H.vecEqual(lp.row_upper_, H.vec(4, inf, 2, 5, inf, 3, inf, 10)))
    local matrix = lp.a_matrix_
    REQUIRE(matrix:isColwise())
    local start = H.vecNew(num_col + 1, 14)
    start[0] = 0
    start[1] = 6
    start[2] = 11
    start[3] = 13
    REQUIRE(H.vecEqual(matrix.start_, start))
    REQUIRE(H.vecEqual(matrix.index_,
        H.vec(0, 1, 2, 4, 5, 7, 0, 1, 3, 5, 7, 3, 5, 2)))
    REQUIRE(H.vecEqual(matrix.value_,
        H.vec(1, 1, 1, 2, 1, 1, 1, -1, 1, 1, 1, 1, 1, 1)))
    REQUIRE(not highs:getModel():isQp())
end)

TEST_CASE("lp-file-format-objective-and-bounds", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-objective-and-bounds"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local highs = Highs.new()
    -- An objective without a name, a constraint on one variable, and bounds
    -- that start with infinity
    REQUIRE(readLp(highs, filename,
        "min\n - x + 1\nst\n c: x = 1\nbounds\n inf >= x\n" ..
        " infinity >= y\n x >= -1\nend\n") == HighsStatus.kOk)
    local lp = highs:getLp()
    REQUIRE(lp.objective_name_ == "")
    REQUIRE(H.vecEqual(lp.col_cost_, H.vec(-1, 0)))
    REQUIRE(lp.offset_ == 1)
    REQUIRE(H.vecEqual(lp.row_lower_, H.vec(1)))
    REQUIRE(H.vecEqual(lp.row_upper_, H.vec(1)))
    REQUIRE(H.vecEqual(lp.col_lower_, H.vec(-1, 0)))
    REQUIRE(H.vecEqual(lp.col_upper_, H.vec(inf, inf)))
end)

TEST_CASE("lp-file-format-hessian", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-hessian"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local highs = Highs.new()
    -- With "/ 2" the bracketed terms are 0.5 x'Qx, and without it they are
    -- x'Qx. The terms in w cancel, so they are not in the Hessian
    REQUIRE(readLp(highs, filename,
        "min\n" ..
        " obj: x + [ 2 x ^ 2 + 4 x * y - y * x + 3 y ^ 2 ] / 2\n" ..
        " + [ z * z ] - [ w ^ 2 ] + [ w ^ 2 + 2 * w * x - 2 x * w ]\n" ..
        "end\n") == HighsStatus.kOk)
    local hessian = highs:getModel().hessian_
    REQUIRE(hessian.dim_ == 4)
    -- HiGHS stores the lower triangle, with an explicit zero for w
    REQUIRE(H.vecEqual(hessian.start_, H.vec(0, 2, 3, 4, 5)))
    REQUIRE(H.vecEqual(hessian.index_, H.vec(0, 1, 1, 2, 3)))
    REQUIRE(H.vecEqual(hessian.value_, H.vec(2, 1.5, 3, 2, 0)))
    REQUIRE(H.vecEqual(highs:getLp().col_cost_, H.vec(1, 0, 0, 0)))

    -- When all of the quadratic terms cancel, there is no Hessian
    REQUIRE(
        readLp(highs, filename, "min\n obj: x + [ x ^ 2 - x * x ] / 2\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(not highs:getModel():isQp())

    -- Brackets can be empty
    REQUIRE(readLp(highs, filename, "min\n obj: x + [ ] / 2\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(not highs:getModel():isQp())
end)

TEST_CASE("lp-file-format-keywords", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-keywords"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local highs = Highs.new()
    for _, keyword in ipairs(
        { "minimize", "Minimise", "MINIMUM", "min" }) do
        REQUIRE(readLp(highs, filename, keyword .. "\n obj: x\nend\n") ==
            HighsStatus.kOk)
        REQUIRE(highs:getLp().sense_ == ObjSense.kMinimize)
    end
    for _, keyword in ipairs(
        { "maximize", "Maximise", "MAXIMUM", "max" }) do
        REQUIRE(readLp(highs, filename, keyword .. "\n obj: x\nend\n") ==
            HighsStatus.kOk)
        REQUIRE(highs:getLp().sense_ == ObjSense.kMaximize)
    end
    for _, keyword in ipairs(
        { "subject to", "Such That", "st", "S.T.", "st." }) do
        REQUIRE(readLp(highs, filename,
            "min\n obj: x\n" .. keyword .. "\n c: x >= 1\nend\n") ==
            HighsStatus.kOk)
        REQUIRE(highs:getLp().num_row_ == 1)
    end
    for _, keyword in ipairs({ "bounds", "BOUND" }) do
        REQUIRE(readLp(highs, filename,
            "min\n obj: x\n" .. keyword .. "\n x <= 1\nend\n") ==
            HighsStatus.kOk)
        REQUIRE(highs:getLp().col_upper_[0] == 1)
    end
    for _, keyword in ipairs(
        { "general", "Generals", "GEN", "integer", "integers" }) do
        REQUIRE(
            readLp(highs, filename, "min\n obj: x\n" .. keyword .. "\n x\nend\n") ==
            HighsStatus.kOk)
        REQUIRE(highs:getLp().integrality_[0] == HighsVarType.kInteger)
    end
    for _, keyword in ipairs({ "binary", "Binaries", "BIN" }) do
        REQUIRE(
            readLp(highs, filename, "min\n obj: x\n" .. keyword .. "\n x\nend\n") ==
            HighsStatus.kOk)
        REQUIRE(highs:getLp().integrality_[0] == HighsVarType.kInteger)
        REQUIRE(highs:getLp().col_upper_[0] == 1)
    end
    for _, keyword in ipairs(
        { "semi-continuous", "Semi-Continuous", "semi", "SEMIS",
            "semi - continuous", "semi -continuous" }) do
        REQUIRE(readLp(highs, filename,
            "min\n obj: x\nbounds\n 1 <= x <= 2\n" .. keyword ..
            "\n x\nend\n") == HighsStatus.kOk)
        REQUIRE(highs:getLp().integrality_[0] == HighsVarType.kSemiContinuous)
    end
    -- Keywords followed by ":" are names, so this is a constraint named "end"
    REQUIRE(readLp(highs, filename, "min\n obj: x\nst\n end: x >= 1\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().row_names_, H.vec("end")))
    -- "subject" and "such" are only keywords when followed by "to" and "that"
    REQUIRE(readLp(highs, filename,
        "min\n obj: x\nst\n subject: x >= 1\n such: x >= 2\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().row_names_,
        H.vec("subject", "such")))
    REQUIRE(readLp(highs, filename,
        "min\n obj: x\nst\nsubject + x >= 1\nsuch + x >= 2\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().col_names_,
        H.vec("x", "subject", "such")))
    -- A keyword that isn't at the start of a line is a name
    REQUIRE(readLp(highs, filename, "min\n obj: x + end + bounds\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().col_names_,
        H.vec("x", "end", "bounds")))
    -- Sections can appear in any order, and be repeated, apart from the
    -- objective
    REQUIRE(readLp(highs, filename,
        "bounds\n x <= 1\nst\n c1: x + y >= 1\nmin\n obj: x\n" ..
        "st\n c2: y >= 0\nbounds\n y <= 2\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(highs:getLp().num_row_ == 2)
    REQUIRE(H.vecEqual(highs:getLp().col_upper_, H.vec(1, 2)))
end)

TEST_CASE("lp-file-format-lexer", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-lexer"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local highs = Highs.new()
    -- Comments, blank lines, tabs, CRLF line endings, and unusual names
    REQUIRE(readLp(highs, filename,
        "\\ comment\r\n" ..
        "\r\n" ..
        "min \\ comment after a keyword\r\n" ..
        "\tobj:\t...100 + x.y_z(1){2}!\"#$%&;,?@`'|~ + caf\195\169\r\n" ..
        "st\r\n" ..
        " c: 2e3 x1 + 2E-1 x2 + 1. x3 + 2e + x4 >= 1e+2\r\n" ..
        "end") == HighsStatus.kOk)
    local lp = highs:getLp()
    REQUIRE(H.vecEqual(lp.col_names_,
        H.vec("...100", "x.y_z(1){2}!\"#$%&;,?@`'|~",
            "caf\195\169", "x1", "x2", "x3", "e", "x4")))
    REQUIRE(H.vecEqual(lp.a_matrix_.value_, H.vec(2000, 0.2, 1, 2, 1)))
    REQUIRE(H.vecEqual(lp.row_lower_, H.vec(100)))
    -- An empty file and a file with only comments are empty models
    for _, content in ipairs({ "", " \n\t\n", "\\ comment" }) do
        REQUIRE(readLp(highs, filename, content) == HighsStatus.kOk)
        REQUIRE(highs:getLp().num_col_ == 0)
        REQUIRE(highs:getLp().num_row_ == 0)
    end
end)

TEST_CASE("lp-file-format-row-names", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-row-names"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local highs = Highs.new()
    -- A name beginning HiGHS_R is fine if there are no unnamed rows
    REQUIRE(
        readLp(highs, filename, "min\n obj: x\nst\n HiGHS_R7: x >= 1\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().row_names_, H.vec("HiGHS_R7")))
    -- Otherwise the generated names might clash, so all row names are removed
    local status, log

    status, log = readLp(highs, filename,
        "min\n obj: x\nst\n HiGHS_R7: x >= 1\n x >= 2\nend\n")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(log:find("WARNING: Cannot create row name beginning \"HiGHS_R\"", 1, true) ~=
        nil)
    REQUIRE(highs:getLp().num_row_ == 2)
    REQUIRE(highs:getLp().row_names_.n == 0)
end)

TEST_CASE("lp-file-format-file-not-found", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:readModel("does-not-exist.lp") == HighsStatus.kError)
end)

TEST_CASE("lp-file-format-integrality", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-integrality"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    -- Semi-continuous variables that are also general or binary are
    -- semi-integer, whatever order the sections are in
    local highs = Highs.new()
    REQUIRE(readLp(highs, filename,
        "min\n obj: a + b + c\nbounds\n 1 <= a <= 2\n 1 <= b <= 2\n" ..
        " 1 <= c <= 2\ngeneral\n a\nsemi\n a b c\ngeneral\n b c\n" ..
        "binary\n b\nsemi\n c\nend\n") == HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().integrality_,
        H.vecNew(3, HighsVarType.kSemiInteger)))
    REQUIRE(H.vecEqual(highs:getLp().col_upper_, H.vec(2, 2, 2)))
end)

-- A file that is larger than the chunks that the reader reads, with tokens
-- that cross the boundaries between chunks
--
-- (the original appends to one std::string; here the lines are joined at the
-- end, since appending to a Lua string copies it every time. std::to_string
-- of a HighsInt is "%d".)
local function largeLpFile(num_row, extra)
    local content = { "min\n obj: y\nst\n" }
    for i = 0, num_row - 1 do
        content[#content + 1] = " c" .. ("%d"):format(i) .. ": " .. ("%d"):format(i + 1) .. " x" ..
            ("%d"):format(i % 1000) .. " + y >= " .. ("%d"):format(i) .. "\n"
    end
    return table.concat(content) .. extra .. "end\n"
end

TEST_CASE("lp-file-format-large-file", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-large-file"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local num_row = 100000
    local highs = Highs.new()
    REQUIRE(readLp(highs, filename, largeLpFile(num_row, "")) ==
        HighsStatus.kOk)
    local lp = highs:getLp()
    REQUIRE(lp.num_row_ == num_row)
    REQUIRE(lp.num_col_ == 1001)
    -- Check every value, by summing them
    local sum_value = 0
    for iEl = 0, lp.a_matrix_.value_.n - 1 do sum_value = sum_value + lp.a_matrix_.value_[iEl] end
    REQUIRE(sum_value == num_row * (num_row + 1) / 2 + num_row)
    local sum_lower = 0
    for iRow = 0, lp.row_lower_.n - 1 do sum_lower = sum_lower + lp.row_lower_[iRow] end
    REQUIRE(sum_lower == num_row * (num_row - 1) / 2)
    REQUIRE(lp.row_names_[lp.row_names_.n - 1] == "c" .. ("%d"):format(num_row - 1))

    -- Diagnostics near the end of the file show the right line
    local status, log
    status, log = readLp(highs, filename, largeLpFile(num_row, " c: x y >= 1\n"))
    REQUIRE(status == HighsStatus.kError)
    REQUIRE(log:find("ERROR:   expected `+` or `-`, found `y`\n" ..
        "      --> " ..
        filename ..
        ":100004:7\n" ..
        "       |\n" ..
        "100004 |  c: x y >= 1\n" ..
        "       |       ^ expected `+` or `-` before this\n", 1, true) ~=
        nil)
    status, log = readLp(highs, filename, largeLpFile(num_row, " d: x0 + 1 >= 1\n"))
    REQUIRE(status == HighsStatus.kWarning)
    REQUIRE(log:find("WARNING: a constant on the left-hand side of a " ..
        "constraint is ignored\n" ..
        "      --> " ..
        filename ..
        ":100004:8\n" ..
        "       |\n" ..
        "100004 |  d: x0 + 1 >= 1\n" ..
        "       |        ^^^ this constant is ignored\n", 1, true) ~=
        nil)

    -- A name that is longer than a chunk
    local name = string.rep("x", 1500000)
    REQUIRE(readLp(highs, filename, "min\n obj: " .. name .. "\nend\n") ==
        HighsStatus.kOk)
    REQUIRE(H.vecEqual(highs:getLp().col_names_, H.vec(name)))
end)

TEST_CASE("lp-file-format-just-over-1mib", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- The lexer reads chunks of 16kB, 32kB, ..., 512kB, and then 1MiB. A file
    -- that is just over 1MiB reaches the end of the file in the first 1MiB
    -- chunk.
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-just-over-1mib"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local one_mib = 2 ^ 20 -- size_t{1} << 20
    -- (as in largeLpFile, the lines are joined at the end; content_size is
    -- content.size() of the original while the lines are added)
    local lines = { "min\n obj: y\nst\n" }
    local content_size = #lines[1]
    local num_row = 0
    while content_size <= one_mib do
        local line = " c" .. ("%d"):format(num_row) .. ": " ..
            ("%d"):format(num_row + 1) .. " x" ..
            ("%d"):format(num_row % 1000) ..
            " + y >= " .. ("%d"):format(num_row) .. "\n"
        lines[#lines + 1] = line
        content_size = content_size + #line
        num_row = num_row + 1
    end
    lines[#lines + 1] = "end\n"
    local content = table.concat(lines)
    REQUIRE(#content > one_mib)
    REQUIRE(#content < one_mib + 64)
    local highs = Highs.new()
    REQUIRE(readLp(highs, filename, content) == HighsStatus.kOk)
    local lp = highs:getLp()
    REQUIRE(lp.num_row_ == num_row)
    REQUIRE(lp.num_col_ == 1001)
    -- Check every value, by summing them
    local sum_value = 0
    for iEl = 0, lp.a_matrix_.value_.n - 1 do sum_value = sum_value + lp.a_matrix_.value_[iEl] end
    REQUIRE(sum_value == num_row * (num_row + 1) / 2 + num_row)
    local sum_lower = 0
    for iRow = 0, lp.row_lower_.n - 1 do sum_lower = sum_lower + lp.row_lower_[iRow] end
    REQUIRE(sum_lower == num_row * (num_row - 1) / 2)
    REQUIRE(lp.row_names_[lp.row_names_.n - 1] == "c" .. ("%d"):format(num_row - 1))
end)

TEST_CASE("lp-file-format-corrupt-gzip", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-corrupt-gzip"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local content = "\031\139\008\000\000\000\000\000\000\003\007"
    local highs = Highs.new()
    local status, log = readLp(highs, filename, content)
    REQUIRE(status == HighsStatus.kError)
    -- #ifdef ZLIB_FOUND in the original: the macro of HConfig.h is
    -- H.ZLIB_FOUND, nil where it is not defined
    if H.ZLIB_FOUND then
        REQUIRE(log:find("invalid block type", 1, true) ~= nil)
    end
end)

TEST_CASE("lp-file-format-long-token-of-utf8-continuation", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-long-token-of-utf8-continuation"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local content = string.rep("\128", 40) .. "\n"
    local highs = Highs.new()
    local status, log = readLp(highs, filename, content)
    REQUIRE(status == HighsStatus.kError)
    REQUIRE(log:find("expected a section keyword", 1, true) ~= nil)
end)

TEST_CASE("lp-file-format-corrupt-gzip-after-parse-error", "[LpFileFormat]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- A parse error at the start of a long line, in a gzip file whose checksum
    -- is wrong. The parser stops before the end of the stream, but rendering
    -- the error reads the rest of the line, which reaches the bad checksum.
    -- The tokens are short, so the parser stops reading early. The data is in
    -- stored (uncompressed) deflate blocks of 60000 bytes.
    os.execute("mkdir -p tests/tmp")
    local test_name = "lp-file-format-corrupt-gzip-after-parse-error"
    local filename = "tests/tmp/" .. test_name .. ".lp"
    local content = "\031\139\008\000\000\000\000\000\000\003"
    local kBlock = 60000
    local kNumBlock = 4
    for b = 0, kNumBlock - 1 do
        -- (pieces joined at the end, as in largeLpFile)
        local pieces = {}
        local data_size = 0
        while data_size < kBlock do
            pieces[#pieces + 1] = "x "
            data_size = data_size + 2
        end
        local data = table.concat(pieces)
        if b == 0 then data = "bad " .. data:sub(5) end -- data.replace(0, 4, "bad ")
        if b + 1 == kNumBlock then data = data:sub(1, -2) .. "\n" end -- data.back() = '\n'
        content = content .. string.char(b + 1 == kNumBlock and 1 or 0) -- BFINAL, BTYPE = stored
        content = content .. string.char(bit.band(kBlock, 0xFF))
        content = content .. string.char(bit.rshift(kBlock, 8))
        content = content .. string.char(bit.band(bit.bnot(kBlock), 0xFF))
        content = content .. string.char(bit.band(bit.rshift(bit.bnot(kBlock), 8), 0xFF))
        content = content .. data
    end
    content = content .. string.rep("\000", 8) -- wrong CRC32 and length
    local highs = Highs.new()
    local status, log = readLp(highs, filename, content)
    REQUIRE(status == HighsStatus.kError)
    -- #ifdef ZLIB_FOUND in the original
    if H.ZLIB_FOUND then
        REQUIRE(log:find("expected a section keyword, found `bad`", 1, true) ~=
            nil)
    end
end)
