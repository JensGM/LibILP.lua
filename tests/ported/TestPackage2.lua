-- NOT FROM HiGHS. Checks written for the port of package 2 (file readers and writers): reading and
-- writing models in MPS format (free and fixed) and in LP format, called directly, without the
-- `Highs` class. HiGHS's own tests of the readers (TestFilereader, TestLpFileFormat, TestIO,
-- TestNames) go through that class and wait for package 5.
--
-- Where the expected values come from:
--   * The tables `free_format` and `fixed_format` and the values of the small models were printed by
--     the reference solver (highspy 1.16.0: readModel, then getLp and getModel). What highspy shows is
--     the model after Highs::passModel, which the readers do not call: the checks say where that
--     makes a difference (values of 1e20 and more become infinite, a Hessian is stored as its lower
--     triangle, tiny matrix values are removed).
--   * The statuses of the files that fail or warn, and the log texts, are HiGHS's, from the same runs.
--   * The texts of `written_mps` and `written_lp` were written by highspy's writeModel for the same
--     model.
--   * The LP format cases of TestLpFileFormat.lua are run as they are, against a stand-in for the
--     `Highs` class made of the few lines of Highs::readModel that call the reader.
local H = dofile("tests/load.lua")("lp_data/HConst", "lp_data/HighsStatus", "lp_data/HStruct", "util/HighsCDouble",
    "util/HighsHash", "util/HighsHashTree", "util/HighsRandom", "util/HighsIntegers", "util/HighsSort", "util/HSet",
    "util/HighsRbTree", "util/HighsUtils", "util/HighsMatrixUtils", "util/HighsSparseMatrix", "lp_data/HighsLp",
    "model/HighsHessian", "model/HighsModel", "io/HighsIO", "util/stringutil", "io/Filereader", "io/HMPSIO",
    "io/HMpsFF", "io/FilereaderMps", "io/LpReader", "io/FilereaderLp")

local vec, vecNew, vecEqual = H.vec, H.vecNew, H.vecEqual
local HighsStatus, HighsVarType, ObjSense = H.HighsStatus, H.HighsVarType, H.ObjSense
local MatrixFormat, HessianFormat = H.MatrixFormat, H.HessianFormat
local FilereaderRetcode = H.FilereaderRetcode
local kHighsInf = H.kHighsInf
local inf = kHighsInf
local nan = 0 / 0

os.execute("mkdir -p tests/tmp")

--------------------------------------------------------------------------
-- helpers
--------------------------------------------------------------------------

-- What the readers and writers read of HighsOptions (lp_data/HighsOptions, package 5), with HiGHS's
-- defaults, and log options that collect what is logged to the user in `log.text`.
local function newOptions(free)
    local log = { text = "" }
    local log_options = H.HighsLogOptions.new()
    log_options.output_flag = true
    log_options.log_to_console = false
    log_options.log_dev_level = 0
    log_options.user_log_callback = function(type, message, data) data.text = data.text .. message end
    log_options.user_log_callback_data = log
    local options = {
        mps_parser_type_free = free ~= false,
        time_limit = kHighsInf,
        keep_n_rows = -1, -- kKeepNRowsDeleteRows
        log_options = log_options,
    }
    return options, log
end

-- Reads a model file as Highs::readModel does, up to the call of passModel:
-- returns the reader's code, the model and the log.
local function read(path, free)
    local options, log = newOptions(free)
    local reader = H.Filereader.getFilereader(options.log_options, path)
    REQUIRE(reader ~= nil, path)
    local model = H.HighsModel.new()
    local code = reader:readModelFromFile(options, path, model)
    -- Highs::passModel gives the matrix the dimensions of the LP, which the MPS readers leave unset
    model.lp_:setMatrixDimensions()
    return code, model, log.text
end

local function readText(text, extension, free)
    local options, log = newOptions(free)
    local reader = H.Filereader.getFilereader(options.log_options, "model." .. extension)
    local model = H.HighsModel.new()
    local code = reader:readModelFromString(options, text, model, "model." .. extension)
    model.lp_:setMatrixDimensions()
    return code, model, log.text
end

local function writeText(model, extension, free)
    local options, log = newOptions(free)
    local writer = H.Filereader.getFilereader(options.log_options, "model." .. extension)
    local status, text = writer:writeModelToString(options, model)
    return status, text, log.text
end

local code_name = {}
for name, value in pairs(FilereaderRetcode) do code_name[value] = name end

-- highspy shows a bound of 1e20 or more as infinite (assessLp does that)
-- (a NaN is not: tested through H.isnan, as the game's Lua compares a NaN as true)
local function isInf(x) return not H.isnan(x) and math.abs(x) >= 1e20 end

local function finiteSum(v)
    local sum = 0
    for index = 0, v.n - 1 do
        if not isInf(v[index]) then sum = sum + v[index] end
    end
    return sum
end

local function countInf(v)
    local count = 0
    for index = 0, v.n - 1 do
        if isInf(v[index]) then count = count + 1 end
    end
    return count
end

-- (NaNs through H.isnan: the game's Lua compares a NaN as equal to anything)
local function same(a, b)
    if H.isnan(a) or H.isnan(b) then return H.isnan(a) and H.isnan(b) end
    return a == b
end

-- the entries of a Hessian as a map "row,col" -> value, lower triangle only, repeated entries summed
-- and zeros left out: what Highs::passModel keeps of it
local function lowerTriangle(hessian)
    local entries, count = {}, 0
    for col = 0, hessian.dim_ - 1 do
        for el = hessian.start_[col], hessian.start_[col + 1] - 1 do
            local row = hessian.index_[el]
            -- a triangular Hessian from the fixed format reader holds the upper triangle of a
            -- QUADOBJ section by columns of the file, which is the lower triangle by rows
            local i, j = math.max(row, col), math.min(row, col)
            if hessian.format_ == HessianFormat.kTriangular or row >= col then
                local key = i .. "," .. j
                entries[key] = (entries[key] or 0) + hessian.value_[el]
            end
        end
    end
    for key, value in pairs(entries) do
        if value == 0 then entries[key] = nil else count = count + 1 end
    end
    return entries, count
end

local function sameEntries(a, b)
    for key, value in pairs(a) do
        if b[key] ~= value then return false, key end
    end
    for key, value in pairs(b) do
        if a[key] ~= value then return false, key end
    end
    return true
end

-- the matrix as a map "row,col" -> value
local function matrixEntries(matrix)
    local entries = {}
    REQUIRE(matrix:isColwise())
    for col = 0, matrix.num_col_ - 1 do
        for el = matrix.start_[col], matrix.start_[col + 1] - 1 do
            entries[matrix.index_[el] .. "," .. col] = matrix.value_[el]
        end
    end
    return entries
end

local function value(matrix, row, col) return matrixEntries(matrix)[row .. "," .. col] end

local function countType(integrality, ...)
    local count = 0
    for index = 0, integrality.n - 1 do
        for k = 1, select("#", ...) do
            if integrality[index] == (select(k, ...)) then count = count + 1 end
        end
    end
    return count
end

local function fileText(path)
    local file = io.open(path, "rb")
    if not file then return nil end
    local text = file:read("*a")
    file:close()
    return text
end

--------------------------------------------------------------------------
-- stringutil
--------------------------------------------------------------------------
TEST_CASE("package2: stringutil", "[package2]", function()
    REQUIRE(H.tolower("MiXed 12") == "mixed 12")
    REQUIRE(H.toupper("MiXed 12") == "MIXED 12")
    REQUIRE(H.ltrim("  \t a b \r\n") == "a b \r\n")
    REQUIRE(H.rtrim("  \t a b \r\n") == "  \t a b")
    REQUIRE(H.trim("  \t a b \r\n") == "a b")
    REQUIRE(H.trim(" \t\r\n") == "")
    REQUIRE(H.trim("") == "")
    REQUIRE(H.trim("xxaxx", "x") == "a")
    REQUIRE(H.is_empty(""))
    REQUIRE(H.is_empty(" \t\r"))
    REQUIRE(not H.is_empty(" a "))
    REQUIRE(H.is_empty(" "))
    REQUIRE(not H.is_empty("a"))
    -- positions count from 0, as in the C++
    REQUIRE(H.is_end("abc  ", 3))
    REQUIRE(H.is_end("abc  ", 5))
    REQUIRE(not H.is_end("abc  d", 3))
    REQUIRE(H.first_word("  ab  cd", 0) == "ab")
    REQUIRE(H.first_word("  ab  cd", 4) == "cd")
    REQUIRE(H.first_word("  ab  cd", 3) == "b")
    REQUIRE(H.first_word("  ab  cd", 8) == "")
    REQUIRE(H.first_word_end("  ab  cd", 0) == 4)
    REQUIRE(H.first_word_end("  ab  cd", 4) == 8)
    REQUIRE(H.first_word_end("  ab  ", 4) == 6)
    REQUIRE(H.is_substring_case("Hello World", "WORLD"))
    REQUIRE(not H.is_substring_case("Hello World", "WORLDS"))
    REQUIRE(H.is_substring_case("Hello", ""))
    REQUIRE(H.joinString(vec("a", "b", "c"), ", ") == "a, b, c")
    REQUIRE(H.joinString(vec(), ", ") == "")
end)

TEST_CASE("package2: atof", "[package2]", function()
    -- C's atof, which the MPS readers use: the longest number at the start, 0 if there is none
    REQUIRE(H.atof("1.5") == 1.5)
    REQUIRE(H.atof("  -2.5e3xyz") == -2500)
    REQUIRE(H.atof("+.5") == 0.5)
    REQUIRE(H.atof("5.") == 5)
    REQUIRE(H.atof("1e") == 1)
    REQUIRE(H.atof("1e+") == 1)
    REQUIRE(H.atof("1.0D3") == 1)
    REQUIRE(H.atof("abc") == 0)
    REQUIRE(H.atof("") == 0)
    REQUIRE(H.atof("-") == 0)
    REQUIRE(H.atof(".") == 0)
    REQUIRE(H.atof("inf") == inf)
    REQUIRE(H.atof("-Infinity") == -inf)
    REQUIRE(H.atof("INFx") == inf)
    REQUIRE(H.isnan(H.atof("nan")))
    REQUIRE(H.atof("0x10") == 16)
    REQUIRE(H.atof("1e400") == inf)
    REQUIRE(H.atof("0.10000000000000001") == 0.1)
    REQUIRE(H.atof("12 34") == 12)
end)

--------------------------------------------------------------------------
-- Filereader
--------------------------------------------------------------------------
TEST_CASE("package2: Filereader helpers", "[package2]", function()
    REQUIRE(FilereaderRetcode.kOk == 0)
    REQUIRE(FilereaderRetcode.kWarning == 1)
    REQUIRE(FilereaderRetcode.kFileNotFound == 2)
    REQUIRE(FilereaderRetcode.kParserError == 3)
    REQUIRE(FilereaderRetcode.kNotImplemented == 4)
    REQUIRE(FilereaderRetcode.kTimeout == 5)

    local options, log = newOptions()
    local log_options = options.log_options
    local mps = H.Filereader.getFilereader(log_options, "a/b/model.mps")
    REQUIRE(getmetatable(mps) == H.FilereaderMps)
    REQUIRE(getmetatable(H.Filereader.getFilereader(log_options, "model.MPS")) == H.FilereaderMps)
    REQUIRE(getmetatable(H.Filereader.getFilereader(log_options, "model.lp")) == H.FilereaderLp)
    REQUIRE(getmetatable(H.Filereader.getFilereader(log_options, "model.Lp")) == H.FilereaderLp)
    REQUIRE(getmetatable(H.Filereader.getFilereader(log_options, "model.mps.lp")) == H.FilereaderLp)
    REQUIRE(H.Filereader.getFilereader(log_options, "tests/instances/model.xyz") == nil)
    REQUIRE(H.Filereader.getFilereader(log_options, "tests/instances/garbage.ems") == nil)
    REQUIRE(H.Filereader.getFilereader(log_options, "model") == nil)
    REQUIRE(H.Filereader.getFilereader(log_options, "") == nil)
    REQUIRE(log.text == "")
    -- A HiGHS built without zlib, as the port is, cannot read a compressed file
    REQUIRE(not H.ZLIB_FOUND)
    REQUIRE(H.Filereader.getFilereader(log_options, "model.mps.gz") == nil)
    REQUIRE(log.text == "ERROR:   HiGHS build without zlib support. Cannot read .gz file.\n")

    REQUIRE(H.extractModelName("tests/instances/afiro.mps") == "afiro")
    REQUIRE(H.extractModelName("afiro.mps") == "afiro")
    REQUIRE(H.extractModelName("C:\\models\\afiro.lp") == "afiro")
    REQUIRE(H.extractModelName("dir.d/afiro.mps.gz") == "afiro")
    REQUIRE(H.extractModelName("dir/a.b.mps") == "a.b")
    REQUIRE(H.extractModelName("dir/noextension") == "noextension")
    REQUIRE(H.extractModelName("") == "")

    local function interpret(code)
        local options, log = newOptions()
        H.interpretFilereaderRetcode(options.log_options, "the.file", code)
        return log.text
    end
    REQUIRE(interpret(FilereaderRetcode.kOk) == "")
    REQUIRE(interpret(FilereaderRetcode.kWarning) == "")
    REQUIRE(interpret(FilereaderRetcode.kFileNotFound) == "ERROR:   File the.file not found\n")
    REQUIRE(interpret(FilereaderRetcode.kParserError) == "ERROR:   Parser error reading the.file\n")
    REQUIRE(interpret(FilereaderRetcode.kNotImplemented) == "ERROR:   Parser not implemented for the.file")
    REQUIRE(interpret(FilereaderRetcode.kTimeout) == "ERROR:   Parser reached timeout\n")
end)

TEST_CASE("package2: files that cannot be opened", "[package2]", function()
    -- TestFilereader "filereader-edge-cases": a file that is not there
    for _, path in ipairs({ "tests/instances/.mps", "tests/instances/.lp", "does-not-exist.lp",
        "tests/instances/nonexistent.mps" }) do
        local code = read(path)
        REQUIRE(code == FilereaderRetcode.kFileNotFound, path)
        code = read(path, false)
        REQUIRE(code == FilereaderRetcode.kFileNotFound, path)
    end
    -- In the game there is no H.readFile: the same outcome
    local readFile = H.readFile
    H.readFile = nil
    local code_mps = read("tests/instances/afiro.mps")
    local code_fixed = read("tests/instances/afiro.mps", false)
    local code_lp = read("tests/instances/qjh.lp")
    H.readFile = readFile
    REQUIRE(code_mps == FilereaderRetcode.kFileNotFound)
    REQUIRE(code_fixed == FilereaderRetcode.kFileNotFound)
    REQUIRE(code_lp == FilereaderRetcode.kFileNotFound)

    -- TestFilereader "filereader-lp-cannot-open-file" and "filereader-mps-cannot-open-file"
    local model = H.HighsModel.new()
    for _, path in ipairs({ "tests/NONEXISTENT/FILEPATH/model.lp", "tests/NONEXISTENT/FILEPATH/model.mps" }) do
        local options, log = newOptions()
        local writer = H.Filereader.getFilereader(options.log_options, path)
        REQUIRE(writer:writeModelToFile(options, path, model) == HighsStatus.kError, path)
        REQUIRE(log.text == "ERROR:   Cannot open file " .. path .. "\n", log.text)
    end
    local writeFile = H.writeFile
    H.writeFile = nil
    local options = newOptions()
    local status_mps = H.FilereaderMps.new():writeModelToFile(options, "tests/tmp/package2-none.mps", model)
    local status_lp = H.FilereaderLp.new():writeModelToFile(options, "tests/tmp/package2-none.lp", model)
    H.writeFile = writeFile
    REQUIRE(status_mps == HighsStatus.kError)
    REQUIRE(status_lp == HighsStatus.kError)
end)

--------------------------------------------------------------------------
-- every instance
--------------------------------------------------------------------------
-- The columns: file, status of Highs::readModel, num_col, num_row, number of matrix nonzeros, sense,
-- offset, number of integer columns, number of semi-continuous and semi-integer columns, size of
-- integrality_, sum of the costs, sum of the matrix values, sum of the matrix indices, sums of the
-- finite column lower and upper bounds and row lower and upper bounds, number of infinite bounds,
-- number of column names and of row names, first and last column name, first and last row name,
-- dimension of the Hessian, number of entries of its lower triangle, and their sum.
local free_format = {
    { "1448.lp", "kError" },
    { "1449a.lp", "kError" },
    { "1449b.lp", "kError" },
    { "1451.lp", "kWarning", 1, 11, 11, 1, 0, 1, 0, 1, 1, 11, 55, 0, 0, 44, 0, 12, 1, 11, "x", "x", "end", "cs9", 0, 0, 0 },
    { "2122.lp", "kOk", 855, 1060, 2342, -1, 0, 257, 0, 855, -1610.3463366592428, -1634020.9166666665, 1210328, 1, 3180302, -80820.39935689903, 5385900.648747297, 1009, 855, 1060, "x1", "x855", "con1", "con1060", 0, 0, 0 },
    { "2171.mps", "kOk", 5, 98, 490, 1, 0, 4, 0, 5, 80.61000000000001, 156.39999999999992, 23765, -1000, 1000, 909.8199999999999, 2.8300000000000125, 98, 5, 98, "x0", "x4", "_C1", "_C98", 0, 0, 0 },
    { "25fv47.mps", "kOk", 1571, 821, 10400, 1, 0, 0, 0, 0, 752.4339000000001, -8163.244722999981, 3969752, 0, 0, 6845.739995000001, 30235.929816999997, 1876, 1571, 821, "MSEXP", "1ZHREX", "F1X.0", "RT1JA", 0, 0, 0 },
    { "2821-duplicate.mps", "kOk", 5, 3, 7, 1, 0, 0, 0, 0, -12, 4, 7, 0, 0, 4, 4, 5, 5, 3, "X0", "X4", "X6", "X8", 5, 7, 12 },
    { "2821-qmatrix.mps", "kOk", 5, 3, 7, 1, 0, 0, 0, 0, -12, 4, 7, 0, 0, 4, 4, 5, 5, 3, "X0", "X4", "X6", "X8", 5, 7, 12 },
    { "2821-quadobj.mps", "kOk", 5, 3, 7, 1, 0, 0, 0, 0, -12, 4, 7, 0, 0, 4, 4, 5, 5, 3, "X0", "X4", "X6", "X8", 5, 7, 12 },
    { "2821-summation.mps", "kOk", 5, 3, 7, 1, 0, 0, 0, 0, -12, 4, 7, 0, 0, 4, 4, 5, 5, 3, "X0", "X4", "X6", "X8", 5, 7, 12 },
    { "2821.mps", "kOk", 5, 3, 7, 1, 0, 0, 0, 0, -12, 4, 7, 0, 0, 4, 4, 5, 5, 3, "X0", "X4", "X6", "X8", 5, 7, 12 },
    { "2894.mps", "kOk", 5, 15, 25, 1, 127.274767880806, 0, 0, 0, -214.96308456251919, -30, 170, 0, 0, 0, -31.716768830925137, 25, 5, 15, "x[1]", "x[5]", "r0", "r14", 5, 15, 160 },
    { "3015.mps", "kOk", 696, 866, 2982, 1, 0, 197, 78, 696, -37163.00000000018, 21328.814216063773, 1279476, 534.9743330958839, 17153.76425105, 0, 72423.8153525, 1506, 696, 866, "c0", "c695", "r0", "r865", 0, 0, 0 },
    { "3322.mps", "kOk", 15, 3, 24, -1, 0, 0, 0, 0, -1113933.1922465567, 12868.250297272383, 32, 0, 0, 1, 1, 13, 15, 3, "MPB_lambda_0_0", "c_ekk7", "MPB_norm_0_0", "MPB_coupling_0_0", 15, 15, -11.390625 },
    { "3359.mps", "kOk", 88, 69, 175, -1, 0, 88, 0, 88, 27, -37, 5945, 0, 0, 1, 1, 88, 88, 69, "x_b0", "e_17_24", "in_b0", "out_b34", 0, 0, 0 },
    { "3459.mps", "kOk", 30, 20, 182, 1, 0, 0, 0, 0, 155, 370, 1748, 0, 0, 56.973303965975845, 116.97330396597584, 30, 30, 20, "c0", "c29", "r0", "r19", 0, 0, 0 },
    { "3512-dual-cancellation.lp", "kOk", 28, 15, 54, 1, 0, 0, 0, 0, -4, 0, 348, 14999999957, 15200000012, 0, 0, 0, 28, 15, "x0", "x27", "r0", "r14", 0, 0, 0 },
    { "3512-feasible.lp", "kOk", 19, 10, 38, 1, 0, 0, 0, 0, 2, 0, 166, -3000000008, -2999999885, 0, 0, 0, 19, 10, "x0", "x18", "r0", "r9", 0, 0, 0 },
    { "3512-solve-error.lp", "kOk", 10, 7, 20, 1, 0, 0, 0, 0, -16723271, 0, 62, 0, 4002502000, 0, 0, 0, 10, 7, "x0", "x9", "r0", "r6", 0, 0, 0 },
    { "80bau3b.mps", "kOk", 9799, 2262, 21002, 1, 0, 0, 0, 0, 96706.2581000011, 4037.5153500000997, 24810743, 378961.4681800038, 3391289.1604499947, 58267.17969000001, 3131.883, 8577, 9799, 2262, "AUAEL...", "ZU9TDUA.", "BCEANAUC", "XD9BSULF", 0, 0, 0 },
    { "adlittle.mps", "kOk", 97, 56, 383, 1, 0, 0, 0, 0, -8910.660000000002, 325.70079999999996, 12476, 0, 0, 1832.5, 3482.100000000001, 138, 97, 56, "...100", "...196", "....01", "....56", 0, 0, 0 },
    { "afiro.mps", "kOk", 32, 27, 83, 1, 0, 0, 0, 0, 8.2, 25.37, 1134, 0, 0, 44, 1814, 51, 32, 27, "X01", "X39", "R09", "X51", 0, 0, 0 },
    { "atwood0.mps", "kOk", 51, 2, 102, 1, 0, 0, 0, 0, 0, 60.61585186899998, 51, 0, 0, 1.26, 1.26, 51, 51, 2, "c0", "c50", "r0", "r1", 51, 1276, 33.11009380999999 },
    { "avgas.mps", "kOk", 8, 10, 30, 1, 0, 0, 0, 0, -20, -22, 153, 0, 8, -8, 0, 10, 8, 10, "C1", "C8", "R1", "R10", 0, 0, 0 },
    { "bandm.mps", "kOk", 472, 305, 2494, 1, 0, 0, 0, 0, -207.3356, 5685.50855000001, 390321, 0, 0, 731.6700000000002, 731.6700000000002, 472, 472, 305, "KUWATS", "200IF", "....3", ".G.22A", 0, 0, 0 },
    { "bell5.mps", "kOk", 104, 91, 266, 1, 0, 58, 0, 104, 1563505.2395700002, -28783.985344000044, 12073, 0, 94630, 0, -26236, 137, 104, 91, "c1", "f16", "A1", "F15", 0, 0, 0 },
    { "bgetam.mps", "kOk", 688, 400, 2409, 1, 0, 0, 0, 0, -2469.3332770689995, 24112.688627115043, 494934, 199.72060105000003, 1105.018751286, 0, 13097.469954600001, 599, 688, 400, "KAPSTK00", "CSPLUT75", "COSTEN00", "CLDMIN40", 0, 0, 0 },
    { "blending.mps", "kOk", 2, 2, 4, 1, 0, 0, 0, 0, -18, 2, 2, 0, 0, 0, 330, 4, 2, 2, "P1", "P2", "F1", "F2", 0, 0, 0 },
    { "bound_implied.mps", "kOk", 112, 73, 177, 1, 0, 96, 0, 112, 0, 1286, 7513, 0, 352, 2, 652, 1, 112, 73, "x14", "x1506", "c10", "c960", 0, 0, 0 },
    { "box1.mps", "kOk", 261, 231, 651, 1, 0, 0, 0, 0, 261, -1, 91455, 261, 0, 0, 0, 261, 261, 231, "E0000", "E0260", "P0000000", "R0035", 0, 0, 0 },
    { "chip.mps", "kOk", 2, 2, 4, 1, 0, 0, 0, 0, -35, 8, 2, 0, 0, 0, 200, 4, 2, 2, "P1", "P2", "ASSEMBLY", "FINISHNG", 0, 0, 0 },
    { "comment.mps", "kError" },
    { "cplex1.mps", "kOk", 3221, 3005, 8944, 1, 0, 0, 0, 0, -1112.9, -85895.2708467824, 13279015, 0, 11605277.690959156, 95327778.86733088, 1085327703.8745, 5006, 3221, 3005, "x1", "x3221", "c1", "c3005", 0, 0, 0 },
    { "dD2e.mps", "kOk", 2, 0, 0, 1, 0, 0, 0, 0, -3, 0, 0, 0, 2000, 0, 0, 0, 2, 0, "C1", "C2", "", "", 0, 0, 0 },
    { "dcmulti.mps", "kOk", 548, 290, 1315, 1, 0, 75, 0, 548, 30648.90000000004, -17760, 183511, 0, 75, 1966, 3266, 685, 548, 290, "D111", "W53", "2", "291", 0, 0, 0 },
    { "dominated-cols-container-overflow.mps", "kOk", 12, 13, 33, 1, 2, 12, 0, 12, 64000, 1807, 172, 0, 12, 2, 802.000004, 11, 12, 13, "t1", "d2_5", "total_disk", "avail_1_5", 0, 0, 0 },
    { "e226.mps", "kOk", 282, 223, 2578, 1, 7.113, 0, 0, 0, 14.867340000000029, -3337.910559999994, 292680, 0, 0, 55.139700000000005, 231.2138, 472, 282, 223, ".ETHSD", ".VNFHF", "...010", "...303", 0, 0, 0 },
    { "egout-ac.mps", "kOk", 141, 98, 282, 1, 0, 0, 0, 0, 0, -6382.199999999999, 10560, 117.03999999999999, 172.03999999999996, 0, 0, 110, 141, 98, "I.001...", "F.042...", "...", "U.042...", 0, 0, 0 },
    { "egout.mps", "kOk", 141, 98, 282, 1, 0, 55, 0, 141, 793.3909999999998, -6382.199999999999, 10560, 117.03999999999999, 172.03999999999996, 0, 0, 110, 141, 98, "I.001...", "F.042...", "...", "U.042...", 0, 0, 0 },
    { "etamacro.mps", "kOk", 688, 400, 2409, 1, 0, 0, 0, 0, 2469.3332967530005, 24112.688659999963, 494934, 199.72059999999993, 1105.01875, 0, 13152.469960000004, 599, 688, 400, "KAPSTK00", "CSPLUT75", "COSTEN00", "CLDMIN40", 0, 0, 0 },
    { "ex72a.mps", "kOk", 215, 197, 467, 1, 0, 0, 0, 0, 215, 1, 50590, 215, 0, 0, 0, 215, 215, 197, "E0000", "E0214", "P0000000", "R0070", 0, 0, 0 },
    { "fixed-binary.lp", "kOk", 1, 0, 0, 1, 0, 1, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 1, 0, "x1", "x1", "", "", 0, 0, 0 },
    { "flugpl.mps", "kOk", 18, 18, 46, 1, 0, 11, 0, 18, 25380, 197.5, 402, 285, 483, 56060, 60, 19, 18, 18, "STM1", "UE6", "ANZ1", "UEB6", 0, 0, 0 },
    { "forest6.mps", "kOk", 95, 66, 210, 1, 0, 0, 0, 0, 320.49433899999997, -34.20000000000001, 6735, 0, 135000, 7050, 0, 126, 95, 66, "IBR0", "WGA6", "D1", "WGA6", 0, 0, 0 },
    { "galenet.mps", "kOk", 8, 8, 16, 1, 0, 0, 0, 0, 0, 8, 56, 0, 132, 60, 60, 6, 8, 8, "T14", "T58", "S1", "D8", 0, 0, 0 },
    { "gams10am.mps", "kOk", 61, 114, 297, 1, 0, 0, 0, 0, 1, 11.72727273, 20439, -187.496503495, 359.748251746, -128.67692307599998, 133.56223775499996, 112, 61, 114, "C0000001", "C0000061", "R0000001", "R0000114", 0, 0, 0 },
    { "garbage.lp", "kError" },
    { "garbage.mps", "kError" },
    { "gas11.mps", "kWarning", 862, 459, 2154, 1, 0, 0, 0, 0, -1782070050232.6816, -2936.5559099853385, 509967, -46308.41499999999, 25558.999999999996, 513685.27200210484, 513685.27200210484, 1062, 862, 459, "ek1", "ek862", "ro1", "ro459", 0, 0, 0 },
    { "gesa2.mps", "kOk", 1224, 1392, 5064, 1, 0, 408, 0, 1224, 90934736.39999998, 25795.583664000136, 2527548, 0, 1248, 41147.38999999999, 48, 1848, 1224, 1392, "x...3101", "yv..1324", "CD..0101", "AD..1324", 0, 0, 0 },
    { "greenbea.mps", "kOk", 5405, 2392, 30877, 1, 0, 0, 0, 0, -17410.96960000001, 11987.61803999997, 36389107, 49789, 199424.09979, 0, 0, 5205, 5405, 2392, "AAG.....", "WVP5GPVE", "AAG.....", "KMC5....", 0, 0, 0 },
    { "gt2.mps", "kOk", 188, 29, 376, 1, 0, 188, 0, 188, 291998, 37104, 4838, 0, 1172, 7873, 108, 29, 188, 29, "x...0101", "x...1217", "dem...01", "avail.17", 0, 0, 0 },
    { "infeasible-mip0.mps", "kOk", 9, 11, 84, 1, 0, 6, 0, 9, 736.4199999999998, -739.2699999999998, 390, -700, 400, -1554.8999999999999, -69881.20000000001, 16, 9, 11, "a", "i", "c1", "c_b", 0, 0, 0 },
    { "infeasible-mip1.mps", "kOk", 22, 38, 281, 1, 0, 11, 0, 22, 1.053, -3618, 6565, 0, 11, 1761, 1845, 43, 22, 38, "C0", "C21", "R0", "R37", 0, 0, 0 },
    { "israel.mps", "kOk", 142, 174, 2269, 1, 0, 0, 0, 0, 11256.503999999994, 22994.935999999976, 150236, 0, 0, 0, 2215548.919999999, 316, 142, 174, "A301", "A442", "B1", "B174", 0, 0, 0 },
    { "issue-2095.mps", "kOk", 66, 29, 637, 1, 0, 66, 0, 66, 66, 637, 10606, 0, 66, 29, 29, 0, 66, 29, "c0", "c65", "r0", "r28", 0, 0, 0 },
    { "issue-2173.mps", "kOk", 15, 192, 2880, 1, 0, 7, 0, 15, -10.849999999999994, 710.429999999999, 275040, -3000, 3000, -355.98999999999995, 711.1700000000001, 192, 15, 192, "x0", "x9", "_C1", "_C192", 0, 0, 0 },
    { "issue-2204.mps", "kOk", 37, 12, 52, 1, 0, 37, 0, 37, 25, 16, 254, 0, 25, 8, 8, 24, 37, 12, "c0", "c36", "r0", "r11", 0, 0, 0 },
    { "issue-2290.mps", "kOk", 30, 35, 81, 1, 0, 2, 0, 30, 3.3333333333999997, 42.2500437499511, 1521, 0, 2, 25.299999999999997, 2056.1, 53, 30, 35, "c0", "c29", "r0", "r34", 0, 0, 0 },
    { "issue-2300.mps", "kOk", 35, 50, 145, -1, 0, 0, 0, 0, 1, -8.999882852947481, 3389, 0, 0, 0, 17, 89, 35, 50, "c0", "c34", "r0", "r49", 0, 0, 0 },
    { "issue-2388.lp", "kOk", 42, 34, 85, 1, 0, 2, 0, 42, 2, 20.66266772146449, 1310, 2.18074031231926, 15.289859263543466, 11.7, 5.5, 63, 42, 34, "x9", "x25", "c1", "c73", 0, 0, 0 },
    { "issue-2402.mps", "kOk", 36, 32, 344, 1, 0, 36, 0, 36, 0, 96, 7798, 0, 36, 36, 36, 8, 36, 32, "c0", "c35", "r0", "r31", 0, 0, 0 },
    { "issue-2446.mps", "kOk", 2200, 1963, 5206, -1, 0, 482, 0, 2200, -128.13202393624036, -1186694.1193333333, 4895200, 0, 3607041.9999999995, 4360.611121944438, 2284183.0915700006, 2032, 2200, 1963, "c0", "c2199", "r0", "r1962", 0, 0, 0 },
    { "issue-2585.lp", "kOk", 4, 6, 15, 1, 0, 2, 0, 4, -2.5999999999999996, 121.86999999999998, 39, -400, 400, 0, 1740.7846, 6, 4, 6, "a", "d", "HiGHS_R0", "HiGHS_R5", 0, 0, 0 },
    { "issue-2874-3.mps", "kOk", 4, 16, 39, 1, 0, 3, 0, 4, 857.07, -1161.92, 301, -400, 400, 2021.7825999999998, -71255.88218262, 16, 4, 16, "x0", "x3", "c0", "fbc", 0, 0, 0 },
    { "issue-2900.mps", "kOk", 40, 41, 153, -1, 0, 40, 0, 40, 693332240.0731605, 135041050.09817603, 4040, 0, 40, 0, 108000000, 41, 40, 41, "x21", "x169", "con44", "con344", 0, 0, 0 },
    { "issue-3166.mps", "kOk", 76, 9804, 76608, 1, 0, 76, 0, 76, 76, 76608, 383603616, 0, 76, 9804, 0, 9804, 76, 9804, "c0", "c75", "r0", "r9803", 0, 0, 0 },
    { "issue-3170.mps", "kOk", 30, 39, 137, 1, 0, 10, 0, 30, -2020367.750004, 197.5, 2407, 0, 4790, 0, 307, 39, 30, 39, "c0", "c29", "r0", "r38", 0, 0, 0 },
    { "issue-3171.mps", "kOk", 99, 85, 300, 1, 0, 49, 0, 99, 59885.24510000005, -877.85215, 11364, 0, 1973.6369999999986, 581.5669999999999, 600.5669999999999, 60, 99, 85, "x0", "z27", "bal0", "cyc26", 0, 0, 0 },
    { "issue-3433.mps", "kOk", 63, 74, 210, 1, 0, 60, 0, 63, 3, -356, 7060, 0, 201, 89, 86, 66, 63, 74, "c0", "c62", "r0", "r73", 0, 0, 0 },
    { "issue-3451.mps", "kOk", 40, 20, 225, 1, -20.63096295964264, 29, 0, 40, -9.147048032787097e-06, 57.99995384301924, 2049, 0, 337, -14.490207748123638, 59.314215531825326, 12, 40, 20, "x0", "x44", "r0", "r23", 0, 0, 0 },
    { "issue-3461.mps", "kOk", 188, 29, 376, 1, 0, 187, 0, 188, 291998, 37104.000001073546, 4838, 0, 1172, 7873, 108, 29, 188, 29, "x0", "x187", "r0", "r28", 0, 0, 0 },
    { "issue-3478.lp", "kOk", 77, 27, 160, 1, 0, 6, 0, 77, -12168.069400000002, -5993267.047199997, 1906, 0, 65009006, 0, 17951969, 21, 77, 27, "x0", "w5", "l0", "budget2", 0, 0, 0 },
    { "klein1.mps", "kOk", 54, 54, 696, 1, 0, 0, 0, 0, 0, 1397, 18194, 0, 0, -16, 0, 108, 54, 54, "x1", "x54", "c1", "c54", 0, 0, 0 },
    { "large-int-bounds.lp", "kOk", 25, 105, 317, 1, 0, 25, 0, 25, 55, -1676.0200713849244, 16095, -1050000001000, 6.6150000020999995e+19, -245, 1009900198.3429129, 105, 25, 105, "c0", "c24", "r0", "r104", 0, 0, 0 },
    { "lseu.mps", "kOk", 89, 28, 309, 1, 0, 89, 0, 89, 15494, -46748, 5620, 0, 89, 0, -5540, 28, 89, 28, "C101", "C189", "R101", "R128", 0, 0, 0 },
    { "nan0.mps", "kOk", 2, 2, 4, 1, 0, 0, 0, 0, nan, 8, 2, 0, 0, 0, 200, 4, 2, 2, "P1", "P2", "ASSEMBLY", "FINISHNG", 0, 0, 0 },
    { "nan1.mps", "kOk", 2, 2, 4, 1, 0, 0, 0, 0, -35, nan, 2, 0, 0, 0, 200, 4, 2, 2, "P1", "P2", "ASSEMBLY", "FINISHNG", 0, 0, 0 },
    { "nan2.mps", "kError" },
    { "no-newline-eof.lp", "kOk", 2, 1, 2, 1, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 1, 3, 2, 1, "x0", "x1", "c1", "c1", 0, 0, 0 },
    { "p01.mps", "kOk", 210, 30, 420, 1, 0, 210, 0, 210, 9270, 420, 6090, 0, 210, 30, 30, 0, 210, 30, "c0", "c209", "r0", "r29", 0, 0, 0 },
    { "p0548.mps", "kOk", 548, 176, 1711, 1, 0, 548, 0, 548, 96797, -9813, 131346, 0, 548, 0, 482683, 176, 548, 176, "C1001", "C1548", "R1002", "R1177", 0, 0, 0 },
    { "perold.mps", "kOk", 1376, 625, 6018, 1, 0, 0, 0, 0, -8.156072, 129074.04443299992, 1968828, 4090.799492, 1378377.0092870009, -98400.54335800002, 3246.072105000002, 1264, 1376, 625, "PLWU01", "WMAC08", "DCOL01", "CNEA08", 0, 0, 0 },
    { "primal1.mps", "kOk", 325, 85, 5815, 1, 0, 0, 0, 0, -1, 85, 241590, 0, 0, 0, 3.165078499999998, 734, 325, 85, "C------1", "C----325", "R------1", "R-----85", 325, 325, 324 },
    { "qap04.mps", "kOk", 88, 104, 416, 1, 0, 0, 0, 0, 560, 224, 21424, 0, 0, 8, 8, 88, 88, 104, "X001", "Y009A012", "NX01", "C06A016", 0, 0, 0 },
    { "qcqp.lp", "kError" },
    { "qjh.lp", "kOk", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x2", "x1", "c1", "c1", 3, 4, 3.2 },
    { "qjh.mps", "kOk", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 3.2 },
    { "qjh_qmatrix.mps", "kOk", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 3.2 },
    { "qjh_quadobj.mps", "kOk", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 3.2 },
    { "qjh_quadobj_qmatrix.mps", "kOk", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 6.4 },
    { "qjh_uncon.lp", "kOk", 3, 0, 0, 1, 0, 0, 0, 0, -4, 0, 0, 0, 0, 0, 0, 6, 3, 0, "x2", "x1", "", "", 3, 4, 3.2 },
    { "qjh_uncon.mps", "kOk", 3, 0, 0, 1, 0, 0, 0, 0, -4, 0, 0, 0, 0, 0, 0, 6, 3, 0, "x1", "x3", "", "", 3, 4, 3.2 },
    { "qpinfeasible.lp", "kOk", 2, 1, 2, -1, 0, 0, 0, 0, 1, 2, 0, 0, 20, 42, 0, 1, 2, 1, "x2", "x1", "HiGHS_R0", "HiGHS_R0", 2, 2, -1 },
    { "qptestnw.lp", "kOk", 2, 3, 6, 1, 0, 0, 0, 0, -7, -3, 6, 0, 0, -10, 0, 5, 2, 3, "x1", "x2", "HiGHS_R0", "HiGHS_R2", 2, 2, 4 },
    { "qpunbounded.lp", "kOk", 2, 0, 0, -1, 0, 0, 0, 0, 1, 0, 0, 0, 40, 0, 0, 1, 2, 0, "x2", "x1", "", "", 2, 2, -1 },
    { "refinery.mps", "kOk", 464, 323, 1626, 1, 0, 0, 0, 0, -220.40000000000055, -10625.049680069991, 197129, 2156.7000000000003, 18178.53747999999, 2249.4624699999995, 2249.4624699999995, 214, 464, 323, "C1", "C464", "R1", "R323", 0, 0, 0 },
    { "rgn.mps", "kOk", 180, 24, 460, 1, 0, 100, 0, 180, 160, -912.0000044000028, 5160, 0, 4180, -70, -66, 4, 180, 24, "A1", "WE4", "2", "25", 0, 0, 0 },
    { "scrs8.mps", "kOk", 1169, 490, 3182, 1, 0, 0, 0, 0, 65710.51956741003, 68258.31905778011, 812622, 0, 0, -417.4986204000001, 25.9601166, 1275, 1169, 490, "PCCOAL00", "WT403075", "CPCOAL00", "CRPETG75", 0, 0, 0 },
    { "sctest.mps", "kOk", 6, 10, 29, 1, 0, 0, 0, 0, 3, 11, 160, 0, 0, 12.5, 11, 11, 6, 10, "x(1)", "x(6)", "r1", "r10", 0, 0, 0 },
    { "semi-continuous.lp", "kOk", 4, 4, 8, -1, 0, 0, 1, 4, -0.10000000000000009, 7, 12, 1.1, 10, 0.5, 5, 7, 4, 4, "x1", "x4", "HiGHS_R0", "HiGHS_R3", 0, 0, 0 },
    { "semi-continuous.mps", "kOk", 4, 4, 8, -1, 0, 0, 1, 4, -0.10000000000000009, 7, 12, 1.1, 10, 0.5, 5, 7, 4, 4, "x1", "x4", "r_1", "r_4", 0, 0, 0 },
    { "semi-integer.lp", "kOk", 4, 4, 8, -1, 0, 0, 1, 4, -0.10000000000000009, 7, 12, 1.1, 10, 0.5, 5, 7, 4, 4, "x1", "x4", "HiGHS_R0", "HiGHS_R3", 0, 0, 0 },
    { "semi-integer.mps", "kOk", 4, 4, 8, -1, 0, 0, 1, 4, -0.10000000000000009, 7, 12, 1.1, 10, 0.5, 5, 7, 4, 4, "x1", "x4", "r_1", "r_4", 0, 0, 0 },
    { "shell.mps", "kOk", 1775, 536, 3556, 1, 0, 0, 0, 0, 253434, 6, 916907, 512474, 8770932, 0, 90500, 1410, 1775, 536, "C10010", "C27750", "3001", "3536", 0, 0, 0 },
    { "silly-names.mps", "kOk", 1, 1, 1, 1, 0, 0, 0, 0, -1, -1, 0, 0, 0, -1, 0, 2, 1, 1, "C0", "C0", "R0", "R0", 0, 0, 0 },
    { "small_mip.mps", "kOk", 8, 5, 14, 1, 0, 2, 0, 8, 2, 15.200000000000001, 24, 3, 14.399999999999999, 11.3, 26.1, 5, 8, 5, "COL01", "COL08", "ROW01", "ROW05", 0, 0, 0 },
    { "smalllp.mps", "kOk", 3, 3, 6, 1, 0, 0, 0, 0, 14, 4, 6, -1, 5, 17, 12, 3, 3, 3, "XONE", "ZTHREE", "LIM1", "MYEQN", 0, 0, 0 },
    { "sp150x300d.mps", "kOk", 600, 450, 1200, 1, 0, 300, 0, 600, 300, -914400, 218091, 0, 915000, 0, 0, 300, 600, 450, "x....001", "y....300", "CNS..001", "UC...300", 0, 0, 0 },
    { "stair.mps", "kOk", 467, 356, 3856, 1, 0, 0, 0, 0, -1, 194.21032999999977, 676149, 826.6125099999996, 858.6125099999996, 395.8209300000001, 565.66939, 532, 467, 356, "KA0", "RQL57", "GINV0", "RED37", 0, 0, 0 },
    { "standata.mps", "kOk", 1075, 359, 3031, 1, 0, 0, 0, 0, 304, 16849.96880000009, 411403, 11, 2617, 0, 4504, 1154, 1075, 359, "A..1X1S1", "ZP26T409", "A..1..S1", "TN.6S2T4", 0, 0, 0 },
    { "standgub.mps", "kOk", 1184, 361, 3139, 1, 0, 0, 0, 0, 304, 16909.128800000086, 417465, 11, 2617, 0, 4504, 1263, 1184, 361, "A..1X1S1", "Z.....99", "'EGROUP'", "TN.6S2T4", 0, 0, 0 },
    { "standmps.mps", "kOk", 1075, 467, 3679, 1, 0, 0, 0, 0, 304, 17499.96880000008, 678703, 11, 2617, 59.160000000000004, 4563.160000000002, 1154, 1075, 467, "A..1X1S1", "ZP26T409", "A..1..S1", "ZP26..09", 0, 0, 0 },
    { "test.mps", "kOk", 7, 7, 16, 1, 0, 0, 0, 0, 4, 6, 56, 1, 2, 8.5, 15, 11, 7, 7, "x(1)", "x(7)", "r1", "r7", 0, 0, 0 },
    { "vol1.mps", "kOk", 464, 323, 1646, 1, 0, 0, 0, 0, -220.40000000000055, -9175.255190069987, 199584, 1850.7000000000003, 18178.57967999999, 2250.9937999999997, 2250.9937999999997, 214, 464, 323, "A1C1.", "X1NH.", "B1C1....", "V3RFSV", 0, 0, 0 },
    { "warnings.mps", "kWarning", 10, 6, 9, 1, 0, 4, 1, 10, -9, -9, 0, 8.2, 6.300000000000001, -1, -0.9, 6, 10, 6, "C0", "C10", "R0", "R5", 0, 0, 0 },
    { "woodinfe.mps", "kOk", 89, 35, 140, 1, 0, 0, 0, 0, 1233, -2, 2189, 660, 830, 0, 0, 75, 89, 35, "SPIDE1", "TMOSELA", "SPIDE", "DMOSE", 0, 0, 0 },
}

-- The same, read with mps_parser_type_free = false. Most of these files are not in fixed format: the
-- fixed format reader then reads something else, without complaint, and the port must read the same.
-- "hang": HiGHS's fixed format reader loops for ever on an empty line; the port stops with a parser
-- error (a listed difference).
local fixed_format = {
    { "2171.mps", "kWarning", 5, 98, 490, 1, 0, 4, 0, 5, 80.61000000000001, 156.39999999999992, 23765, -1000, 1000, 909.8199999999999, 2.8300000000000125, 98, 5, 98, "x0", "x4", "_C1", "_C98", 0, 0, 0 },
    { "25fv47.mps", "kOk", 1571, 821, 10400, 1, 0, 0, 0, 0, 752.4339000000001, -8163.244722999981, 3969752, 0, 0, 6845.739995000001, 30235.929816999997, 1876, 1571, 821, "MSEXP", "1ZHREX", "F1X.0", "RT1JA", 0, 0, 0 },
    { "2821-duplicate.mps", "kError" },
    { "2821.mps", "kError" },
    { "2821-qmatrix.mps", "kError" },
    { "2821-quadobj.mps", "kError" },
    { "2821-summation.mps", "kError" },
    { "2894.mps", "kWarning", 5, 15, 25, 1, 127.274767880806, 0, 0, 0, -214.96308456251919, -30, 170, 0, 0, 0, -31.716768830925137, 25, 5, 15, "x[1]", "x[5]", "r0", "r14", 5, 15, 160 },
    { "3015.mps", "kWarning", 696, 866, 2982, 1, 0, 197, 0, 696, -37163.00000000018, 21328.814216063773, 1279476, 534.9743330958839, 2097, 0, 72423.8153525, 1781, 696, 866, "c0", "c695", "r0", "r865", 0, 0, 0 },
    { "3322.mps", "kError" },
    { "3359.mps", "kError" },
    { "3459.mps", "kWarning", 30, 20, 182, 1, 0, 0, 0, 0, 155, 370, 1748, 0, 0, 56.973303965975845, 116.97330396597584, 30, 30, 20, "c0", "c29", "r0", "r19", 0, 0, 0 },
    { "80bau3b.mps", "kOk", 9799, 2262, 21002, 1, 0, 0, 0, 0, 96706.2581000011, 4037.5153500000997, 24810743, 378961.4681800038, 3391289.1604499947, 58267.17969000001, 3131.883, 8577, 9799, 2262, "AUAEL...", "ZU9TDUA.", "BCEANAUC", "XD9BSULF", 0, 0, 0 },
    { "adlittle.mps", "kOk", 97, 56, 383, 1, 0, 0, 0, 0, -8910.660000000002, 325.70079999999996, 12476, 0, 0, 1832.5, 3482.100000000001, 138, 97, 56, "...100", "...196", "....01", "....56", 0, 0, 0 },
    { "afiro.mps", "kOk", 32, 27, 83, 1, 0, 0, 0, 0, 8.2, 25.37, 1134, 0, 0, 44, 1814, 51, 32, 27, "X01", "X39", "R09", "X51", 0, 0, 0 },
    { "atwood0.mps", "kWarning", 51, 2, 102, 1, 0, 0, 0, 0, 0, 60.61585186899998, 51, 0, 0, 1.26, 1.26, 51, 51, 2, "c0", "c50", "r0", "r1", 51, 1276, 33.11009380999999 },
    { "avgas.mps", "kOk", 8, 10, 30, 1, 0, 0, 0, 0, -20, -22, 153, 0, 8, -8, 0, 10, 8, 10, "C1", "C8", "R1", "R10", 0, 0, 0 },
    { "bandm.mps", "kOk", 472, 305, 2494, 1, 0, 0, 0, 0, -207.3356, 5685.50855000001, 390321, 0, 0, 731.6700000000002, 731.6700000000002, 472, 472, 305, "KUWATS", "200IF", "....3", ".G.22A", 0, 0, 0 },
    { "bell5.mps", "kOk", 104, 91, 266, 1, 0, 58, 0, 104, 1563505.2395700002, -28783.985344000044, 12073, 0, 94630, 0, -26236, 137, 104, 91, "c1", "f16", "A1", "F15", 0, 0, 0 },
    { "bgetam.mps", "kOk", 688, 400, 2409, 1, 0, 0, 0, 0, -2469.3332770689995, 24112.688627115043, 494934, 199.72060105000003, 1105.018751286, 0, 13097.469954600001, 599, 688, 400, "KAPSTK00", "CSPLUT75", "COSTEN00", "CLDMIN40", 0, 0, 0 },
    { "blending.mps", "kWarning", 2, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 2, "P1", "P2", "1", "2", 0, 0, 0 },
    { "bound_implied.mps", "kWarning", 112, 73, 177, 1, 0, 0, 0, 0, 0, 1286, 7513, 0, 256, 2, 652, 97, 112, 73, "x14", "x1506", "c10", "c960", 0, 0, 0 },
    { "box1.mps", "kOk", 261, 231, 651, 1, 0, 0, 0, 0, 261, -1, 91455, 261, 0, 0, 0, 261, 261, 231, "E0000", "E0260", "P0000000", "R0035", 0, 0, 0 },
    { "chip.mps", "kWarning", 2, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 2, "P1", "P2", "SSEMBLY", "INISHNG", 0, 0, 0 },
    { "comment.mps", "kWarning", 2, 3, 2, 1, 0, 0, 0, 0, 0, 2, 0, 0, 1, 1, 2, 3, 2, 3, "C0", "C1", "R0", "R2 $Comm", 0, 0, 0 },
    { "cplex1.mps", "kOk", 3221, 3005, 8944, 1, 0, 0, 0, 0, -1112.9, -85895.2708467824, 13279015, 0, 11605277.690959156, 95327778.86733088, 1085327703.8745, 5006, 3221, 3005, "x1", "x3221", "c1", "c3005", 0, 0, 0 },
    { "dcmulti.mps", "kOk", 548, 290, 1315, 1, 0, 75, 0, 548, 30648.90000000004, -17760, 183511, 0, 75, 1966, 3266, 685, 548, 290, "D111", "W53", "2", "291", 0, 0, 0 },
    { "dD2e.mps", "kWarning", 2, 0, 0, 1, 0, 0, 0, 0, -3, 0, 0, 0, 0, 0, 0, 2, 2, 0, "C1", "C2", "", "", 0, 0, 0 },
    { "dominated-cols-container-overflow.mps", "kWarning", 12, 13, 26, 1, 2, 12, 0, 12, 64000, 1800, 176, 0, 12, 0, 800.000004, 11, 12, 13, "t1", "d2_5", "total_di", "avail_1_", 0, 0, 0 },
    { "e226.mps", "kOk", 282, 223, 2578, 1, 7.113, 0, 0, 0, 14.867340000000029, -3337.910559999994, 292680, 0, 0, 55.139700000000005, 231.2138, 472, 282, 223, ".ETHSD", ".VNFHF", "...010", "...303", 0, 0, 0 },
    { "egout-ac.mps", "kOk", 141, 98, 282, 1, 0, 0, 0, 0, 0, -6382.199999999999, 10560, 117.03999999999999, 172.03999999999996, 0, 0, 110, 141, 98, "I.001...", "F.042...", "...", "U.042...", 0, 0, 0 },
    { "egout.mps", "kOk", 141, 98, 282, 1, 0, 55, 0, 141, 793.3909999999998, -6382.199999999999, 10560, 117.03999999999999, 172.03999999999996, 0, 0, 110, 141, 98, "I.001...", "F.042...", "...", "U.042...", 0, 0, 0 },
    { "etamacro.mps", "kOk", 688, 400, 2409, 1, 0, 0, 0, 0, 2469.3332967530005, 24112.688659999963, 494934, 199.72059999999993, 1105.01875, 0, 13152.469960000004, 599, 688, 400, "KAPSTK00", "CSPLUT75", "COSTEN00", "CLDMIN40", 0, 0, 0 },
    { "ex72a.mps", "kOk", 215, 197, 467, 1, 0, 0, 0, 0, 215, 1, 50590, 215, 0, 0, 0, 215, 215, 197, "E0000", "E0214", "P0000000", "R0070", 0, 0, 0 },
    { "flugpl.mps", "kOk", 18, 18, 46, 1, 0, 11, 0, 18, 25380, 197.5, 402, 285, 483, 56060, 60, 19, 18, 18, "STM1", "UE6", "ANZ1", "UEB6", 0, 0, 0 },
    { "forest6.mps", "kOk", 95, 66, 210, 1, 0, 0, 0, 0, 320.49433899999997, -34.20000000000001, 6735, 0, 135000, 7050, 0, 126, 95, 66, "IBR0", "WGA6", "D1", "WGA6", 0, 0, 0 },
    { "galenet.mps", "kOk", 8, 8, 16, 1, 0, 0, 0, 0, 0, 8, 56, 0, 132, 60, 60, 6, 8, 8, "T14", "T58", "S1", "D8", 0, 0, 0 },
    { "gams10am.mps", "kOk", 61, 114, 297, 1, 0, 0, 0, 0, 1, 11.72727273, 20439, -187.496503495, 359.748251746, -128.67692307599998, 133.56223775499996, 112, 61, 114, "C0000001", "C0000061", "R0000001", "R0000114", 0, 0, 0 },
    { "garbage.mps", "kOk", 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "", "", "", "", 0, 0, 0 },
    { "gas11.mps", "kWarning", 862, 459, 2154, 1, 0, 0, 0, 0, -1782070050232.6816, -2936.5559099853385, 509967, -46308.41499999999, 25558.999999999996, 513685.27200210484, 513685.27200210484, 1062, 862, 459, "ek1", "ek862", "ro1", "ro459", 0, 0, 0 },
    { "gesa2.mps", "kOk", 1224, 1392, 5064, 1, 0, 0, 0, 0, 90934736.39999998, 25795.583664000136, 2527548, 0, 576, 41147.38999999999, 48, 2424, 1224, 1392, "x...3101", "yv..1324", "CD..0101", "AD..1324", 0, 0, 0 },
    { "greenbea.mps", "kOk", 5405, 2392, 30877, 1, 0, 0, 0, 0, -17410.96960000001, 11987.61803999997, 36389107, 49789, 199424.09979, 0, 0, 5205, 5405, 2392, "AAG.....", "WVP5GPVE", "AAG.....", "KMC5....", 0, 0, 0 },
    { "gt2.mps", "kOk", 188, 29, 376, 1, 0, 188, 0, 188, 291998, 37104, 4838, 0, 1172, 7873, 108, 29, 188, 29, "x...0101", "x...1217", "dem...01", "avail.17", 0, 0, 0 },
    { "infeasible-mip0.mps", "kWarning", 9, 11, 0, 1, 0, 6, 0, 9, 0, 0, 0, 700, 403, -1554.8999999999999, -69881.20000000001, 13, 9, 11, "a", "i", "c1", "c_b", 0, 0, 0 },
    { "infeasible-mip1.mps", "kOk", 22, 38, 281, 1, 0, 11, 0, 22, 1.053, -3618, 6565, 0, 11, 1761, 1845, 43, 22, 38, "C0", "C21", "R0", "R37", 0, 0, 0 },
    { "israel.mps", "kOk", 142, 174, 2269, 1, 0, 0, 0, 0, 11256.503999999994, 22994.935999999976, 150236, 0, 0, 0, 2215548.919999999, 316, 142, 174, "A301", "A442", "B1", "B174", 0, 0, 0 },
    { "issue-2095.mps", "kOk", 66, 29, 637, 1, 0, 66, 0, 66, 66, 637, 10606, 0, 66, 29, 29, 0, 66, 29, "c0", "c65", "r0", "r28", 0, 0, 0 },
    { "issue-2173.mps", "kWarning", 15, 192, 2880, 1, 0, 7, 0, 15, -10.849999999999994, 710.429999999999, 275040, -3000, 3000, -355.98999999999995, 711.1700000000001, 192, 15, 192, "x0", "x9", "_C1", "_C192", 0, 0, 0 },
    { "issue-2204.mps", "kOk", 37, 12, 52, 1, 0, 37, 0, 37, 25, 16, 254, 0, 37, 8, 8, 12, 37, 12, "c0", "c36", "r0", "r11", 0, 0, 0 },
    { "issue-2290.mps", "kOk", 30, 35, 81, 1, 0, 2, 0, 30, 3.3333333333999997, 42.2500437499511, 1521, 0, 2, 25.299999999999997, 2056.1, 53, 30, 35, "c0", "c29", "r0", "r34", 0, 0, 0 },
    { "issue-2300.mps", "kWarning", 35, 50, 145, -1, 0, 0, 0, 0, 1, -8.999882852947481, 3389, 0, 0, 0, 17, 89, 35, 50, "c0", "c34", "r0", "r49", 0, 0, 0 },
    { "issue-2402.mps", "kOk", 36, 32, 344, 1, 0, 36, 0, 36, 0, 96, 7798, 0, 36, 36, 36, 8, 36, 32, "c0", "c35", "r0", "r31", 0, 0, 0 },
    { "issue-2446.mps", "kWarning", 2200, 1963, 5206, -1, 0, 482, 0, 2200, -128.13202393624036, -1186694.1193333333, 4895200, 0, 3607031.9999999995, 4360.611121944438, 2284183.0915700006, 2042, 2200, 1963, "c0", "c2199", "r0", "r1962", 0, 0, 0 },
    { "issue-2874-3.mps", "kWarning", 4, 16, 39, 1, 0, 3, 0, 4, 857.07, -1161.92, 301, -400, 400, 2021.7825999999998, -71255.88218262, 16, 4, 16, "x0", "x3", "c0", "fbc", 0, 0, 0 },
    { "issue-2900.mps", "kOk", 40, 41, 153, -1, 0, 40, 0, 40, 693332240.0731605, 135041050.09817603, 4040, 0, 40, 0, 108000000, 41, 40, 41, "x21", "x169", "con44", "con344", 0, 0, 0 },
    { "issue-3166.mps", "kOk", 76, 9804, 76608, 1, 0, 76, 0, 76, 76, 76608, 383603616, 0, 76, 9804, 0, 9804, 76, 9804, "c0", "c75", "r0", "r9803", 0, 0, 0 },
    { "issue-3170.mps", "kWarning", 32, 39, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 4790, 0, 307, 41, 32, 39, "MARKER", "c29", "r0", "r38", 0, 0, 0 },
    { "issue-3171.mps", "kOk", 99, 85, 300, 1, 0, 49, 0, 99, 59885.24510000005, -877.85215, 11364, 0, 1973.6369999999986, 581.5669999999999, 600.5669999999999, 60, 99, 85, "x0", "z27", "bal0", "cyc26", 0, 0, 0 },
    { "issue-3433.mps", "kOk", 63, 74, 210, 1, 0, 60, 0, 63, 3, -356, 7060, 0, 60, 89, 86, 96, 63, 74, "c0", "c62", "r0", "r73", 0, 0, 0 },
    { "issue-3451.mps", "kWarning", 40, 20, 225, 1, -20.63096295964264, 29, 0, 40, -9.147048032787097e-06, 57.99995384301924, 2049, 0, 112, -14.490207748123638, 59.314215531825326, 38, 40, 20, "x0", "x44", "r0", "r23", 0, 0, 0 },
    { "issue-3461.mps", "kWarning", 472, 29, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 501, 472, 29, "'MARKER'", "8 'MARKE", "0", "28", 0, 0, 0 },
    { "klein1.mps", "kOk", 54, 54, 696, 1, 0, 0, 0, 0, 0, 1397, 18194, 0, 0, -16, 0, 108, 54, 54, "x1", "x54", "c1", "c54", 0, 0, 0 },
    { "lseu.mps", "kOk", 89, 28, 309, 1, 0, 89, 0, 89, 15494, -46748, 5620, 0, 89, 0, -5540, 28, 89, 28, "C101", "C189", "R101", "R128", 0, 0, 0 },
    { "nan0.mps", "kWarning", 2, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 2, "P1", "P2", "SSEMBLY", "INISHNG", 0, 0, 0 },
    { "nan1.mps", "kWarning", 2, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 2, "P1", "P2", "SSEMBLY", "INISHNG", 0, 0, 0 },
    { "nan2.mps", "kWarning", 2, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2, 2, "P1", "P2", "SSEMBLY", "INISHNG", 0, 0, 0 },
    { "p01.mps", "kOk", 210, 30, 420, 1, 0, 210, 0, 210, 9270, 420, 6090, 0, 210, 30, 30, 0, 210, 30, "c0", "c209", "r0", "r29", 0, 0, 0 },
    { "p0548.mps", "kOk", 548, 176, 1711, 1, 0, 548, 0, 548, 96797, -9813, 131346, 0, 548, 0, 482683, 176, 548, 176, "C1001", "C1548", "R1002", "R1177", 0, 0, 0 },
    { "perold.mps", "kOk", 1376, 625, 6018, 1, 0, 0, 0, 0, -8.156072, 129074.04443299992, 1968828, 4090.799492, 1378377.0092870009, -98400.54335800002, 3246.072105000002, 1264, 1376, 625, "PLWU01", "WMAC08", "DCOL01", "CNEA08", 0, 0, 0 },
    { "primal1.mps", "kWarning", 325, 85, 5815, 1, 0, 0, 0, 0, -1, 85, 241590, 0, 0, 0, 3.165078499999998, 734, 325, 85, "C------1", "C----325", "R------1", "R-----85", 325, 325, 324 },
    { "qap04.mps", "kOk", 88, 104, 416, 1, 0, 0, 0, 0, 560, 224, 21424, 0, 0, 8, 8, 88, 88, 104, "X001", "Y009A012", "NX01", "C06A016", 0, 0, 0 },
    { "qjh.mps", "kWarning", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 3.2 },
    { "qjh_qmatrix.mps", "kError" },
    { "qjh_quadobj.mps", "kWarning", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 3.2 },
    { "qjh_quadobj_qmatrix.mps", "kWarning", 3, 1, 2, 1, 0, 0, 0, 0, -4, 2, 0, 0, 0, 0, 2, 4, 3, 1, "x1", "x3", "c1", "c1", 3, 4, 3.2 },
    { "qjh_uncon.mps", "kWarning", 3, 0, 0, 1, 0, 0, 0, 0, -4, 0, 0, 0, 0, 0, 0, 3, 3, 0, "x1", "x3", "", "", 3, 4, 3.2 },
    { "refinery.mps", "kOk", 464, 323, 1626, 1, 0, 0, 0, 0, -220.40000000000055, -10625.049680069991, 197129, 2156.7000000000003, 18178.53747999999, 2249.4624699999995, 2249.4624699999995, 214, 464, 323, "C1", "C464", "R1", "R323", 0, 0, 0 },
    { "rgn.mps", "kOk", 180, 24, 460, 1, 0, 100, 0, 180, 160, -912.0000044000028, 5160, 0, 4180, -70, -66, 4, 180, 24, "A1", "WE4", "2", "25", 0, 0, 0 },
    { "scrs8.mps", "kOk", 1169, 490, 3182, 1, 0, 0, 0, 0, 65710.51956741003, 68258.31905778011, 812622, 0, 0, -417.4986204000001, 25.9601166, 1275, 1169, 490, "PCCOAL00", "WT403075", "CPCOAL00", "CRPETG75", 0, 0, 0 },
    { "sctest.mps", "hang" },
    { "semi-continuous.mps", "kOk", 4, 4, 8, -1, 0, 1, 0, 4, -0.10000000000000009, 7, 12, 1.1, 1, 0.5, 5, 7, 4, 4, "x1", "x4", "r_1", "r_4", 0, 0, 0 },
    { "semi-integer.mps", "kOk", 4, 4, 8, -1, 0, 0, 0, 0, -0.10000000000000009, 7, 12, 1.1, 0, 0.5, 5, 8, 4, 4, "x1", "x4", "r_1", "r_4", 0, 0, 0 },
    { "shell.mps", "kOk", 1775, 536, 3556, 1, 0, 0, 0, 0, 253434, 6, 916907, 512474, 8770932, 0, 90500, 1410, 1775, 536, "C10010", "C27750", "3001", "3536", 0, 0, 0 },
    { "silly-names.mps", "kError" },
    { "smalllp.mps", "kOk", 3, 3, 6, 1, 0, 0, 0, 0, 14, 4, 6, -1, 5, 17, 12, 3, 3, 3, "XONE", "ZTHREE", "LIM1", "MYEQN", 0, 0, 0 },
    { "small_mip.mps", "kOk", 8, 5, 14, 1, 0, 2, 0, 8, 2, 15.200000000000001, 24, 3, 14.399999999999999, 11.3, 26.1, 5, 8, 5, "COL01", "COL08", "ROW01", "ROW05", 0, 0, 0 },
    { "sp150x300d.mps", "kOk", 600, 450, 1200, 1, 0, 0, 0, 0, 300, -914400, 218091, 0, 914700, 0, 0, 600, 600, 450, "x....001", "y....300", "CNS..001", "UC...300", 0, 0, 0 },
    { "stair.mps", "kOk", 467, 356, 3856, 1, 0, 0, 0, 0, -1, 194.21032999999977, 676149, 826.6125099999996, 858.6125099999996, 395.8209300000001, 565.66939, 532, 467, 356, "KA0", "RQL57", "GINV0", "RED37", 0, 0, 0 },
    { "standata.mps", "kOk", 1075, 359, 3031, 1, 0, 0, 0, 0, 304, 16849.96880000009, 411403, 11, 2617, 0, 4504, 1154, 1075, 359, "A..1X1S1", "ZP26T409", "A..1..S1", "TN.6S2T4", 0, 0, 0 },
    { "standgub.mps", "kOk", 1184, 361, 3139, 1, 0, 0, 0, 0, 304, 16909.128800000086, 417465, 11, 2617, 0, 4504, 1263, 1184, 361, "A..1X1S1", "Z.....99", "'EGROUP'", "TN.6S2T4", 0, 0, 0 },
    { "standmps.mps", "kOk", 1075, 467, 3679, 1, 0, 0, 0, 0, 304, 17499.96880000008, 678703, 11, 2617, 59.160000000000004, 4563.160000000002, 1154, 1075, 467, "A..1X1S1", "ZP26T409", "A..1..S1", "ZP26..09", 0, 0, 0 },
    { "test.mps", "hang" },
    { "vol1.mps", "kOk", 464, 323, 1646, 1, 0, 0, 0, 0, -220.40000000000055, -9175.255190069987, 199584, 1850.7000000000003, 18178.57967999999, 2250.9937999999997, 2250.9937999999997, 214, 464, 323, "A1C1.", "X1NH.", "B1C1....", "V3RFSV", 0, 0, 0 },
    { "warnings.mps", "kError" },
    { "woodinfe.mps", "kOk", 89, 35, 140, 1, 0, 0, 0, 0, 1233, -2, 2189, 660, 830, 0, 0, 75, 89, 35, "SPIDE1", "TMOSELA", "SPIDE", "DMOSE", 0, 0, 0 },
}

-- What the reader itself returns where Highs::readModel returns something else, or the model that
-- highspy shows is not the one that was read:
local free_reader = {
    -- the warning comes from passModel: 12 matrix values of 1e-9 are removed there
    ["gas11.mps"] = { code = "kOk", num_nz = 2154 + 12, matrix = false },
    -- the error comes from passModel: the right-hand side of a row is NaN
    ["nan2.mps"] = { code = "kOk" },
}

local function checkRow(row, model, name)
    local lp, hessian = model.lp_, model.hessian_
    local function check(what, got, expected)
        CHECK(same(got, expected), ("%s: %s is %s, expected %s"):format(name, what, tostring(got), tostring(expected)))
    end
    local adjust = row.adjust or {}
    check("num_col", lp.num_col_, row[3])
    check("num_row", lp.num_row_, row[4])
    check("matrix columns", lp.a_matrix_.num_col_, row[3])
    check("matrix rows", lp.a_matrix_.num_row_, row[4])
    check("matrix format", lp.a_matrix_.format_, MatrixFormat.kColwise)
    check("starts", lp.a_matrix_.start_.n, row[3] + 1)
    check("num_nz", lp.a_matrix_:numNz(), adjust.num_nz or row[5])
    check("index_.n", lp.a_matrix_.index_.n, adjust.num_nz or row[5])
    check("value_.n", lp.a_matrix_.value_.n, adjust.num_nz or row[5])
    check("sense", lp.sense_, row[6])
    check("offset", lp.offset_, row[7])
    if adjust.integrality ~= false then
        check("integer columns", countType(lp.integrality_, HighsVarType.kInteger), row[8])
        check("semi columns", countType(lp.integrality_, HighsVarType.kSemiContinuous, HighsVarType.kSemiInteger), row[9])
        check("integrality_.n", lp.integrality_.n, row[10])
    end
    check("col_cost_.n", lp.col_cost_.n, row[3])
    check("col_lower_.n", lp.col_lower_.n, row[3])
    check("col_upper_.n", lp.col_upper_.n, row[3])
    check("row_lower_.n", lp.row_lower_.n, row[4])
    check("row_upper_.n", lp.row_upper_.n, row[4])
    check("sum of costs", finiteSum(lp.col_cost_), row[11])
    if adjust.matrix ~= false then
        check("sum of values", finiteSum(lp.a_matrix_.value_), row[12])
        check("sum of indices", finiteSum(lp.a_matrix_.index_), row[13])
    end
    if adjust.bounds ~= false then
        check("sum of col_lower", finiteSum(lp.col_lower_), row[14])
        check("sum of col_upper", finiteSum(lp.col_upper_), row[15])
        check("sum of row_lower", finiteSum(lp.row_lower_), row[16])
        check("sum of row_upper", finiteSum(lp.row_upper_), row[17])
        check("infinite bounds", countInf(lp.col_lower_) + countInf(lp.col_upper_) + countInf(lp.row_lower_) +
            countInf(lp.row_upper_), row[18])
    end
    if row[19] >= 0 and adjust.names ~= false then
        check("col_names_.n", lp.col_names_.n, row[19])
        check("row_names_.n", lp.row_names_.n, row[20])
        check("first column", lp.col_names_.n > 0 and lp.col_names_[0] or "", row[21])
        check("last column", lp.col_names_.n > 0 and lp.col_names_[lp.col_names_.n - 1] or "", row[22])
        check("first row", lp.row_names_.n > 0 and lp.row_names_[0] or "", row[23])
        check("last row", lp.row_names_.n > 0 and lp.row_names_[lp.row_names_.n - 1] or "", row[24])
    end
    -- (the free format MPS reader makes up a name for the objective where the file has none)
    if row.free then check("objective name is set", lp.objective_name_ ~= "" or name:find("%.lp$") ~= nil, true) end
    check("Hessian dimension", hessian.dim_, row[25])
    check("Hessian starts", hessian.start_.n, hessian.dim_ + 1)
    if hessian.dim_ > 0 and adjust.hessian ~= false then
        local entries, count = lowerTriangle(hessian)
        local sum = 0
        for _, v in pairs(entries) do sum = sum + v end
        -- passModel adds the diagonal entries that are missing, as zeros: count what is not zero
        CHECK(count <= row[26], name .. ": Hessian entries " .. count .. " > " .. row[26])
        CHECK(Approx(sum, row[27]), name .. ": sum of the Hessian is " .. sum .. ", expected " .. row[27])
    end
end

TEST_CASE("package2: every instance, free format MPS and LP", "[package2]", function()
    local num_read = 0
    for _, row in ipairs(free_format) do
        local name = row[1]
        local expected = row[2]
        local adjust = free_reader[name]
        if adjust then
            expected = adjust.code
            row.adjust = adjust
        end
        row.free = true
        local code, model, log = read("tests/instances/" .. name)
        if expected == "kError" then
            CHECK(code == FilereaderRetcode.kParserError, name .. ": " .. tostring(code_name[code]))
        else
            CHECK(code == FilereaderRetcode[expected], name .. ": " .. tostring(code_name[code]) .. "\n" .. log)
            if row[3] then checkRow(row, model, name) end
            num_read = num_read + 1
        end
    end
    REQUIRE(#free_format == 118)
    REQUIRE(num_read == 111)
end)

-- The status in the table is that of Highs::readModel, which is a warning also when passModel
-- warns. These are the files where the fixed format reader itself has nothing to warn about, or
-- where highspy does not show the model that was read.
local fixed_reader = {
    -- the warning comes from passModel: 12 matrix values of 1e-9 are removed there
    ["gas11.mps"] = { code = "kOk", num_nz = 2154 + 12, matrix = false },
    -- the reader warns; the error comes from passModel (a column with two entries in one row)
    ["warnings.mps"] = { code = "kWarning", model = false },
    -- A line of 40 characters: the reader takes what is behind it in its buffer for a second entry.
    -- In HiGHS the buffer is not initialised, and whether there is a warning (an entry with a row
    -- that is not there) changes from run to run; the port's buffer starts as zeros: no entry.
    ["issue-2300.mps"] = { code = "kOk" },
}

TEST_CASE("package2: every MPS instance, fixed format", "[package2]", function()
    for _, row in ipairs(fixed_format) do
        local name = row[1]
        local expected = row[2]
        local adjust = fixed_reader[name]
        if adjust then
            expected = adjust.code or expected
            row.adjust = adjust
        end
        local code, model, log = read("tests/instances/" .. name, false)
        if expected == "kError" or expected == "hang" then
            CHECK(code == FilereaderRetcode.kParserError, name .. ": " .. tostring(code_name[code]))
        else
            CHECK(code == FilereaderRetcode[expected], name .. ": " .. tostring(code_name[code]) .. "\n" .. log)
            if row[3] and not (adjust and adjust.model == false) then checkRow(row, model, name) end
        end
    end
    REQUIRE(#fixed_format == 95)
end)

--------------------------------------------------------------------------
-- spot values
--------------------------------------------------------------------------
TEST_CASE("package2: afiro", "[package2]", function()
    local code, model, log = read("tests/instances/afiro.mps")
    REQUIRE(code == FilereaderRetcode.kOk)
    REQUIRE(log == "")
    local lp = model.lp_
    REQUIRE(lp.num_col_ == 32)
    REQUIRE(lp.num_row_ == 27)
    REQUIRE(lp.a_matrix_:numNz() == 83)
    REQUIRE(lp.sense_ == ObjSense.kMinimize)
    REQUIRE(lp.offset_ == 0)
    REQUIRE(lp.objective_name_ == "COST")
    REQUIRE(lp.cost_row_location_ == 27)
    REQUIRE(lp.integrality_.n == 0)
    REQUIRE(not model:isQp())
    REQUIRE(lp.col_names_[0] == "X01")
    REQUIRE(lp.col_names_[1] == "X02")
    REQUIRE(lp.col_names_[31] == "X39")
    REQUIRE(lp.row_names_[0] == "R09")
    REQUIRE(lp.row_names_[26] == "X51")
    -- X01: X48 .301, R09 -1., R10 -1.06, X05 1.
    REQUIRE(lp.col_cost_[0] == 0)
    REQUIRE(lp.col_cost_[1] == -0.4) -- X02
    REQUIRE(lp.a_matrix_.start_[0] == 0)
    REQUIRE(lp.a_matrix_.start_[1] == 4)
    REQUIRE(lp.a_matrix_.start_[32] == 83)
    local index, values = {}, {}
    for el = 0, 3 do
        index[#index + 1] = lp.row_names_[lp.a_matrix_.index_[el]]
        values[#values + 1] = lp.a_matrix_.value_[el]
    end
    REQUIRE(table.concat(index, " ") == "X48 R09 R10 X05")
    REQUIRE(table.concat(values, " ") == "0.301 -1 -1.06 1")
    -- R09 is an equality with no right-hand side, X05 is <= 80, X51 is <= 300, R10 = 0, X17 <= 80
    REQUIRE(lp.row_lower_[0] == 0)
    REQUIRE(lp.row_upper_[0] == 0)
    REQUIRE(lp.row_lower_[2] == -inf)
    REQUIRE(lp.row_upper_[2] == 80)
    REQUIRE(lp.row_upper_[26] == 300)
    for iCol = 0, 31 do
        REQUIRE(lp.col_lower_[iCol] == 0)
        REQUIRE(lp.col_upper_[iCol] == inf)
    end
    -- the fixed format reader reads the same model
    local code_fixed, model_fixed = read("tests/instances/afiro.mps", false)
    REQUIRE(code_fixed == FilereaderRetcode.kOk)
    REQUIRE(model_fixed.lp_ == lp)
    REQUIRE(model_fixed == model)
end)

TEST_CASE("package2: avgas", "[package2]", function()
    for _, free in ipairs({ true, false }) do
        local code, model = read("tests/instances/avgas.mps", free)
        REQUIRE(code == FilereaderRetcode.kOk)
        local lp = model.lp_
        REQUIRE(lp.num_col_ == 8)
        REQUIRE(lp.num_row_ == 10)
        REQUIRE(vecEqual(lp.col_cost_, vec(0, -2, -1, -3, -2, -4, -3, -5)))
        REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, 0, 0, 0, 0, 0, 0)))
        REQUIRE(vecEqual(lp.col_upper_, vec(1, 1, 1, 1, 1, 1, 1, 1)))
        REQUIRE(vecEqual(lp.row_lower_, vec(-1, -1, -1, -1, -2, -2, 0, 0, 0, 0)))
        REQUIRE(vecEqual(lp.row_upper_, vec(inf, inf, inf, inf, inf, inf, inf, inf, inf, inf)))
        REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 4, 8, 12, 15, 18, 22, 26, 30)))
        REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 4, 6, 7, 0, 5, 8, 9, 1, 4, 6, 7, 1, 5, 8, 2, 4, 7, 2, 5, 8, 9, 3,
            4, 6, 7, 3, 5, 8, 9)))
        REQUIRE(vecEqual(lp.a_matrix_.value_, vec(-1, -1, 2, 5, -1, -1, 1, 1, -1, -1, 1, 3, -1, -1, -1, -1, -1, -3,
            -1, -1, -3, -3, -1, -1, -1, -1, -1, -1, -5, -2)))
        REQUIRE(lp.integrality_.n == 0)
        REQUIRE(vecEqual(lp.col_names_, vec("C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8")))
        REQUIRE(vecEqual(lp.row_names_, vec("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "R9", "R10")))
    end
end)

TEST_CASE("package2: small_mip", "[package2]", function()
    -- TestFilereader "filereader-integrality-constraints"
    local kIntegers = vec(HighsVarType.kContinuous, HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kContinuous, HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kContinuous)
    local code, model_free = read("tests/instances/small_mip.mps")
    REQUIRE(code == FilereaderRetcode.kOk)
    local lp_free = model_free.lp_
    REQUIRE(lp_free.integrality_.n == lp_free.num_col_)
    REQUIRE(vecEqual(lp_free.integrality_, kIntegers))

    local code_fixed, model_fixed = read("tests/instances/small_mip.mps", false)
    REQUIRE(code_fixed == FilereaderRetcode.kOk)
    local lp_fixed = model_fixed.lp_
    REQUIRE(lp_fixed.integrality_.n == lp_fixed.num_col_)
    REQUIRE(vecEqual(lp_fixed.integrality_, kIntegers))
    REQUIRE(lp_free == lp_fixed)

    for _, lp in ipairs({ lp_free, lp_fixed }) do
        REQUIRE(vecEqual(lp.col_cost_, vec(1, 0, 0, 0, 2, 0, 0, -1)))
        REQUIRE(vecEqual(lp.col_lower_, vec(2.5, 0, 0, 0, 0.5, 0, 0, 0)))
        REQUIRE(vecEqual(lp.col_upper_, vec(inf, 4.1, 1, 1, 4, inf, inf, 4.3)))
        REQUIRE(vecEqual(lp.row_lower_, vec(2.5, -inf, 4, 1.8, 3)))
        REQUIRE(vecEqual(lp.row_upper_, vec(inf, 2.1, 4, 5, 15)))
        REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 2, 4, 6, 8, 10, 11, 12, 14)))
        REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 4, 0, 1, 1, 2, 0, 3, 0, 4, 2, 3, 0, 4)))
        REQUIRE(vecEqual(lp.a_matrix_.value_, vec(3, 5.6, 1, 2, 1.1, 1, -2, 2.8, -1, 1, 1, -1.2, -1, 1.9)))
        REQUIRE(vecEqual(lp.col_names_, vec("COL01", "COL02", "COL03", "COL04", "COL05", "COL06", "COL07", "COL08")))
        REQUIRE(vecEqual(lp.row_names_, vec("ROW01", "ROW02", "ROW03", "ROW04", "ROW05")))
    end
end)

TEST_CASE("package2: flugpl", "[package2]", function()
    for _, free in ipairs({ true, false }) do
        local code, model = read("tests/instances/flugpl.mps", free)
        REQUIRE(code == FilereaderRetcode.kOk)
        local lp = model.lp_
        REQUIRE(lp.num_col_ == 18)
        REQUIRE(lp.num_row_ == 18)
        REQUIRE(lp.a_matrix_:numNz() == 46)
        REQUIRE(countType(lp.integrality_, HighsVarType.kInteger) == 11)
        REQUIRE(lp.integrality_.n == 18)
        REQUIRE(lp.col_names_[0] == "STM1")
        REQUIRE(lp.col_names_[17] == "UE6")
        REQUIRE(lp.row_names_[0] == "ANZ1")
        REQUIRE(lp.row_names_[17] == "UEB6")
        -- STM1 is continuous with cost 2700, ANM1 is the first integer column, with cost 1500 and
        -- an upper bound of 18
        REQUIRE(lp.col_cost_[0] == 2700)
        REQUIRE(lp.integrality_[0] == HighsVarType.kContinuous)
        REQUIRE(lp.integrality_[1] == HighsVarType.kInteger)
        REQUIRE(lp.col_cost_[1] == 1500)
        REQUIRE(finiteSum(lp.col_cost_) == 25380)
        REQUIRE(finiteSum(lp.col_lower_) == 285)
        REQUIRE(finiteSum(lp.col_upper_) == 483)
        REQUIRE(finiteSum(lp.row_lower_) == 56060)
        REQUIRE(finiteSum(lp.a_matrix_.value_) == 197.5)
    end
end)

TEST_CASE("package2: semi-continuous and semi-integer", "[package2]", function()
    for _, kind in ipairs({ "continuous", "integer" }) do
        local semi = kind == "continuous" and HighsVarType.kSemiContinuous or HighsVarType.kSemiInteger
        for _, extension in ipairs({ "mps", "lp" }) do
            local name = "tests/instances/semi-" .. kind .. "." .. extension
            local code, model = read(name)
            REQUIRE(code == FilereaderRetcode.kOk, name)
            local lp = model.lp_
            REQUIRE(lp.num_col_ == 4)
            REQUIRE(lp.num_row_ == 4)
            REQUIRE(lp.sense_ == ObjSense.kMaximize)
            REQUIRE(vecEqual(lp.col_cost_, vec(1, 2, -0.1, -3)), name)
            REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, 1.1, 0)), name)
            REQUIRE(vecEqual(lp.col_upper_, vec(inf, inf, 10, inf)), name)
            REQUIRE(vecEqual(lp.row_lower_, vec(-inf, 0, 0, 0.5)), name)
            REQUIRE(vecEqual(lp.row_upper_, vec(5, inf, inf, inf)), name)
            REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 3, 6, 7, 8)), name)
            REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 1, 2, 0, 1, 2, 3, 3)), name)
            REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 2, -1, 1, -1, 3, 1, 1)), name)
            REQUIRE(vecEqual(lp.integrality_, vec(HighsVarType.kContinuous, HighsVarType.kContinuous, semi,
                HighsVarType.kContinuous)), name)
            REQUIRE(vecEqual(lp.col_names_, vec("x1", "x2", "x3", "x4")), name)
            if extension == "mps" then
                REQUIRE(vecEqual(lp.row_names_, vec("r_1", "r_2", "r_3", "r_4")), name)
            else
                REQUIRE(vecEqual(lp.row_names_, vec("HiGHS_R0", "HiGHS_R1", "HiGHS_R2", "HiGHS_R3")), name)
            end
        end
    end
end)

TEST_CASE("package2: qjh, a QP in five files", "[package2]", function()
    -- min -x2 - 3x3 + (1/2)(2x1^2 - 2x1x3 + 0.2x2^2 + 2x3^2) st x1 + x3 <= 2
    local lower = { ["0,0"] = 2, ["2,0"] = -1, ["1,1"] = 0.2, ["2,2"] = 2 }
    for _, name in ipairs({ "qjh.mps", "qjh_quadobj.mps", "qjh_qmatrix.mps" }) do
        local code, model = read("tests/instances/" .. name)
        REQUIRE(code == FilereaderRetcode.kOk, name)
        local lp, hessian = model.lp_, model.hessian_
        REQUIRE(vecEqual(lp.col_cost_, vec(0, -1, -3)), name)
        REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, 0)), name)
        REQUIRE(vecEqual(lp.col_upper_, vec(inf, inf, inf)), name)
        REQUIRE(vecEqual(lp.row_lower_, vec(-inf)), name)
        REQUIRE(vecEqual(lp.row_upper_, vec(2)), name)
        REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 1, 1, 2)), name)
        REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 0)), name)
        REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1)), name)
        REQUIRE(vecEqual(lp.col_names_, vec("x1", "x2", "x3")), name)
        REQUIRE(vecEqual(lp.row_names_, vec("c1")), name)
        REQUIRE(model:isQp(), name)
        -- The free format reader gives the whole of the symmetric matrix, by columns
        REQUIRE(hessian.dim_ == 3, name)
        REQUIRE(hessian.format_ == HessianFormat.kSquare, name)
        REQUIRE(vecEqual(hessian.start_, vec(0, 2, 3, 5)), name)
        REQUIRE(vecEqual(hessian.index_, vec(0, 2, 1, 0, 2)), name)
        REQUIRE(vecEqual(hessian.value_, vec(2, -1, 0.2, -1, 2)), name)
        REQUIRE(sameEntries(lowerTriangle(hessian), lower), name)
    end
    do
        -- Both a QUADOBJ and a QMATRIX section: the entries of both
        local code, model = read("tests/instances/qjh_quadobj_qmatrix.mps")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(sameEntries(lowerTriangle(model.hessian_), { ["0,0"] = 4, ["2,0"] = -2, ["1,1"] = 0.4, ["2,2"] = 4 }))
    end
    do
        local code, model = read("tests/instances/qjh_uncon.mps")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(model.lp_.num_row_ == 0)
        REQUIRE(vecEqual(model.lp_.col_lower_, vec(-inf, -inf, -inf)))
        REQUIRE(vecEqual(model.lp_.col_upper_, vec(inf, inf, inf)))
        REQUIRE(sameEntries(lowerTriangle(model.hessian_), lower))
    end
    -- The LP files name the columns in the order they are met: x2, x3, x1
    local lower_lp = { ["2,2"] = 2, ["2,1"] = -1, ["0,0"] = 0.2, ["1,1"] = 2 }
    do
        local code, model = read("tests/instances/qjh.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        local lp, hessian = model.lp_, model.hessian_
        REQUIRE(vecEqual(lp.col_names_, vec("x2", "x3", "x1")))
        REQUIRE(vecEqual(lp.col_cost_, vec(-1, -3, 0)))
        REQUIRE(vecEqual(lp.row_names_, vec("c1")))
        REQUIRE(vecEqual(lp.row_lower_, vec(-inf)))
        REQUIRE(vecEqual(lp.row_upper_, vec(2)))
        REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 0, 1, 2)))
        REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 0)))
        REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1)))
        REQUIRE(lp.integrality_.n == 0)
        REQUIRE(hessian.dim_ == 3)
        REQUIRE(hessian.format_ == HessianFormat.kSquare)
        REQUIRE(vecEqual(hessian.start_, vec(0, 1, 3, 5)))
        REQUIRE(vecEqual(hessian.index_, vec(0, 1, 2, 1, 2)))
        REQUIRE(vecEqual(hessian.value_, vec(0.2, 2, -1, -1, 2)))
        REQUIRE(sameEntries(lowerTriangle(hessian), lower_lp))
    end
    do
        local code, model = read("tests/instances/qjh_uncon.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(model.lp_.num_row_ == 0)
        REQUIRE(vecEqual(model.lp_.col_lower_, vec(-inf, -inf, -inf)))
        REQUIRE(vecEqual(model.lp_.col_upper_, vec(inf, inf, inf)))
        REQUIRE(sameEntries(lowerTriangle(model.hessian_), lower_lp))
    end
    -- TestFilereader "filereader-free-format-parser-qp": the fixed format reader warns that its
    -- quadratic section is under development, and reads the same model
    for _, name in ipairs({ "qjh", "qjh_quadobj" }) do
        local code_free, model_free = read("tests/instances/" .. name .. ".mps")
        local code_fixed, model_fixed, log = read("tests/instances/" .. name .. ".mps", false)
        REQUIRE(code_free == FilereaderRetcode.kOk)
        REQUIRE(code_fixed == FilereaderRetcode.kWarning)
        REQUIRE(log == "WARNING: Quadratic section: under development. Assumes QUADOBJ/QSECTION section\n", log)
        REQUIRE(model_free.lp_ == model_fixed.lp_)
        -- the fixed format reader gives the triangle of the file
        REQUIRE(model_fixed.hessian_.dim_ == 3)
        REQUIRE(model_fixed.hessian_.format_ == HessianFormat.kTriangular)
        REQUIRE(vecEqual(model_fixed.hessian_.start_, vec(0, 2, 3, 4)))
        REQUIRE(vecEqual(model_fixed.hessian_.index_, vec(0, 2, 1, 2)))
        REQUIRE(vecEqual(model_fixed.hessian_.value_, vec(2, -1, 0.2, 2)))
        REQUIRE(sameEntries(lowerTriangle(model_free.hessian_), lowerTriangle(model_fixed.hessian_)))
    end
    -- "This test can't be used since fixed format reader can't handle QMATRIX section"
    REQUIRE(read("tests/instances/qjh_qmatrix.mps", false) == FilereaderRetcode.kParserError)
end)

TEST_CASE("package2: the issue LP files", "[package2]", function()
    do
        local code, model, log = read("tests/instances/issue-2585.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(log == "")
        local lp = model.lp_
        REQUIRE(lp.num_col_ == 4)
        REQUIRE(lp.num_row_ == 6)
        REQUIRE(vecEqual(lp.col_cost_, vec(-24, 5, 7.4, 9)))
        REQUIRE(vecEqual(lp.col_lower_, vec(-100, -100, -100, -100)))
        REQUIRE(vecEqual(lp.col_upper_, vec(100, 100, 100, 100)))
        REQUIRE(vecEqual(lp.row_lower_, vec(-inf, -inf, -inf, -inf, -inf, -inf)))
        REQUIRE(vecEqual(lp.row_upper_, vec(1216.06, -50.5404, 3.422, -35.25, 411.403, 195.69)))
        REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 4, 8, 11, 15)))
        REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 1, 4, 5, 1, 2, 4, 5, 0, 2, 3, 0, 3, 4, 5)))
        REQUIRE(vecEqual(lp.a_matrix_.value_, vec(96.55, -3.14, 79.17, -10.61, -78.02, 11.8, 1.73, -94.66, -32.45,
            -21.94, 91.59, 88.78, -10.58, -73.23, 76.88)))
        REQUIRE(vecEqual(lp.integrality_, vec(0, 0, 1, 1)))
        REQUIRE(vecEqual(lp.col_names_, vec("a", "b", "c", "d")))
        REQUIRE(vecEqual(lp.row_names_, vec("HiGHS_R0", "HiGHS_R1", "HiGHS_R2", "HiGHS_R3", "HiGHS_R4", "HiGHS_R5")))
    end
    do
        local code, model = read("tests/instances/issue-2388.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        local lp = model.lp_
        REQUIRE(lp.num_col_ == 42)
        REQUIRE(lp.num_row_ == 34)
        REQUIRE(lp.a_matrix_:numNz() == 85)
        REQUIRE(countType(lp.integrality_, HighsVarType.kInteger) == 2)
        REQUIRE(lp.col_names_[0] == "x9")
        REQUIRE(lp.col_names_[41] == "x25")
        REQUIRE(lp.row_names_[0] == "c1")
        REQUIRE(lp.row_names_[33] == "c73")
        REQUIRE(finiteSum(lp.col_cost_) == 2)
        REQUIRE(finiteSum(lp.a_matrix_.value_) == 20.66266772146449)
        REQUIRE(finiteSum(lp.row_lower_) == 11.7)
        REQUIRE(finiteSum(lp.row_upper_) == 5.5)
    end
    do
        local code, model = read("tests/instances/issue-3478.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        local lp = model.lp_
        REQUIRE(lp.num_col_ == 77)
        REQUIRE(lp.num_row_ == 27)
        REQUIRE(lp.a_matrix_:numNz() == 160)
        REQUIRE(countType(lp.integrality_, HighsVarType.kInteger) == 6)
        REQUIRE(lp.col_names_[0] == "x0")
        REQUIRE(lp.col_names_[76] == "w5")
        REQUIRE(lp.row_names_[0] == "l0")
        REQUIRE(lp.row_names_[26] == "budget2")
        REQUIRE(finiteSum(lp.col_cost_) == -12168.069400000002)
        REQUIRE(finiteSum(lp.col_upper_) == 65009006)
        REQUIRE(finiteSum(lp.row_upper_) == 17951969)
    end
    do
        -- TestFilereader "filereader-fixed-integer": a binary variable with a bound in the bounds section
        local code, model = read("tests/instances/fixed-binary.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(vecEqual(model.lp_.col_cost_, vec(-1)))
        REQUIRE(vecEqual(model.lp_.col_lower_, vec(0)))
        REQUIRE(vecEqual(model.lp_.col_upper_, vec(0)))
        REQUIRE(vecEqual(model.lp_.integrality_, vec(HighsVarType.kInteger)))
    end
    do
        -- an LP file that does not end with a newline
        local code, model = read("tests/instances/no-newline-eof.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(vecEqual(model.lp_.col_cost_, vec(1, 1)))
        REQUIRE(vecEqual(model.lp_.row_upper_, vec(1)))
        REQUIRE(vecEqual(model.lp_.col_names_, vec("x0", "x1")))
        REQUIRE(vecEqual(model.lp_.row_names_, vec("c1")))
    end
    do
        local code, model = read("tests/instances/qptestnw.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(vecEqual(model.lp_.col_cost_, vec(-2, -5)))
        REQUIRE(vecEqual(model.lp_.row_lower_, vec(-2, -6, -2)))
        REQUIRE(vecEqual(model.lp_.a_matrix_.value_, vec(1, -1, -1, -2, -2, 2)))
        REQUIRE(sameEntries(lowerTriangle(model.hessian_), { ["0,0"] = 2, ["1,1"] = 2 }))
    end
    do
        local code, model = read("tests/instances/qpinfeasible.lp")
        REQUIRE(code == FilereaderRetcode.kOk)
        REQUIRE(model.lp_.sense_ == ObjSense.kMaximize)
        REQUIRE(vecEqual(model.lp_.col_names_, vec("x2", "x1")))
        REQUIRE(vecEqual(model.lp_.col_upper_, vec(10, 10)))
        REQUIRE(vecEqual(model.lp_.row_lower_, vec(42)))
        REQUIRE(sameEntries(lowerTriangle(model.hessian_), { ["1,1"] = -1 }))
    end
end)

TEST_CASE("package2: dD2e", "[package2]", function()
    -- TestFilereader "filereader-dD2e": upper bounds 1.0D3 and 1.0d3
    local code, model = read("tests/instances/dD2e.mps")
    REQUIRE(code == FilereaderRetcode.kOk)
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(-1, -2)))
    REQUIRE(vecEqual(model.lp_.col_lower_, vec(0, 0)))
    REQUIRE(vecEqual(model.lp_.col_upper_, vec(1000, 1000)))
    REQUIRE(model.lp_.num_row_ == 0)
    REQUIRE(model.lp_.objective_name_ == "COST")
end)

--------------------------------------------------------------------------
-- files that fail or warn
--------------------------------------------------------------------------
TEST_CASE("package2: files that fail", "[package2]", function()
    local code, model, log
    -- TestFilereader "filereader-edge-cases"
    code, model, log = read("tests/instances/garbage.mps")
    REQUIRE(code == FilereaderRetcode.kParserError)
    code, model, log = read("tests/instances/garbage.lp")
    REQUIRE(code == FilereaderRetcode.kParserError)
    REQUIRE(log ==
        "ERROR:   expected a section keyword, found `dvhfalkmnthry6v54y76m87yq,x,`\n" ..
        " --> tests/instances/garbage.lp:2:1\n" ..
        "  |\n" ..
        "2 | dvhfalkmnthry6v54y76m87yq,x,^%(^%(T&*)(lksz\n" ..
        "  | ^^^^^^^^^^^^^^^^^^^^^^^^^^^^ expected a keyword like `minimize` or `maximize`\n" ..
        "  |\n" ..
        "  = help: an LP file must start with a section keyword\n", log)
    -- blah blah not a good file
    REQUIRE(read("tests/instances/1448.lp") == FilereaderRetcode.kParserError)
    -- Minimize a subject to a >= 1 bounds a <= 0
    REQUIRE(read("tests/instances/1449a.lp") == FilereaderRetcode.kParserError)
    -- Minimize a subject to a >= 1
    REQUIRE(read("tests/instances/1449b.lp") == FilereaderRetcode.kParserError)
    -- TestLpFileFormat "lp-file-format-quad-no-space": quadratic constraints
    code, model, log = read("tests/instances/qcqp.lp")
    REQUIRE(code == FilereaderRetcode.kParserError)
    REQUIRE(log ==
        "ERROR:   quadratic constraints are not supported by HiGHS\n" ..
        " --> tests/instances/qcqp.lp:4:14\n" ..
        "  |\n" ..
        "4 |  c1: 10 x1 + [ x0 * x1 ] <= 10\n" ..
        "  |              ^ quadratic term in a constraint\n", log)
    -- "filereader-comment" (commented out in HiGHS): comments after a $ are not handled
    code, model, log = read("tests/instances/comment.mps")
    REQUIRE(code == FilereaderRetcode.kParserError)
    -- "filereader-nan" (commented out in HiGHS): the readers read a NaN as a number; for nan2.mps
    -- Highs::passModel then fails
    for _, name in ipairs({ "nan0", "nan1", "nan2" }) do
        code, model, log = read("tests/instances/" .. name .. ".mps")
        REQUIRE(code == FilereaderRetcode.kOk, name)
        REQUIRE(log == "", name)
        REQUIRE(model.lp_.num_col_ == 2, name)
        REQUIRE(model.lp_.num_row_ == 2, name)
    end
    code, model = read("tests/instances/nan0.mps")
    REQUIRE(H.isnan(model.lp_.col_cost_[0]))
    REQUIRE(model.lp_.col_cost_[1] == -25)
    code, model = read("tests/instances/nan1.mps")
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(-10, -25)))
    -- P2 has 2.0 in ASSEMBLY and nan in FINISHNG
    REQUIRE(model.lp_.a_matrix_.value_[2] == 2)
    REQUIRE(H.isnan(model.lp_.a_matrix_.value_[3]))
    code, model = read("tests/instances/nan2.mps")
    REQUIRE(H.isnan(model.lp_.row_upper_[0]))
    REQUIRE(model.lp_.row_upper_[1] == 120)
    -- a file type without a reader
    local options = newOptions()
    REQUIRE(H.Filereader.getFilereader(options.log_options, "tests/instances/model.xyz") == nil)
end)

TEST_CASE("package2: files that warn", "[package2]", function()
    -- TestFilereader "mps-warnings"
    local code, model, log = read("tests/instances/warnings.mps")
    REQUIRE(code == FilereaderRetcode.kWarning)
    REQUIRE(log ==
        "WARNING: Row name \"R11\" in COLUMNS section is not defined: ignored\n" ..
        "WARNING: Row name \"R12\" in COLUMNS section is not defined: ignored\n" ..
        "WARNING: Row name \"R14\" in COLUMNS section is not defined: ignored\n" ..
        "WARNING: Column \"C0\" has duplicate nonzero 1 in objective row \"COST\": ignored\n" ..
        "WARNING: Column \"C0\" has duplicate nonzero 2 in objective row \"COST\": ignored\n" ..
        "WARNING: Column \"C0\" has duplicate nonzero 4 in objective row \"COST\": ignored\n" ..
        "WARNING: Column \"C0\" has duplicate nonzero 1 in row \"R0\": ignored\n" ..
        "WARNING: Column \"C0\" has duplicate nonzero 2 in row \"R0\": ignored\n" ..
        "WARNING: Column \"C0\" has duplicate nonzero 4 in row \"R0\": ignored\n" ..
        "WARNING: COLUMNS section: ignored 5 undefined rows 5 duplicate cost values and 6 duplicate matrix values\n" ..
        "WARNING: Row name \"R11\" in RHS section is not defined: ignored\n" ..
        "WARNING: Row name \"R12\" in RHS section is not defined: ignored\n" ..
        "WARNING: Row name \"R14\" in RHS section is not defined: ignored\n" ..
        "WARNING: Row name \"R0\" in RHS section has duplicate value 1: ignored\n" ..
        "WARNING: Row name \"R0\" in RHS section has duplicate value 2: ignored\n" ..
        "WARNING: Row name \"R0\" in RHS section has duplicate value 4: ignored\n" ..
        "WARNING: RHS section: ignored 5 undefined rows and 5 duplicate values\n" ..
        "WARNING: Column name \"C0\" in BOUNDS section has duplicate upper bound definition: ignored\n" ..
        "WARNING: Column name \"C0\" in BOUNDS section has duplicate upper bound definition: ignored\n" ..
        "WARNING: Column name \"C0\" in BOUNDS section has duplicate upper bound definition: ignored\n" ..
        "WARNING: Bound for LI/UI/SI column \"C1\" is 1.1: not integer\n" ..
        "WARNING: Bound for LI/UI/SI column \"C2\" is 2.1: not integer\n" ..
        "WARNING: Bound for LI/UI/SI column \"C4\" is 4.1: not integer\n" ..
        "Number of LI entries in BOUNDS section is 2\n" ..
        "Number of UI entries in BOUNDS section is 2\n" ..
        "Number of SI entries in BOUNDS section is 1\n" ..
        "WARNING: BOUNDS section: ignored 6 duplicate values and 5 fractional integer bounds\n" ..
        "WARNING: Row name \"R0\" in RANGES section has duplicate value 1: ignored\n" ..
        "WARNING: Row name \"R0\" in RANGES section has duplicate value 2: ignored\n" ..
        "WARNING: Row name \"R0\" in RANGES section has duplicate value 4: ignored\n" ..
        "WARNING: Row name \"R11\" in RANGES section is not defined: ignored\n" ..
        "WARNING: Row name \"R12\" in RANGES section is not defined: ignored\n" ..
        "WARNING: Row name \"R14\" in RANGES section is not defined: ignored\n" ..
        "WARNING: Row name \"COST\" in RANGES section is not valid: ignored\n" ..
        "WARNING: RANGES section: ignored 10 undefined/illegal rows and 5 duplicate values\n", log)
    local lp = model.lp_
    REQUIRE(lp.num_col_ == 10)
    REQUIRE(lp.num_row_ == 6)
    REQUIRE(vecEqual(lp.col_cost_, vec(-1, -1, -1, -1, -1, -1, -1, -1, -1, 0)))
    REQUIRE(vecEqual(lp.col_lower_, vec(0, 1.1, 0, 0, 4.1, 0, 1, 1, 1, 0)))
    REQUIRE(vecEqual(lp.col_upper_, vec(-1, inf, 2.1, 3.1, -1, 5.1, -1, -1, -1, 1)))
    REQUIRE(vecEqual(lp.row_lower_, vec(-1, 0, 0, 0, 0, 0)))
    REQUIRE(vecEqual(lp.row_upper_, vec(-0.9, inf, inf, inf, inf, inf)))
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 9)))
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 0, 0, 0, 0, 0, 0, 0, 0)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(-1, -1, -1, -1, -1, -1, -1, -1, -1)))
    REQUIRE(vecEqual(lp.integrality_, vec(0, 1, 1, 3, 1, 1, 0, 0, 0, 0)))
    REQUIRE(vecEqual(lp.col_names_, vec("C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C10")))
    REQUIRE(vecEqual(lp.row_names_, vec("R0", "R1", "R2", "R3", "R4", "R5")))

    -- TestFilereader "mps-silly-names": keywords as names of columns
    code, model, log = read("tests/instances/silly-names.mps")
    REQUIRE(code == FilereaderRetcode.kOk)
    REQUIRE(log == "")
    REQUIRE(vecEqual(model.lp_.col_names_, vec("C0")))
    REQUIRE(vecEqual(model.lp_.row_names_, vec("R0")))
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(-1)))
    REQUIRE(vecEqual(model.lp_.row_lower_, vec(-1)))
    REQUIRE(vecEqual(model.lp_.a_matrix_.value_, vec(-1)))

    -- TestFilereader "filereader-edge-cases": a constraint named "end", and ten more with a constant
    -- on the left-hand side, which is ignored; eleven warnings, of which ten are shown
    code, model, log = read("tests/instances/1451.lp")
    REQUIRE(code == FilereaderRetcode.kWarning)
    REQUIRE(vecEqual(model.lp_.col_names_, vec("x")))
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(1)))
    REQUIRE(vecEqual(model.lp_.row_lower_, vec(-1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9)))
    REQUIRE(vecEqual(model.lp_.row_names_, vec("end", "cs0", "cs1", "cs2", "cs3", "cs4", "cs5", "cs6", "cs7", "cs8",
        "cs9")))
    REQUIRE(vecEqual(model.lp_.a_matrix_.value_, vec(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)))
    REQUIRE(vecEqual(model.lp_.integrality_, vec(HighsVarType.kInteger)))
    REQUIRE(log:find(
        "WARNING: a constant on the left-hand side of a constraint is ignored\n" ..
        " --> tests/instances/1451.lp:5:9\n" ..
        "  |\n" ..
        "5 |  end: x - 1 >= -1\n" ..
        "  |         ^^^ this constant is ignored\n" ..
        "  |\n" ..
        "  = help: move the constant to the right-hand side\n", 1, true) == 1, log)
    REQUIRE(log:find(
        "WARNING: a constant on the left-hand side of a constraint is ignored\n" ..
        "  --> tests/instances/1451.lp:14:9\n" ..
        "   |\n" ..
        "14 |  cs8: x - 1 >= 8\n" ..
        "   |         ^^^ this constant is ignored\n" ..
        "   |\n" ..
        "   = help: move the constant to the right-hand side\n" ..
        "WARNING: 1 more warning was not shown\n", 1, true) ~= nil, log)
    REQUIRE(select(2, log:gsub("WARNING: a constant", "")) == 10)

    -- the 2821 files (duplicate and summed Hessian entries) and the 3512 LP files read without a
    -- warning: what Highs::passModel makes of the Hessian is package 5
    for _, name in ipairs({ "2821.mps", "2821-duplicate.mps", "2821-qmatrix.mps", "2821-quadobj.mps",
        "2821-summation.mps", "3512-dual-cancellation.lp", "3512-feasible.lp", "3512-solve-error.lp" }) do
        code, model, log = read("tests/instances/" .. name)
        REQUIRE(code == FilereaderRetcode.kOk, name)
        REQUIRE(log == "", name)
    end
    -- min -4x1 -4x2 -2x3 -2x4 + x0^2 - 2x0x1 + 2x1^2 + 2x1x2 + x2^2 + x3^2 + x4^2
    local lower = { ["0,0"] = 2, ["1,0"] = -2, ["1,1"] = 4, ["2,1"] = 2, ["2,2"] = 2, ["3,3"] = 2, ["4,4"] = 2 }
    for _, name in ipairs({ "2821.mps", "2821-duplicate.mps", "2821-qmatrix.mps", "2821-quadobj.mps",
        "2821-summation.mps" }) do
        code, model = read("tests/instances/" .. name)
        local ok, key = sameEntries(lowerTriangle(model.hessian_), lower)
        REQUIRE(ok, name .. " " .. tostring(key))
        REQUIRE(vecEqual(model.lp_.col_cost_, vec(0, -4, -4, -2, -2)), name)
        REQUIRE(vecEqual(model.lp_.row_lower_, vec(4, 0, 0)), name)
        REQUIRE(vecEqual(model.lp_.row_upper_, vec(4, 0, 0)), name)
        REQUIRE(vecEqual(model.lp_.a_matrix_.start_, vec(0, 1, 3, 4, 5, 7)), name)
        REQUIRE(vecEqual(model.lp_.a_matrix_.index_, vec(0, 0, 2, 1, 1, 1, 2)), name)
        REQUIRE(vecEqual(model.lp_.a_matrix_.value_, vec(1, 3, 1, 1, 1, -2, -1)), name)
    end
end)

TEST_CASE("package2: MPS texts", "[package2]", function()
    local code, model, log
    -- line ends of DOS, tabs, comment lines, lower case keywords, a negative upper bound, RANGES on
    -- every kind of row, an objective offset, OBJSENSE in both forms
    local text =
        "* a comment\r\n" ..
        "NAME\tTEXT\r\n" ..
        "objsense\r\n" ..
        "    MAXIMIZE\r\n" ..
        "\r\n" ..
        "ROWS\r\n" ..
        " N obj\r\n" ..
        " L\tlo\r\n" ..
        " G ge\r\n" ..
        " E eq1\r\n" ..
        " E eq2\r\n" ..
        " N free\r\n" ..
        "COLUMNS\r\n" ..
        "* another comment\r\n" ..
        " x obj 1 lo 2\r\n" ..
        " x ge 3\r\n" ..
        " y obj -1.5e0 eq1 4\r\n" ..
        " y eq2 5 free 9\r\n" ..
        " z lo 6\r\n" ..
        "RHS\r\n" ..
        " rhs obj -7 lo 10\r\n" ..
        " rhs ge 1 eq1 2\r\n" ..
        " rhs eq2 3\r\n" ..
        "RANGES\r\n" ..
        " rng lo 4 ge 5\r\n" ..
        " rng eq1 6 eq2 -7\r\n" ..
        "BOUNDS\r\n" ..
        " UP bnd x -2\r\n" ..
        " MI bnd y\r\n" ..
        " FX bnd z 3.5\r\n" ..
        "ENDATA\r\n"
    code, model, log = readText(text, "mps")
    REQUIRE(code == FilereaderRetcode.kOk, log)
    local lp = model.lp_
    REQUIRE(lp.sense_ == ObjSense.kMaximize)
    REQUIRE(lp.offset_ == 7)
    REQUIRE(lp.objective_name_ == "obj")
    REQUIRE(lp.cost_row_location_ == 0)
    REQUIRE(vecEqual(lp.col_names_, vec("x", "y", "z")))
    REQUIRE(vecEqual(lp.row_names_, vec("lo", "ge", "eq1", "eq2")))
    REQUIRE(vecEqual(lp.col_cost_, vec(1, -1.5, 0)))
    -- a negative upper bound with a zero lower bound: HiGHS keeps the lower bound
    REQUIRE(vecEqual(lp.col_lower_, vec(0, -inf, 3.5)))
    REQUIRE(vecEqual(lp.col_upper_, vec(-2, inf, 3.5)))
    REQUIRE(vecEqual(lp.row_lower_, vec(6, 1, 2, -4)))
    REQUIRE(vecEqual(lp.row_upper_, vec(10, 6, 8, 3)))
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 2, 4, 5)))
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 1, 2, 3, 0)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(2, 3, 4, 5, 6)))
    REQUIRE(lp.integrality_.n == 0)

    -- Gurobi's form of OBJSENSE, and a column that is only in the BOUNDS section
    code, model, log = readText("NAME x\nOBJSENSE MAX\nROWS\n N c\n G r\nCOLUMNS\n a c 1 r 1\nBOUNDS\n" ..
        " UP b new 4\n BV b a\nENDATA\n", "mps")
    REQUIRE(code == FilereaderRetcode.kOk, log)
    REQUIRE(model.lp_.sense_ == ObjSense.kMaximize)
    REQUIRE(vecEqual(model.lp_.col_names_, vec("a", "new")))
    REQUIRE(vecEqual(model.lp_.col_upper_, vec(1, 4)))
    REQUIRE(vecEqual(model.lp_.integrality_, vec(HighsVarType.kInteger, HighsVarType.kContinuous)))
    REQUIRE(vecEqual(model.lp_.a_matrix_.start_, vec(0, 1, 1)))
    REQUIRE(log == "Number of BV entries in BOUNDS section is 1\n", log)

    -- integer markers: binary unless bounds say otherwise
    code, model, log = readText("NAME x\nROWS\n N c\n G r\nCOLUMNS\n M 'MARKER' 'INTORG'\n a c 1 r 1\n b c 1 r 1\n" ..
        " d c 1\n M 'MARKER' 'INTEND'\n e c 1\nRHS\n rhs r 1\nBOUNDS\n UP bnd b 7\n LI bnd d -3\nENDATA\n", "mps")
    REQUIRE(code == FilereaderRetcode.kOk, log)
    REQUIRE(vecEqual(model.lp_.integrality_, vec(1, 1, 1, 0)))
    REQUIRE(vecEqual(model.lp_.col_lower_, vec(0, 0, -3, 0)))
    REQUIRE(vecEqual(model.lp_.col_upper_, vec(1, 7, inf, inf)))
    -- A bound name that is the name of a column is taken for the column (for files in SIF format
    -- that leave the bound name out), and the column's name for the value: HiGHS reads these two
    -- lines as an upper bound of 0 and a lower bound of 0 on b
    code, model, log = readText("NAME x\nROWS\n N c\n G r\nCOLUMNS\n M 'MARKER' 'INTORG'\n a c 1 r 1\n b c 1 r 1\n" ..
        " d c 1\n M 'MARKER' 'INTEND'\n e c 1\nRHS\n rhs r 1\nBOUNDS\n UP b b 7\n LI b d -3\nENDATA\n", "mps")
    REQUIRE(code == FilereaderRetcode.kOk, log)
    REQUIRE(vecEqual(model.lp_.integrality_, vec(1, 1, 1, 0)))
    REQUIRE(vecEqual(model.lp_.col_lower_, vec(0, 0, 0, 0)))
    REQUIRE(vecEqual(model.lp_.col_upper_, vec(1, 0, 1, inf)))

    -- no objective row: a warning in the log, which the reader forgets at the end of the COLUMNS
    -- section (HiGHS sets warning_issued_ anew there), so its code is kOk
    code, model, log = readText("NAME x\nROWS\n G r\nCOLUMNS\n a r 1\nRHS\n rhs r 1\nENDATA\n", "mps")
    REQUIRE(code == FilereaderRetcode.kOk)
    REQUIRE(log == "WARNING: No objective row found\n", log)
    REQUIRE(model.lp_.num_col_ == 1)
    REQUIRE(model.lp_.objective_name_ == "Objective")

    -- errors
    local function fails(text, message)
        local code, model, log = readText(text, "mps")
        REQUIRE(code == FilereaderRetcode.kParserError, text)
        REQUIRE(log == message, log)
    end
    fails("NAME x\nROWS\n N c\n X r\nCOLUMNS\nENDATA\n",
        "ERROR:   Entry \"X r\" in ROWS section of MPS file is unidentified\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r\nENDATA\n", "ERROR:   No coefficient given for column \"r\"\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n M 'MARKER' 'INTEND'\n a r 1\nENDATA\n",
        "ERROR:   Integrality marker error in COLUMNS section of MPS file\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nRHS\n rhs r\nENDATA\n", "ERROR:   No bound given for row \"r\"\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nBOUNDS\n XX b a 1\nENDATA\n",
        "ERROR:   Entry in BOUNDS section of MPS file is of type \"XX\"\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nBOUNDS\n UP b a\nENDATA\n",
        "ERROR:   No bound given for UP row \"a\"\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nRANGES\n rng r\nENDATA\n",
        "ERROR:   No range given for row \"r\"\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nINDICATORS\n IF r a 1\nENDATA\n",
        "ERROR:   MPS file reader cannot parse INDICATORS section\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nSOS\n S1 s\n a 1\nENDATA\n", "ERROR:   SOS not supported by HiGHS\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nQCMATRIX r\n a a 1\nENDATA\n",
        "ERROR:   Quadratic rows not supported by HiGHS\n")
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\nCSECTION k 0.0 QUAD\n a\nENDATA\n",
        "ERROR:   Cones not supported by HiGHS\n")
    -- no ENDATA
    fails("NAME x\nROWS\n N c\n G r\nCOLUMNS\n a r 1\n", "")
    fails("", "")

    -- duplicate names: a warning, and the names are dropped
    code, model, log = readText("NAME x\nROWS\n N c\n G r\n G r\nCOLUMNS\n a c 1 r 1\n b c 1\n a c 2\nENDATA\n", "mps")
    REQUIRE(code == FilereaderRetcode.kWarning)
    REQUIRE(log == "WARNING: Linear constraints 0 and 1 have the same name \"r\"\n" ..
        "WARNING: Variables 0 and 2 have the same name \"a\"\n", log)
    REQUIRE(model.lp_.num_col_ == 3)
    REQUIRE(model.lp_.num_row_ == 2)
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(1, 1, 2)))
    REQUIRE(vecEqual(model.lp_.a_matrix_.start_, vec(0, 1, 1, 1)))
    REQUIRE(model.lp_.col_names_.n == 0)
    REQUIRE(model.lp_.row_names_.n == 0)

    -- free format falls back on fixed format when a name has a space in it
    code, model, log = readText(
        "NAME          SPACES\n" ..
        "ROWS\n" ..
        " N  COST\n" ..
        " G  ROW 1\n" ..
        " L  ROW 2\n" ..
        "COLUMNS\n" ..
        "    COL A     COST               1.0   ROW 1              1.0\n" ..
        "    COL A     ROW 2              1.0\n" ..
        "    COL B     COST               2.0   ROW 1              1.0\n" ..
        "RHS\n" ..
        "    RHS       ROW 1              1.0   ROW 2              4.0\n" ..
        "BOUNDS\n" ..
        " UP BND       COL B              3.0\n" ..
        "ENDATA\n", "mps")
    -- (a warning in the log; the code is that of the fixed format reader, which has nothing to warn of)
    REQUIRE(code == FilereaderRetcode.kOk, log)
    REQUIRE(log == "WARNING: Free format reader has detected row/col names with spaces: switching to fixed " ..
        "format parser\n", log)
    REQUIRE(vecEqual(model.lp_.col_names_, vec("COL A", "COL B")))
    REQUIRE(vecEqual(model.lp_.row_names_, vec("ROW 1", "ROW 2")))
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(1, 2)))
    REQUIRE(vecEqual(model.lp_.col_upper_, vec(inf, 3)))
    REQUIRE(vecEqual(model.lp_.row_lower_, vec(1, -inf)))
    REQUIRE(vecEqual(model.lp_.row_upper_, vec(inf, 4)))
    REQUIRE(vecEqual(model.lp_.a_matrix_.start_, vec(0, 2, 3)))
    REQUIRE(vecEqual(model.lp_.a_matrix_.index_, vec(0, 1, 0)))
    REQUIRE(model.lp_.objective_name_ == "COST")

    -- HiGHS's fixed format reader loops for ever on an empty line: the port fails instead
    code = readText("NAME          BLANK\nROWS\n N  COST\n G  R1\nCOLUMNS\n\n" ..
        "    X         COST                 1   R1                   1\nRHS\n" ..
        "    RHS       R1                   3\nENDATA\n", "mps", false)
    REQUIRE(code == FilereaderRetcode.kParserError)
end)

TEST_CASE("package2: the time limit of the free format MPS reader", "[package2]", function()
    -- options.time_limit is given to the parser (FilereaderMps.cpp); without a clock (H.getWallTime
    -- is nil in the game unless the addon sets it) no time passes
    local parser = H.HMpsFF.new()
    REQUIRE(parser.time_limit_ == kHighsInf)
    REQUIRE(parser.warning_issued_ == false)
    local options = newOptions()
    local model = H.HighsModel.new()
    local text = fileText("tests/instances/afiro.mps")
    REQUIRE(parser:loadProblemFromString(options.log_options, text, model) == H.FreeFormatParserReturnCode.kSuccess)
    REQUIRE(model.lp_.num_col_ == 32)

    local getWallTime = H.getWallTime
    local now = 0
    H.getWallTime = function()
        now = now + 1
        return now
    end
    options.time_limit = 5
    local reader = H.FilereaderMps.new()
    local code = reader:readModelFromString(options, text, H.HighsModel.new())
    H.getWallTime = getWallTime
    REQUIRE(code == FilereaderRetcode.kTimeout)
end)

--------------------------------------------------------------------------
-- writing
--------------------------------------------------------------------------

-- The model of written_mps and written_lp, as highspy holds it after passModel: every kind of
-- column bound and type, every kind of row, a maximisation with an offset, and a Hessian (its
-- lower triangle, with the zero diagonal entries that passModel adds).
local function writtenModel()
    local model = H.HighsModel.new()
    local lp = model.lp_
    local I, C, SC, SI = HighsVarType.kInteger, HighsVarType.kContinuous, HighsVarType.kSemiContinuous,
        HighsVarType.kSemiInteger
    lp.num_col_ = 12
    lp.num_row_ = 5
    lp.col_names_ = vec("x", "y", "z", "w", "v", "u", "t", "s", "r", "q", "p", "o")
    lp.row_names_ = vec("r1", "r2", "r3", "r4", "r5")
    lp.col_cost_ = vec(1, -2.5, 0, 3, 1, 1, 0, 0.1, 0, 2, 0, 0)
    lp.col_lower_ = vec(0, -inf, 0, 2, 1, 2, 3, -inf, -inf, 0, 0, -inf)
    lp.col_upper_ = vec(inf, inf, 1, 10, 5, 8, 3, 4, 7, inf, 6, inf)
    lp.integrality_ = vec(C, C, I, I, SC, SI, C, C, I, I, C, I)
    lp.row_lower_ = vec(4, -inf, 1.5, -2, -inf)
    lp.row_upper_ = vec(4, 10, inf, 6.25, inf)
    lp.sense_ = ObjSense.kMaximize
    lp.offset_ = 1.5
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 12
    lp.a_matrix_.num_row_ = 5
    lp.a_matrix_.start_ = vec(0, 2, 4, 6, 7, 8, 9, 10, 11, 12, 13, 13, 13)
    lp.a_matrix_.index_ = vec(0, 1, 0, 2, 1, 3, 3, 2, 1, 0, 4, 3, 2)
    lp.a_matrix_.value_ = vec(1, 2, 1, -1, 1, 1, 0.1, 1, 1e-3, 1, 1, -1, 1 / 3)
    local hessian = model.hessian_
    hessian.dim_ = 12
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_ = vec(0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13)
    hessian.index_ = vec(0, 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)
    hessian.value_ = vec(-2, 0.5, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
    return model
end

local written_mps =
    "NAME        \n" ..
    "OBJSENSE\n" ..
    "  MAX\n" ..
    "ROWS\n" ..
    " N  Obj     \n" ..
    " E  r1      \n" ..
    " L  r2      \n" ..
    " G  r3      \n" ..
    " L  r4      \n" ..
    " N  r5      \n" ..
    "COLUMNS\n" ..
    "    x         Obj       1\n" ..
    "    x         r1        1\n" ..
    "    x         r2        2\n" ..
    "    y         Obj       -2.5\n" ..
    "    y         r1        1\n" ..
    "    y         r3        -1\n" ..
    "    MARK0000  'MARKER'                 'INTORG'\n" ..
    "    z         r2        1\n" ..
    "    z         r4        1\n" ..
    "    w         Obj       3\n" ..
    "    w         r4        0.10000000000000001\n" ..
    "    MARK0001  'MARKER'                 'INTEND'\n" ..
    "    v         Obj       1\n" ..
    "    v         r3        1\n" ..
    "    u         Obj       1\n" ..
    "    u         r2        0.001\n" ..
    "    t         r1        1\n" ..
    "    s         Obj       0.10000000000000001\n" ..
    "    s         r5        1\n" ..
    "    MARK0002  'MARKER'                 'INTORG'\n" ..
    "    r         r4        -1\n" ..
    "    q         Obj       2\n" ..
    "    q         r3        0.33333333333333331\n" ..
    "    p         Obj       0\n" ..
    "    o         Obj       0\n" ..
    "    MARK0003  'MARKER'                 'INTEND'\n" ..
    "RHS\n" ..
    "    RHS_V     Obj       -1.5\n" ..
    "    RHS_V     r1        4\n" ..
    "    RHS_V     r2        10\n" ..
    "    RHS_V     r3        1.5\n" ..
    "    RHS_V     r4        6.25\n" ..
    "RANGES\n" ..
    "    RANGE     r4        8.25\n" ..
    "BOUNDS\n" ..
    " FR BOUND     y       \n" ..
    " BV BOUND     z       \n" ..
    " LI BOUND     w         2\n" ..
    " UI BOUND     w         10\n" ..
    " LO BOUND     v         1\n" ..
    " SC BOUND     v         5\n" ..
    " LO BOUND     u         2\n" ..
    " SI BOUND     u         8\n" ..
    " FX BOUND     t         3\n" ..
    " MI BOUND     s       \n" ..
    " UP BOUND     s         4\n" ..
    " MI BOUND     r       \n" ..
    " UI BOUND     r         7\n" ..
    " LI BOUND     q         0\n" ..
    " UP BOUND     p         6\n" ..
    " FR BOUND     o       \n" ..
    "QUADOBJ\n" ..
    "    x         x         -2\n" ..
    "    x         y         0.5\n" ..
    "    y         y         -1\n" ..
    "ENDATA\n"

local written_lp =
    "\\ File written by HiGHS .lp file handler\n" ..
    "max\n" ..
    " obj: +1 x -2.5 y +3 w +1 v +1 u +0.10000000000000001 s +2 q + [ -2 x * x +1 x * y -1 y * y  ]/2  +1.5\n" ..
    "st\n" ..
    " r1: +1 x +1 y +1 t = +4\n" ..
    " r2: +2 x +1 z +0.001 u <= +10\n" ..
    " r3: -1 y +1 v +0.33333333333333331 q >= +1.5\n" ..
    " r4lo: +1 z +0.10000000000000001 w -1 r >= -2\n" ..
    " r4up: +1 z +0.10000000000000001 w -1 r <= +6.25\n" ..
    "bounds\n" ..
    " y free\n" ..
    " z <= 1\n" ..
    " 2 <= w <= 10\n" ..
    " 1 <= v <= 5\n" ..
    " 2 <= u <= 8\n" ..
    " t = 3\n" ..
    " -inf <= s <= 4\n" ..
    " -inf <= r <= 7\n" ..
    " p <= 6\n" ..
    " o free\n" ..
    "bin\n" ..
    " z\n" ..
    "gen\n" ..
    " w\n" ..
    " u\n" ..
    " r\n" ..
    " q\n" ..
    " o\n" ..
    "semi\n" ..
    " v\n" ..
    " u\n" ..
    "end\n"

TEST_CASE("package2: the text of a written MPS file", "[package2]", function()
    local model = writtenModel()
    local status, text, log = writeText(model, "mps")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(text == written_mps, text)
    REQUIRE(log == "Model has 2 zero columns with no costs: 2 have finite upper bounds or nonzero lower " ..
        "bounds and are written in MPS file\n", log)
    -- the names are short, so fixed format is the same text
    status, text = writeText(model, "mps", false)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(text == written_mps)

    -- to a file
    local path = "tests/tmp/package2-written.mps"
    local options = newOptions()
    REQUIRE(H.FilereaderMps.new():writeModelToFile(options, path, model) == HighsStatus.kOk)
    REQUIRE(fileText(path) == written_mps)
    REQUIRE(H.writeModelAsMps(options, path, model, true) == HighsStatus.kOk)
    REQUIRE(fileText(path) == written_mps)

    -- and read again: the free row r5 goes, as HiGHS drops free rows by default
    local code, model2 = read(path)
    os.remove(path)
    REQUIRE(code == FilereaderRetcode.kOk)
    local lp, lp2 = model.lp_, model2.lp_
    REQUIRE(lp2.num_col_ == 12)
    REQUIRE(lp2.num_row_ == 4)
    REQUIRE(lp2.sense_ == ObjSense.kMaximize)
    REQUIRE(lp2.offset_ == 1.5)
    REQUIRE(lp2.objective_name_ == "Obj")
    REQUIRE(vecEqual(lp2.col_names_, lp.col_names_))
    REQUIRE(vecEqual(lp2.row_names_, vec("r1", "r2", "r3", "r4")))
    REQUIRE(vecEqual(lp2.col_cost_, lp.col_cost_))
    REQUIRE(vecEqual(lp2.col_lower_, lp.col_lower_))
    REQUIRE(vecEqual(lp2.col_upper_, lp.col_upper_))
    -- p, a continuous column without a cost or an entry, is written before the marker that ends
    -- the integer columns r and q (HiGHS writes such a column without looking at its type), and
    -- comes back as an integer column
    local I, C, SC, SI = HighsVarType.kInteger, HighsVarType.kContinuous, HighsVarType.kSemiContinuous,
        HighsVarType.kSemiInteger
    REQUIRE(lp.integrality_[10] == C)
    REQUIRE(vecEqual(lp2.integrality_, vec(C, C, I, I, SC, SI, C, C, I, I, I, I)))
    REQUIRE(vecEqual(lp2.row_lower_, vec(4, -inf, 1.5, -2)))
    REQUIRE(vecEqual(lp2.row_upper_, vec(4, 10, inf, 6.25)))
    REQUIRE(vecEqual(lp2.a_matrix_.start_, vec(0, 2, 4, 6, 7, 8, 9, 10, 10, 11, 12, 12, 12)))
    REQUIRE(vecEqual(lp2.a_matrix_.index_, vec(0, 1, 0, 2, 1, 3, 3, 2, 1, 0, 3, 2)))
    REQUIRE(vecEqual(lp2.a_matrix_.value_, vec(1, 2, 1, -1, 1, 1, 0.1, 1, 1e-3, 1, -1, 1 / 3)))
    REQUIRE(sameEntries(lowerTriangle(model2.hessian_), lowerTriangle(model.hessian_)))

    -- with the free rows kept (keep_n_rows = kKeepNRowsKeepRows is for the fixed format reader only)
    -- names longer than 8 characters: fixed format is not possible, with a warning
    model.lp_.col_names_[0] = "a_long_name"
    status, text, log = writeText(model, "mps", false)
    REQUIRE(status == HighsStatus.kWarning)
    REQUIRE(log:find("WARNING: Maximum name length is 11 so using free format rather than fixed format\n", 1, true) == 1,
        log)
    REQUIRE(text:find("\n    a_long_name  Obj       1\n", 1, true) ~= nil)
    REQUIRE(H.writeMps(options.log_options, path, "", 5, 12, 0, ObjSense.kMinimize, 0, lp.col_cost_, lp.col_lower_,
        lp.col_upper_, lp.row_lower_, lp.row_upper_, lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_,
        vec(0), vec(), vec(), lp.integrality_, "Obj", lp.col_names_, lp.row_names_, false) == HighsStatus.kError)
    os.remove(path)

    -- names are needed
    H.vecClear(model.lp_.row_names_)
    REQUIRE(writeText(model, "mps") == HighsStatus.kError)
    model.lp_.row_names_ = vec("r1", "r 2", "r3", "r4", "r5")
    REQUIRE(writeText(model, "mps") == HighsStatus.kError)
end)

TEST_CASE("package2: the text of a written LP file", "[package2]", function()
    local model = writtenModel()
    local status, text, log = writeText(model, "lp")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(text == written_lp, text)
    REQUIRE(log == "")

    local path = "tests/tmp/package2-written.lp"
    local options = newOptions()
    REQUIRE(H.FilereaderLp.new():writeModelToFile(options, path, model) == HighsStatus.kOk)
    REQUIRE(fileText(path) == written_lp)

    -- and read again: the columns in the order they are met, the free row r5 not written, the
    -- boxed row r4 as two rows
    local code, model2, log2 = read(path)
    os.remove(path)
    REQUIRE(code == FilereaderRetcode.kOk, log2)
    local lp2 = model2.lp_
    local I, C, SC, SI = HighsVarType.kInteger, HighsVarType.kContinuous, HighsVarType.kSemiContinuous,
        HighsVarType.kSemiInteger
    REQUIRE(lp2.sense_ == ObjSense.kMaximize)
    REQUIRE(lp2.offset_ == 1.5)
    REQUIRE(lp2.objective_name_ == "obj")
    REQUIRE(vecEqual(lp2.col_names_, vec("x", "y", "w", "v", "u", "s", "q", "t", "z", "r", "p", "o")))
    REQUIRE(vecEqual(lp2.col_cost_, vec(1, -2.5, 3, 1, 1, 0.1, 2, 0, 0, 0, 0, 0)))
    REQUIRE(vecEqual(lp2.col_lower_, vec(0, -inf, 2, 1, 2, -inf, 0, 3, 0, -inf, 0, -inf)))
    REQUIRE(vecEqual(lp2.col_upper_, vec(inf, inf, 10, 5, 8, 4, inf, 3, 1, 7, 6, inf)))
    REQUIRE(vecEqual(lp2.integrality_, vec(C, C, I, SC, SI, C, I, C, I, I, C, I)))
    REQUIRE(vecEqual(lp2.row_names_, vec("r1", "r2", "r3", "r4lo", "r4up")))
    REQUIRE(vecEqual(lp2.row_lower_, vec(4, -inf, 1.5, -2, -inf)))
    REQUIRE(vecEqual(lp2.row_upper_, vec(4, 10, inf, inf, 6.25)))
    REQUIRE(lp2.a_matrix_:numNz() == 15)
    REQUIRE(value(lp2.a_matrix_, 0, 0) == 1)
    REQUIRE(value(lp2.a_matrix_, 1, 0) == 2)
    REQUIRE(value(lp2.a_matrix_, 2, 6) == 1 / 3)
    REQUIRE(value(lp2.a_matrix_, 3, 2) == 0.1)
    REQUIRE(value(lp2.a_matrix_, 4, 2) == 0.1)
    REQUIRE(value(lp2.a_matrix_, 4, 9) == -1)
    REQUIRE(value(lp2.a_matrix_, 1, 4) == 1e-3)
    REQUIRE(sameEntries(lowerTriangle(model2.hessian_), { ["0,0"] = -2, ["1,0"] = 0.5, ["1,1"] = -1 }))

    -- names are needed
    H.vecClear(model.lp_.col_names_)
    REQUIRE(writeText(model, "lp") == HighsStatus.kError)
end)

TEST_CASE("package2: long lines of a written LP file", "[package2]", function()
    -- a line of the LP writer is broken before a token that would take it to 560 characters
    local model = H.HighsModel.new()
    local lp = model.lp_
    local num_col = 200
    lp.num_col_ = num_col
    lp.num_row_ = 1
    lp.a_matrix_.num_col_ = num_col
    lp.a_matrix_.num_row_ = 1
    lp.row_names_ = vec("row")
    lp.row_lower_ = vec(1)
    lp.row_upper_ = vec(inf)
    H.vecClear(lp.a_matrix_.start_)
    for iCol = 0, num_col - 1 do
        H.vecPush(lp.col_names_, ("column%03d"):format(iCol))
        H.vecPush(lp.col_cost_, iCol + 1)
        H.vecPush(lp.col_lower_, 0)
        H.vecPush(lp.col_upper_, inf)
        H.vecPush(lp.a_matrix_.start_, iCol)
        H.vecPush(lp.a_matrix_.index_, 0)
        H.vecPush(lp.a_matrix_.value_, 1)
    end
    H.vecPush(lp.a_matrix_.start_, num_col)
    local status, text = writeText(model, "lp")
    REQUIRE(status == HighsStatus.kOk)
    local longest, lines = 0, 0
    for line in text:gmatch("([^\n]*)\n") do
        longest = math.max(longest, #line)
        lines = lines + 1
    end
    REQUIRE(longest < 560)
    REQUIRE(longest > 540)
    local code, model2 = readText(text, "lp")
    REQUIRE(code == FilereaderRetcode.kOk)
    model2.lp_.model_name_ = lp.model_name_
    lp.objective_name_ = "obj"
    REQUIRE(model2.lp_ == lp)
end)

-- A model as Highs::writeModel hands it to the writers: the Hessian as its lower triangle.
local function forWriting(model)
    local hessian = model.hessian_
    if hessian.dim_ == 0 or hessian.format_ == HessianFormat.kTriangular then return model end
    local entries = lowerTriangle(hessian)
    local start, index, values = vec(0), vec(), vec()
    for col = 0, hessian.dim_ - 1 do
        for row = col, hessian.dim_ - 1 do
            local v = entries[row .. "," .. col]
            if v or row == col then
                H.vecPush(index, row)
                H.vecPush(values, v or 0)
            end
        end
        H.vecPush(start, index.n)
    end
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_, hessian.index_, hessian.value_ = start, index, values
    return model
end

TEST_CASE("package2: MPS round trip", "[package2]", function()
    -- Written and read again, the model is the same, to the last bit (%.17g), but for the lower
    -- bound of a row with a range: the file has the upper bound and the range, upper - lower, and
    -- upper - (upper - lower) need not be lower again (small_mip: 5 - (5 - 1.8) is 1.7999999999999998).
    --
    -- (Not primal1.mps: it has columns that are only in the quadratic objective, which HiGHS's
    -- writer leaves out of the COLUMNS section, so they come back as the last columns. The port
    -- writes the same file as HiGHS.)
    local num_exact = 0
    for _, name in ipairs({ "afiro.mps", "avgas.mps", "adlittle.mps", "small_mip.mps", "flugpl.mps", "rgn.mps",
        "lseu.mps", "e226.mps", "egout.mps", "bell5.mps", "gt2.mps", "semi-continuous.mps", "semi-integer.mps",
        "israel.mps", "25fv47.mps", "dcmulti.mps", "issue-3451.mps", "qjh.mps", "atwood0.mps", "2821.mps",
        "issue-2585.lp", "issue-2388.lp", "issue-3478.lp", "semi-continuous.lp", "qjh.lp", "large-int-bounds.lp",
        "3512-feasible.lp", "2122.lp" }) do
        local code, model = read("tests/instances/" .. name)
        REQUIRE(code == FilereaderRetcode.kOk, name)
        if model.lp_.objective_name_ == "" then model.lp_.objective_name_ = "Obj" end
        forWriting(model)
        for _, free in ipairs({ true, false }) do
            local status, text = writeText(model, "mps", free)
            REQUIRE(status == HighsStatus.kOk or (not free and status == HighsStatus.kWarning), name)
            local code2, model2, log2 = readText(text, "mps")
            if name == "large-int-bounds.lp" then
                -- Bounds of 4.41e18 on integer columns do not fit a HighsInt, and HiGHS, looking
                -- for a fractional part, finds one: five warnings, as highspy gives for this file
                REQUIRE(code2 == FilereaderRetcode.kWarning, name)
                REQUIRE(select(2, log2:gsub("is 4.41e%+18: not integer", "")) == 5, log2)
            else
                REQUIRE(code2 == FilereaderRetcode.kOk, name .. "\n" .. log2)
            end
            local lp, lp2 = model.lp_, model2.lp_
            local exact = vecEqual(lp2.row_lower_, lp.row_lower_)
            if not exact then
                REQUIRE(lp2.row_lower_.n == lp.row_lower_.n, name)
                for iRow = 0, lp.num_row_ - 1 do
                    local lower, lower2 = lp.row_lower_[iRow], lp2.row_lower_[iRow]
                    if lower2 ~= lower then
                        REQUIRE(lower > -inf and lp.row_upper_[iRow] < inf and lower ~= lp.row_upper_[iRow], name)
                        REQUIRE(lower2 == lp.row_upper_[iRow] - (lp.row_upper_[iRow] - lower), name)
                        REQUIRE(math.abs(lower2 - lower) <= 1e-12 * math.max(1, math.abs(lower)), name)
                    end
                end
                lp2.row_lower_ = H.vecCopy(lp.row_lower_)
            end
            REQUIRE(lp2 == lp, name)
            REQUIRE(lp2:equalButForNames(lp), name)
            REQUIRE(sameEntries(lowerTriangle(model2.hessian_), lowerTriangle(model.hessian_)), name)
            if exact then
                num_exact = num_exact + 1
                -- and written again, the text is the same
                local status3, text3 = writeText(forWriting(model2), "mps", free)
                REQUIRE(status3 == status, name)
                REQUIRE(text3 == text, name)
            end
        end
    end
    REQUIRE(num_exact >= 40)
end)

TEST_CASE("package2: MPS round trip through the fixed format reader", "[package2]", function()
    -- The writer's layout is that of fixed format when the names are short. A value of more than
    -- 15 characters reaches into the field of a second entry, and the fixed format reader takes
    -- the LI and UI bounds of integer columns for MI bounds, so only models with short numbers and
    -- without such bounds come back the same.
    for _, name in ipairs({ "avgas.mps", "lseu.mps", "p0548.mps", "p01.mps", "issue-2095.mps", "issue-3166.mps" }) do
        local code, model = read("tests/instances/" .. name)
        REQUIRE(code == FilereaderRetcode.kOk, name)
        local status, text = writeText(model, "mps", false)
        REQUIRE(status == HighsStatus.kOk, name)
        local code2, model2, log2 = readText(text, "mps", false)
        REQUIRE(code2 == FilereaderRetcode.kOk, name .. "\n" .. log2)
        REQUIRE(model2.lp_ == model.lp_, name)
    end
end)

-- Compares a model with what the LP reader makes of its LP file: the columns by name (the reader
-- numbers them as it meets them), a boxed row as the two rows it was written as, a free row gone.
local function sameAsLp(lp, lp2, name)
    local col2 = {}
    for iCol = 0, lp2.num_col_ - 1 do col2[lp2.col_names_[iCol]] = iCol end
    local row2 = {}
    for iRow = 0, lp2.num_row_ - 1 do row2[lp2.row_names_[iRow]] = iRow end
    local entries2 = matrixEntries(lp2.a_matrix_)
    local entries = matrixEntries(lp.a_matrix_)
    local has_entry = {}
    for key in pairs(entries) do has_entry[tonumber(key:match(",(%d+)$"))] = true end
    local function integrality(a, iCol) return a.integrality_.n > 0 and a.integrality_[iCol] or HighsVarType.kContinuous end
    REQUIRE(lp2.sense_ == lp.sense_, name)
    REQUIRE(lp2.offset_ == lp.offset_, name)
    local num_col2 = 0
    for iCol = 0, lp.num_col_ - 1 do
        local j = col2[lp.col_names_[iCol]]
        if j == nil then
            -- a column that the file does not mention: nothing to say about it
            REQUIRE(lp.col_cost_[iCol] == 0 and not has_entry[iCol] and lp.col_lower_[iCol] == 0 and
                lp.col_upper_[iCol] == inf and integrality(lp, iCol) == HighsVarType.kContinuous,
                name .. ": column " .. lp.col_names_[iCol] .. " is missing")
        else
            num_col2 = num_col2 + 1
            REQUIRE(lp2.col_cost_[j] == lp.col_cost_[iCol], name .. ": cost of " .. lp.col_names_[iCol])
            REQUIRE(lp2.col_lower_[j] == lp.col_lower_[iCol], name .. ": lower bound of " .. lp.col_names_[iCol])
            REQUIRE(lp2.col_upper_[j] == lp.col_upper_[iCol], name .. ": upper bound of " .. lp.col_names_[iCol])
            REQUIRE(integrality(lp2, j) == integrality(lp, iCol), name .. ": type of " .. lp.col_names_[iCol])
        end
    end
    REQUIRE(num_col2 == lp2.num_col_, name)
    local num_row2, num_nz2 = 0, 0
    local function sameRow(iRow, row_name, lower, upper)
        local i = row2[row_name]
        REQUIRE(i ~= nil, name .. ": row " .. row_name .. " is missing")
        REQUIRE(lp2.row_lower_[i] == lower, name .. ": lower bound of " .. row_name)
        REQUIRE(lp2.row_upper_[i] == upper, name .. ": upper bound of " .. row_name)
        num_row2 = num_row2 + 1
        for iCol = 0, lp.num_col_ - 1 do
            local v = entries[iRow .. "," .. iCol]
            if v ~= nil then
                REQUIRE(entries2[i .. "," .. col2[lp.col_names_[iCol]]] == v,
                    name .. ": entry of " .. row_name .. " and " .. lp.col_names_[iCol])
                num_nz2 = num_nz2 + 1
            end
        end
    end
    for iRow = 0, lp.num_row_ - 1 do
        local lower, upper = lp.row_lower_[iRow], lp.row_upper_[iRow]
        local row_name = lp.row_names_[iRow]
        if lower == upper then
            sameRow(iRow, row_name, lower, upper)
        elseif lower > -inf and upper < inf then
            sameRow(iRow, row_name .. "lo", lower, inf)
            sameRow(iRow, row_name .. "up", -inf, upper)
        elseif lower > -inf then
            sameRow(iRow, row_name, lower, inf)
        elseif upper < inf then
            sameRow(iRow, row_name, -inf, upper)
        end
    end
    REQUIRE(num_row2 == lp2.num_row_, name)
    REQUIRE(num_nz2 == lp2.a_matrix_:numNz(), name)
end

TEST_CASE("package2: LP round trip", "[package2]", function()
    for _, name in ipairs({ "afiro.mps", "avgas.mps", "adlittle.mps", "small_mip.mps", "flugpl.mps", "rgn.mps",
        "lseu.mps", "egout.mps", "bell5.mps", "gt2.mps", "semi-continuous.mps", "semi-integer.mps", "israel.mps",
        "e226.mps", "dcmulti.mps", "smalllp.mps", "issue-2585.lp", "issue-2388.lp", "issue-3478.lp",
        "semi-integer.lp", "3512-feasible.lp" }) do
        local code, model = read("tests/instances/" .. name)
        REQUIRE(code == FilereaderRetcode.kOk, name)
        local status, text, log = writeText(model, "lp")
        REQUIRE(status == HighsStatus.kOk, name)
        REQUIRE(log == "", name)
        REQUIRE(text:sub(1, 41) == "\\ File written by HiGHS .lp file handler\n", name)
        REQUIRE(text:sub(-4) == "end\n", name)
        local code2, model2, log2 = readText(text, "lp")
        REQUIRE(code2 == FilereaderRetcode.kOk, name .. "\n" .. log2)
        sameAsLp(model.lp_, model2.lp_, name)
        REQUIRE(not model2:isQp(), name)
    end
    -- QPs: the quadratic part of the objective
    -- (primal1.mps has names like C------1, which an LP file cannot have: Highs::writeModel gives
    -- such a model other names before it is written, in package 5)
    for _, name in ipairs({ "qjh.mps", "qjh.lp", "qjh_uncon.lp", "qptestnw.lp", "2821.mps", "atwood0.mps" }) do
        local code, model = read("tests/instances/" .. name)
        REQUIRE(code == FilereaderRetcode.kOk, name)
        forWriting(model)
        local status, text = writeText(model, "lp")
        REQUIRE(status == HighsStatus.kOk, name)
        local code2, model2, log2 = readText(text, "lp")
        REQUIRE(code2 == FilereaderRetcode.kOk, name .. "\n" .. log2)
        sameAsLp(model.lp_, model2.lp_, name)
        -- by the names of the columns, since the LP reader numbers them as it meets them
        local function named(m)
            local entries = {}
            for key, v in pairs((lowerTriangle(m.hessian_))) do
                local i, j = key:match("^(%d+),(%d+)$")
                local a, b = m.lp_.col_names_[tonumber(i)], m.lp_.col_names_[tonumber(j)]
                if a > b then a, b = b, a end
                entries[a .. "*" .. b] = v
            end
            return entries
        end
        local ok, key = sameEntries(named(model), named(model2))
        REQUIRE(ok, name .. ": " .. tostring(key))
    end
end)

TEST_CASE("package2: TestFilereader, the cases of reading and writing", "[package2]", function()
    -- "filereader-free-format-parser-lp" and "filereader-read-mps-lp": adlittle
    local code, model = read("tests/instances/adlittle.mps")
    REQUIRE(code == FilereaderRetcode.kOk)
    local code_fixed, model_fixed = read("tests/instances/adlittle.mps", false)
    REQUIRE(code_fixed == FilereaderRetcode.kOk)
    REQUIRE(model.lp_ == model_fixed.lp_)
    local path = "tests/tmp/package2-filereader-read-mps-lp.lp"
    local options = newOptions()
    REQUIRE(H.Filereader.getFilereader(options.log_options, path):writeModelToFile(options, path, model.lp_ and model) ==
        HighsStatus.kOk)
    local code_lp, model_lp = read(path)
    os.remove(path)
    REQUIRE(code_lp == FilereaderRetcode.kOk)
    sameAsLp(model.lp_, model_lp.lp_, "adlittle")

    -- "read-highs-lp-file0": row names that are numbers
    do
        local lp = H.HighsLp.new()
        lp.num_col_ = 1
        lp.num_row_ = 3
        lp.col_cost_ = vec(8)
        lp.col_lower_ = vec(0)
        lp.col_upper_ = vec(inf)
        lp.row_lower_ = vec(-21, 31, 43)
        lp.row_upper_ = vec(inf, inf, inf)
        lp.a_matrix_.start_ = vec(0, 3)
        lp.a_matrix_.index_ = vec(0, 1, 2)
        lp.a_matrix_.value_ = vec(2, -3, 7)
        lp.col_names_ = vec("col")
        lp.row_names_ = vec("row", "55", "9.9")
        lp:setMatrixDimensions()
        local model0 = H.HighsModel.new()
        model0.lp_ = lp
        local status, text0 = writeText(model0, "lp")
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(text0 ==
            "\\ File written by HiGHS .lp file handler\n" ..
            "min\n" ..
            " obj: +8 col \n" ..
            "st\n" ..
            " row: +2 col >= -21\n" ..
            " 55: -3 col >= +31\n" ..
            " 9.9: +7 col >= +43\n" ..
            "bounds\n" ..
            "end\n", text0)
        local code1, model1 = readText(text0, "lp")
        REQUIRE(code1 == FilereaderRetcode.kOk)
        REQUIRE(vecEqual(model1.lp_.row_names_, vec("row", "55", "9.9")))
        local status1, text1 = writeText(model1, "lp")
        REQUIRE(status1 == HighsStatus.kOk)
        REQUIRE(text1 == text0)
    end

    -- "lp-duplicate-variable"
    do
        local code, model, log = readText("Minimize\n obj: 2 x + y + z\nSubject To\nr0: 2 x + y - x + 0 z >= " ..
            "2\nr1: y + x - y >= 1\nEnd\n", "lp")
        REQUIRE(code == FilereaderRetcode.kWarning)
        REQUIRE(vecEqual(model.lp_.col_cost_, vec(2, 1, 1)))
        -- the repeated variables are summed, and the zeros that come of it are not stored
        REQUIRE(vecEqual(model.lp_.a_matrix_.start_, vec(0, 2, 3, 3)))
        REQUIRE(vecEqual(model.lp_.a_matrix_.index_, vec(0, 1, 0)))
        REQUIRE(vecEqual(model.lp_.a_matrix_.value_, vec(1, 1, 1)))
        REQUIRE(select(2, log:gsub("appears more than once in this constraint", "")) == 2)
    end

    -- "lp-file-format-corrupt-files"
    do
        local bad_models = {
            -- Terms after the first in an expression must be separated by a sign
            "min\n obj: x y\nst\n c: x + y >= 1\nend\n",
            "min\n obj: x + y\nst\n c: x + y >= 1 + 1\nend\n",
            "min\n obj: x + y\nst\n c: x y >= 1\nend\n",
            "min\n obj: 2 3 x\nst\n c: x >= 1\nend\n",
            "min\n obj: x 3\nst\n c: x >= 1\nend\n",
            "min\n obj: x [ x^2 ] / 2\nst\n c: x >= 1\nend\n",
            "min\n obj: x + [ x^2 y^2 ] / 2\nst\n c: x + y >= 1\nend\n",
            "min\n obj: x + [ x^2 2 x * y ] / 2\nst\n c: x + y >= 1\nend\n",
            -- Tokens before the first section keyword
            "x + y\nmin\n obj: x + y\nst\n c: x + y >= 1\nend\n",
            "comment\nmin\nend",
        }
        for _, text in ipairs(bad_models) do
            REQUIRE(readText(text, "lp") == FilereaderRetcode.kParserError, text)
        end
        local good_models = {
            "min\n obj: x + y\nst\n c: x + y >= 1\nend\n",
            "min\n obj: - x - 2 y + 3\nst\n c: x\n + y >= 1\nend\n",
            "min\n obj: 2 + 3 x\nst\n c: x >= 1\nend\n",
            "min\n obj: x + [ x^2 + 2 x * y + y^2 ] / 2\nst\n c: x + y >= 1\nend\n",
            "min\n obj: [ x^2 ] / 2 + x\nst\n c: x >= 1\n x + y >= 2\nend\n",
            "\\ comment\nmin\n obj: x + y\nst\n c: x + y >= 1\nend\n",
            "\\ comment",
        }
        for _, text in ipairs(good_models) do
            REQUIRE(readText(text, "lp") == FilereaderRetcode.kOk, text)
        end
    end

    -- "write-semicontinuous-variable" and "write-semiinteger-variable"
    for _, semi in ipairs({ HighsVarType.kSemiContinuous, HighsVarType.kSemiInteger }) do
        local model1 = H.HighsModel.new()
        local lp = model1.lp_
        lp.num_col_ = 1
        lp.num_row_ = 0
        lp.col_cost_ = vec(1)
        lp.col_lower_ = vec(3)
        lp.col_upper_ = vec(5)
        lp.integrality_ = vec(semi)
        lp.col_names_ = vec("x")
        lp:setMatrixDimensions()
        lp.a_matrix_.start_ = vec(0, 0)
        for _, extension in ipairs({ "lp", "mps" }) do
            local status, text = writeText(model1, extension)
            REQUIRE(status == HighsStatus.kOk)
            local code2, model2 = readText(text, extension)
            REQUIRE(code2 == FilereaderRetcode.kOk)
            REQUIRE(model2.lp_.col_lower_[0] == 3)
            REQUIRE(model2.lp_.col_upper_[0] == 5)
            REQUIRE(model2.lp_.integrality_[0] == semi)
        end
    end

    -- "issue-3457": a fixed integer column, and no rows
    do
        local model1 = H.HighsModel.new()
        local lp = model1.lp_
        lp.num_col_ = 1
        lp.num_row_ = 0
        lp.col_cost_ = vec(1)
        lp.col_lower_ = vec(2)
        lp.col_upper_ = vec(2)
        lp.col_names_ = vec("x")
        lp.integrality_ = vec(HighsVarType.kInteger)
        lp:setMatrixDimensions()
        lp.a_matrix_.start_ = vec(0, 0)
        local status, text, log = writeText(model1, "lp")
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(log == "")
        REQUIRE(text ==
            "\\ File written by HiGHS .lp file handler\n" ..
            "min\n" ..
            " obj: +1 x \n" ..
            "st\n" ..
            "bounds\n" ..
            " x = 2\n" ..
            "bin\n" ..
            "gen\n" ..
            " x\n" ..
            "semi\n" ..
            "end\n", text)
    end

    -- "write-MI-bound-model": an integer column without a lower bound must be written with an MI bound
    do
        local model1 = H.HighsModel.new()
        local lp = model1.lp_
        lp.num_col_ = 1
        lp.num_row_ = 1
        lp.col_cost_ = vec(1)
        lp.col_lower_ = vec(-inf)
        lp.col_upper_ = vec(1)
        lp.integrality_ = vec(HighsVarType.kInteger)
        lp.col_names_ = vec("x")
        lp.row_names_ = vec("r")
        lp.row_lower_ = vec(-10)
        lp.row_upper_ = vec(inf)
        lp:setMatrixDimensions()
        lp.a_matrix_.start_ = vec(0, 1)
        lp.a_matrix_.index_ = vec(0)
        lp.a_matrix_.value_ = vec(1)
        local status, text = writeText(model1, "mps")
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(text:find("\n MI BOUND     x       \n UI BOUND     x         1\n", 1, true) ~= nil, text)
        local code2, model2 = readText(text, "mps")
        REQUIRE(code2 == FilereaderRetcode.kOk)
        REQUIRE(model2.lp_.col_lower_[0] == -inf)
        REQUIRE(model2.lp_.col_upper_[0] == 1)
        REQUIRE(model2.lp_.integrality_[0] == HighsVarType.kInteger)
    end
    -- the cases of TestFilereader that solve, change the model or need Highs::writeLocalModel (names
    -- made up or put right, the checks of the model) wait for the Highs class: package 5
end)

--------------------------------------------------------------------------
-- LP format: the cases of TestLpFileFormat
--------------------------------------------------------------------------
TEST_CASE("package2: LP reader: the Hessian", "[package2]", function()
    -- TestLpFileFormat "lp-file-format-hessian", for what the reader gives: the whole symmetric
    -- matrix, by columns. (Highs::passModel then keeps the lower triangle.)
    --
    -- With "/ 2" the bracketed terms are 0.5 x'Qx, and without it they are
    -- x'Qx. The terms in w cancel, so they are not in the Hessian
    local code, model = readText(
        "min\n" ..
        " obj: x + [ 2 x ^ 2 + 4 x * y - y * x + 3 y ^ 2 ] / 2\n" ..
        " + [ z * z ] - [ w ^ 2 ] + [ w ^ 2 + 2 * w * x - 2 x * w ]\n" ..
        "end\n", "lp")
    REQUIRE(code == FilereaderRetcode.kOk)
    local hessian = model.hessian_
    REQUIRE(hessian.dim_ == 4)
    REQUIRE(hessian.format_ == HessianFormat.kSquare)
    REQUIRE(vecEqual(hessian.start_, vec(0, 2, 4, 5, 5)))
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 0, 1, 2)))
    REQUIRE(vecEqual(hessian.value_, vec(2, 1.5, 1.5, 3, 2)))
    REQUIRE(vecEqual(model.lp_.col_cost_, vec(1, 0, 0, 0)))
    REQUIRE(model:isQp())

    -- When all of the quadratic terms cancel, there is no Hessian
    code, model = readText("min\n obj: x + [ x ^ 2 - x * x ] / 2\nend\n", "lp")
    REQUIRE(code == FilereaderRetcode.kOk)
    REQUIRE(not model:isQp())
    REQUIRE(vecEqual(model.hessian_.start_, vec(0)))

    -- Brackets can be empty
    code, model = readText("min\n obj: x + [ ] / 2\nend\n", "lp")
    REQUIRE(code == FilereaderRetcode.kOk)
    REQUIRE(not model:isQp())
end)

-- A stand-in for the `Highs` class (package 5), for the cases of TestLpFileFormat.lua: what those
-- cases call, with readModel made of the lines of Highs::readModel up to passModel. The model is
-- kept as the reader gives it.
local Standin = {}
Standin.__index = Standin

function Standin.new()
    local log_options = H.HighsLogOptions.new()
    log_options.output_flag = true
    log_options.log_to_console = true
    log_options.log_dev_level = 0
    return setmetatable({
        options_ = { mps_parser_type_free = true, time_limit = kHighsInf, keep_n_rows = -1, log_options = log_options },
        model_ = H.HighsModel.new(),
    }, Standin)
end

function Standin:setOptionValue(name, option_value)
    self.options_[name] = option_value
    if name == "output_flag" or name == "log_to_console" then self.options_.log_options[name] = option_value end
    return HighsStatus.kOk
end

function Standin:setCallback(user_callback, user_callback_data)
    self.user_callback_, self.user_callback_data_ = user_callback, user_callback_data
    return HighsStatus.kOk
end

function Standin:startCallback(callback_type)
    local user_callback = self.user_callback_
    self.options_.log_options.user_log_callback = function(type, message, data)
        user_callback(H.kCallbackLogging, message, { log_type = type }, nil, data)
    end
    self.options_.log_options.user_log_callback_data = self.user_callback_data_
    return HighsStatus.kOk
end

function Standin:stopCallback(callback_type)
    self.options_.log_options.user_log_callback = nil
    return HighsStatus.kOk
end

function Standin:readModel(filename)
    local options_ = self.options_
    local return_status = HighsStatus.kOk
    local reader = H.Filereader.getFilereader(options_.log_options, filename)
    if reader == nil then
        H.highsLogUser(options_.log_options, H.HighsLogType.kError, "Model file %s not supported\n", filename)
        return HighsStatus.kError
    end
    local model = H.HighsModel.new()
    local call_code = reader:readModelFromFile(options_, filename, model)
    if call_code ~= FilereaderRetcode.kOk then
        H.interpretFilereaderRetcode(options_.log_options, filename, call_code)
        local call_status = call_code == FilereaderRetcode.kWarning and HighsStatus.kWarning or HighsStatus.kError
        return_status = H.interpretCallStatus(options_.log_options, call_status, return_status, "readModelFromFile")
        if return_status == HighsStatus.kError then return return_status end
    end
    model.lp_.model_name_ = H.extractModelName(filename)
    -- passModel(std::move(model)): the references that getLp and getModel gave stay good
    model.lp_:setMatrixDimensions()
    self.model_.lp_:assign(model.lp_)
    self.model_.hessian_:assign(model.hessian_)
    return return_status
end

function Standin:getLp() return self.model_.lp_ end

function Standin:getModel() return self.model_ end

do
    -- These cases need more of the Highs class than the stand-in has
    local not_with_standin = {
        ["lp-file-format-hessian"] = "pending: the lower triangle that Highs::passModel makes of the Hessian " ..
            "(package 5); what the reader gives is checked in 'package2: LP reader: the Hessian'",
    }
    local path = "tests/ported/TestLpFileFormat.lua"
    local chunk = assert(loadfile(path))
    local num_case = 0
    local env = setmetatable({}, { __index = _G })
    env.TEST_CASE = function(name, tags, fn)
        num_case = num_case + 1
        TEST_CASE("package2: " .. name .. " (TestLpFileFormat.lua with a stand-in for Highs)", "[package2]", function()
            if not_with_standin[name] then SKIP(not_with_standin[name]) end
            local saved = H.Highs
            H.Highs = Standin
            local ok, problem = pcall(fn)
            H.Highs = saved
            if not ok then error(problem, 0) end
        end)
    end
    setfenv(chunk, env)
    -- The file loads the whole library (the shell of the Highs class with it) and takes `Highs`
    -- from H: so the library first, then the stand-in in its place while the file is loaded
    dofile("tests/load.lua")()
    local saved = H.Highs
    H.Highs = Standin
    local ok, problem = pcall(chunk)
    H.Highs = saved
    if not ok then error(problem, 0) end
    TEST_CASE("package2: every case of TestLpFileFormat.lua is here", "[package2]", function()
        REQUIRE(num_case == 17)
    end)
end
