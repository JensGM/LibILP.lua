# Solve LPs with HiGHS itself (highspy) by the primal simplex and print what it finds as Lua:
# the model status, the objective value and the simplex iteration count. Its output is the table
# `expected` in tests/ported/TestPrimalOracle.lua.
#
# From the addon folder:   tests/.venv/bin/python tests/oracle/oracle_primal.py
#
# The instances are read from tests/instances/; the small LPs of tests/ported/SpecialLps.lua are
# built by that file itself (through luajit) and passed to HiGHS as they are. issue669Lp is left
# out: its matrix has no entries, so HiGHS solves it without the simplex (solveUnconstrainedLp).
import json
import subprocess
import sys

import highspy

INSTANCES = ["afiro", "adlittle", "avgas", "25fv47", "israel", "bandm", "e226", "etamacro", "perold", "qap04",
             "chip", "galenet", "forest6", "box1", "ex72a", "klein1", "refinery", "bgetam", "gams10am", "80bau3b"]
EDGE_WEIGHT_INSTANCES = ["afiro", "adlittle", "avgas", "israel", "bandm", "e226", "etamacro", "galenet", "forest6",
                         "box1", "ex72a"]
SPECIAL = ["issue272Lp", "issue280Lp", "issue282Lp", "issue285Lp", "issue295Lp", "issue306Lp",
           "issue425Lp", "primalDualInfeasible1Lp", "primalDualInfeasible2Lp",
           "primalDualInfeasible3Lp", "scipLpi2Lp", "scipLpi3Lp", "distillationLp", "blendingLp",
           "blendingMaxLp", "ThreeDLp"]

# Lua that builds each special LP and prints it as JSON, one line per LP
DUMP = r"""
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local H = LibILP.highs
local function list(v, n)
    local out = {}
    for i = 0, n - 1 do
        local x = v[i]
        if x == math.huge then out[#out + 1] = '"inf"'
        elseif x == -math.huge then out[#out + 1] = '"-inf"'
        else out[#out + 1] = string.format("%.17g", x) end
    end
    return "[" .. table.concat(out, ",") .. "]"
end
for name in string.gmatch(arg[1], "%S+") do
    local lp = H.HighsLp.new()
    SpecialLps.new()[name](SpecialLps.new(), lp)
    local m = lp.a_matrix_
    print(string.format('{"name":"%s","num_col":%d,"num_row":%d,"cost":%s,"col_lower":%s,"col_upper":%s,' ..
        '"row_lower":%s,"row_upper":%s,"format":%d,"start":%s,"index":%s,"value":%s,"sense":%d,"offset":%.17g}',
        name, lp.num_col_, lp.num_row_, list(lp.col_cost_, lp.num_col_), list(lp.col_lower_, lp.num_col_),
        list(lp.col_upper_, lp.num_col_), list(lp.row_lower_, lp.num_row_), list(lp.row_upper_, lp.num_row_),
        m.format_, list(m.start_, m.start_.n), list(m.index_, m.index_.n), list(m.value_, m.value_.n),
        lp.sense_, lp.offset_))
end
"""


def number(x):
    if x == "inf":
        return highspy.kHighsInf
    if x == "-inf":
        return -highspy.kHighsInf
    return x


def primal_highs():
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("solver", "simplex")
    h.setOptionValue("simplex_strategy", 4)
    return h


def report(name, h):
    status = h.getModelStatus()
    info = h.getInfo()
    print('    %-26s = { status = %d, objective = %.17g, iterations = %d }, -- %s' % (
        '["%s"]' % name, int(status), info.objective_function_value, info.simplex_iteration_count,
        h.modelStatusToString(status)))


print("local expected = {")
for name in INSTANCES:
    h = primal_highs()
    h.readModel("tests/instances/%s.mps" % name)
    h.run()
    report(name, h)
# The other primal edge weights: Dantzig (0) and steepest edge (2); Devex (1) is the default
for strategy, suffix in ((0, "dantzig"), (2, "steepest-edge")):
    for name in EDGE_WEIGHT_INSTANCES:
        h = primal_highs()
        h.setOptionValue("simplex_primal_edge_weight_strategy", strategy)
        h.readModel("tests/instances/%s.mps" % name)
        h.run()
        report("%s-%s" % (name, suffix), h)

dump = subprocess.run(["luajit", "-", " ".join(SPECIAL)], input=DUMP, capture_output=True, text=True, check=True)
for line in dump.stdout.splitlines():
    d = json.loads(line)
    lp = highspy.HighsLp()
    lp.num_col_ = d["num_col"]
    lp.num_row_ = d["num_row"]
    lp.col_cost_ = [number(x) for x in d["cost"]]
    lp.col_lower_ = [number(x) for x in d["col_lower"]]
    lp.col_upper_ = [number(x) for x in d["col_upper"]]
    lp.row_lower_ = [number(x) for x in d["row_lower"]]
    lp.row_upper_ = [number(x) for x in d["row_upper"]]
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise if d["format"] == 2 else highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = [int(x) for x in d["start"]]
    lp.a_matrix_.index_ = [int(x) for x in d["index"]]
    lp.a_matrix_.value_ = d["value"]
    lp.sense_ = highspy.ObjSense.kMaximize if d["sense"] == -1 else highspy.ObjSense.kMinimize
    lp.offset_ = d["offset"]
    h = primal_highs()
    h.passModel(lp)
    h.run()
    report(d["name"], h)
print("}")
