# Not from HiGHS: makes the expected numbers of tests/ported/TestDualOracle.lua.
#
# Solves LPs with the reference solver (highspy 1.16.0) by the serial dual
# simplex, without presolve, and prints for each the model status, the
# objective value and the simplex iteration count as Lua table entries.
#
# The LPs are the instances named below (read by HiGHS from tests/instances/)
# and the small LPs of tests/ported/SpecialLps.lua, which the port's own code
# dumps (run by luajit from the addon folder) and highspy passes as models.
#
#   tests/.venv/bin/python tests/oracle/dual_oracle.py          the table
#   tests/.venv/bin/python tests/oracle/dual_oracle.py afiro    HiGHS's iteration log for one LP
import json, subprocess, sys
import numpy as np
import highspy

INSTANCES = ["afiro", "adlittle", "avgas", "25fv47"]
SPECIAL = ["issue272Lp", "issue280Lp", "issue282Lp", "issue285Lp", "issue295Lp", "issue306Lp",
           "issue425Lp", "primalDualInfeasible1Lp", "primalDualInfeasible2Lp", "primalDualInfeasible3Lp",
           "scipLpi2Lp", "scipLpi3Lp", "distillationLp", "blendingLp", "blendingMaxLp", "ThreeDLp"]

DUMP = r"""
local H = dofile("tests/load.lua")()
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local special = SpecialLps.new()
local function v(x)
  local out = {}
  for i = 0, x.n - 1 do
    local e = x[i]
    out[#out + 1] = e == math.huge and '"inf"' or e == -math.huge and '"-inf"' or string.format("%.17g", e)
  end
  return "[" .. table.concat(out, ",") .. "]"
end
for name in io.read("*a"):gmatch("%S+") do
  local lp = H.HighsLp.new()
  special[name](special, lp)
  local m = lp.a_matrix_
  print(string.format('{"name":"%s","num_col":%d,"num_row":%d,"cost":%s,"col_lower":%s,"col_upper":%s,'
    .. '"row_lower":%s,"row_upper":%s,"start":%s,"index":%s,"value":%s,"rowwise":%s,"sense":%d,"offset":%.17g}',
    name, lp.num_col_, lp.num_row_, v(lp.col_cost_), v(lp.col_lower_), v(lp.col_upper_), v(lp.row_lower_),
    v(lp.row_upper_), v(m.start_), v(m.index_), v(m.value_), tostring(m.format_ == H.MatrixFormat.kRowwise),
    lp.sense_, lp.offset_))
end
"""


def num(x):
    return float(x)  # "inf" and "-inf" are read by float()


def dump_special(names):
    proc = subprocess.run(["luajit", "-e", DUMP], input=" ".join(names), capture_output=True, text=True,
                          check=True)
    return [json.loads(line) for line in proc.stdout.splitlines() if line.startswith("{")]


def make_highs(log):
    h = highspy.Highs()
    h.setOptionValue("output_flag", log)
    if log:
        h.setOptionValue("log_dev_level", 3)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("solver", "simplex")
    h.setOptionValue("simplex_strategy", 1)
    return h


def pass_special(h, d):
    lp = highspy.HighsLp()
    lp.num_col_ = d["num_col"]
    lp.num_row_ = d["num_row"]
    lp.col_cost_ = np.array([num(x) for x in d["cost"]])
    lp.col_lower_ = np.array([num(x) for x in d["col_lower"]])
    lp.col_upper_ = np.array([num(x) for x in d["col_upper"]])
    lp.row_lower_ = np.array([num(x) for x in d["row_lower"]])
    lp.row_upper_ = np.array([num(x) for x in d["row_upper"]])
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise if d["rowwise"] else highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = np.array([int(x) for x in d["start"]], dtype=np.int32)
    lp.a_matrix_.index_ = np.array([int(x) for x in d["index"]], dtype=np.int32)
    lp.a_matrix_.value_ = np.array([num(x) for x in d["value"]])
    lp.sense_ = highspy.ObjSense.kMaximize if d["sense"] == -1 else highspy.ObjSense.kMinimize
    lp.offset_ = d["offset"]
    h.passModel(lp)


def solve(name, log=False):
    h = make_highs(log)
    if name in SPECIAL:
        pass_special(h, dump_special([name])[0])
    else:
        h.readModel("tests/instances/%s.mps" % name)
    h.run()
    info = h.getInfo()
    return int(h.getModelStatus()), info.objective_function_value, info.simplex_iteration_count


if __name__ == "__main__":
    if len(sys.argv) > 1:
        solve(sys.argv[1], True)
        sys.exit(0)
    for name in INSTANCES + SPECIAL:
        status, objective, iterations = solve(name)
        print('    { name = "%s", model_status = %d, objective = %.17g, iterations = %d },' %
              (name, status, objective, iterations))
