# Ranging from HiGHS itself (highspy 1.16.0), for tests/ported/TestRangingOracle.lua.
#
# For each LP: solve it with presolve and scaling off (so that the basis is the
# one the simplex ends on, in the unscaled space the port works in), and print
# as a Lua table the optimal basis (HighsBasisStatus values), the objective and
# the six HighsRangingRecord of h.getRanging(), and the order of the basic
# variables in HiGHS's simplex basis. Hand-built LPs are printed in
# full; the instances are named by file and read by the port's own MPS reader.
#
#   tests/.venv/bin/python tests/oracle/oracle_ranging.py <fixture.lua>
#
# The output is pasted into TestRangingOracle.lua (the block between the
# "fixture" markers).
import math
import sys
import highspy

inf = highspy.kHighsInf


def num(x):
    if x == math.inf:
        return "inf"
    if x == -math.inf:
        return "-inf"
    r = repr(float(x))
    return r


def lst(values, fmt=num):
    return "{" + ", ".join(fmt(v) for v in values) + "}"


def ints(values):
    return lst(values, lambda v: str(int(v)))


# Hand-built LPs: (name, sense, cost, lower, upper, row_lower, row_upper, columns)
# with columns a list of (rows, values).
HAND = [
    # max 3x + 5y as a minimisation: x <= 4, 2y <= 12, 3x + 2y <= 18. Optimum (2, 6),
    # not degenerate.
    ("nondegenerate", 1, [-3, -5], [0, 0], [inf, inf], [-inf, -inf, -inf], [4, 12, 18],
     [([0, 2], [1, 3]), ([1, 2], [2, 2])]),
    # The same with x + y <= 8, also tight at (2, 6): primal degenerate.
    ("primal-degenerate", 1, [-3, -5], [0, 0], [inf, inf], [-inf, -inf, -inf, -inf], [4, 12, 18, 8],
     [([0, 2, 3], [1, 3, 1]), ([1, 2, 3], [2, 2, 1])]),
    # min -x - y: x + y <= 4, x <= 3, y <= 3. A face of optima: dual degenerate.
    ("dual-degenerate", 1, [-1, -1], [0, 0], [inf, inf], [-inf, -inf, -inf], [4, 3, 3],
     [([0, 1], [1, 1]), ([0, 2], [1, 1])]),
    # max 2x + 3y - z + w: x + y + z + w = 10, -5 <= x - y <= 5, x in [0, 6],
    # y in [1, 8], z free, w fixed at 2. Maximisation, boxed, free, fixed, equality, ranged.
    ("max-mixed-bounds", -1, [2, 3, -1, 1], [0, 1, -inf, 2], [6, 8, inf, 2], [10, -5], [10, 5],
     [([0, 1], [1, 1]), ([0, 1], [1, -1]), ([0], [1]), ([0], [1])]),
    # min x + 2y + 3z: x + y >= 2, y + z >= 3, x + z >= 1 (rows with lower bounds), all
    # columns boxed in [0, 10]
    ("covering", 1, [1, 2, 3], [0, 0, 0], [10, 10, 10], [2, 3, 1], [inf, inf, inf],
     [([0, 2], [1, 1]), ([0, 1], [1, 1]), ([1, 2], [1, 1])]),
]

FILES = [
    ("afiro", "tests/instances/afiro.mps", 1),
    ("afiro-max", "tests/instances/afiro.mps", -1),
    ("adlittle", "tests/instances/adlittle.mps", 1),
    ("avgas", "tests/instances/avgas.mps", 1),
]


def solve(h):
    h.setOptionValue("output_flag", False)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("simplex_scale_strategy", 0)
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, h.getModelStatus()
    basis = h.getBasis()
    # Solve again from the optimal basis: HiGHS then sets its simplex basis up from the
    # HighsBasis, factorises and computes the primal and dual values, and stops with no
    # iterations, which is exactly what the port does in TestRangingOracle. Ranging that is
    # read after the first solve carries the rounding of HiGHS's last factorisation, which
    # decides ties in the ratio tests differently.
    h.setBasis(basis)
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, h.getModelStatus()
    assert h.getInfo().simplex_iteration_count == 0, h.getInfo().simplex_iteration_count
    basis = h.getBasis()
    status, ranging = h.getRanging()
    assert status == highspy.HighsStatus.kOk
    out = []
    out.append("        objective = %s," % num(h.getInfo().objective_function_value))
    out.append("        col_status = %s," % ints([int(s) for s in basis.col_status]))
    out.append("        row_status = %s," % ints([int(s) for s in basis.row_status]))
    # HiGHS's order of the basic variables after its INVERT (HEkk::basis_.basicIndex_), as
    # getBasicVariables gives it: a column, or -(1 + row) for a row's logical
    num_col = h.getNumCol()
    status, basic = h.getBasicVariables()
    assert status == highspy.HighsStatus.kOk
    out.append("        basic_index = %s," % ints([b if b >= 0 else num_col - 1 - b for b in basic]))
    out.append("        ranging = {")
    for record in ["col_cost_up", "col_cost_dn", "col_bound_up", "col_bound_dn", "row_bound_up", "row_bound_dn"]:
        r = getattr(ranging, record)
        out.append("            %s = { value_ = %s, objective_ = %s, in_var_ = %s, ou_var_ = %s }," %
                   (record, lst(r.value_), lst(r.objective_), ints(r.in_var_), ints(r.ou_var_)))
    out.append("        },")
    return out


# HiGHS prints its banner to stdout when a Highs is made: the fixture goes to
# the file named on the command line instead.
_out = open(sys.argv[1], "w")


def print(*args):
    _out.write(" ".join(str(a) for a in args) + "\n")


print("local fixture = {")
for name, sense, cost, lower, upper, rlower, rupper, columns in HAND:
    lp = highspy.HighsLp()
    lp.num_col_ = len(cost)
    lp.num_row_ = len(rlower)
    lp.col_cost_ = cost
    lp.col_lower_ = lower
    lp.col_upper_ = upper
    lp.row_lower_ = rlower
    lp.row_upper_ = rupper
    start, index, value = [0], [], []
    for rows, vals in columns:
        index += rows
        value += vals
        start.append(len(index))
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = start
    lp.a_matrix_.index_ = index
    lp.a_matrix_.value_ = value
    lp.sense_ = highspy.ObjSense.kMinimize if sense == 1 else highspy.ObjSense.kMaximize
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.passModel(lp)
    print("    {")
    print('        name = "%s", sense = %d,' % (name, sense))
    print("        lp = { col_cost_ = %s, col_lower_ = %s, col_upper_ = %s, row_lower_ = %s, row_upper_ = %s," %
          (lst(cost), lst(lower), lst(upper), lst(rlower), lst(rupper)))
    print("               start_ = %s, index_ = %s, value_ = %s }," % (ints(start), ints(index), lst(value)))
    print("\n".join(solve(h)))
    print("    },")
for name, path, sense in FILES:
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.readModel(path)
    if sense == -1:
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    print("    {")
    print('        name = "%s", file = "%s", sense = %d,' % (name, path, sense))
    print("\n".join(solve(h)))
    print("    },")
print("}")
_out.close()
