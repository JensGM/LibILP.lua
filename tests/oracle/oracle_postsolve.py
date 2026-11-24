# Solve the small LPs of tests/ported/TestPostsolveOracle.lua with HiGHS itself (highspy 1.16.0)
# and print them as Lua: for each case the original LP with its optimal objective, and the
# reduced LP (the original after one or more presolve reductions applied by hand) with an
# optimal primal and dual solution and basis. The output is the table FIXTURE in that file.
#
# The script also checks that each reduced LP, with its objective offset, has the same optimal
# objective as the original: that the reduction written by hand is valid.
#
# From the addon folder:   tests/.venv/bin/python tests/oracle/oracle_postsolve.py
import math

import highspy

INF = highspy.kHighsInf


def lp(c, lb, ub, A, rl, ru, offset=0.0):
    return dict(c=c, lb=lb, ub=ub, A=A, rl=rl, ru=ru, offset=offset)


CASES = []


def case(name, orig, reduced):
    CASES.append((name, orig, reduced))


# fixed columns: x1 fixed (removedFixedCol), x3 dominated at its lower bound (fixedColAtLower),
# x4 dominated at its upper bound (fixedColAtUpper), x5 empty and free with zero cost
# (fixedColAtZero). The reduced LP keeps x0 and x2.
case("fixed-col",
     lp([1, 2, 1.5, 3, -1, 0], [0, 0.5, 0, 0, 0, -INF], [10, 0.5, 10, 4, 1, INF],
        [[1, 1, 1, 0, 0.5, 0], [1, -1, 0, 1, 0, 0], [1, 0, -1, 0, 0, 0]],
        [2, -INF, -0.5], [INF, 1, INF]),
     lp([1, 1.5], [0, 0], [10, 10], [[1, 1], [1, 0], [1, -1]], [1, -INF, -0.5], [INF, 1.5, INF],
        offset=2 * 0.5 + 3 * 0 + (-1) * 1))

# singleton row r1 (2 x0 >= 2 tightens x0 >= 1) and redundant row r2
case("singleton-row",
     lp([2, 1], [0, 0], [10, 10], [[1, 1], [2, 0], [1, 1]], [3, 2, -INF], [INF, INF, 100]),
     lp([2, 1], [1, 0], [10, 10], [[1, 1]], [3], [INF]))

# forcing row r0: x0 + x1 <= 0 fixes x0 and x1 at their lower bounds
case("forcing-row",
     lp([1, -1, 1], [0, 0, 0], [10, 10, 10], [[1, 1, 0], [0, 1, 1]], [-INF, 1], [0, INF]),
     lp([1], [0], [10], [[1]], [1], [INF]))

# forcing column x0 (cost 0, upper bound infinite) removes r0
case("forcing-column",
     lp([0, 1, 2], [0, 0, 0], [INF, 10, 10], [[1, 1, 0], [0, 1, 1]], [2, 1], [INF, INF]),
     lp([1, 2], [0, 0], [10, 10], [[1, 1]], [1], [INF]))

# free column substitution: x0 = 1 + x1 + x2 from the equation r0
case("free-col-substitution",
     lp([1, 1, -2], [-INF, 0, 0], [INF, 10, 10], [[1, -1, -1], [1, 0, 1]], [1, -INF], [1, 5]),
     lp([2, -1], [0, 0], [10, 10], [[1, 2]], [-INF], [4], offset=1))

# doubleton equation r0: x0 + 2 x1 = 6, x1 substituted, the upper bound of x0 tightened to 6
case("doubleton-equation",
     lp([-2, -1, 1], [0, 0, 0], [10, 4, 10], [[1, 2, 0], [0, 1, 1]], [6, 2], [6, INF]),
     lp([-1.5, 1], [0, 0], [6, 10], [[-0.5, 1]], [-1], [INF], offset=-3))

# duplicate row: r1 = 2 r0, the lower bound of r1 tightened from 3 to 4, r0 removed
case("duplicate-row",
     lp([1, 2], [0, 0], [10, 10], [[1, 1], [2, 2], [1, -1]], [2, 3, -INF], [INF, INF, 1]),
     lp([1, 2], [0, 0], [10, 10], [[2, 2], [1, -1]], [4, -INF], [INF, 1]))

# duplicate column: column x1 = 2 column x0, merged into z = x0 + 2 x1 in [0, 8]
case("duplicate-column",
     lp([1, 2, 3], [0, 0, 0], [2, 3, 10], [[1, 2, 1], [1, 2, -1]], [5, -INF], [INF, 4]),
     lp([1, 3], [0, 0], [8, 10], [[1, 1], [1, -1]], [5, -INF], [INF, 4]))

# equality row addition: -1 times the equation r0 added to r1
case("equality-row-addition",
     lp([1, 2, 1], [0, 0, 0], [10, 10, 10], [[1, 1, 0], [1, 1, 1]], [2, 3], [2, INF]),
     lp([1, 2, 1], [0, 0, 0], [10, 10, 10], [[1, 1, 0], [0, 0, 1]], [2, 1], [2, INF]))

# equality row additions (sparsify): the equation r0 added to r1 (scale -1) and r2 (scale -2)
case("equality-row-additions",
     lp([1, 2, 1], [0, 0, 0], [10, 10, 10], [[1, 1, 0], [1, 1, 1], [2, 2, -1]], [2, 3, -INF], [2, INF, 5]),
     lp([1, 2, 1], [0, 0, 0], [10, 10, 10], [[1, 1, 0], [0, 0, 1], [0, 0, -1]], [2, 1, -INF], [2, INF, 1]))

# implied equation: 2 <= x0 + x1 <= 10 is an equation at its lower bound, the lower bound of the
# column singleton x1 is dropped
case("implied-equation",
     lp([2, 1], [0, 0], [2, INF], [[1, 1], [1, 3]], [2, 3], [10, INF]),
     lp([2, 1], [0, -INF], [2, INF], [[1, 1], [1, 3]], [2, 3], [2, INF]))

# zero cost singleton column x2 in the ranged row 2 <= x0 + x1 + x2 <= 4
case("zero-cost-singleton",
     lp([1, 2, 0], [0, 0, 0], [10, 10, 1], [[1, 1, 1], [1, -1, 0]], [2, -2], [4, INF]),
     lp([1, 2], [0, 0], [10, 10], [[1, 1], [1, -1]], [1, -2], [4, INF]))

# linear transform x0 = 2 x0' + 2
case("linear-transform",
     lp([1, 3], [2, 0], [12, 10], [[1, 1]], [5], [INF]),
     lp([2, 3], [0, 0], [5, 10], [[2, 1]], [3], [INF], offset=2))

# Fourier-Motzkin objective column: z = x0 + 2 x1 appended as a column, with the row
# x0 + 2 x1 - z <= 0, and the costs moved onto z
case("fourier-motzkin-obj-col",
     lp([1, 2], [0, 0], [10, 10], [[1, 1]], [3], [INF]),
     lp([0, 0, 1], [0, 0, -INF], [10, 10, INF], [[1, 1, 0], [1, 2, -1]], [3, -INF], [INF, 0]))

# Fourier-Motzkin block: the free column x0 eliminated from x0 - x1 <= 0 and -x0 <= -2, which
# leave the new row -x1 <= -2
case("fourier-motzkin-block",
     lp([0, 1], [-INF, 0], [INF, 10], [[1, -1], [-1, 0]], [-INF, -INF], [0, -2]),
     lp([1], [0], [10], [[-1]], [-INF], [-2]))


def solve(model):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("solver", "simplex")
    num_col, num_row = len(model["c"]), len(model["rl"])
    for j in range(num_col):
        h.addVar(model["lb"][j], model["ub"][j])
        h.changeColCost(j, model["c"][j])
    for i in range(num_row):
        idx = [j for j in range(num_col) if model["A"][i][j] != 0]
        val = [model["A"][i][j] for j in idx]
        h.addRow(model["rl"][i], model["ru"][i], len(idx), idx, val)
    h.changeObjectiveOffset(model["offset"])
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, h.getModelStatus()
    sol = h.getSolution()
    basis = h.getBasis()
    return dict(obj=h.getInfo().objective_function_value, col_value=list(sol.col_value),
                col_dual=list(sol.col_dual), row_value=list(sol.row_value),
                row_dual=list(sol.row_dual), col_status=[int(s.value) for s in basis.col_status],
                row_status=[int(s.value) for s in basis.row_status])


def num(x):
    if x == INF:
        return "math.huge"
    if x == -INF:
        return "-math.huge"
    return repr(float(x))


def lst(v):
    return "{ " + ", ".join(num(x) if isinstance(x, float) or not isinstance(x, int) else str(x)
                            for x in v) + " }"


def lua_lp(model, extra):
    out = ["c = " + lst(model["c"]), "lb = " + lst(model["lb"]), "ub = " + lst(model["ub"]),
           "A = { " + ", ".join(lst(row) for row in model["A"]) + " }",
           "rl = " + lst(model["rl"]), "ru = " + lst(model["ru"]),
           "offset = " + num(model["offset"])]
    for key in ["obj", "col_value", "col_dual", "row_value", "row_dual", "col_status", "row_status"]:
        if key in extra:
            value = extra[key]
            out.append(key + " = " + (lst(value) if isinstance(value, list) else num(value)))
    return "{ " + ", ".join(out) + " }"


print("local FIXTURE = {}")
for name, orig, reduced in CASES:
    o = solve(orig)
    r = solve(reduced)
    assert abs(o["obj"] - r["obj"]) <= 1e-9 * (1 + abs(o["obj"])), (name, o["obj"], r["obj"])
    print('FIXTURE["%s"] = {' % name)
    print("    orig = %s," % lua_lp(orig, {"obj": o["obj"]}))
    print("    reduced = %s," % lua_lp(reduced, r))
    print("}")
