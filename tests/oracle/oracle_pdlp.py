# Solve the LPs of TestPdlp.cpp (and the other PDLP cases of HiGHS's tests) with HiGHS itself
# (highspy 1.16.0), solver=pdlp or solver=hipdlp, presolve off, and print what it finds as Lua
# table entries for tests/ported/TestPdlpOracle.lua: model status, objective value, PDLP
# iteration count. Run from the addon folder:
#
#   tests/.venv/bin/python tests/oracle/oracle_pdlp.py
#
# A case with "warm" is run twice on the same Highs object: after the first run, its solution is
# taken, the solver cleared and the solution passed back with setSolution, so that the second run
# hot-starts PDLP from it (as TestPdlp's pdlp-restart cases do); both runs are recorded.
# HiPDLP has no infeasibility detection: on the infeasible and unbounded LPs, and on test-1966, it
# is run with an iteration limit.
import highspy

inf = highspy.kHighsInf
MIN, MAX = highspy.ObjSense.kMinimize, highspy.ObjSense.kMaximize


def lp(ncol, nrow, cost, cl, cu, rl, ru, start, index, value, sense=MIN, offset=0.0, rowwise=False):
    m = highspy.HighsLp()
    m.num_col_, m.num_row_ = ncol, nrow
    m.col_cost_, m.col_lower_, m.col_upper_ = cost, cl, cu
    m.row_lower_, m.row_upper_ = rl, ru
    m.a_matrix_.format_ = highspy.MatrixFormat.kRowwise if rowwise else highspy.MatrixFormat.kColwise
    m.a_matrix_.start_, m.a_matrix_.index_, m.a_matrix_.value_ = start, index, value
    m.sense_ = sense
    m.offset_ = offset
    return m


cases = []  # (name, model (HighsLp or file), solver, options, warm)
distillation = lp(2, 3, [8, 10], [0, 0], [inf, inf], [7, 12, 6], [inf, inf, inf],
                  [0, 3, 6], [0, 1, 2, 0, 1, 2], [2, 3, 2, 2, 4, 1])
three_d = lp(3, 2, [1, 2, 3], [0, 0, 0], [inf, inf, inf], [-inf, -inf], [3, 2],
             [0, 1, 2, 4], [0, 1, 0, 1], [1, 1, 2, 2], sense=MAX)
boxed_row = lp(2, 2, [-1, -2], [0, 0], [inf, 6], [3, -4], [10, 2], [0, 2, 4], [0, 1, 0, 1], [1, 1, 1, -1])
infeasible = lp(2, 1, [-1, -2], [0, 0], [inf, inf], [-inf], [-1], [0, 1, 2], [0, 0], [1, 1])
unbounded = lp(2, 1, [-1, -2], [0, 0], [inf, inf], [1], [inf], [0, 1, 2], [0, 0], [1, 1])
restart_lp = lp(3, 4, [1, 3, 5], [0, 0, 0], [inf, inf, inf], [1, 3, 2, -inf], [inf, 3, 10, 5],
                [0, 4, 8, 12], [0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3], [1, 1, 1, 1, 2, 1, 2, 2, 4, 3, 2, 3], sense=MAX)
lp_1966 = lp(2, 2, [2, -1], [0, 0], [inf, inf], [-inf, 2], [1, inf], [0, 2, 4], [0, 1, 0, 1], [1, -1, 1, -1],
             sense=MAX, rowwise=True)
free_rows = lp(3, 4, [1, 2, 3], [0, 0, 0], [inf, inf, inf], [1, -inf, 2, 4], [inf, inf, inf, 4],
               [0, 3, 6, 9], [0, 1, 3, 0, 2, 3, 1, 2, 3], [1, 1, 1, 1, 1, 1, -1, 1, 1])
all_free_rows = lp(2, 2, [1, 2], [0, 1], [3, 2], [-inf, -inf], [inf, inf], [0, 2, 4], [0, 1, 0, 1], [1, 1, 1, -1])

kkt4 = {"kkt_tolerance": 1e-4}
for solver in ("pdlp", "hipdlp"):
    limit = {"pdlp_iteration_limit": 2000} if solver == "hipdlp" else {}
    cases += [
        ("distillation", distillation, solver, kkt4, False),
        ("distillation-iteration-limit-80", distillation, solver, dict(kkt4, pdlp_iteration_limit=80), False),
        ("3d", three_d, solver, kkt4, False),
        ("boxed-row", boxed_row, solver, kkt4, False),
        ("infeasible", infeasible, solver, dict(kkt4, **limit), False),
        ("unbounded", unbounded, solver, dict(kkt4, **limit), False),
        ("restart-lp", restart_lp, solver, kkt4, True),
        ("test-1966", lp_1966, solver, dict(limit), False),
        ("free-rows", free_rows, solver, kkt4, False),
        ("all-free-rows", all_free_rows, solver, kkt4, False),
        ("afiro", "afiro", solver, kkt4, True),
        ("adlittle", "adlittle", solver, kkt4, True),
        ("avgas", "avgas", solver, {}, False),
    ]


def run(name, model, solver, options, warm):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    if isinstance(model, str):
        h.readModel("tests/instances/%s.mps" % model)
    else:
        h.passModel(model)
    h.setOptionValue("solver", solver)
    h.setOptionValue("presolve", "off")
    for key, value in options.items():
        h.setOptionValue(key, value)
    runs = []
    for k in range(2 if warm else 1):
        if k == 1:
            solution = h.getSolution()
            h.clearSolver()
            h.setSolution(solution)
        h.run()
        info = h.getInfo()
        runs.append((h.modelStatusToString(h.getModelStatus()), info.objective_function_value,
                     info.pdlp_iteration_count))
    return runs


def lua_options(options):
    return "{ " + ", ".join("%s = %r" % (k, v) for k, v in options.items()) + " }"


print("-- made by tests/oracle/oracle_pdlp.py with highspy %s" % highspy.Highs().version())
for name, model, solver, options, warm in cases:
    runs = run(name, model, solver, options, warm)
    print('    { name = "%s", solver = "%s", options = %s, runs = {' % (name, solver, lua_options(options)))
    for status, objective, count in runs:
        print('        { status = "%s", objective = %.17g, iterations = %d },' % (status, objective, count))
    print("    } },")
