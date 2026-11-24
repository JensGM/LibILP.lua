# Produces the expected numbers of tests/ported/TestHipoOracle.lua with highspy 1.16.0.
#
# This build of highspy does not offer HiPO (setOptionValue("solver", "hipo")
# returns kError), so the LPs are solved with IPX and the QPs with the active
# set QP solver (the only QP solver of this build), presolve and crossover off.
# Run from the addon folder: tests/.venv/bin/python tests/oracle/hipo_oracle.py
import highspy

LPS = ["afiro.mps", "adlittle.mps", "avgas.mps", "blending.mps", "israel.mps", "bgetam.mps", "klein1.mps", "box1.mps"]
QPS = ["qptestnw.lp", "qjh.lp", "qpinfeasible.lp", "qpunbounded.lp", "primal1.mps"]

def solve(name, solver):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    hipo = h.setOptionValue("solver", "hipo")
    h.setOptionValue("solver", solver)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("run_crossover", "off")
    h.readModel("tests/instances/" + name)
    h.run()
    info = h.getInfo()
    return hipo, int(h.getModelStatus()), info.objective_function_value, info.ipm_iteration_count

for name in LPS:
    hipo, status, obj, iters = solve(name, "ipx")
    print('    { file = "%s", model_status = %d, objective = %r, ipx_iterations = %d },' % (name, status, obj, iters))
for name in QPS:
    hipo, status, obj, iters = solve(name, "qpasm")
    print('    { file = "%s", qp = true, model_status = %d, objective = %r },' % (name, status, obj))
print("-- hipo offered by highspy:", hipo)
