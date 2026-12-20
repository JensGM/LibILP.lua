# Solve LPs from tests/instances/ with HiGHS itself (highspy) by IPX, without presolve, with
# crossover on and off, and print what tests/ported/TestIpxOracle.lua compares with: the model
# status, the objective value and the number of IPM iterations (and of crossover updates).
#
#   tests/.venv/bin/python tests/oracle/oracle_ipx.py afiro adlittle ...
import sys
import highspy

def solve(name, crossover):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("solver", "ipx")
    h.setOptionValue("presolve", "off")
    h.setOptionValue("run_crossover", crossover)
    h.readModel("tests/instances/%s.mps" % name)
    h.run()
    info = h.getInfo()
    return (h.modelStatusToString(h.getModelStatus()), info.objective_function_value,
            info.ipm_iteration_count, info.crossover_iteration_count)

for name in sys.argv[1:]:
    on = solve(name, "on")
    off = solve(name, "off")
    print('    { name = "%s", status = "%s", objective = %.17g, ipm_iterations = %d, crossover_updates = %d,'
          % (name, on[0], on[1], on[2], on[3]))
    print('      interior = { status = "%s", objective = %.17g, ipm_iterations = %d } },'
          % (off[0], off[1], off[2]))
