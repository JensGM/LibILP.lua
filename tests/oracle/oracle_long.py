# As oracle_ft.py, but long runs: the basic variables after every iteration (INVERTs included),
# and solves at the end.
import sys, random
sys.path.insert(0, sys.argv[2])
from oracle_ft import model, run, fmt

def main(out):
    import os
    rng = random.Random(int(os.environ.get('SEED', '99')))
    lines = ["return {"]
    for (m, n, entries, K) in eval(os.environ.get('SPEC', '[(40, 120, 2, 300), (80, 200, 2, 300), (150, 400, 2, 400), (150, 300, 3, 400), (300, 700, 2, 450)]')):
        # a packing problem: many rows end up binding, so the dual simplex has plenty to do
        cost = [-round(rng.uniform(0.2, 1), 3) for _ in range(n)]
        upper = [round(rng.uniform(1, 5), 2) for _ in range(m)]
        start, index, value = [0], [], []
        for j in range(n):
            for r in rng.sample(range(m), min(m, 2 + rng.randrange(2 * entries - 1))):
                sign = -1 if rng.random() < 0.15 else 1
                index.append(r); value.append(sign * round(rng.uniform(0.1, 2), 2))
            start.append(len(index))
        orders = []
        k_done = 0
        for k in range(1, K + 1):
            iters, order, _, status = run(m, n, cost, upper, start, index, value, k)
            if iters != k:
                break
            orders.append(order); k_done = k
        rhs_list = []
        r1 = [0.0] * m; r1[rng.randrange(m)] = 1.0; rhs_list.append(r1)
        rhs_list.append([round(rng.uniform(-4, 4), 3) for _ in range(m)])
        iters, order, solves, status = run(m, n, cost, upper, start, index, value, k_done, rhs_list)
        assert order == orders[-1]
        lines.append("  { num_row = %d, num_col = %d," % (m, n))
        lines.append("    start = %s," % fmt(start, False))
        lines.append("    index = %s," % fmt(index, False))
        lines.append("    value = %s," % fmt(value, True))
        lines.append("    orders = {")
        for o in orders:
            lines.append("      %s," % fmt(o, False))
        lines.append("    },")
        lines.append("    solves = {")
        for rhs, x, y in solves:
            lines.append("      { rhs = %s, ftran = %s, btran = %s }," % (fmt(rhs, True), fmt(x, True), fmt(y, True)))
        lines.append("    } },")
        print("m", m, "n", n, "iterations", k_done, status)
    lines.append("}")
    open(out, "w").write("\n".join(lines) + "\n")

main(sys.argv[1])
