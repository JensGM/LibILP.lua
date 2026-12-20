# The dual simplex of HiGHS (Dantzig pricing, no scaling, from the logical basis), stopped after
# k = 0..K iterations: the basic variables after each, which give the basis change of every
# iteration, and at the end FTRAN/BTRAN results with the factor as updated K times.
import sys, random
import numpy as np
import highspy
inf = highspy.kHighsInf

def model(rng, m, n, entries):
    cost = [round(rng.uniform(-1, 1), 3) for _ in range(n)]
    upper = [round(rng.uniform(1, 5), 2) for _ in range(m)]
    start, index, value = [0], [], []
    for j in range(n):
        rows = rng.sample(range(m), min(m, 1 + rng.randrange(2 * entries - 1)))
        for r in rows:
            v = round(rng.uniform(0.1, 2), 2) * (1 if rng.random() < 0.5 else -1)
            index.append(r); value.append(v)
        start.append(len(index))
    return cost, upper, start, index, value

def run(m, n, cost, upper, start, index, value, limit, solves_rhs=None):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("simplex_scale_strategy", 0)
    h.setOptionValue("simplex_dual_edge_weight_strategy", 0)
    h.setOptionValue("simplex_strategy", 1)
    h.setOptionValue("threads", 1)
    h.setOptionValue("simplex_iteration_limit", limit)
    lp = highspy.HighsLp()
    lp.num_col_ = n; lp.num_row_ = m
    lp.col_cost_ = np.array(cost)
    lp.col_lower_ = np.zeros(n); lp.col_upper_ = np.full(n, 10.0)
    lp.row_lower_ = np.full(m, -inf); lp.row_upper_ = np.array(upper)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = start; lp.a_matrix_.index_ = index; lp.a_matrix_.value_ = value
    assert h.passModel(lp) == highspy.HighsStatus.kOk
    h.run()
    iters = h.getInfo().simplex_iteration_count
    res = h.getBasicVariables()
    assert res[0] == highspy.HighsStatus.kOk
    order = [int(v) if v >= 0 else n + (-int(v) - 1) for v in res[1]]
    solves = []
    if solves_rhs:
        for rhs in solves_rhs:
            r = h.getBasisSolve(rhs); t = h.getBasisTransposeSolve(rhs)
            solves.append((rhs, list(r[1]), list(t[1])))
    return iters, order, solves, str(h.getModelStatus())

def fmt(xs, is_float):
    if is_float:
        return "{ " + ", ".join(repr(float(x)) for x in xs) + " }"
    return "{ " + ", ".join(str(int(x)) for x in xs) + " }"

def main(out):
    rng = random.Random(77)
    lines = ["return {"]
    for (m, n, entries, K) in [(12, 24, 2, 10), (30, 60, 2, 25), (30, 60, 2, 45), (60, 120, 2, 45), (60, 150, 3, 48), (120, 240, 2, 48), (300, 600, 2, 49)]:
        cost, upper, start, index, value = model(rng, m, n, entries)
        prev = list(range(n, n + m))
        changes = []
        ok = True
        k_done = 0
        for k in range(1, K + 1):
            iters, order, _, status = run(m, n, cost, upper, start, index, value, k)
            if iters != k:
                break
            diff = [i for i in range(m) if order[i] != prev[i]]
            if len(diff) != 1:
                print("m", m, "iteration", k, "changes", len(diff), "positions: an INVERT in between?"); ok = False; break
            changes.append((diff[0], order[diff[0]]))
            prev = order; k_done = k
        if not ok or k_done == 0:
            continue
        rhs_list = []
        r1 = [0.0] * m; r1[rng.randrange(m)] = 1.0; rhs_list.append(r1)
        rhs_list.append([round(rng.uniform(-4, 4), 3) for _ in range(m)])
        iters, order, solves, status = run(m, n, cost, upper, start, index, value, k_done, rhs_list)
        assert order == prev
        lines.append("  { num_row = %d, num_col = %d, status = \"%s\"," % (m, n, status))
        lines.append("    start = %s," % fmt(start, False))
        lines.append("    index = %s," % fmt(index, False))
        lines.append("    value = %s," % fmt(value, True))
        lines.append("    cost = %s," % fmt(cost, True))
        lines.append("    row_upper = %s," % fmt(upper, True))
        lines.append("    rows = %s," % fmt([c[0] for c in changes], False))
        lines.append("    entering = %s," % fmt([c[1] for c in changes], False))
        lines.append("    order = %s," % fmt(order, False))
        lines.append("    solves = {")
        for rhs, x, y in solves:
            lines.append("      { rhs = %s, ftran = %s, btran = %s }," % (fmt(rhs, True), fmt(x, True), fmt(y, True)))
        lines.append("    } },")
        print("m", m, "n", n, "iterations", k_done, status)
    lines.append("}")
    open(out, "w").write("\n".join(lines) + "\n")

if __name__ == "__main__":
    main(sys.argv[1])
