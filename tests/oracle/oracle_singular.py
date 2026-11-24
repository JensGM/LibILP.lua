# As oracle.py, for singular bases: HiGHS (run() from the given basis, zero costs, everything
# free) repairs the basis with logicals and keeps the INVERT; report the basic variables and solves.
import random, sys
import numpy as np
import highspy
sys.path.insert(0, sys.argv[2])
from oracle import make_case, lua_list

inf = highspy.kHighsInf

def run_case(m, n, cols, basic, rng):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("presolve", "off")
    h.setOptionValue("simplex_scale_strategy", 0)
    lp = highspy.HighsLp()
    lp.num_col_ = n; lp.num_row_ = m
    lp.col_cost_ = np.zeros(n)
    lp.col_lower_ = np.full(n, -inf); lp.col_upper_ = np.full(n, inf)
    lp.row_lower_ = np.full(m, -inf); lp.row_upper_ = np.full(m, inf)
    start, index, value = [0], [], []
    for rows, vals in cols:
        index += rows; value += vals; start.append(len(index))
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = start; lp.a_matrix_.index_ = index; lp.a_matrix_.value_ = value
    assert h.passModel(lp) == highspy.HighsStatus.kOk
    b = highspy.HighsBasis()
    b.col_status = [highspy.HighsBasisStatus.kBasic if j in basic else highspy.HighsBasisStatus.kZero for j in range(n)]
    b.row_status = [highspy.HighsBasisStatus.kBasic if n + i in basic else highspy.HighsBasisStatus.kZero for i in range(m)]
    b.valid = True
    assert h.setBasis(b) == highspy.HighsStatus.kOk
    h.run()
    info = h.getInfo()
    res = h.getBasicVariables()
    assert res[0] == highspy.HighsStatus.kOk
    order = [v if v >= 0 else n + (-v - 1) for v in res[1]]
    solves = []
    for count in (1, m):
        rhs = [0.0] * m
        if count >= m:
            rhs = [4 * (0.05 + 0.95 * rng.random()) * (-1 if rng.random() < 0.5 else 1) for _ in range(m)]
        else:
            rhs[rng.randrange(m)] = 1.5
        r = h.getBasisSolve(rhs); t = h.getBasisTransposeSolve(rhs)
        assert r[0] == highspy.HighsStatus.kOk and t[0] == highspy.HighsStatus.kOk
        solves.append((rhs, list(r[1]), list(t[1])))
    return start, index, value, order, solves, info.simplex_iteration_count, str(h.getModelStatus())

def main(out, spec):
    rng = random.Random(4711)
    lines = ["return {"]
    for (m, extra, entries, slack, unit, repeat) in spec:
        for _ in range(repeat):
            m_, n, cols, basic = make_case(rng, m, extra, entries, slack, unit)
            # make some basic structurals dependent on basic columns that stay
            structurals = sorted(v for v in basic if v < n)
            wanted = min(len(structurals) - 2, 1 + rng.randrange(3))
            if wanted < 1:
                continue
            replace = rng.sample(structurals, wanted)
            stays = sorted(v for v in basic if v not in replace)
            def col_of(v):
                return cols[v] if v < n else ([v - n], [1.0])
            new_cols = []
            for k, v in enumerate(replace):
                kind = k % 3
                if kind == 0:
                    new_cols.append(([], []))
                elif kind == 1:
                    rows, vals = col_of(rng.choice(stays))
                    new_cols.append((list(rows), [2 * x for x in vals]))
                else:
                    acc = {}
                    for src in (rng.choice(stays), rng.choice(stays)):
                        rows, vals = col_of(src)
                        for r, x in zip(rows, vals):
                            acc[r] = acc.get(r, 0.0) + x
                    rows = [r for r in sorted(acc) if acc[r] != 0]
                    new_cols.append((rows, [acc[r] for r in rows]))
            old_n = n
            new_basic = set()
            for v in basic:
                if v in replace:
                    continue
                new_basic.add(v if v < old_n else v + len(new_cols))
            for c in new_cols:
                cols.append(c); new_basic.add(len(cols) - 1)
            n = len(cols)
            start, index, value, order, solves, iters, status = run_case(m_, n, cols, new_basic, rng)
            lines.append("  { num_row = %d, num_col = %d, dependent = %d, iterations = %d, status = %q," .replace("%q", '"%s"') % (m_, n, wanted, iters, status))
            lines.append("    start = %s," % lua_list(start, False))
            lines.append("    index = %s," % lua_list(index, False))
            lines.append("    value = %s," % lua_list(value, True))
            lines.append("    basic = %s," % lua_list(sorted(new_basic), False))
            lines.append("    order = %s," % lua_list(order, False))
            lines.append("    solves = {")
            for rhs, x, y in solves:
                lines.append("      { rhs = %s, ftran = %s, btran = %s }," % (lua_list(rhs, True), lua_list(x, True), lua_list(y, True)))
            lines.append("    } },")
    lines.append("}")
    open(out, "w").write("\n".join(lines) + "\n")

if __name__ == "__main__":
    main(sys.argv[1], [(5, 3, 2.5, 0.2, 0.1, 6), (12, 6, 3, 0.2, 0.1, 8), (30, 10, 3, 0.1, 0.1, 8), (80, 20, 3, 0.2, 0.1, 5), (150, 30, 3, 0.1, 0.1, 3)])
