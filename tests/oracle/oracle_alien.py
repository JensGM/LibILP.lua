# What HiGHS itself (highspy) makes of a set of basic variables given to it as an "alien" basis:
# accommodateAlienBasis() factorises the set with HFactor (as many, fewer or more variables than
# rows; singular or not) and repairs it with logicals; the simplex solver then inverts the repaired
# basis. With zero costs and everything free that basis is optimal as it stands, so after run()
# getBasicVariables() is the order INVERT left, and getBasisSolve / getBasisTransposeSolve are its
# FTRAN and BTRAN. Writes the cases as a Lua table.
import random, sys
import numpy as np
import highspy
sys.path.insert(0, sys.argv[2])
from oracle import make_case

inf = highspy.kHighsInf

def fmt(xs, is_float):
    if is_float:
        return "{ " + ", ".join(repr(float(x)) for x in xs) + " }"
    return "{ " + ", ".join(str(int(x)) for x in xs) + " }"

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
    b.alien = True
    assert h.setBasis(b) == highspy.HighsStatus.kOk
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    assert h.getInfo().simplex_iteration_count == 0
    res = h.getBasicVariables()
    assert res[0] == highspy.HighsStatus.kOk
    order = [v if v >= 0 else n + (-v - 1) for v in res[1]]
    solves = []
    for count in (1, m):
        rhs = [0.0] * m
        if count >= m:
            rhs = [round(4 * (0.05 + 0.95 * rng.random()) * (-1 if rng.random() < 0.5 else 1), 3) for _ in range(m)]
        else:
            rhs[rng.randrange(m)] = 1.5
        r = h.getBasisSolve(rhs); t = h.getBasisTransposeSolve(rhs)
        assert r[0] == highspy.HighsStatus.kOk and t[0] == highspy.HighsStatus.kOk
        solves.append((rhs, list(r[1]), list(t[1])))
    return start, index, value, order, solves

def main(out, spec, digits):
    rng = random.Random(1234)
    lines = ["return {"]
    counts = {}
    for (m, extra, entries, slack, unit, repeat) in spec:
        for rep in range(repeat):
            m_, n, cols, basic = make_case(rng, m, extra, entries, slack, unit)
            if digits:
                cols = [(rows, [round(v, digits) for v in vals]) for rows, vals in cols]
            kind = ("regular", "singular", "fewer", "more")[rep % 4]
            if kind == "singular":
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
                    if k % 3 == 0:
                        new_cols.append(([], []))
                    elif k % 3 == 1:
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
                new_basic = set(v if v < n else v + len(new_cols) for v in basic if v not in replace)
                for c in new_cols:
                    cols.append(c); new_basic.add(len(cols) - 1)
                n = len(cols); basic = new_basic
            elif kind == "fewer":
                drop = rng.sample(sorted(basic), min(len(basic) - 1, 1 + rng.randrange(3)))
                basic = set(v for v in basic if v not in drop)
                if rng.random() < 0.5 and n > 0:
                    # and one that depends on the rest: twice a column that stays
                    src = rng.choice(sorted(basic))
                    rows, vals = cols[src] if src < n else ([src - n], [1.0])
                    basic = set(v if v < n else v + 1 for v in basic)
                    cols.append((list(rows), [2 * x for x in vals])); basic.add(len(cols) - 1); n = len(cols)
            elif kind == "more":
                others = [v for v in range(n + m_) if v not in basic]
                basic = basic | set(rng.sample(others, min(len(others), 1 + rng.randrange(3))))
            start, index, value, order, solves = run_case(m_, n, cols, basic, rng)
            counts[kind] = counts.get(kind, 0) + 1
            lines.append("    { kind = \"%s\", num_row = %d, num_col = %d," % (kind, m_, n))
            lines.append("        start = %s," % fmt(start, False))
            lines.append("        index = %s," % fmt(index, False))
            lines.append("        value = %s," % fmt(value, True))
            lines.append("        basic = %s," % fmt(sorted(basic), False))
            lines.append("        order = %s," % fmt(order, False))
            lines.append("        solves = {")
            for rhs, x, y in solves:
                lines.append("            { rhs = %s," % fmt(rhs, True))
                lines.append("                ftran = %s," % fmt(x, True))
                lines.append("                btran = %s }," % fmt(y, True))
            lines.append("        } },")
    lines.append("}")
    open(out, "w").write("\n".join(lines) + "\n")
    print(counts)

if __name__ == "__main__":
    if sys.argv[3] == "small":
        main(sys.argv[1], [(4, 2, 2.5, 0.25, 0.2, 4), (7, 3, 3, 0.1, 0.1, 4), (10, 4, 3.5, 0.0, 0.1, 1)], 2)
    else:
        main(sys.argv[1], [(5, 3, 2.5, 0.2, 0.1, 12), (12, 6, 3, 0.2, 0.1, 16), (30, 10, 3, 0.1, 0.1, 16), (80, 20, 3, 0.2, 0.1, 12), (150, 30, 3, 0.1, 0.1, 8)], 0)
