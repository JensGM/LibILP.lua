# Factor random bases with HiGHS itself (highspy) and write what it finds as a Lua table:
# the order of the basic variables after INVERT, and FTRAN / BTRAN results.
import random, sys
import numpy as np
import highspy

inf = highspy.kHighsInf

def make_case(rng, m, extra, entries, slack_fraction, unit_fraction):
    perm = list(range(m)); rng.shuffle(perm)
    spread = max(1, int(2 * (entries - 1) + 1.5))
    cols = []
    def column(count, strong_row):
        used, rows, vals = set(), [], []
        if strong_row is not None:
            used.add(strong_row); rows.append(strong_row)
            vals.append((1 + rng.random()) * (-1 if rng.random() < 0.5 else 1))
        count = min(count, m)
        while len(rows) < count:
            i = rng.randrange(m)
            if i not in used:
                used.add(i); rows.append(i)
                v = 0.05 + 0.95 * rng.random()
                vals.append(-v if rng.random() < 0.5 else v)
        order = list(range(len(rows))); rng.shuffle(order)
        return [rows[k] for k in order], [vals[k] for k in order]
    for j in range(m):
        if rng.random() < unit_fraction:
            cols.append(([perm[j]], [1.0 if rng.random() < 0.5 else 2.5]))
        else:
            cols.append(column(1 + rng.randrange(spread), perm[j]))
    for _ in range(extra):
        cols.append(column(1 + rng.randrange(spread), None))
    n = len(cols)
    basic = set()
    for j in range(m):
        basic.add(n + perm[j] if rng.random() < slack_fraction else j)
    return m, n, cols, basic

def solve_case(m, n, cols, basic, rng, singular=False):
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
    res = h.getBasicVariables()
    status, bv = res[0], list(res[1])
    if status != highspy.HighsStatus.kOk:
        return None
    order = [v if v >= 0 else n + (-v - 1) for v in bv]
    solves = []
    for count in (1, 2, m):
        rhs = [0.0] * m
        if count >= m:
            rhs = [4 * (0.05 + 0.95 * rng.random()) * (-1 if rng.random() < 0.5 else 1) for _ in range(m)]
        else:
            placed = 0
            while placed < count:
                i = rng.randrange(m)
                if rhs[i] == 0:
                    rhs[i] = 4 * (0.05 + 0.95 * rng.random()) * (-1 if rng.random() < 0.5 else 1); placed += 1
        r = h.getBasisSolve(rhs)
        assert r[0] == highspy.HighsStatus.kOk
        t = h.getBasisTransposeSolve(rhs)
        assert t[0] == highspy.HighsStatus.kOk
        solves.append((rhs, list(r[1]), list(t[1])))
    return start, index, value, order, solves

def lua_list(xs, is_float):
    if is_float:
        return "{" + ",".join(repr(float(x)) for x in xs) + "}"
    return "{" + ",".join(str(int(x)) for x in xs) + "}"

def main(out, spec):
    rng = random.Random(20261124)
    lines = ["return {"]
    made = 0
    for (m, extra, entries, slack, unit, repeat) in spec:
        for _ in range(repeat):
            m_, n, cols, basic = make_case(rng, m, extra, entries, slack, unit)
            got = solve_case(m_, n, cols, basic, rng)
            if got is None:
                continue
            start, index, value, order, solves = got
            lines.append("  { num_row = %d, num_col = %d," % (m_, n))
            lines.append("    start = %s," % lua_list(start, False))
            lines.append("    index = %s," % lua_list(index, False))
            lines.append("    value = %s," % lua_list(value, True))
            lines.append("    basic = %s," % lua_list(sorted(basic), False))
            lines.append("    order = %s," % lua_list(order, False))
            lines.append("    solves = {")
            for rhs, x, y in solves:
                lines.append("      { rhs = %s, ftran = %s, btran = %s }," % (lua_list(rhs, True), lua_list(x, True), lua_list(y, True)))
            lines.append("    } },")
            made += 1
    lines.append("}")
    open(out, "w").write("\n".join(lines) + "\n")
    print("cases", made)

if __name__ == "__main__":
    big = [
        (3, 3, 2, 0.3, 0.1, 6), (6, 6, 3, 0.2, 0.1, 8), (12, 12, 3, 0.0, 0.1, 8), (12, 12, 3, 0.5, 0.1, 6),
        (30, 30, 3, 0.0, 0.1, 6), (30, 30, 4, 0.3, 0.1, 6), (30, 30, 10, 0.0, 0.0, 4),
        (80, 80, 3, 0.0, 0.1, 4), (80, 80, 3, 0.6, 0.2, 4), (80, 40, 6, 0.1, 0.0, 3),
        (200, 200, 3, 0.0, 0.1, 3), (200, 200, 3, 0.5, 0.1, 2), (60, 0, 30, 0.0, 0.0, 2),
        (400, 400, 3, 0.0, 0.1, 2),
    ]
    small = [(4, 3, 2.5, 0.25, 0.2, 2), (9, 6, 3, 0.1, 0.1, 2), (14, 8, 3.5, 0.0, 0.1, 1)]
    main(sys.argv[1], small if len(sys.argv) > 2 and sys.argv[2] == "small" else big)
