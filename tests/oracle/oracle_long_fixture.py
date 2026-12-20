# One long run of HiGHS's dual simplex for the test fixture: the basis change of every iteration,
# the iterations after which HiGHS inverted, and fingerprints of solves at the end.
import sys, random
sys.path.insert(0, sys.argv[2])
from oracle_ft import run, fmt

def packing(rng, m, n, entries):
    cost = [-round(rng.uniform(0.2, 1), 3) for _ in range(n)]
    upper = [round(rng.uniform(1, 5), 2) for _ in range(m)]
    start, index, value = [0], [], []
    for j in range(n):
        for r in rng.sample(range(m), min(m, 2 + rng.randrange(2 * entries - 1))):
            sign = -1 if rng.random() < 0.15 else 1
            index.append(r); value.append(sign * round(rng.uniform(0.1, 2), 2))
        start.append(len(index))
    return cost, upper, start, index, value

def wrap(prefix, xs, is_float, width=116, pad="            "):
    items = [repr(float(x)) if is_float else str(int(x)) for x in xs]
    lines, cur = [], prefix + "{ "
    for i, it in enumerate(items):
        piece = it + (", " if i < len(items) - 1 else "")
        if len(cur) + len(piece) > width:
            lines.append(cur.rstrip()); cur = pad + piece
        else:
            cur += piece
    lines.append(cur + " },")
    return lines

def main(out, m, n, entries, K):
    for seed in range(8, 40):
        rng = random.Random(seed)
        cost, upper, start, index, value = packing(rng, m, n, entries)
        prev = list(range(n, n + m))
        rows, entering, leaving, inverts = [], [], [], []
        ok = True
        for k in range(1, K + 1):
            iters, order, _, status = run(m, n, cost, upper, start, index, value, k)
            if iters != k:
                ok = False; break
            new = set(order) - set(prev); old = set(prev) - set(order)
            assert len(new) == 1 and len(old) == 1
            q = new.pop(); row = order.index(q)
            if sum(1 for i in range(m) if order[i] != prev[i]) != 1:
                inverts.append(k - 1)
            rows.append(row); entering.append(q); leaving.append(old.pop())
            prev = order
        if not ok:
            continue
        if not any(i % 50 for i in inverts):
            print("seed", seed, "inverts", inverts, "- all at the minimum number of updates, next"); continue
        r1 = [0.0] * m; r1[rng.randrange(m)] = 1.0
        r2 = [round(rng.uniform(-4, 4), 3) for _ in range(m)]
        iters, order, solves, status = run(m, n, cost, upper, start, index, value, K, [r1, r2])
        assert order == prev
        def finger(xs):
            s, q = 0.0, 0.0
            for x in xs:
                s += x; q += x * x
            return s, q
        L = ["local highs_long_run = {"]
        L.append("    num_row = %d, num_col = %d," % (m, n))
        L += wrap("    start = ", start, False)
        L += wrap("    index = ", index, False)
        L += wrap("    value = ", value, True)
        L += wrap("    cost = ", cost, True)
        L += wrap("    row_upper = ", upper, True)
        L += wrap("    rows = ", rows, False)
        L += wrap("    entering = ", entering, False)
        L += wrap("    leaving = ", leaving, False)
        L += wrap("    inverts = ", inverts, False)
        L += wrap("    order = ", order, False)
        L.append("    solves = {")
        for name, (rhs, x, y) in zip(("unit", "dense"), solves):
            nz = [i for i in range(m) if rhs[i] != 0]
            L.append("        {")
            if len(nz) == 1:
                L.append("            unit = %d," % nz[0])
            else:
                L += wrap("            rhs = ", rhs, True, pad="                ")
            fs, fq = finger(x); bs, bq = finger(y)
            L.append("            ftran_sum = %r, ftran_squares = %r," % (float(fs), float(fq)))
            L.append("            btran_sum = %r, btran_squares = %r," % (float(bs), float(bq)))
            L.append("        },")
        L.append("    },")
        L.append("}")
        open(out, "w").write("\n".join(L) + "\n")
        print("seed", seed, "inverts", inverts, "written")
        return

main(sys.argv[1], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
