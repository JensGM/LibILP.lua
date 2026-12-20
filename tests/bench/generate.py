"""Generates the benchmark MIPs of tests/bench/ as .mps files in tests/bench/models/.

    tests/.venv/bin/python tests/bench/generate.py

Three families, fixed seeds, built with highspy and written with HiGHS's own
MPS writer so that native HiGHS and the port read the same file:

  lot_<size>_s<seed>   multi-item production planning over T periods (the kind
                       of model the first user of LibILP builds):
                         x[p,t]  integer production of item p in period t, 0..30
                         z1,z2   sales at full and at discounted price (continuous,
                                 bounded by the period's demand)
                         s[p,t]  inventory (continuous)
                         y[p,t]  binary set-up of item p in period t
                         c[t]    cash at the end of period t (continuous, >= 0)
                       rows: inventory balance per item and period
                         s[p,t-1] + x[p,t] - z1[p,t] - z2[p,t] - s[p,t] = 0;
                       big-M per item and period, M = min(30, demand still to come)
                         x[p,t] - M y[p,t] <= 0;
                       cash balance per period (start cash in period 0)
                         c[t] - c[t-1] - revenue + production + set-up + holding = start;
                       budget per period: production cost + set-up cost <= B[t].
                       Objective: minimise costs - revenue (maximise profit).
                       Sizes: P x T = 5 x 12, 10 x 20, 20 x 30 (4 PT + T columns,
                       2 PT + 2 T rows: more rows per column than the other two).
  knap_<size>_s<seed>  multiple-choice knapsack: binary x[g,j], at most one item per
                       group (a row per group) and 3 knapsack rows over all items
  cfl_<size>_s<seed>   capacitated facility location, binary open y[f], continuous
                       x[f,c] (fraction of customer c served by f, only from its 4
                       nearest facilities): demand rows, capacity rows sum d x <= cap y.

Sizes: small (about 100 rows x 300 columns), medium (300 x 1,000), large
(800 x 3,000). Each model is solved once natively (threads=1) and only those
solved to optimality in under KEEP_SECONDS are kept; when one is not, the
next seed is tried. tests/bench/models/generated.json records every model
generated, its size, the native time and whether it was kept.

Parameters were chosen by trial (on 2026-11-24) so that native HiGHS solves
the models in seconds: with tighter budgets, larger production bounds or
integer sales, most lot-sizing seeds were not solved in 15 to 60 s natively.
"""
import json
import os
import random
import sys
import time

import highspy
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "models")
KEEP_SECONDS = 20.0
INF = highspy.kHighsInf


class Builder:
    def __init__(self):
        self.lb, self.ub, self.cost, self.integ, self.names = [], [], [], [], []
        self.rows = []  # (lower, upper, {col: value})

    def col(self, name, lb, ub, cost=0.0, integer=False):
        self.names.append(name)
        self.lb.append(lb)
        self.ub.append(ub)
        self.cost.append(cost)
        self.integ.append(integer)
        return len(self.names) - 1

    def row(self, lower, upper, coeffs):
        self.rows.append((lower, upper, coeffs))

    def lp(self):
        lp = highspy.HighsLp()
        n = len(self.names)
        lp.num_col_ = n
        lp.num_row_ = len(self.rows)
        lp.col_cost_ = np.array(self.cost, dtype=np.double)
        lp.col_lower_ = np.array(self.lb, dtype=np.double)
        lp.col_upper_ = np.array(self.ub, dtype=np.double)
        lp.row_lower_ = np.array([r[0] for r in self.rows], dtype=np.double)
        lp.row_upper_ = np.array([r[1] for r in self.rows], dtype=np.double)
        # column-wise matrix
        cols = [[] for _ in range(n)]
        for i, (_, _, coeffs) in enumerate(self.rows):
            for j, v in sorted(coeffs.items()):
                if v != 0:
                    cols[j].append((i, v))
        start, index, value = [0], [], []
        for j in range(n):
            for i, v in cols[j]:
                index.append(i)
                value.append(v)
            start.append(len(index))
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = np.array(start, dtype=np.int32)
        lp.a_matrix_.index_ = np.array(index, dtype=np.int32)
        lp.a_matrix_.value_ = np.array(value, dtype=np.double)
        lp.integrality_ = [highspy.HighsVarType.kInteger if k else highspy.HighsVarType.kContinuous
                           for k in self.integ]
        lp.col_names_ = self.names
        lp.row_names_ = ["r%d" % i for i in range(len(self.rows))]
        return lp


def lot_sizing(P, T, seed, start_cash, budget=(250, 450), cap=60, setups=(60, 250)):
    rnd = random.Random(seed)
    b = Builder()
    price = [rnd.randint(20, 60) for _ in range(P)]
    discount = [round(price[p] * rnd.uniform(0.5, 0.8)) for p in range(P)]
    unit = [round(price[p] * rnd.uniform(0.35, 0.6)) for p in range(P)]
    hold = [rnd.randint(1, 3) for _ in range(P)]
    setup = [rnd.randint(setups[0], setups[1]) for _ in range(P)]
    d1 = {(p, t): rnd.randint(0, 25) for p in range(P) for t in range(T)}
    d2 = {(p, t): rnd.randint(0, 15) for p in range(P) for t in range(T)}
    x, z1, z2, s, y, c = {}, {}, {}, {}, {}, {}
    for t in range(T):
        for p in range(P):
            x[p, t] = b.col("x_%d_%d" % (p, t), 0, cap, unit[p], True)
            z1[p, t] = b.col("z1_%d_%d" % (p, t), 0, d1[p, t], -price[p])
            z2[p, t] = b.col("z2_%d_%d" % (p, t), 0, d2[p, t], -discount[p])
            s[p, t] = b.col("s_%d_%d" % (p, t), 0, 200, hold[p])
            y[p, t] = b.col("y_%d_%d" % (p, t), 0, 1, setup[p], True)
        c[t] = b.col("c_%d" % t, 0, INF)
    for t in range(T):
        for p in range(P):
            row = {x[p, t]: 1, z1[p, t]: -1, z2[p, t]: -1, s[p, t]: -1}
            if t > 0:
                row[s[p, t - 1]] = 1
            b.row(0, 0, row)
            # tight M: the production bound, never more than what can still be sold
            M = min(cap, sum(d1[p, u] + d2[p, u] for u in range(t, T)))
            b.row(-INF, 0, {x[p, t]: 1, y[p, t]: -M})
        # cash balance: c[t] - c[t-1] - revenue + costs = start cash (t = 0) or 0
        row = {c[t]: 1}
        if t > 0:
            row[c[t - 1]] = -1
        for p in range(P):
            row[z1[p, t]] = -price[p]
            row[z2[p, t]] = -discount[p]
            row[x[p, t]] = unit[p]
            row[s[p, t]] = hold[p]
            row[y[p, t]] = setup[p]
        start = start_cash if t == 0 else 0.0
        b.row(start, start, row)
        # budget: production and set-up spending in the period
        row = {}
        for p in range(P):
            row[x[p, t]] = unit[p]
            row[y[p, t]] = setup[p]
        b.row(-INF, rnd.randint(budget[0], budget[1]) * P, row)
    return b


def knapsack(m, n, per_col, seed, fraction=0.3):
    rnd = random.Random(seed)
    b = Builder()
    cols = []
    rows = [dict() for _ in range(m)]
    for j in range(n):
        u = rnd.randint(1, 5)
        weights = {}
        for i in rnd.sample(range(m), per_col):
            weights[i] = rnd.randint(5, 40)
        # values not correlated with the weights (correlated ones are far harder)
        value = rnd.randint(10, 60)
        jj = b.col("x_%d" % j, 0, u, -float(value), True)
        cols.append(jj)
        for i, w in weights.items():
            rows[i][jj] = w
    for i in range(m):
        total = sum(w * b.ub[j] for j, w in rows[i].items())
        b.row(-INF, round(total * fraction), rows[i])
    return b


def choice_knapsack(groups, per_group, k, seed, fraction=0.5):
    """Multiple-choice multi-dimensional knapsack: binary x[g,j], at most one
    item per group (one row per group), k knapsack rows over all items."""
    rnd = random.Random(seed)
    b = Builder()
    caps = [dict() for _ in range(k)]
    for g in range(groups):
        row = {}
        for j in range(per_group):
            x = b.col("x_%d_%d" % (g, j), 0, 1, -float(rnd.randint(10, 60)), True)
            row[x] = 1
            for i in range(k):
                caps[i][x] = rnd.randint(5, 40)
        b.row(-INF, 1, row)
    for i in range(k):
        # the average item of each group would use sum/per_group
        total = sum(caps[i].values()) / per_group
        b.row(-INF, round(total * fraction), caps[i])
    return b


def facility(F, C, k, seed):
    rnd = random.Random(seed)
    b = Builder()
    fpos = [(rnd.random(), rnd.random()) for _ in range(F)]
    cpos = [(rnd.random(), rnd.random()) for _ in range(C)]
    demand = [rnd.randint(5, 35) for _ in range(C)]
    total = sum(demand)
    y = [b.col("y_%d" % f, 0, 1, rnd.randint(300, 700), True) for f in range(F)]
    cap = [round(total / F * rnd.uniform(2.0, 4.0)) for _ in range(F)]
    xs = {}
    for c in range(C):
        near = sorted(range(F), key=lambda f: (fpos[f][0] - cpos[c][0]) ** 2 + (fpos[f][1] - cpos[c][1]) ** 2)[:k]
        for f in near:
            dist = ((fpos[f][0] - cpos[c][0]) ** 2 + (fpos[f][1] - cpos[c][1]) ** 2) ** 0.5
            xs[f, c] = b.col("x_%d_%d" % (f, c), 0, 1, round(100 * dist * demand[c], 2))
    for c in range(C):
        b.row(1, 1, {xs[f, cc]: 1 for (f, cc) in xs if cc == c})
    for f in range(F):
        row = {xs[ff, c]: demand[c] for (ff, c) in xs if ff == f}
        row[y[f]] = -cap[f]
        b.row(-INF, 0, row)
    return b


# Groups: (group, how many to keep, candidates in order). Candidates are tried in
# order until the group has as many kept models as it wants; a candidate that
# native HiGHS does not solve in KEEP_SECONDS is dropped and the next seed tried.
MAX_SEEDS = 8
GROUPS = []
# lot sizing: P items, T periods, start cash, budget per item and period
for size, (P, T, cash) in (("small", (5, 12, 1500)), ("medium", (10, 20, 3000)), ("large", (20, 30, 6000))):
    GROUPS.append(("lot_" + size, 3, [
        ("lot_%s_s%d" % (size, seed),
         lambda P=P, T=T, cash=cash, seed=seed: lot_sizing(P, T, seed, cash, (450, 600), 30, (20, 80)))
        for seed in range(1, MAX_SEEDS + 1)]))
# knapsack type: multiple-choice knapsack with 3 knapsack rows (the plain
# multi-dimensional knapsack of `knapsack` above, with 100 to 800 rows, was not
# solved by native HiGHS in 25 s for any of the 7 seeds tried at the small size)
for size, (G, per) in (("small", (100, 3)), ("medium", (300, 3)), ("large", (750, 4))):
    GROUPS.append(("knap_" + size, 1, [
        ("knap_%s_s%d" % (size, seed), lambda G=G, per=per, seed=seed: choice_knapsack(G, per, 3, 100 + seed))
        for seed in range(1, MAX_SEEDS + 1)]))
for size, (F, C) in (("small", (15, 85)), ("medium", (40, 260)), ("large", (100, 700))):
    GROUPS.append(("cfl_" + size, 1, [
        ("cfl_%s_s%d" % (size, seed), lambda F=F, C=C, seed=seed: facility(F, C, 4, 200 + seed))
        for seed in range(1, MAX_SEEDS + 1)]))


def main():
    os.makedirs(OUT, exist_ok=True)
    only = sys.argv[1] if len(sys.argv) > 1 else None
    record_path = os.path.join(OUT, "generated.json")
    records = {}
    if os.path.exists(record_path):
        with open(record_path) as fh:
            records = json.load(fh)
    for group, want, candidates in GROUPS:
        if only and only not in group:
            continue
        for name in [k for k in records if k.startswith(group + "_s")]:
            del records[name]
        kept = 0
        for name, make in candidates:
            if kept >= want:
                break
            rec = generate_one(name, make)
            records[name] = rec
            kept += rec["kept"] and 1 or 0
            print(name, rec, flush=True)
            with open(record_path, "w") as fh:
                json.dump(records, fh, indent=1, sort_keys=True)


def generate_one(name, make):
    """Writes the model, solves the written file once natively, keeps or deletes it."""
    b = make()
    lp = b.lp()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.passModel(lp)
    path = os.path.join(OUT, name + ".mps")
    h.writeModel(path)
    # solve what was written, as the benchmark will
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", 25.0)
    h.readModel(path)
    t0 = time.perf_counter()
    h.run()
    dt = time.perf_counter() - t0
    info = h.getInfo()
    status = h.modelStatusToString(h.getModelStatus())
    keep = status == "Optimal" and dt < KEEP_SECONDS
    rec = {
        "rows": lp.num_row_, "cols": lp.num_col_, "int": sum(1 for k in b.integ if k),
        "nnz": len(lp.a_matrix_.value_), "native_seconds_1thread": round(dt, 4),
        "status": status, "objective": info.objective_function_value,
        "nodes": info.mip_node_count, "lp_iterations": info.simplex_iteration_count,
        "kept": keep,
    }
    if not keep:
        os.remove(path)
    return rec


if __name__ == "__main__":
    main()
