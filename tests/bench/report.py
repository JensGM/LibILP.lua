"""Prints the benchmark tables (Markdown) from the JSON files in tests/bench/results/.

    tests/.venv/bin/python tests/bench/report.py [results-dir]

Files: native-*.json from highs.py; <label>[.<chunk>].json from bench.lua (a
column's problems may be spread over several files, one per process: they are
merged by label, mode and presolve setting).

"Same work" for a problem and a Lua column: the same model status, objective
within 1e-6 (relative), the same node count and the same LP iteration count as
native HiGHS with threads=1. Ratios are Lua wall time / native one-thread wall
time (medians of the runs). The summary takes the geometric mean, minimum and
maximum of the ratios over the problems where the column did the same work.
"""
import glob
import json
import math
import os
import statistics
import sys

import highspy

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
LUA_COLUMNS = ["luajit", "luajit-joff", "lua5.1", "lua5.5"]
REPRESENTATIVE = ["lseu", "lot_small_s3", "cfl_medium_s1"]
# Lua wall times include about 1.6 ms of reading the clock (io.popen of date);
# the summary also gives the ratios over the problems that take at least BIG
# seconds natively, where that is negligible.
BIG = 0.05


# The laptop was suspended from 19:31:38 to 19:56:52 (local time) on
# 2026-11-24 while runs were going on; a run whose wall time exceeds its CPU
# time by more than SLEEP_GAP seconds spans that suspension and is discarded
# (the medians are taken over the remaining runs).
SLEEP_GAP = 1000.0
DISCARDED = []


def drop_sleep(name, key, rec):
    runs = rec.get("runs")
    if not runs:
        return rec
    good = [r for r in runs if not (r.get("wall") and r.get("cpu") is not None and r["wall"] - r["cpu"] > SLEEP_GAP)]
    if len(good) == len(runs):
        return rec
    DISCARDED.append((key, name, len(runs) - len(good), len(good)))
    if not good:
        return None
    rec = dict(rec)
    rec["runs"] = good
    rec["n"] = len(good)
    rec["wall"] = statistics.median(r["wall"] for r in good)
    rec["cpu"] = statistics.median(r["cpu"] for r in good)
    return rec


def load_files(pattern):
    out = []
    for path in sorted(glob.glob(pattern)):
        with open(path) as fh:
            out.append((path, json.load(fh)))
    return out


# Load average above which a figure is marked as taken under load.
UNDER_LOAD = 8.0


def chunk_loads(results_dir):
    """The 1-minute load averages log.txt recorded at the START and END of each
    chunk (label.chunk), for the result files written before bench.lua
    recorded the load itself."""
    out = {}
    path = os.path.join(results_dir, "log.txt")
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 6 and parts[0] in ("START", "END") and "load" in parts:
                k = parts.index("load")
                try:
                    out.setdefault(parts[1] + "." + parts[2], []).append(float(parts[k + 1]))
                except (ValueError, IndexError):
                    pass
    return out


def figure_load(rec, rep, chunk_load):
    """Highest 1-minute load average seen around the runs of a figure, and where it came from."""
    vals = []
    for r in rec.get("runs") or []:
        for k in ("loadavg_start", "loadavg_end"):
            if r.get(k):
                vals.append(r[k][0])
    if vals:
        return max(vals), "per run"
    if chunk_load:
        return max(chunk_load), "chunk start/end (log.txt)"
    vals = [rep[k][0] for k in ("loadavg_start", "loadavg_end") if rep.get(k)]
    if vals:
        return max(vals), "file start/end"
    return None, "not recorded"


def load(results_dir):
    columns = {}
    meta = {}
    loads = chunk_loads(results_dir)
    for path in sorted(glob.glob(os.path.join(results_dir, "*.json"))):
        with open(path) as fh:
            rep = json.load(fh)
        chunk = os.path.basename(path)[:-5]
        for name in list(rep["problems"]):
            rp = rep["problems"][name]
            rp["load"], rp["load_source"] = figure_load(rp, rep, loads.get(chunk))
            rec = drop_sleep(name, rep["label"] + " (" + os.path.basename(path) + ")", rp)
            if rec is None:
                del rep["problems"][name]
            else:
                rec["file"] = os.path.basename(path)
                rec["file_started"] = rep.get("started")
                rec["tick_sites"] = rep.get("tick_sites")
                rep["problems"][name] = rec
        label = rep["label"]
        if label.startswith("native"):
            key = label
        else:
            key = label
            if rep.get("mode") == "async":
                key += "-async"
            if rep.get("presolve", "default") != "default":
                key += "-presolve-" + rep["presolve"]
            if not rep.get("sample_memory", True):
                key += "-nosample"
        col = columns.setdefault(key, {})
        col.update(rep["problems"])
        m = meta.setdefault(key, {"interpreter": rep.get("interpreter"), "loads": [], "files": [],
                                  "mem_after_load_kb": [], "shim": rep.get("shim"),
                                  "failed": rep.get("files_failed_to_load"), "file_info": [],
                                  "bit_source": rep.get("bit_source")})
        m["files"].append(os.path.basename(path))
        m["file_info"].append((os.path.basename(path), rep.get("started"), rep.get("finished"),
                               rep.get("tick_sites"), len(rep["problems"])))
        for l in rep.get("load", []):
            m["loads"].append(l)
        if rep.get("mem_after_load_kb"):
            m["mem_after_load_kb"].append(rep["mem_after_load_kb"])
    return columns, meta


def order():
    names = []
    with open(os.path.join(HERE, "problems.txt")) as fh:
        for line in fh:
            line = line.split("#")[0].strip()
            if line:
                base = os.path.basename(line)
                names.append((base[:-4] if base.endswith(".mps") else base, line))
    return names


def sizes(names):
    out = {}
    for name, path in names:
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.readModel(os.path.join(ROOT, path))
        lp = h.getLp()
        integ = sum(1 for t in lp.integrality_ if t != highspy.HighsVarType.kContinuous)
        out[name] = (lp.num_row_, lp.num_col_, integ, len(lp.a_matrix_.value_))
    return out


def same_work(lua, nat):
    if not lua or not nat or lua.get("error"):
        return False
    if lua.get("status") != nat.get("status"):
        return False
    a, b = lua.get("objective"), nat.get("objective")
    if a is None or b is None or abs(a - b) > 1e-6 * max(1.0, abs(b)):
        return False
    return int(lua.get("nodes", -1)) == int(nat["nodes"]) and \
        int(lua.get("lp_iterations", -1)) == int(nat["lp_iterations"])


def fmt_t(t):
    if t is None:
        return "-"
    if t >= 100:
        return "%.0f" % t
    if t >= 10:
        return "%.1f" % t
    if t >= 1:
        return "%.2f" % t
    if t >= 0.01:
        return "%.3f" % t
    return "%.4f" % t


def fmt_r(r):
    if r is None:
        return "-"
    return "%.0f" % r if r >= 100 else "%.1f" % r


def lmark(rec):
    """' [L 12]': the highest 1-minute load average around the figure's runs."""
    l = rec.get("load")
    if l is None:
        return " [L ?]"
    return " [L %.0f]" % l


def geomean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


PAIRED_ORDER = ["lua5.1", "luajit-joff", "luajit", "lua5.5"]


def span(values, fmt):
    values = [v for v in values if v is not None]
    if not values:
        return "?"
    lo, hi = min(values), max(values)
    return (fmt % lo) if fmt % lo == fmt % hi else (fmt % lo + "-" + fmt % hi)


def conditions(runs):
    """'L 6-7, 91-94 C, 3600-3800 MHz': load, package temperature and pinned CPU's
    frequency over the start and end readings of the runs."""
    rs = []
    for r in runs or []:
        for k in ("at_start", "at_end"):
            if r.get(k):
                rs.append(r[k])
    return "L %s, %s C, %s MHz" % (span([x.get("load") for x in rs], "%.0f"),
                                   span([x.get("temp_c") for x in rs], "%.0f"),
                                   span([x.get("freq_mhz") for x in rs], "%.0f"))


def paired_report(paired_dir):
    """Tables of the paired runs of paired.py: native before, Lua, native after, same CPU."""
    p = print
    names = order()
    size = sizes(names)
    rows = {}
    for interp in PAIRED_ORDER:
        d = os.path.join(paired_dir, interp)
        if not os.path.isdir(d):
            continue
        for name, _ in names:
            files = [os.path.join(d, name + s) for s in (".native-before.json", ".lua.json", ".native-after.json")]
            got = []
            for f in files:
                if os.path.exists(f):
                    with open(f) as fh:
                        rep = json.load(fh)
                    got.append((rep, rep["problems"].get(name)))
                else:
                    got.append((None, None))
            if got[1][1] is None and got[0][1] is None:
                continue
            rows.setdefault(interp, []).append((name, got))
    p("| problem | rows x cols (int) | interp | Lua started | tick sites | native before (s) | native after (s) "
      "| before/after differ | Lua wall (s) | runs | ratio to mean native | same work | Lua runs: conditions "
      "| native runs: conditions |")
    p("|" + "---|" * 14)
    summary = {}
    summary_all = {}
    summary_all_named = {}
    for interp in PAIRED_ORDER:
        for name, got in rows.get(interp, []):
            (rb, nb), (rl, lr), (ra, na) = got
            r_, c_, i_, z_ = size[name]
            nb_w = nb["wall"] if nb else None
            na_w = na["wall"] if na else None
            nat = [x for x in (nb_w, na_w) if x is not None]
            mean = sum(nat) / len(nat) if nat else None
            differ = "-"
            if nb_w and na_w:
                d = abs(nb_w - na_w) / min(nb_w, na_w)
                differ = ("%.0f %%" % (100 * d)) + (" FLAG" if d > 0.15 else "")
            if lr is None:
                p("| %s | %d x %d (%d) | %s | running or not started | | %s | %s | %s | - | | | | | |" % (
                    name, r_, c_, i_, interp, fmt_t(nb_w), fmt_t(na_w), differ))
                continue
            runs = lr.get("runs") or []
            started = (runs[0].get("started") if runs else None) or "?"
            if lr.get("error"):
                lua_cell, ratio, same = "error: " + lr["error"].splitlines()[0][:120], "-", "-"
            elif lr.get("status") == "Time limit reached":
                lua_cell, ratio, same = "over %s (stopped)" % fmt_t(lr["wall"]), "-", "-"
            else:
                lua_cell = fmt_t(lr["wall"])
                ok = same_work(lr, nb) if nb else False
                same = "yes" if ok else "NO"
                ratio = fmt_r(lr["wall"] / mean) if mean else "-"
                if mean:
                    summary_all.setdefault(interp, []).append(lr["wall"] / mean)
                    summary_all_named.setdefault(interp, []).append((name, lr["wall"] / mean))
                if ok and mean:
                    summary.setdefault(interp, []).append((name, lr["wall"] / mean))
            # native files keep the readings of every run ("runs"), older ones of the last run only
            nat_runs = []
            for n in (nb, na):
                if n:
                    nat_runs += n.get("runs") or [n]
            p("| %s | %d x %d (%d) | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                name, r_, c_, i_, interp, started.replace("2026-11-24T", ""), rl.get("tick_sites"),
                fmt_t(nb_w), fmt_t(na_w), differ, lua_cell, lr.get("n"), ratio, same,
                conditions(runs), conditions(nat_runs)))
    p()
    p("Same work: status, objective (1e-6 relative), nodes and LP iterations equal to the native run before. "
      "Ratio: Lua median wall / mean of the two native medians. FLAG: the two native times differ by more "
      "than 15 %.\n")
    p("| interp | problems with the same work | geometric mean ratio | min | max "
      "| all finished problems (work may differ): n, geometric mean, min, max |")
    p("|---|---|---|---|---|---|")
    for interp in PAIRED_ORDER:
        rs = summary.get(interp)
        al = summary_all.get(interp)
        if rs or al:
            vals = [r for _, r in rs] if rs else []
            p("| %s | %d | %s | %s | %s | %s |" % (
                interp, len(vals), fmt_r(geomean(vals)),
                ("%s (%s)" % (fmt_r(min(vals)), min(rs, key=lambda x: x[1])[0])) if rs else "-",
                ("%s (%s)" % (fmt_r(max(vals)), max(rs, key=lambda x: x[1])[0])) if rs else "-",
                ("%d, %s, %s, %s" % (len(al), fmt_r(geomean(al)), fmt_r(min(al)), fmt_r(max(al)))) if al else "-"))
    # the same over the planner and generated models only, and over the instances only
    gen = {n for n, path in names if not path.startswith("tests/instances")}
    for title, keep in (("planner and generated models", lambda n: n in gen),
                        ("instances of tests/instances/", lambda n: n not in gen)):
        p("\nOver the %s only:\n" % title)
        p("| interp | same work: n, geometric mean, min, max | all finished: n, geometric mean, min, max |")
        p("|---|---|---|")
        for interp in PAIRED_ORDER:
            sw = [r for n, r in summary.get(interp, []) if keep(n)]
            al = [r for n, r in summary_all_named.get(interp, []) if keep(n)]
            if sw or al:
                p("| %s | %s | %s |" % (
                    interp,
                    ("%d, %s, %s, %s" % (len(sw), fmt_r(geomean(sw)), fmt_r(min(sw)), fmt_r(max(sw)))) if sw else "-",
                    ("%d, %s, %s, %s" % (len(al), fmt_r(geomean(al)), fmt_r(min(al)), fmt_r(max(al)))) if al else "-"))
    p()
    # differences in work
    p("Where the port did not do the same work as native HiGHS (one thread):\n")
    any_ = False
    for interp in PAIRED_ORDER:
        for name, got in rows.get(interp, []):
            nb, lr = got[0][1], got[1][1]
            if lr and nb and not lr.get("error") and lr.get("status") != "Time limit reached" and not same_work(lr, nb):
                any_ = True
                p("- %s, %s: port %s obj %r nodes %s LP iter %s; native %s obj %r nodes %s LP iter %s" % (
                    interp, name, lr.get("status"), lr.get("objective"), lr.get("nodes"), lr.get("lp_iterations"),
                    nb["status"], nb["objective"], nb["nodes"], nb["lp_iterations"]))
            elif lr and lr.get("error"):
                any_ = True
                p("- %s, %s: error `%s`" % (interp, name, lr["error"].splitlines()[0][:300]))
    if not any_:
        p("- none")
    p()
    # native default threads against the paired one-thread runs
    f = os.path.join(paired_dir, "native-threadsdefault.json")
    if os.path.exists(f):
        with open(f) as fh:
            nd = json.load(fh)["problems"]
        p("#### Native, default threads (not pinned) against one thread (mean of the paired native runs)\n")
        p("| problem | one thread (s) | default threads (s) | default / one | nodes / LP iter default | same work as one thread | conditions |")
        p("|---|---|---|---|---|---|---|")
        rs = []
        for name, _ in names:
            if name not in nd:
                continue
            ones = []
            ref = None
            for interp in PAIRED_ORDER:
                for n2, got in rows.get(interp, []):
                    if n2 == name:
                        for _, rec in (got[0], got[2]):
                            if rec:
                                ones.append(rec["wall"])
                                ref = ref or rec
            if not ones:
                continue
            one = sum(ones) / len(ones)
            r = nd[name]["wall"] / one
            rs.append(r)
            p("| %s | %s | %s | %.2f | %s / %s | %s | %s |" % (
                name, fmt_t(one), fmt_t(nd[name]["wall"]), r, nd[name]["nodes"], nd[name]["lp_iterations"],
                "yes" if same_work(nd[name], ref) else "no", conditions(nd[name].get("runs"))))
        if rs:
            p("\nGeometric mean default / one thread: %.2f (min %.2f, max %.2f) over %d problems.\n" % (
                geomean(rs), min(rs), max(rs), len(rs)))
    # presolve off and spread over frames (paired.py --mode)
    for mode in ("presolve-off", "async"):
        for interp in PAIRED_ORDER:
            d = os.path.join(paired_dir, interp + "-" + mode)
            if not os.path.isdir(d):
                continue
            p("#### %s, %s\n" % (interp, mode))
            if mode == "presolve-off":
                p("| problem | native before (s) | native after (s) | nodes / LP iter native | Lua wall (s) | runs "
                  "| nodes / LP iter Lua | ratio to mean native | same work | Lua conditions |")
                p("|" + "---|" * 10)
            else:
                p("| problem | budget (s) | native sync before / after (s) | Lua spread total wall (s) | frames "
                  "| work in pump (CPU s) | mean slice (ms) | longest slice (ms) | same work "
                  "| calculated in game at 60 fps: frames / 60 (s) | Lua conditions |")
                p("|" + "---|" * 11)
            for name, _ in names:
                fs = [os.path.join(d, name + s) for s in (".native-before.json", ".lua.json", ".native-after.json")]
                if not os.path.exists(fs[1]):
                    continue
                recs = []
                for f in fs:
                    if os.path.exists(f):
                        with open(f) as fh:
                            recs.append(json.load(fh)["problems"].get(name))
                    else:
                        recs.append(None)
                nb, lr, na = recs
                if not lr:
                    continue
                if lr.get("error"):
                    p("| %s | error: %s |" % (name, lr["error"].splitlines()[0][:200]))
                    continue
                nat = [x["wall"] for x in (nb, na) if x]
                mean = sum(nat) / len(nat) if nat else None
                ok = "yes" if nb and same_work(lr, nb) else "NO"
                if mode == "presolve-off":
                    p("| %s | %s | %s | %s / %s | %s | %s | %s / %s | %s | %s | %s |" % (
                        name, fmt_t(nb["wall"]) if nb else "-", fmt_t(na["wall"]) if na else "-",
                        nb["nodes"] if nb else "-", nb["lp_iterations"] if nb else "-", fmt_t(lr["wall"]), lr.get("n"),
                        lr.get("nodes"), lr.get("lp_iterations"), fmt_r(lr["wall"] / mean) if mean else "-", ok,
                        conditions(lr.get("runs"))))
                else:
                    p("| %s | %s | %s / %s | %s | %d | %s | %.1f | %.1f | %s | %s | %s |" % (
                        name, lr.get("frame_budget"), fmt_t(nb["wall"]) if nb else "-",
                        fmt_t(na["wall"]) if na else "-", fmt_t(lr["wall"]), lr["frames"], fmt_t(lr["work_cpu"]),
                        lr["mean_frame"] * 1000, lr["max_frame"] * 1000, ok, fmt_t(lr["frames"] / 60.0),
                        conditions(lr.get("runs"))))
            p()
    # memory and load time of the paired Lua runs
    p("| problem | interp | memory before (MiB) | peak (MiB) | end (MiB) | library load (s, median of 3) |")
    p("|---|---|---|---|---|---|")
    for interp in PAIRED_ORDER:
        for name, got in rows.get(interp, []):
            rl, lr = got[1]
            if lr and lr.get("mem_peak_kb"):
                p("| %s | %s | %.1f | %.1f | %.1f | %.3f |" % (
                    name, interp, lr["mem_before_kb"] / 1024, lr["mem_peak_kb"] / 1024, lr["mem_end_kb"] / 1024,
                    rl.get("load_wall_median") or 0))
    p()


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--paired":
        paired_report(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "paired"))
        return
    results_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results")
    columns, meta = load(results_dir)
    names = order()
    size = sizes(names)
    nat1 = columns.get("native-threads1", {})
    natd = columns.get("native-threadsdefault", {})
    lua_cols = [c for c in LUA_COLUMNS if c in columns]
    p = print

    p("## Columns\n")
    for key in sorted(columns):
        m = meta[key]
        p("- `%s`: %s (%d problems; files %s)" % (key, m["interpreter"], len(columns[key]), ", ".join(m["files"])))
    p()

    # per-problem table
    def table(title, subset):
        p("### " + title + "\n")
        head = ["problem", "rows", "cols", "int", "nnz", "nodes", "LP iter", "native 1 thr (s)", "native default thr (s)"]
        for c in lua_cols:
            head += [c + " (s)", "ratio"]
        p("| " + " | ".join(head) + " |")
        p("|" + "---|" * len(head))
        for name in subset:
            n1 = nat1.get(name)
            if not n1:
                continue
            nd = natd.get(name)
            r, c_, i, z = size[name]
            row = [name, str(r), str(c_), str(i), str(z), str(n1["nodes"]), str(n1["lp_iterations"]),
                   fmt_t(n1["wall"]) + lmark(n1), (fmt_t(nd["wall"]) + lmark(nd)) if nd else "-"]
            for c in lua_cols:
                lr = columns[c].get(name)
                if not lr:
                    row += ["-", "-"]
                    continue
                if lr.get("error"):
                    row += ["error", "-"]
                    continue
                mark = "" if same_work(lr, n1) else " (*)"
                once = " (1 run)" if lr.get("n") == 1 else ""
                if lr.get("status") == "Time limit reached":
                    row += ["over %s%s%s" % (fmt_t(lr["wall"]), mark, lmark(lr)), "-"]
                    continue
                row += [fmt_t(lr["wall"]) + once + mark + lmark(lr), fmt_r(lr["wall"] / n1["wall"])]
            p("| " + " | ".join(row) + " |")
        p()

    inst = [n for n, path in names if path.startswith("tests/instances")]
    gen_lot = [n for n, path in names if n.startswith("lot_")]
    gen_other = [n for n, path in names if n.startswith("knap_") or n.startswith("cfl_")]
    table("Generated lot-sizing models", gen_lot)
    table("Generated knapsack and facility-location models", gen_other)
    table("Instances of tests/instances/", inst)
    p("(*) the port did not do the same work as native HiGHS with one thread (see the list below). "
      "[L n]: the highest 1-minute load average recorded around the figure's runs (per run where "
      "recorded, else at the start and end of the process's chunk); above %.0f the figure was taken "
      "under load and is to be repeated on a quiet machine.\n" % UNDER_LOAD)

    # summary
    p("### Summary: Lua wall time / native one-thread wall time\n")
    p("| column | problems (same work) | geometric mean | min | max | lot-sizing geo. mean | instances geo. mean "
      "| problems with native >= %.2f s: n, geo. mean, min, max |" % BIG)
    p("|---|---|---|---|---|---|---|---|")
    for c in lua_cols:
        ratios, lot, ins, big = [], [], [], []
        for name, _ in names:
            lr, n1 = columns[c].get(name), nat1.get(name)
            if same_work(lr, n1):
                ratio = lr["wall"] / n1["wall"]
                ratios.append(ratio)
                (lot if name.startswith("lot_") else ins if name in inst else []).append(ratio)
                if n1["wall"] >= BIG:
                    big.append(ratio)
        if ratios:
            p("| %s | %d of %d | %s | %s | %s | %s | %s | %d, %s, %s, %s |" % (
                c, len(ratios), len(columns[c]), fmt_r(geomean(ratios)), fmt_r(min(ratios)),
                fmt_r(max(ratios)), fmt_r(geomean(lot)), fmt_r(geomean(ins)), len(big),
                fmt_r(geomean(big)), fmt_r(min(big) if big else None), fmt_r(max(big) if big else None)))
    # native default against one thread
    rs = []
    for name, _ in names:
        if name in nat1 and name in natd:
            rs.append(natd[name]["wall"] / nat1[name]["wall"])
    if rs:
        p("| native default threads / one thread | %d | %.2f | %.2f | %.2f | | |" % (
            len(rs), geomean(rs), min(rs), max(rs)))
    p()
    # weighted by time: total time over the problems with same work in every Lua column
    common = [n for n, _ in names if n in nat1 and all(same_work(columns[c].get(n), nat1[n]) for c in lua_cols)]
    if common:
        tot1 = sum(nat1[n]["wall"] for n in common)
        line = "Totals over the %d problems where every Lua column did the same work: native 1 thread %.2f s" % (
            len(common), tot1)
        for c in lua_cols:
            tc = sum(columns[c][n]["wall"] for n in common)
            line += "; %s %.0f s (%.0f x)" % (c, tc, tc / tot1)
        p(line + ".\n")

    # differences in work and failures
    p("### Where the port did not do the same work, or failed\n")
    any_ = False
    for c in lua_cols:
        for name, _ in names:
            lr, n1 = columns[c].get(name), nat1.get(name)
            if lr is None or n1 is None:
                continue
            if not same_work(lr, n1):
                any_ = True
                if lr.get("error"):
                    p("- %s, %s: error: `%s`" % (c, name, lr["error"].splitlines()[0][:300]))
                else:
                    p("- %s, %s: port %s obj %r nodes %s LP iter %s; native %s obj %r nodes %s LP iter %s" % (
                        c, name, lr.get("status"), lr.get("objective"), lr.get("nodes"), lr.get("lp_iterations"),
                        n1["status"], n1["objective"], n1["nodes"], n1["lp_iterations"]))
    for name, _ in names:
        n1, nd = nat1.get(name), natd.get(name)
        if n1 and nd and (n1["nodes"] != nd["nodes"] or n1["lp_iterations"] != nd["lp_iterations"]):
            any_ = True
            p("- native default threads, %s: nodes %s LP iter %s (one thread: %s, %s)" % (
                name, nd["nodes"], nd["lp_iterations"], n1["nodes"], n1["lp_iterations"]))
    if not any_:
        p("- none")
    p()

    # CPU against wall
    p("### CPU time against wall time (sum over all problems of the column)\n")
    p("| column | wall (s) | CPU (s) |")
    p("|---|---|---|")
    for key in ["native-threads1", "native-threadsdefault"] + lua_cols:
        if key in columns:
            w = sum(v["wall"] for v in columns[key].values() if v.get("wall"))
            cpu = sum(v["cpu"] for v in columns[key].values() if v.get("cpu"))
            p("| %s | %.1f | %.1f |" % (key, w, cpu))
    p()

    # load time
    p("### Library load (all files of LibILP.toc, through tests/load.lua)\n")
    p("| column | interpreter | loads timed | median wall (s) | min | max | memory after load (KiB) |")
    p("|---|---|---|---|---|---|---|")
    for c in lua_cols:
        m = meta[c]
        ws = [l["wall"] for l in m["loads"]]
        p("| %s | %s | %d | %.3f | %.3f | %.3f | %.0f |" % (
            c, m["interpreter"], len(ws), statistics.median(ws), min(ws), max(ws),
            statistics.median(m["mem_after_load_kb"])))
    p()

    # memory
    p("### Memory (collectgarbage(\"count\"), MiB)\n")
    p("Before: after reading the model and a full collection. Peak: highest sample during the run. "
      "End: after the run and a full collection, with the solved Highs object alive.\n")
    head = ["problem"]
    for c in lua_cols:
        head += [c + " before", "peak", "end"]
    p("| " + " | ".join(head) + " |")
    p("|" + "---|" * len(head))
    for name, _ in names:
        row = [name]
        have = False
        for c in lua_cols:
            lr = columns[c].get(name)
            if lr and not lr.get("error") and lr.get("mem_peak_kb"):
                have = True
                row += ["%.1f" % (lr["mem_before_kb"] / 1024), "%.1f" % (lr["mem_peak_kb"] / 1024),
                        "%.1f" % (lr["mem_end_kb"] / 1024)]
            else:
                row += ["-", "-", "-"]
        if have:
            p("| " + " | ".join(row) + " |")
    p()

    # presolve off
    p("### Presolve off (three representative problems)\n")
    head = ["problem", "column", "presolve default (s)", "nodes / LP iter", "presolve off (s)", "nodes / LP iter",
            "ratio to native 1 thr, off"]
    p("| " + " | ".join(head) + " |")
    p("|" + "---|" * len(head))
    off_nat = columns.get("native-threads1-presolve-off", {})
    for name in REPRESENTATIVE:
        for c in ["native-threads1"] + lua_cols:
            on = columns.get(c, {}).get(name)
            key = c + "-presolve-off"
            off = columns.get(key, {}).get(name)
            if not off:
                continue
            ratio = "-"
            if not c.startswith("native") and name in off_nat:
                mark = "" if same_work(off, off_nat[name]) else " (*)"
                ratio = fmt_r(off["wall"] / off_nat[name]["wall"]) + mark
            p("| %s | %s | %s | %s / %s | %s | %s / %s | %s |" % (
                name, c, fmt_t(on["wall"]) if on else "-", on["nodes"] if on else "-",
                on["lp_iterations"] if on else "-", fmt_t(off["wall"]), off.get("nodes"), off.get("lp_iterations"),
                ratio))
    p()

    # async
    p("### Spread over frames: highs:runAsync driven by LibILP.pump, default budget\n")
    head = ["problem", "column", "synchronous (s)", "frames", "work in pump (CPU s)", "spread total (wall s)",
            "mean frame (ms)", "max frame (ms)", "work / synchronous", "same work",
            "calculated in game at 60 fps: frames / 60 (s)"]
    p("| " + " | ".join(head) + " |")
    p("|" + "---|" * len(head))
    for name in REPRESENTATIVE:
        for c in lua_cols:
            a = columns.get(c + "-async", {}).get(name)
            s = columns.get(c, {}).get(name)
            if not a:
                continue
            if a.get("error"):
                p("| %s | %s | - | error: %s |" % (name, c, a["error"].splitlines()[0][:200]))
                continue
            p("| %s | %s | %s | %d | %s | %s | %.2f | %.2f | %s | %s | %s |" % (
                name, c, fmt_t(s["wall"]) if s else "-", a["frames"], fmt_t(a["work_cpu"]), fmt_t(a["wall"]),
                a["mean_frame"] * 1000, a["max_frame"] * 1000,
                ("%.3f" % (a["work_cpu"] / s["cpu"])) if s else "-",
                "yes" if same_work(a, nat1.get(name)) else "NO",
                fmt_t(a["frames"] / 60.0)))
    p()

    # Lua 5.1: the share of the Lua-written bit library
    counts = load_files(os.path.join(HERE, "countbit", "lua5.1-countbit.json"))
    costs = load_files(os.path.join(HERE, "countbit", "bitcost-lua5.1.json"))
    if counts and costs:
        cost = costs[0][1]
        p("### Lua 5.1: estimated share of tests/bit51.lua (a `bit` written in Lua) in the time\n")
        p("Per-call CPU cost measured by tests/bench/bitcost.lua under lua-5.1 (microseconds): %s; "
          "a call of a C function of the same shape (math.max): %.3f. Calls counted by a run of "
          "bench.lua --count-bit (the counting wrapper slows that run, so its time is not used). "
          "Estimated cost of bit51 = sum over functions of calls x per-call cost; estimated saving with a "
          "C library = sum of calls x (per-call cost - C call cost).\n" % (
              ", ".join("%s %.3f" % kv for kv in sorted(cost["per_call_us"].items())), cost["c_call_us"]))
        p("| problem | bit calls (by function) | Lua 5.1 synchronous wall (s) | estimated bit51 time (s) | share | "
          "estimated saving with a C bit (s) |")
        p("|---|---|---|---|---|---|")
        for name, rec in counts[0][1]["problems"].items():
            calls = rec.get("bit_calls") or {}
            t = sum(n * cost["per_call_us"].get(f, 0) for f, n in calls.items()) / 1e6
            save = sum(n * (cost["per_call_us"].get(f, 0) - cost["c_call_us"]) for f, n in calls.items()) / 1e6
            sync = columns.get("lua5.1", {}).get(name)
            p("| %s | %s | %s | %.2f | %s | %.2f |" % (
                name, ", ".join("%s %d" % kv for kv in sorted(calls.items())), fmt_t(sync["wall"]) if sync else "-",
                t, ("%.1f %%" % (100 * t / sync["wall"])) if sync else "-", save))
        p()

    # before and after the yield points: luajit -joff, three problems
    after = load_files(os.path.join(HERE, "after", "*.json"))
    if after:
        p("### luajit -joff before and after the added yield points (H.tick() sites)\n")
        p("| problem | before: tick sites | wall (s) | nodes / LP iter | after: tick sites | wall (s) | nodes / LP iter | after / before |")
        p("|---|---|---|---|---|---|---|---|")
        for path, rep in after:
            for name in REPRESENTATIVE:
                a = rep["problems"].get(name)
                b = columns.get("luajit-joff", {}).get(name)
                if a and b:
                    p("| %s | %s | %s | %s / %s | %s | %s | %s / %s | %.2f |" % (
                        name, b.get("tick_sites") or "33 (not recorded; count at the start)", fmt_t(b["wall"]),
                        b["nodes"], b["lp_iterations"], rep.get("tick_sites"), fmt_t(a["wall"]),
                        a.get("nodes"), a.get("lp_iterations"), a["wall"] / b["wall"]))
        p()

    # drift of native timings
    drift = load_files(os.path.join(HERE, "drift", "*.json"))
    if drift:
        p("### Native one-thread timings repeated at the end (drift)\n")
        p("| problem | first (s) | at the end (s) | end / first |")
        p("|---|---|---|---|")
        for path, rep in drift:
            for name, rec in rep["problems"].items():
                if name in nat1:
                    p("| %s | %s | %s | %.2f |" % (name, fmt_t(nat1[name]["wall"]), fmt_t(rec["wall"]),
                                                    rec["wall"] / nat1[name]["wall"]))
            p("\nLoad average at the start of the repeat: %s; at its end: %s.\n" % (
                rep.get("loadavg_start"), rep.get("loadavg_end")))

    # result files: when, and which state of the library
    p("### Result files\n")
    p("| column | file | started (UTC) | finished (UTC) | H.tick() sites in src when loaded | problems |")
    p("|---|---|---|---|---|---|")
    for key in sorted(meta):
        for f, s, e, t, n in meta[key]["file_info"]:
            p("| %s | %s | %s | %s | %s | %d |" % (key, f, s, e, t if t is not None else "not recorded", n))
    p()
    if DISCARDED:
        p("Runs discarded because they spanned the suspension of 19:31:38 to 19:56:52 local time "
          "(wall time more than %d s above CPU time):\n" % SLEEP_GAP)
        for key, name, n, left in DISCARDED:
            p("- %s, %s: %d run(s) discarded, %d left" % (key, name, n, left))
        p()

    # memory sampling overhead
    for c in lua_cols:
        ns = columns.get(c + "-nosample")
        if ns:
            for name, v in ns.items():
                s = columns[c].get(name)
                if s:
                    p("Memory sampling cost, %s, %s: with sampling %s s, without %s s.\n" % (
                        c, name, fmt_t(s["wall"]), fmt_t(v["wall"])))


if __name__ == "__main__":
    main()
