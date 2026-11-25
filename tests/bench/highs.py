"""Native HiGHS timings (highspy) on the benchmark problems of tests/bench/problems.txt.

    tests/.venv/bin/python tests/bench/highs.py [--threads 1|default] [--presolve off]
                                                [--reps N] [--out FILE] [names]

names: comma-separated problem names, a trailing '*' matching a prefix (as in
bench.lua). Each configuration runs in its own process because HiGHS sets up
its thread pool once per process, on the first run.

Timed: highs.run() only (model reading excluded), wall clock by
time.perf_counter() and CPU by time.process_time() (all threads of the
process). Each problem runs at least --reps times (default 3), and short ones
more often, until about MIN_TOTAL seconds have been spent or MAX_REPS reached;
the median is reported. Runs over ONCE seconds are made once.
Options: output_flag=false, threads=1 unless --threads default, presolve as given.
"""
import argparse
import glob
import json
import os
import platform
import statistics
import sys
import time

import highspy

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
MIN_TOTAL = 1.0
MAX_REPS = 25
ONCE = 120.0


def problems():
    out = []
    with open(os.path.join(HERE, "problems.txt")) as fh:
        for line in fh:
            line = line.split("#")[0].strip()
            if not line:
                continue
            base = os.path.basename(line)
            name = base[:-4] if base.endswith(".mps") else base
            out.append((name, line))
    return out


def wanted(name, names):
    if not names:
        return True
    for pattern in names.split(","):
        if pattern.endswith("*"):
            if name.startswith(pattern[:-1]):
                return True
        elif name == pattern:
            return True
    return False


def _pkg_zone():
    for z in sorted(glob.glob("/sys/class/thermal/thermal_zone*")):
        try:
            with open(z + "/type") as fh:
                if fh.read().strip() == "x86_pkg_temp":
                    return z + "/temp"
        except OSError:
            pass
    return None


PKG_ZONE = _pkg_zone()


def _read(path):
    try:
        with open(path) as fh:
            return float(fh.read().strip())
    except (OSError, ValueError, TypeError):
        return None


def readings(cpu):
    """Load average (1 min), package temperature (C), current frequency (MHz) of the pinned CPU."""
    t = _read(PKG_ZONE) if PKG_ZONE else None
    f = _read("/sys/devices/system/cpu/cpu%d/cpufreq/scaling_cur_freq" % cpu) if cpu is not None else None
    return {"load": os.getloadavg()[0], "temp_c": t / 1000 if t else None,
            "freq_mhz": f / 1000 if f else None, "cpu": cpu}


def one_run(path, args):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    if args.threads != "default":
        h.setOptionValue("threads", int(args.threads))
    if args.presolve:
        h.setOptionValue("presolve", args.presolve)
    h.readModel(os.path.join(ROOT, path))
    load0 = os.getloadavg()
    at0 = readings(args.cpu)
    w0, c0 = time.perf_counter(), time.process_time()
    h.run()
    c1, w1 = time.process_time(), time.perf_counter()
    load1 = os.getloadavg()
    at1 = readings(args.cpu)
    info = h.getInfo()
    return {
        "loadavg_start": load0, "loadavg_end": load1, "at_start": at0, "at_end": at1,
        "started": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "wall": w1 - w0, "cpu": c1 - c0,
        "status": h.modelStatusToString(h.getModelStatus()),
        "objective": info.objective_function_value,
        "nodes": info.mip_node_count, "lp_iterations": info.simplex_iteration_count,
        "mip_gap": info.mip_gap,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", default="1")
    ap.add_argument("--presolve", default=None)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--out", default=None)
    ap.add_argument("--cpu", type=int, default=None, help="the CPU the process is pinned to (for its frequency)")
    ap.add_argument("names", nargs="?", default=None)
    args = ap.parse_args()
    label = "native-%s" % ("threads1" if args.threads == "1" else "threads" + args.threads)
    if args.presolve:
        label += "-presolve-" + args.presolve
    out_path = args.out or os.path.join(HERE, "results", label + ".json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    report = {
        "label": label, "interpreter": "HiGHS %s (highspy), native" % highspy.Highs().version(),
        "threads": args.threads, "presolve": args.presolve or "default",
        "cpu_count": os.cpu_count(), "python": platform.python_version(),
        "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "loadavg_start": os.getloadavg(), "problems": {},
    }
    for name, path in problems():
        if not wanted(name, args.names):
            continue
        runs = []
        total = 0.0
        while len(runs) < MAX_REPS:
            r = one_run(path, args)
            runs.append(r)
            total += r["wall"]
            if r["wall"] > ONCE:
                break
            if len(runs) >= args.reps and total >= MIN_TOTAL:
                break
        last = runs[-1]
        rec = dict(last)
        rec.update({
            "path": path, "n": len(runs),
            "wall": statistics.median(r["wall"] for r in runs),
            "cpu": statistics.median(r["cpu"] for r in runs),
            "walls": [r["wall"] for r in runs],
            "runs": runs,
            "same_counts_every_run": len({(r["nodes"], r["lp_iterations"]) for r in runs}) == 1,
        })
        report["problems"][name] = rec
        print("%-28s %s  wall %.4f  cpu %.4f  n %d  %s  obj %r  nodes %d  iters %d" % (
            name, label, rec["wall"], rec["cpu"], rec["n"], rec["status"], rec["objective"],
            rec["nodes"], rec["lp_iterations"]), file=sys.stderr, flush=True)
    report["loadavg_end"] = os.getloadavg()
    report["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
