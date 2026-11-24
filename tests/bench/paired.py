"""Paired timings: for each (interpreter, problem), native HiGHS (threads=1)
immediately before and after the Lua runs, all three pinned to the same CPU.

    tests/.venv/bin/python tests/bench/paired.py --cpus 2,10,12,14 \
        --interps lua5.1,luajit-joff --problems planner_1,planner_2,lot_small_s1,...

Workers: one per CPU given (each a performance-core thread of its own
physical core); they take the tasks in order (interpreter-major, then the
problems in the order given) from one queue. Each step is a separate process
started with `taskset -c CPU`:

    highs.py --threads 1 --cpu CPU --out paired/<interp>/<problem>.native-before.json <problem>
    <interp> tests/bench/bench.lua --cpu CPU --out paired/<interp>/<problem>.lua.json <problem>
    highs.py --threads 1 --cpu CPU --out paired/<interp>/<problem>.native-after.json <problem>

Both scripts record, at the start and end of every run, the load average,
the package temperature and the pinned CPU's current frequency. Nothing is
discarded here; report.py computes the ratio against the mean of the two
native times and flags a problem whose two native times differ by over 15 %.
A task whose three files all exist is skipped (so a stopped run can resume).
"""
import argparse
import os
import queue
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PY = os.path.join(ROOT, "tests", ".venv", "bin", "python")
INTERPS = {
    "lua5.1": ["lua-5.1", "-e", "dofile('tests/bit51.lua')"],
    "luajit-joff": ["luajit", "-joff"],
    "luajit": ["luajit"],
    "lua5.5": ["lua"],
}
LOCK = threading.Lock()


def log(dirname, text):
    with LOCK:
        line = "%s %s load %s\n" % (time.strftime("%H:%M:%S"), text, open("/proc/loadavg").read().split()[0])
        with open(os.path.join(dirname, "log.txt"), "a") as fh:
            fh.write(line)
        sys.stderr.write(line)


def run(cmd, logfile, timeout):
    with open(logfile, "a") as fh:
        try:
            return subprocess.run(cmd, cwd=ROOT, stdout=fh, stderr=fh, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            fh.write("TIMEOUT after %d s\n" % timeout)
            return "timeout"


def worker(cpu, tasks, out_dir, args):
    while True:
        try:
            interp, problem = tasks.get_nowait()
        except queue.Empty:
            return
        d = os.path.join(out_dir, interp + (("-" + args.mode) if args.mode else ""))
        os.makedirs(d, exist_ok=True)
        base = os.path.join(d, problem)
        files = [base + ".native-before.json", base + ".lua.json", base + ".native-after.json"]
        if all(os.path.exists(f) for f in files):
            log(out_dir, "SKIP %s %s (done)" % (interp, problem))
            continue
        # claim the task, so that two paired.py processes never run the same one
        # (a .log file means another process has started it)
        if os.path.exists(base + ".log"):
            log(out_dir, "SKIP %s %s (started elsewhere)" % (interp, problem))
            continue
        try:
            os.close(os.open(base + ".claim", os.O_CREAT | os.O_EXCL | os.O_WRONLY))
        except FileExistsError:
            log(out_dir, "SKIP %s %s (claimed)" % (interp, problem))
            continue
        pin = ["taskset", "-c", str(cpu)]
        native = pin + [PY, "tests/bench/highs.py", "--threads", "1", "--cpu", str(cpu), "--reps", "3"]
        extra = []
        if args.mode == "presolve-off":
            native += ["--presolve", "off"]
            extra = ["--presolve", "off"]
        elif args.mode == "async":
            extra = ["--async", "--budget", str(args.budget)]
        log(out_dir, "START %s%s %s cpu %d" % (interp, (" " + args.mode) if args.mode else "", problem, cpu))
        run(native + ["--out", files[0], problem], base + ".log", 3600)
        rc = run(pin + INTERPS[interp] + ["tests/bench/bench.lua", "--label", interp, "--cpu", str(cpu),
                                          "--limit", str(args.limit), "--out", files[1]] + extra + [problem],
                 base + ".log", args.limit * 2 + 600)
        run(native + ["--out", files[2], problem], base + ".log", 3600)
        log(out_dir, "END %s%s %s cpu %d (lua exit %s)" % (interp, (" " + args.mode) if args.mode else "",
                                                           problem, cpu, rc))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", required=True)
    ap.add_argument("--interps", required=True)
    ap.add_argument("--problems", required=True)
    ap.add_argument("--dir", default=os.path.join(HERE, "paired"))
    ap.add_argument("--limit", type=int, default=2700, help="time_limit given to the port (s)")
    ap.add_argument("--mode", default=None, choices=[None, "presolve-off", "async"],
                    help="presolve-off: presolve off on both sides; async: Lua through runAsync and pump")
    ap.add_argument("--budget", type=float, default=0.008, help="frame budget for --mode async (s)")
    ap.add_argument("--reverse", action="store_true", help="take the tasks from the end of the list")
    args = ap.parse_args()
    os.makedirs(args.dir, exist_ok=True)
    tasks = queue.Queue()
    order = [(i, p) for i in args.interps.split(",") for p in args.problems.split(",")]
    for t in (reversed(order) if args.reverse else order):
        tasks.put(t)
    threads = [threading.Thread(target=worker, args=(int(c), tasks, args.dir, args)) for c in args.cpus.split(",")]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    log(args.dir, "ALL DONE")


if __name__ == "__main__":
    main()
