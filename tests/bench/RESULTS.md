# LibILP against HiGHS on MIPs (2026-11-24)

Two sets of figures are in this file:

1. **Paired runs (from 20:40, in progress)**, the current method, below. They
   are the figures to use.
2. **The first run (18:56 to 20:08), taken under load and superseded**,
   further down. Its timings are not to be used as such. Its work counts,
   frame counts, bit-call counts and memory figures are still valid.

Nothing was measured inside the game. Every "in game" time in this file is a
calculation (frames / 60), not a measurement.

## 1. Paired runs (interim: the table grows as the runs finish)

How these were taken (tests/bench/paired.py):

- Up to six workers, each pinned with `taskset` to one thread of its own
  performance core: **CPUs 2, 6, 12 and 14** from 20:40 (physical cores 1, 3,
  6 and 7 of the i9-13900HX), and **CPUs 4 and 10** (cores 2 and 5) as well
  from 20:49. `lscpu -e` lists CPUs 0-15 as the 8 P-cores with 2 threads
  each and 16-31 as the E-cores. No two workers share a core, apart from the
  21:13-21:21 mistake noted below, and none runs on an E-core. Cores 0 and 4
  (CPUs 0, 1, 8, 9) were left to the game and the other agents. The sibling
  threads of the workers' CPUs were not reserved: other agents' unpinned
  processes and the game (`Wow.exe`, about 1.6 cores, often on CPU 11, the
  sibling of CPU 10) could run there.
- Native default threads was one unpinned run (21:13 to 21:16), taken while
  four or five pinned benchmark processes were running.
- For each problem and interpreter, on the same CPU and one right after the
  other: native HiGHS (highspy 1.16.0, threads=1, median of at least 3 runs),
  then the Lua runs (median of 3, or 1 if a run takes over 120 s), then native
  again. The ratio is the Lua median against the mean of the two native
  medians. When the two native medians differ by over 15 %, the row is marked
  FLAG.
- Every run records the 1-minute load average, the package temperature
  (x86_pkg_temp) and the pinned CPU's current frequency at its start and end.
  The "conditions" columns show the range of those readings. The machine ran
  hot: the package was at 90 to 96 C and the pinned cores at 3.1 to 3.8 GHz
  (their maximum is 5.2 GHz), so **every figure here was taken throttled**,
  the native ones as much as the Lua ones. Runs are not discarded for load or
  temperature.
- Lua 5.1 is `/usr/bin/lua-5.1` (5.1.5), with `tests/bit51.lua` loaded first.
  That is a `bit` library written in Lua, which is slower than the game's
  built-in one. It is estimated at about 6 % of the Lua 5.1 time on
  lot_small_s3 (see section 2).
- The library under src/ is being edited during the runs. "Tick sites" is
  the number of `H.tick()` calls in src/ when the run loaded the library, and
  "Lua started" is the local time of the run. Figures from different hours
  come from slightly different code.
- planner_1 and planner_2 are the planner's exported models
  (tests/bench/models/planner_*.mps). Default options are used except
  output_flag (and threads=1 natively). planner_1 is solved in presolve.

<!-- paired:start -->
State at 21:50: the Lua 5.1 and luajit-joff columns are complete for the
planner models and all generated models. Lua 5.1 is also complete for the 38
instances. The presolve-off and frame-spread runs (85 ms budget) are done
for the planner models, and native default threads for the planner and
generated models.

| problem | rows x cols (int) | interp | Lua started | tick sites | native before (s) | native after (s) | before/after differ | Lua wall (s) | runs | ratio to mean native | same work | Lua runs: conditions | native runs: conditions |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| planner_1 | 783 x 2817 (2537) | lua5.1 | 20:40:29 | 231 | 0.087 | 0.087 | 0 % | 18.1 | 3 | 208 | yes | L 6-9, 91-94 C, 3300-3600 MHz | L 6-9, 90-94 C, 3157-3800 MHz |
| planner_2 | 655 x 2193 (1977) | lua5.1 | 20:40:30 | 231 | 1.31 | 1.75 | 33 % FLAG | 242 | 1 | 158 | NO | L 7-10, 91-92 C, 3400-3700 MHz | L 6-10, 91-95 C, 3306-3600 MHz |
| lot_small_s1 | 144 x 312 (120) | lua5.1 | 20:40:27 | 231 | 0.093 | 0.087 | 7 % | 8.54 | 3 | 94.9 | yes | L 6-8, 91-96 C, 3300-3600 MHz | L 6-8, 93-94 C, 3200-3400 MHz |
| lot_small_s2 | 144 x 312 (120) | lua5.1 | 20:40:27 | 231 | 0.236 | 0.165 | 43 % FLAG | 14.0 | 3 | 69.9 | yes | L 6-8, 91-94 C, 3200-3700 MHz | L 6-8, 91-94 C, 3142-3600 MHz |
| lot_small_s3 | 144 x 312 (120) | lua5.1 | 20:40:59 | 231 | 1.24 | 1.31 | 6 % | 104 | 3 | 81.3 | yes | L 8-11, 91-94 C, 3300-3700 MHz | L 8-10, 90-93 C, 3296-3500 MHz |
| lot_medium_s1 | 440 x 1020 (400) | lua5.1 | 20:41:38 | 231 | 9.01 | 8.66 | 4 % | 409 | 1 | 46.3 | NO | L 9-15, 92-93 C, 3400-3473 MHz | L 9-15, 91-94 C, 3400-3500 MHz |
| lot_medium_s2 | 440 x 1020 (400) | lua5.1 | 20:41:43 | 231 | 5.18 | 4.87 | 6 % | 387 | 1 | 76.9 | NO | L 9-15, 93-94 C, 3300-3500 MHz | L 9-15, 91-95 C, 3200-3609 MHz |
| lot_medium_s3 | 440 x 1020 (400) | lua5.1 | 20:44:47 | 231 | 2.85 | 2.81 | 1 % | 206 | 1 | 72.8 | NO | L 11-15, 91-92 C, 3300-3400 MHz | L 10-15, 90-94 C, 3200-3600 MHz |
| lot_large_s1 | 1260 x 3030 (1200) | lua5.1 | 20:46:44 | 231 | 9.33 | 8.28 | 13 % | 1554 | 1 | 176 | NO | L 12-18, 92-93 C, 3300-3500 MHz | L 10-18, 91-93 C, 3290-3500 MHz |
| lot_large_s2 | 1260 x 3030 (1200) | lua5.1 | 20:48:47 | 231 | 8.10 | 8.31 | 3 % | 582 | 1 | 71.0 | NO | L 15-19, 91-92 C, 3400 MHz | L 15-19, 90-95 C, 3249-3800 MHz |
| lot_large_s4 | 1260 x 3030 (1200) | lua5.1 | 20:48:50 | 231 | 8.27 | 8.61 | 4 % | 691 | 1 | 81.9 | NO | L 15-22, 93 C, 3200-3400 MHz | L 15-22, 91-94 C, 3100-3500 MHz |
| knap_small_s1 | 103 x 300 (300) | lua5.1 | 20:48:57 | 231 | 0.869 | 0.862 | 1 % | 112 | 3 | 130 | NO | L 15-18, 91-94 C, 3297-3400 MHz | L 15-17, 91-95 C, 3189-3800 MHz |
| knap_medium_s1 | 303 x 900 (900) | lua5.1 | 20:54:42 | 233 | 1.84 | 1.86 | 1 % | 213 | 1 | 115 | NO | L 17-19, 93-94 C, 3400-3500 MHz | L 17-19, 91-96 C, 3300-3600 MHz |
| knap_large_s1 | 753 x 3000 (3000) | lua5.1 | 20:58:25 | 248 | 1.09 | 1.13 | 4 % | 152 | 1 | 136 | NO | L 19-22, 90-93 C, 3200-3300 MHz | L 19-22, 91-94 C, 3200-3500 MHz |
| cfl_small_s1 | 100 x 355 (15) | lua5.1 | 20:58:56 | 248 | 0.077 | 0.077 | 0 % | 12.6 | 3 | 164 | yes | L 20-21, 90-93 C, 3200-3600 MHz | L 20-21, 90-94 C, 3100-3600 MHz |
| cfl_medium_s1 | 300 x 1080 (40) | lua5.1 | 20:59:37 | 248 | 0.335 | 0.321 | 4 % | 49.8 | 3 | 152 | yes | L 21-22, 91-93 C, 3200-3500 MHz | L 21-22, 91-94 C, 3300-3700 MHz |
| cfl_large_s1 | 800 x 2900 (100) | lua5.1 | 21:00:50 | 248 | 0.836 | 0.812 | 3 % | 85.0 | 3 | 103 | yes | L 20-22, 91-94 C, 3300-3500 MHz | L 20-22, 90-94 C, 3186-3800 MHz |
| planner_1 | 783 x 2817 (2537) | luajit-joff | 21:01:03 | 248 | 0.138 | 0.082 | 68 % FLAG | 7.89 | 3 | 72.0 | yes | L 21-22, 91-94 C, 3300-3500 MHz | L 22, 91-94 C, 3041-3600 MHz |
| planner_2 | 655 x 2193 (1977) | luajit-joff | 21:01:36 | 266 | 1.20 | 1.17 | 3 % | 105 | 3 | 88.8 | NO | L 20-22, 91-94 C, 3300-3500 MHz | L 20-22, 89-94 C, 3349-3500 MHz |
| lot_small_s1 | 144 x 312 (120) | luajit-joff | 21:02:10 | 275 | 0.082 | 0.081 | 1 % | 4.08 | 3 | 49.9 | yes | L 21-22, 88-93 C, 3400-3700 MHz | L 21-22, 90-93 C, 3346-3700 MHz |
| lot_small_s2 | 144 x 312 (120) | luajit-joff | 21:02:25 | 276 | 0.160 | 0.162 | 1 % | 6.49 | 3 | 40.2 | yes | L 21, 91-95 C, 3400-3630 MHz | L 21, 91-94 C, 3348-3700 MHz |
| lot_small_s3 | 144 x 312 (120) | luajit-joff | 21:02:50 | 283 | 1.21 | 1.22 | 1 % | 46.8 | 3 | 38.6 | yes | L 20-21, 91-95 C, 3400-3700 MHz | L 20-21, 91-94 C, 3491-3600 MHz |
| lot_medium_s1 | 440 x 1020 (400) | luajit-joff | 21:05:35 | 306 | 8.68 | 8.70 | 0 % | 236 | 1 | 27.2 | NO | L 20, 91-92 C, 3200-3400 MHz | L 20, 91-93 C, 3363-3700 MHz |
| lot_medium_s2 | 440 x 1020 (400) | luajit-joff | 21:05:29 | 304 | 4.70 | 4.72 | 0 % | 189 | 1 | 40.2 | NO | L 20, 92 C, 3400-3500 MHz | L 20, 92-94 C, 3349-3600 MHz |
| lot_medium_s3 | 440 x 1020 (400) | luajit-joff | 21:07:07 | 313 | 2.73 | 2.82 | 3 % | 103 | 3 | 37.2 | yes | L 18-20, 91-93 C, 3400-3600 MHz | L 18-20, 91-93 C, 3314-3600 MHz |
| lot_large_s1 | 1260 x 3030 (1200) | luajit-joff | 21:09:18 | 328 | 8.33 | 8.10 | 3 % | 240 | 1 | 29.2 | yes | L 17-19, 91-93 C, 3500 MHz | L 17-20, 91-94 C, 3400-3800 MHz |
| lot_large_s2 | 1260 x 3030 (1200) | luajit-joff | 21:36:02 | 335 | 7.71 | 7.43 | 4 % | 266 | 1 | 35.2 | yes | L 15-17, 91-94 C, 3600-3800 MHz | L 15-18, 88-96 C, 3388-3800 MHz |
| lot_large_s4 | 1260 x 3030 (1200) | luajit-joff | 21:36:23 | 335 | 7.79 | 7.52 | 4 % | 655 | 1 | 85.5 | yes | L 12-17, 92-96 C, 3564-3600 MHz | L 12-18, 86-95 C, 3688-3800 MHz |
| knap_small_s1 | 103 x 300 (300) | luajit-joff | 20:54:24 | 233 | 0.880 | 4.30 | 389 % FLAG | 52.2 | 3 | 20.1 | NO | L 15-19, 90-94 C, 2900-3400 MHz | L 17-20, 92-94 C, 2700-3600 MHz |
| knap_medium_s1 | 303 x 900 (900) | luajit-joff | 20:51:27 | 233 | 1.94 | 1.84 | 5 % | 100 | 3 | 53.1 | NO | L 16-18, 92-93 C, 3337-3500 MHz | L 16-18, 91-94 C, 3200-3500 MHz |
| knap_large_s1 | 753 x 3000 (3000) | luajit-joff | 20:50:59 | 231 | 1.10 | 1.08 | 2 % | 66.4 | 3 | 61.0 | NO | L 17-18, 93-94 C, 3300-3600 MHz | L 17-18, 91-94 C, 3200-3500 MHz |
| cfl_small_s1 | 100 x 355 (15) | luajit-joff | 20:50:37 | 231 | 0.078 | 0.079 | 1 % | 5.67 | 3 | 72.5 | yes | L 18, 91-94 C, 3300-3400 MHz | L 18, 90-95 C, 3125-3600 MHz |
| cfl_medium_s1 | 300 x 1080 (40) | luajit-joff | 20:49:28 | 231 | 0.343 | 0.335 | 3 % | 22.2 | 3 | 65.6 | yes | L 16-18, 91-93 C, 3197-3400 MHz | L 16-18, 91-94 C, 3200-3400 MHz |
| cfl_large_s1 | 800 x 2900 (100) | luajit-joff | 20:49:29 | 231 | 0.848 | 0.839 | 1 % | 36.1 | 3 | 42.8 | yes | L 16-18, 91-94 C, 3200-3363 MHz | L 16-18, 91-94 C, 3046-3445 MHz |

"Same work" means the status, the objective (within 1e-6 relative), the
nodes and the LP iterations all equal those of the native run before. The
ratio is the Lua median wall time against the mean of the two native medians.

**Summary of Lua wall time against native one-thread wall time:**

| column | planner and generated models, same work: n, geometric mean, min, max | planner and generated models, all 17 (work may differ): geometric mean, min, max | instances of tests/instances/ (all 38 did the same work): geometric mean, min, max |
|---|---|---|---|
| lua5.1 (`lua-5.1` with tests/bit51.lua) | 7, 116, 69.9 (lot_small_s2), 208 (planner_1) | 105, 46.3, 208 | 112, 30.7 (small_mip), 304 (p01) |
| luajit-joff | 11, 48.7, 29.2 (lot_large_s1), 85.5 (lot_large_s4) | 46.6, 20.1, 88.8 | not run |
| native, default threads (not pinned) | | 0.89, 0.43, 1.29 (default / one thread; 9 of 17 did the same work) | not run |

Over all 55 Lua 5.1 problems (planner, generated and instances), the
geometric mean ratio is 110 (113 over the 45 that did the same work).

**Where the port did not do the same work as native HiGHS (one thread).** The
status is the same everywhere (Optimal), and the objectives differ by at most
6 in 160040 (inside the default relative gap 1e-4):

- planner_2, under both lua5.1 and luajit-joff: 591 LP iterations against
  native's 663 (1 node, the same objective).
- lot_medium_s1/s2/s3 and lot_large_s1/s2/s4 under lua5.1 (library with 231
  tick sites, 20:41 to 20:49). For example, lot_large_s1 took 187 nodes and
  33257 iterations against native's 24 and 9856. Under luajit-joff, run later
  on the edited library (306 to 335 sites, 21:05 to 21:36), lot_medium_s3 and
  all three lot_large models did the same work, and only lot_medium_s1 and s2
  still differ. **So the library changed what it computes on these models
  between 20:49 and 21:05**, and the Lua 5.1 lot_medium/lot_large figures are
  for the earlier code.
- knap_small/medium/large under both: for example knap_small_s1 took 1207
  nodes and 9014 iterations against 1120 and 7964.
- All 38 instances did the same work under lua5.1 (21:28 to 21:35, 335 or
  more sites). In the first run (section 2, older code) several did not.

**Rows to treat with care (FLAG, or other processes on the same core):**

- planner_1 joff (native 0.138 / 0.082), lot_small_s2 lua5.1 (0.236 /
  0.165), knap_small_s1 joff (native after 4.30 s against 0.88 s before, at
  2.7 GHz), and the instances 2122.lp, gesa2 (0.66 / 3.02 s) and issue-2290.
- CPU 10 shares its physical core with CPU 11, where the game (`Wow.exe`)
  was running. Runs on CPU 10: luajit-joff cfl_medium, knap_large, knap_small
  and the presolve-off runs. Its frequency readings were the lowest
  (2.7 to 3.0 GHz).
- Repeated runs:
  - 21:13 to 21:21: through a mistake of mine, two benchmark processes ran on
    the same CPU at times. Every run of that window (the lua5.1 instances,
    presolve-off and frame-spread runs, luajit-joff lot_large_s2 and s4) was
    moved to paired/contended-2026-11-24/ and repeated from 21:28, one
    process per CPU.
  - luajit-joff lot_large_s4's first run (921 s, ratio 87.5) is among the
    moved ones. Its repeat gave 655 s (ratio 85.5), on later code.

**Presolve off (Lua 5.1, the planner models, both on CPU 10, at 2.7 to 3.0 GHz):**

| problem | native before / after (s) | nodes / LP iter native | Lua 5.1 wall (s) | nodes / LP iter Lua | ratio | same work |
|---|---|---|---|---|---|---|
| planner_1 | 0.552 / 0.564 | 1 / 89 | 185 (1 run) | 1 / 89 | 332 | yes |
| planner_2 | 3.37 / 3.32 | 1 / 884 | 573 (1 run) | 1 / 884 | 171 | yes |

With presolve on, the same problems took 0.087 s and 1.31 to 1.75 s natively
and 18.1 s and 242 s under Lua 5.1, on other cores and earlier code. The
contended presolve-off run of 21:13 (moved aside) had given 35.2 s for
planner_1. **These two rows are the least reliable in this section**: the
native times are 2.5 to 5 times their presolve-on values on a core at
2.7 GHz, and the core's sibling ran the game.

**Spread over frames (Lua 5.1, the planner models, `frameBudget = 0.085`
given to runAsync and to LibILP.pump, CPU 14):**

| problem | native sync before / after (s) | spread total, wall (s) | frames | work inside pump (CPU s) | mean slice (ms) | longest slice (ms) | same work |
|---|---|---|---|---|---|---|---|
| planner_1 | 0.117 / 0.076 | 21.8 | 194 | 17.7 | 91.0 | 288 | yes |
| planner_2 | 1.08 / 1.19 | 221 | 2341 | 220 | 94.2 | 462 | yes |

Calculated, not measured: with 85 ms of work per frame, a frame takes at
least 85 ms plus the game's own frame time, so the rate is at most about
11 fps, not 60. If the game's own work is about 16.7 ms a frame:
- planner_1: about 194 x (91.0 + 16.7) ms = 21 s;
- planner_2: about 2341 x (94.2 + 16.7) ms = 260 s.

frames / 60 (3.2 s and 39 s) would be the time only if each of those frames
took 1/60 s, which an 85 ms slice cannot. The longest single slice was 288 ms
and 462 ms: the clock is looked at every 8 calls of H.tick, and some stretches
between ticks are long.

**Memory (Lua 5.1, collectgarbage("count")).** Before the solve the total is
8.6 to 11.6 MiB, and after it, with a full collection, the same again. The
peak between collections is 47 to 83 MiB on lot_small, 144 to 214 on
lot_medium, 391 to 447 on lot_large, 128 on planner_1, 781 on planner_2,
170 to 258 on knap, and 51 to 290 on cfl. The library loads (all files of
LibILP.toc) in 0.10 to 0.14 s under Lua 5.1 and 0.08 to 0.12 s under
luajit-joff.

The full tables, including every instance row and the per-problem memory,
are in tests/bench/paired-tables.md, generated by
`tests/.venv/bin/python tests/bench/report.py --paired`. The raw files are in
tests/bench/paired/ (one directory per interpreter and mode, a log.txt with
every start and end).

Not run yet: LuaJIT with the JIT on, and Lua 5.5, under the paired method;
luajit-joff on the instances; the frame-spread run with the default 8 ms
budget under the paired method (the 8 ms figures in section 2 are from the
first run).
<!-- paired:end -->

## 2. The first run, under load (superseded)

**Status of this part: the owner paused the benchmarks at 20:08 local time. Every
timing below was taken under load (1-minute load average 12 to 34 on 32
hardware threads, shown as `[L n]` beside each figure). Every timing is TO BE
REPEATED ON A QUIET MACHINE.** The work counts (status, objective, nodes,
LP iterations), the same-work checks, the frame counts, the bit-call counts
and the memory figures do not depend on the load and can be used now. The time
ratios cannot be trusted to better than about +-40 %: a check run of `lseu`
under `luajit -joff` took 7.1 s on a lightly loaded machine before the
benchmark started (load about 5) and 11.5 to 13.0 s in the loaded runs.

Nothing was measured inside the game. The "in game" times further down are
calculations (frames / 60), not measurements.

## How the figures were taken

- Machine: 13th Gen Intel Core i9-13900HX (8 P-cores with 2 threads each,
  CPUs 0-15, up to 5.2/5.4 GHz; 16 E-cores, CPUs 16-31, up to 3.9 GHz), 31 GiB,
  Linux 7.3.4 (Fedora), governor `powersave`. Each benchmark process was pinned
  with `taskset` to one even-numbered P-core thread (0, 2, ..., 14), but the
  sibling threads and the E-cores were used by other agents' processes (many
  `luajit` jobs) and by the game (`Wow.exe`), and up to 8 of my own processes
  ran side by side (18:56 to 20:07). That is why everything is under load.
- Native: HiGHS 1.16.0 through highspy (Python 3.15.2), `tests/bench/highs.py`,
  `output_flag=false`, `threads=1` (and a second column with default threads,
  run in a separate process since HiGHS sets its thread pool once per
  process). Timed: `run()` only, perf_counter (wall) and process_time (CPU).
  Median of at least 3 runs, more for short problems (until 1 s in total, up
  to 25 runs).
- Lua: `tests/bench/bench.lua` under `luajit` (2.1.1767980792, JIT on),
  `luajit -joff` (its interpreter), `lua-5.1` (PUC-Rio Lua 5.1.5, with
  `tests/bit51.lua` loaded first: a `bit` library WRITTEN IN LUA that behaves
  as the game's; the game's is built in, so this column includes the cost of
  a slower `bit`, estimated further down at about 6 % of the time) and `lua`
  (PUC-Rio Lua 5.5.1, with a shim in bench.lua for `bit`, `unpack`,
  `math.pow`, `math.log10`; nothing in src/ changed). Options:
  `output_flag=false`, and `time_limit=1800` as a guard (never reached).
  Wall time from `date +%s.%N` read through io.popen just before and after
  `highs:run()` (this adds about 1.6 ms to each Lua figure: it matters only
  for problems under 0.05 s natively, so the summary also gives the ratios
  over the problems that take at least 0.05 s natively); CPU from os.clock.
  Median of 3 runs; one run only for a run over 120 s ("(1 run)").
- Same work: same status, objective within 1e-6 relative, same node count,
  same LP iteration count as native one-thread. Ratios are Lua wall / native
  one-thread wall; the summary uses only problems with the same work.
- Library load: all files of LibILP.toc through tests/load.lua, from a fresh
  global state, 3 times per process.
- Memory: collectgarbage("count") after the model is read; its peak during the
  run, sampled every 64 calls of H.tick (sync runs) or after every frame
  (async runs); and after the run and a full collection.
- The laptop was suspended from 19:31:38 to 19:56:52. Runs spanning it are
  discarded (listed at the end of the tables); for lot_small_s3 (lua5.5
  nosample, luajit async) and knap_large_s1 (luajit) the median is of the 2
  remaining runs; luajit-joff lot_large_s2 lost its only run (its repeat was
  killed by the pause); the lua5.5 lot_large chunk was in progress across the
  suspension, was killed, restarted and killed again by the pause: no lua5.5
  lot_large figures exist.
- The library was being edited during the measurement: 33 `H.tick()` sites
  when the benchmark started (18:56), 231 at 20:00. Result files from before
  20:00 did not record the count (they are marked "not recorded"); all lua5.1
  files and the "after" file were taken with 231 sites. So the lua5.1 column
  measures a later state of the library than the other columns.

## Problems

(1) The MIP instances of tests/instances/ that native HiGHS (one thread)
solves to optimality within a minute: 38 files (sizes in the tables). Left out:
infeasible (infeasible-mip0, infeasible-mip1, issue-2402, issue-2874-3,
warnings), "Solve error" natively (3015), not solved in 90 s (issue-3166), not
read by highspy (1448.lp, 1449a.lp, 1449b.lp, comment, garbage.lp,
garbage.mps, nan2, qcqp.lp).

(2) Generated by tests/bench/generate.py (fixed seeds, files in
tests/bench/models/, every model tried with its native time in
models/generated.json): lot sizing in three sizes, three seeds each
(lot_large_s3 was dropped: not solved natively in 25 s, s4 took its place);
one multiple-choice knapsack and one capacitated facility-location model per
size. The plain multi-dimensional knapsack (100 to 800 rows) was not solved
natively in 25 s for any of 7 seeds and was replaced by the multiple-choice
form. The lot-sizing models have about 0.4 rows per column (144 x 312,
440 x 1020, 1260 x 3030), more than the 1:3 asked for.

## What remains, and how to resume (quiet machine, one process at a time)

Move the under-load files aside first, so that the new figures are not merged
with them, then run in this order, from the addon folder (each command runs
the problems shortest first; `tests/bench/order.txt` holds that order):

    mv tests/bench/results tests/bench/results-under-load-2026-11-24 && mkdir tests/bench/results
    cp tests/bench/results-under-load-2026-11-24/log.txt tests/bench/results/log-under-load.txt
    # 1. native
    taskset -c 14 tests/.venv/bin/python tests/bench/highs.py --threads 1
    tests/.venv/bin/python tests/bench/highs.py --threads default
    taskset -c 14 tests/.venv/bin/python tests/bench/highs.py --threads 1 --presolve off "lseu,lot_small_s3,cfl_medium_s1"
    # 2. the game's interpreter first, then the others (each about 1 to 3 hours)
    taskset -c 14 lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/bench.lua --label lua5.1 --out tests/bench/results/lua5.1.json "$(cat tests/bench/order.txt)"
    taskset -c 14 luajit -joff tests/bench/bench.lua --out tests/bench/results/luajit-joff.json "$(cat tests/bench/order.txt)"
    taskset -c 14 luajit tests/bench/bench.lua --out tests/bench/results/luajit.json "$(cat tests/bench/order.txt)"
    taskset -c 14 lua tests/bench/bench.lua --out tests/bench/results/lua5.5.json "$(cat tests/bench/order.txt)"
    # 3. presolve off, spread over frames, memory sampling off: per interpreter (shown for lua-5.1)
    taskset -c 14 lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/bench.lua --label lua5.1 --presolve off --out tests/bench/results/lua5.1.presolve.json "lseu,lot_small_s3,cfl_medium_s1"
    taskset -c 14 lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/bench.lua --label lua5.1 --async --out tests/bench/results/lua5.1.async.json "lseu,lot_small_s3,cfl_medium_s1"
    taskset -c 14 lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/bench.lua --label lua5.1 --nosample --out tests/bench/results/lua5.1.nosample.json "lseu,lot_small_s3"
    #    (the same three with `luajit -joff`, `luajit` and `lua` in place of lua-5.1, labels luajit-joff, luajit, lua5.5)
    # 4. the per-call cost of tests/bit51.lua (the call counts are done: tests/bench/countbit/)
    taskset -c 14 lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/bitcost.lua tests/bench/countbit/bitcost-lua5.1.json
    # 5. native drift at the end
    taskset -c 14 tests/.venv/bin/python tests/bench/highs.py --threads 1 --out tests/bench/drift/native-threads1-end.json "lseu,lot_small_s3,cfl_medium_s1,dcmulti,lot_medium_s2"
    # then
    tests/.venv/bin/python tests/bench/report.py > /tmp/tables.md   # and replace the tables below

The before/after comparison of the yield points cannot be repeated as such:
the 33-site state of src/ is not kept anywhere I could find (src/ is not
committed). The quiet luajit-joff run of step 2 is the "after" figure; the
"before" figures exist only under load (below).

## Tables as measured today (all under load: to be repeated)

Generated by `tests/.venv/bin/python tests/bench/report.py` from
tests/bench/results/ (and countbit/, after/). Notes on reading them:

- Async table: "work / synchronous" compares the CPU time inside `pump` with
  the synchronous run's CPU, taken at a different time under a different load,
  so it is not a measure of the cost of the spreading. Frames are counted
  exactly; "in game" = frames / 60 assumes one 8 ms slice per frame at 60 fps
  on a machine as fast as this one under this load (calculated, not measured).
  Mean slice 8.3 to 9.0 ms; longest slice 15 to 45 ms (the clock is looked at
  every 8 calls of H.tick, and some stretches between ticks are long).
- "Memory sampling cost" lines compare runs taken at different times and loads:
  they do not isolate the cost of the sampling (which is one counter increment
  per H.tick call).
- lua5.1, bit share: only lot_small_s3 has a synchronous Lua 5.1 time;
  bit calls cost about 8.7 s of its 135 s (6.4 %), of which about 7.6 s would
  be saved by a C `bit`; for lseu and cfl_medium_s1 the estimated bit51 time
  is 2.6 s and 10.2 s (their Lua 5.1 bit-counting runs took 37.8 s and 87.3 s
  with the counting wrapper on).

## Columns

- `lua5.1`: Lua 5.1 (PUC-Rio) (9 problems; files lua5.1.gen1.json, lua5.1.inst.json, lua5.1.seq.json)
- `lua5.5`: Lua 5.5 (PUC-Rio) (50 problems; files lua5.5.gen1.json, lua5.5.inst.json, lua5.5.medium.json)
- `lua5.5-async`: Lua 5.5 (PUC-Rio) (3 problems; files lua5.5.async.json)
- `lua5.5-nosample`: Lua 5.5 (PUC-Rio) (2 problems; files lua5.5.nosample.json)
- `lua5.5-presolve-off`: Lua 5.5 (PUC-Rio) (3 problems; files lua5.5.presolve.json)
- `luajit`: LuaJIT 2.1.1767980792 (JIT on) (53 problems; files luajit.gen1.json, luajit.inst.json, luajit.large.json, luajit.medium.json)
- `luajit-async`: LuaJIT 2.1.1767980792 (JIT on) (3 problems; files luajit.async.json)
- `luajit-joff`: LuaJIT 2.1.1767980792 (JIT off: interpreter) (52 problems; files luajit-joff.gen1.json, luajit-joff.inst.json, luajit-joff.large.json, luajit-joff.medium.json)
- `luajit-joff-async`: LuaJIT 2.1.1767980792 (JIT off: interpreter) (3 problems; files luajit-joff.async.json)
- `luajit-joff-nosample`: LuaJIT 2.1.1767980792 (JIT off: interpreter) (2 problems; files luajit-joff.nosample.json)
- `luajit-joff-presolve-off`: LuaJIT 2.1.1767980792 (JIT off: interpreter) (3 problems; files luajit-joff.presolve.json)
- `luajit-nosample`: LuaJIT 2.1.1767980792 (JIT on) (2 problems; files luajit.nosample.json)
- `luajit-presolve-off`: LuaJIT 2.1.1767980792 (JIT on) (3 problems; files luajit.presolve.json)
- `native-threads1`: HiGHS 1.16.0 (highspy), native (53 problems; files native-threads1.json)
- `native-threads1-presolve-off`: HiGHS 1.16.0 (highspy), native (3 problems; files native-threads1-presolve-off.json)
- `native-threadsdefault`: HiGHS 1.16.0 (highspy), native (53 problems; files native-threadsdefault.json)

### Generated lot-sizing models

| problem | rows | cols | int | nnz | nodes | LP iter | native 1 thr (s) | native default thr (s) | luajit (s) | ratio | luajit-joff (s) | ratio | lua5.1 (s) | ratio | lua5.5 (s) | ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| lot_small_s1 | 144 | 312 | 120 | 858 | 1 | 289 | 0.098 [L 22] | 0.138 [L 28] | 8.35 [L 26] | 85.2 | 4.68 [L 15] | 47.8 | 16.2 [L 29] | 166 | 7.32 [L 12] | 74.7 |
| lot_small_s2 | 144 | 312 | 120 | 858 | 1 | 583 | 0.188 [L 22] | 0.278 [L 28] | 9.49 [L 26] | 50.5 | 7.10 [L 15] | 37.8 | 20.6 [L 29] | 110 | 11.0 [L 12] | 58.3 |
| lot_small_s3 | 144 | 312 | 120 | 858 | 9 | 4669 | 1.39 [L 22] | 2.15 [L 28] | 59.8 [L 26] | 43.2 | 53.5 [L 15] | 38.6 | 135 (1 run) [L 29] | 97.1 | 106 [L 12] | 76.2 |
| lot_medium_s1 | 440 | 1020 | 400 | 2829 | 154 | 23626 | 9.61 [L 22] | 14.1 [L 28] | 233 (1 run) (*) [L 26] | 24.3 | 203 (1 run) (*) [L 27] | 21.1 | - | - | 357 (1 run) (*) [L 18] | 37.2 |
| lot_medium_s2 | 440 | 1020 | 400 | 2829 | 1 | 13164 | 5.21 [L 22] | 7.98 [L 28] | 262 (1 run) (*) [L 26] | 50.2 | 247 (1 run) (*) [L 27] | 47.3 | - | - | 411 (1 run) (*) [L 18] | 78.8 |
| lot_medium_s3 | 440 | 1020 | 400 | 2829 | 5 | 7906 | 2.94 [L 22] | 4.60 [L 28] | 125 (1 run) (*) [L 26] | 42.6 | 138 (1 run) (*) [L 27] | 47.1 | - | - | 194 (1 run) (*) [L 18] | 66.2 |
| lot_large_s1 | 1260 | 3030 | 1200 | 8439 | 24 | 9856 | 10.3 [L 22] | 13.9 [L 28] | 778 (1 run) (*) [L 28] | 75.6 | 747 (1 run) (*) [L 24] | 72.5 | - | - | - | - |
| lot_large_s2 | 1260 | 3030 | 1200 | 8439 | 1 | 15248 | 9.46 [L 22] | 13.3 [L 28] | 202 (1 run) (*) [L 28] | 21.4 | - | - | - | - | - | - |
| lot_large_s4 | 1260 | 3030 | 1200 | 8439 | 1 | 12697 | 10.0 [L 22] | 14.5 [L 28] | 288 (1 run) (*) [L 28] | 28.7 | 386 (1 run) (*) [L 24] | 38.5 | - | - | - | - |

### Generated knapsack and facility-location models

| problem | rows | cols | int | nnz | nodes | LP iter | native 1 thr (s) | native default thr (s) | luajit (s) | ratio | luajit-joff (s) | ratio | lua5.1 (s) | ratio | lua5.5 (s) | ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| knap_small_s1 | 103 | 300 | 300 | 1200 | 1120 | 7964 | 1.23 [L 22] | 1.32 [L 28] | 90.1 (*) [L 26] | 73.4 | 80.4 (*) [L 15] | 65.5 | - | - | 122 (1 run) (*) [L 12] | 99.5 |
| knap_medium_s1 | 303 | 900 | 900 | 3600 | 2387 | 12219 | 2.62 [L 22] | 2.34 [L 28] | 157 (1 run) (*) [L 26] | 59.9 | 171 (1 run) (*) [L 15] | 65.2 | - | - | 246 (1 run) (*) [L 12] | 93.9 |
| knap_large_s1 | 753 | 3000 | 3000 | 12000 | 1 | 1825 | 1.42 [L 22] | 1.71 [L 28] | 81.6 (*) [L 26] | 57.3 | 93.5 (*) [L 15] | 65.6 | - | - | 142 (1 run) (*) [L 12] | 99.7 |
| cfl_small_s1 | 100 | 355 | 15 | 695 | 1 | 486 | 0.110 [L 22] | 0.143 [L 28] | 9.68 [L 26] | 87.6 | 8.80 [L 15] | 79.7 | - | - | 12.2 [L 12] | 110 |
| cfl_medium_s1 | 300 | 1080 | 40 | 2120 | 1 | 2447 | 0.480 [L 22] | 0.595 [L 28] | 26.5 [L 26] | 55.2 | 25.6 [L 15] | 53.4 | - | - | 41.5 [L 12] | 86.4 |
| cfl_large_s1 | 800 | 2900 | 100 | 5700 | 1 | 5114 | 1.18 [L 22] | 1.45 [L 28] | 54.2 [L 26] | 46.0 | 45.2 [L 15] | 38.3 | - | - | 78.3 [L 12] | 66.4 |

### Instances of tests/instances/

| problem | rows | cols | int | nnz | nodes | LP iter | native 1 thr (s) | native default thr (s) | luajit (s) | ratio | luajit-joff (s) | ratio | lua5.1 (s) | ratio | lua5.5 (s) | ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1451.lp | 11 | 1 | 1 | 11 | 0 | 0 | 0.0001 [L 22] | 0.0012 [L 28] | 0.0062 [L 7] | 91.8 | 0.0029 [L 19] | 42.7 | 0.0029 [L 19] | 43.4 | 0.0046 [L 12] | 68.6 |
| 2122.lp | 1060 | 855 | 257 | 2342 | 1 | 3371 | 0.429 [L 22] | 0.713 [L 28] | 40.8 [L 7] | 95.2 | 21.7 [L 19] | 50.6 | 63.4 [L 29] | 148 | 38.7 [L 12] | 90.3 |
| 2171 | 98 | 5 | 4 | 490 | 1 | 34 | 0.0096 [L 22] | 0.020 [L 28] | 1.14 [L 7] | 119 | 0.761 [L 19] | 79.0 | 1.69 [L 29] | 175 | 1.33 [L 12] | 138 |
| 3359 | 69 | 88 | 88 | 175 | 0 | 0 | 0.0004 [L 22] | 0.0016 [L 28] | 0.048 [L 7] | 133 | 0.016 [L 19] | 43.5 | 0.032 [L 29] | 87.8 | 0.030 [L 12] | 84.0 |
| bell5 | 91 | 104 | 58 | 266 | 172 | 1548 | 0.266 [L 22] | 0.568 [L 28] | 35.9 [L 7] | 135 | 16.2 [L 19] | 61.1 | 53.4 [L 29] | 201 | 35.5 (*) [L 12] | 134 |
| bound_implied | 73 | 112 | 96 | 177 | 0 | 0 | 0.0005 [L 22] | 0.0020 [L 28] | 0.099 [L 7] | 187 | 0.033 [L 19] | 62.3 | 0.085 [L 29] | 162 | 0.083 [L 12] | 157 |
| dcmulti | 290 | 548 | 75 | 1315 | 9 | 9189 | 1.10 [L 22] | 1.76 [L 28] | 78.3 [L 7] | 70.9 | 62.5 [L 19] | 56.6 | - | - | 172 (1 run) (*) [L 12] | 155 |
| dominated-cols-container-overflow | 13 | 12 | 12 | 33 | 0 | 0 | 0.0002 [L 22] | 0.0014 [L 28] | 0.027 [L 7] | 160 | 0.0091 [L 19] | 53.7 | - | - | 0.021 [L 12] | 123 |
| egout | 98 | 141 | 55 | 282 | 1 | 38 | 0.0096 [L 22] | 0.020 [L 28] | 1.90 [L 7] | 198 | 1.16 [L 19] | 121 | - | - | 2.45 [L 12] | 256 |
| fixed-binary.lp | 0 | 1 | 1 | 0 | 0 | 0 | 0.0001 [L 22] | 0.0011 [L 28] | 0.0080 [L 7] | 132 | 0.0023 [L 19] | 37.6 | - | - | 0.0038 [L 12] | 61.9 |
| flugpl | 18 | 18 | 11 | 46 | 9 | 242 | 0.070 [L 22] | 0.120 [L 28] | 3.30 [L 7] | 47.1 | 2.05 [L 19] | 29.3 | - | - | 3.73 [L 12] | 53.2 |
| gesa2 | 1392 | 1224 | 408 | 5064 | 1 | 2626 | 0.659 [L 22] | 1.22 [L 28] | 67.8 [L 7] | 103 | 47.8 [L 19] | 72.5 | - | - | 80.8 [L 12] | 123 |
| gt2 | 29 | 188 | 188 | 376 | 1 | 288 | 0.049 [L 22] | 0.096 [L 28] | 6.46 [L 7] | 133 | 5.39 [L 19] | 111 | - | - | 9.90 (*) [L 12] | 203 |
| issue-2095 | 29 | 66 | 66 | 637 | 1 | 7 | 0.0080 [L 22] | 0.018 [L 28] | 1.64 [L 7] | 206 | 1.76 [L 19] | 221 | - | - | 2.72 [L 12] | 341 |
| issue-2173 | 192 | 15 | 7 | 2880 | 28 | 293 | 0.086 [L 22] | 0.180 [L 28] | 10.7 [L 7] | 125 | 11.5 [L 19] | 134 | - | - | 14.9 [L 12] | 173 |
| issue-2204 | 12 | 37 | 37 | 52 | 1 | 0 | 0.0043 [L 22] | 0.010 [L 28] | 0.695 [L 7] | 162 | 0.944 [L 19] | 220 | - | - | 1.52 [L 12] | 354 |
| issue-2290 | 35 | 30 | 2 | 81 | 1 | 0 | 0.0046 [L 22] | 0.011 [L 28] | 0.639 [L 7] | 140 | 0.801 [L 19] | 175 | - | - | 1.38 [L 12] | 302 |
| issue-2388.lp | 34 | 42 | 2 | 85 | 0 | 0 | 0.0002 [L 22] | 0.0014 [L 28] | 0.032 [L 7] | 167 | 0.012 [L 19] | 60.4 | - | - | 0.022 [L 12] | 111 |
| issue-2446 | 1963 | 2200 | 482 | 5206 | 1 | 559 | 0.110 [L 22] | 0.169 [L 28] | 15.0 (*) [L 7] | 136 | 13.7 (*) [L 19] | 125 | - | - | 17.2 (*) [L 12] | 156 |
| issue-2585.lp | 6 | 4 | 2 | 15 | 0 | 0 | 0.0001 [L 22] | 0.0013 [L 28] | 0.017 [L 7] | 134 | 0.0081 [L 19] | 65.6 | - | - | 0.012 [L 12] | 96.4 |
| issue-2900 | 41 | 40 | 40 | 153 | 0 | 0 | 0.0011 [L 22] | 0.0023 [L 28] | 0.124 [L 7] | 116 | 0.107 [L 19] | 100 | - | - | 0.128 [L 12] | 119 |
| issue-3170 | 39 | 30 | 10 | 137 | 1 | 16 | 0.0024 [L 22] | 0.0065 [L 28] | 0.391 [L 7] | 160 | 0.341 [L 19] | 140 | - | - | 0.239 (*) [L 12] | 98.0 |
| issue-3171 | 85 | 99 | 49 | 300 | 0 | 324 | 0.061 [L 22] | 0.114 [L 28] | 8.56 (*) [L 7] | 140 | 6.16 (*) [L 19] | 101 | - | - | 10.3 (*) [L 12] | 169 |
| issue-3433 | 74 | 63 | 60 | 210 | 26 | 1421 | 0.061 [L 22] | 0.250 [L 28] | 7.26 [L 7] | 120 | 4.82 [L 19] | 79.6 | - | - | 7.86 (*) [L 12] | 130 |
| issue-3451 | 20 | 40 | 29 | 225 | 4637 | 21003 | 1.73 [L 22] | 2.11 [L 28] | 196 (1 run) [L 7] | 114 | 169 (1 run) [L 19] | 98.0 | - | - | 210 (1 run) [L 12] | 121 |
| issue-3461 | 29 | 188 | 187 | 376 | 1 | 222 | 0.035 [L 22] | 0.073 [L 28] | 4.89 [L 7] | 142 | 3.47 [L 19] | 100 | - | - | 5.10 [L 12] | 148 |
| issue-3478.lp | 27 | 77 | 6 | 160 | 1 | 33 | 0.010 [L 22] | 0.029 [L 28] | 1.79 [L 7] | 173 | 1.84 [L 19] | 177 | - | - | 2.19 [L 12] | 211 |
| large-int-bounds.lp | 105 | 25 | 25 | 317 | 25 | 794 | 0.392 [L 22] | 0.697 [L 28] | 14.5 (*) [L 7] | 37.0 | 15.6 (*) [L 19] | 39.8 | - | - | 9.39 (*) [L 12] | 24.0 |
| lseu | 28 | 89 | 89 | 309 | 9 | 1669 | 0.169 [L 22] | 0.315 [L 28] | 16.0 [L 7] | 94.7 | 13.0 [L 19] | 76.9 | - | - | 25.4 (*) [L 12] | 150 |
| p01 | 30 | 210 | 210 | 420 | 1 | 30 | 0.0058 [L 22] | 0.012 [L 28] | 0.809 [L 7] | 139 | 0.957 [L 19] | 164 | - | - | 0.885 [L 12] | 152 |
| p0548 | 176 | 548 | 548 | 1711 | 1 | 339 | 0.097 [L 22] | 0.146 [L 28] | 6.91 [L 7] | 70.9 | 6.63 [L 19] | 68.0 | - | - | 8.69 [L 12] | 89.2 |
| rgn | 24 | 180 | 100 | 460 | 1 | 1495 | 0.243 [L 22] | 0.386 [L 28] | 14.4 [L 7] | 59.1 | 14.8 [L 19] | 60.8 | - | - | 15.2 [L 12] | 62.3 |
| semi-continuous.lp | 4 | 4 | 1 | 8 | 1 | 6 | 0.014 [L 22] | 0.025 [L 28] | 1.17 [L 7] | 85.4 | 1.57 [L 19] | 115 | - | - | 2.39 [L 12] | 174 |
| semi-continuous | 4 | 4 | 1 | 8 | 1 | 6 | 0.013 [L 22] | 0.025 [L 28] | 1.18 [L 7] | 88.5 | 1.54 [L 19] | 116 | - | - | 2.41 [L 12] | 181 |
| semi-integer.lp | 4 | 4 | 1 | 8 | 1 | 2 | 0.0060 [L 22] | 0.012 [L 28] | 0.499 [L 7] | 83.9 | 0.687 [L 19] | 115 | - | - | 1.03 [L 12] | 173 |
| semi-integer | 4 | 4 | 1 | 8 | 1 | 2 | 0.0059 [L 22] | 0.012 [L 28] | 0.489 [L 7] | 83.4 | 0.712 [L 19] | 121 | - | - | 1.00 [L 12] | 171 |
| small_mip | 5 | 8 | 2 | 14 | 0 | 0 | 0.0001 [L 22] | 0.0012 [L 28] | 0.0067 [L 7] | 62.3 | 0.0033 [L 19] | 30.2 | - | - | 0.0030 [L 12] | 27.5 |
| sp150x300d | 450 | 600 | 300 | 1200 | 1 | 153 | 0.050 [L 22] | 0.075 [L 28] | 4.12 [L 7] | 82.2 | 3.47 [L 19] | 69.2 | - | - | 4.16 [L 12] | 83.0 |

(*) the port did not do the same work as native HiGHS with one thread (see the list below). [L n]: the highest 1-minute load average recorded around the figure's runs (per run where recorded, else at the start and end of the process's chunk); above 8 the figure was taken under load and is to be repeated on a quiet machine.

### Summary: Lua wall time / native one-thread wall time

| column | problems (same work) | geometric mean | min | max | lot-sizing geo. mean | instances geo. mean | problems with native >= 0.05 s: n, geo. mean, min, max |
|---|---|---|---|---|---|---|---|
| luajit | 41 of 53 | 103 | 43.2 | 206 | 57.1 | 113 | 18, 77.5, 43.2, 135 |
| luajit-joff | 41 of 52 | 76.7 | 29.3 | 221 | 41.2 | 83.3 | 18, 59.9, 29.3, 134 |
| lua5.1 | 9 of 9 | 121 | 43.4 | 201 | 121 | 121 | 5, 139, 97.1, 201 |
| lua5.5 | 35 of 50 | 116 | 27.5 | 354 | 69.2 | 126 | 14, 85.9, 53.2, 173 |
| native default threads / one thread | 53 | 2.22 | 0.89 | 18.50 | | |

Totals over the 8 problems where every Lua column did the same work: native 1 thread 2.11 s; luajit 120 s (57 x); luajit-joff 88 s (42 x); lua5.1 237 s (112 x); lua5.5 164 s (78 x).

### Where the port did not do the same work, or failed

- luajit, issue-2446: port Optimal obj -785.355236309711 nodes 1 LP iter 642; native Optimal obj -785.3552363097097 nodes 1 LP iter 559
- luajit, issue-3171: port Optimal obj 42215.52500054 nodes 0 LP iter 325; native Optimal obj 42215.52500054 nodes 0 LP iter 324
- luajit, large-int-bounds.lp: port Optimal obj 9 nodes 25 LP iter 784; native Optimal obj 9.0 nodes 25 LP iter 794
- luajit, lot_medium_s1: port Optimal obj -59435.99999999999 nodes 115 LP iter 16228; native Optimal obj -59438.0 nodes 154 LP iter 23626
- luajit, lot_medium_s2: port Optimal obj -48817 nodes 1 LP iter 14383; native Optimal obj -48817.0 nodes 1 LP iter 13164
- luajit, lot_medium_s3: port Optimal obj -71185.00000000007 nodes 5 LP iter 7370; native Optimal obj -71188.0 nodes 5 LP iter 7906
- luajit, lot_large_s1: port Optimal obj -142695 nodes 187 LP iter 33257; native Optimal obj -142696.0 nodes 24 LP iter 9856
- luajit, lot_large_s2: port Optimal obj -160034 nodes 9 LP iter 12975; native Optimal obj -160040.0000000002 nodes 1 LP iter 15248
- luajit, lot_large_s4: port Optimal obj -148550 nodes 1 LP iter 14375; native Optimal obj -148555.99999999994 nodes 1 LP iter 12697
- luajit, knap_small_s1: port Optimal obj -3214 nodes 1207 LP iter 9014; native Optimal obj -3214.0000000000005 nodes 1120 LP iter 7964
- luajit, knap_medium_s1: port Optimal obj -9590 nodes 2270 LP iter 12625; native Optimal obj -9590.0 nodes 2387 LP iter 12219
- luajit, knap_large_s1: port Optimal obj -25091.99999999999 nodes 1 LP iter 1824; native Optimal obj -25091.99999999999 nodes 1 LP iter 1825
- luajit-joff, issue-2446: port Optimal obj -785.355236309711 nodes 1 LP iter 642; native Optimal obj -785.3552363097097 nodes 1 LP iter 559
- luajit-joff, issue-3171: port Optimal obj 42215.52500054 nodes 0 LP iter 325; native Optimal obj 42215.52500054 nodes 0 LP iter 324
- luajit-joff, large-int-bounds.lp: port Optimal obj 9 nodes 25 LP iter 784; native Optimal obj 9.0 nodes 25 LP iter 794
- luajit-joff, lot_medium_s1: port Optimal obj -59435.99999999999 nodes 115 LP iter 16228; native Optimal obj -59438.0 nodes 154 LP iter 23626
- luajit-joff, lot_medium_s2: port Optimal obj -48817 nodes 1 LP iter 14383; native Optimal obj -48817.0 nodes 1 LP iter 13164
- luajit-joff, lot_medium_s3: port Optimal obj -71185.00000000007 nodes 5 LP iter 7370; native Optimal obj -71188.0 nodes 5 LP iter 7906
- luajit-joff, lot_large_s1: port Optimal obj -142695 nodes 187 LP iter 33257; native Optimal obj -142696.0 nodes 24 LP iter 9856
- luajit-joff, lot_large_s4: port Optimal obj -148550 nodes 1 LP iter 14375; native Optimal obj -148555.99999999994 nodes 1 LP iter 12697
- luajit-joff, knap_small_s1: port Optimal obj -3214 nodes 1207 LP iter 9014; native Optimal obj -3214.0000000000005 nodes 1120 LP iter 7964
- luajit-joff, knap_medium_s1: port Optimal obj -9590 nodes 2270 LP iter 12625; native Optimal obj -9590.0 nodes 2387 LP iter 12219
- luajit-joff, knap_large_s1: port Optimal obj -25091.99999999999 nodes 1 LP iter 1824; native Optimal obj -25091.99999999999 nodes 1 LP iter 1825
- lua5.5, bell5: port Optimal obj 8966406.49152 nodes 313 LP iter 1844; native Optimal obj 8966406.491520088 nodes 172 LP iter 1548
- lua5.5, dcmulti: port Optimal obj 188182 nodes 9 LP iter 11067; native Optimal obj 188182.0 nodes 9 LP iter 9189
- lua5.5, gt2: port Optimal obj 21166 nodes 1 LP iter 290; native Optimal obj 21166.0 nodes 1 LP iter 288
- lua5.5, issue-2446: port Optimal obj -785.355236309711 nodes 1 LP iter 642; native Optimal obj -785.3552363097097 nodes 1 LP iter 559
- lua5.5, issue-3170: port Optimal obj -21446579.364727043 nodes 1 LP iter 22; native Optimal obj -21446579.364727046 nodes 1 LP iter 16
- lua5.5, issue-3171: port Optimal obj 42215.52500053999 nodes 0 LP iter 401; native Optimal obj 42215.52500054 nodes 0 LP iter 324
- lua5.5, issue-3433: port Optimal obj 18.999999999999996 nodes 16 LP iter 1114; native Optimal obj 19.0 nodes 26 LP iter 1421
- lua5.5, large-int-bounds.lp: port Infeasible obj inf nodes 1 LP iter 175; native Optimal obj 9.0 nodes 25 LP iter 794
- lua5.5, lseu: port Optimal obj 1120.0000000000002 nodes 7 LP iter 1769; native Optimal obj 1119.9999999999998 nodes 9 LP iter 1669
- lua5.5, lot_medium_s1: port Optimal obj -59435.99999999999 nodes 115 LP iter 16228; native Optimal obj -59438.0 nodes 154 LP iter 23626
- lua5.5, lot_medium_s2: port Optimal obj -48817 nodes 1 LP iter 14383; native Optimal obj -48817.0 nodes 1 LP iter 13164
- lua5.5, lot_medium_s3: port Optimal obj -71185.00000000007 nodes 5 LP iter 7370; native Optimal obj -71188.0 nodes 5 LP iter 7906
- lua5.5, knap_small_s1: port Optimal obj -3214 nodes 1207 LP iter 9049; native Optimal obj -3214.0000000000005 nodes 1120 LP iter 7964
- lua5.5, knap_medium_s1: port Optimal obj -9590 nodes 2270 LP iter 12627; native Optimal obj -9590.0 nodes 2387 LP iter 12219
- lua5.5, knap_large_s1: port Optimal obj -25091.99999999999 nodes 1 LP iter 1819; native Optimal obj -25091.99999999999 nodes 1 LP iter 1825
- native default threads, bell5: nodes 314 LP iter 2706 (one thread: 172, 1548)
- native default threads, dcmulti: nodes 3 LP iter 9094 (one thread: 9, 9189)
- native default threads, flugpl: nodes 5 LP iter 256 (one thread: 9, 242)
- native default threads, issue-2173: nodes 41 LP iter 551 (one thread: 28, 293)
- native default threads, issue-3433: nodes 40 LP iter 3546 (one thread: 26, 1421)
- native default threads, issue-3451: nodes 6670 LP iter 29296 (one thread: 4637, 21003)
- native default threads, large-int-bounds.lp: nodes 5 LP iter 547 (one thread: 25, 794)
- native default threads, lseu: nodes 3 LP iter 1896 (one thread: 9, 1669)
- native default threads, lot_small_s3: nodes 7 LP iter 4748 (one thread: 9, 4669)
- native default threads, lot_medium_s1: nodes 409 LP iter 35792 (one thread: 154, 23626)
- native default threads, lot_medium_s3: nodes 3 LP iter 7949 (one thread: 5, 7906)
- native default threads, lot_large_s1: nodes 10 LP iter 11577 (one thread: 24, 9856)
- native default threads, knap_small_s1: nodes 1259 LP iter 12968 (one thread: 1120, 7964)
- native default threads, knap_medium_s1: nodes 2744 LP iter 20490 (one thread: 2387, 12219)

### CPU time against wall time (sum over all problems of the column)

| column | wall (s) | CPU (s) |
|---|---|---|
| native-threads1 | 62.0 | 61.3 |
| native-threadsdefault | 87.7 | 128.3 |
| luajit | 2929.7 | 2750.7 |
| luajit-joff | 2642.5 | 2607.3 |
| lua5.1 | 290.0 | 279.8 |
| lua5.5 | 2416.2 | 2396.7 |

### Library load (all files of LibILP.toc, through tests/load.lua)

| column | interpreter | loads timed | median wall (s) | min | max | memory after load (KiB) |
|---|---|---|---|---|---|---|
| luajit | LuaJIT 2.1.1767980792 (JIT on) | 12 | 0.125 | 0.096 | 0.157 | 5207 |
| luajit-joff | LuaJIT 2.1.1767980792 (JIT off: interpreter) | 12 | 0.097 | 0.089 | 0.128 | 5204 |
| lua5.1 | Lua 5.1 (PUC-Rio) | 9 | 0.175 | 0.111 | 0.223 | 8362 |
| lua5.5 | Lua 5.5 (PUC-Rio) | 9 | 0.158 | 0.120 | 0.179 | 6165 |

### Memory (collectgarbage("count"), MiB)

Before: after reading the model and a full collection. Peak: highest sample during the run. End: after the run and a full collection, with the solved Highs object alive.

| problem | luajit before | peak | end | luajit-joff before | peak | end | lua5.1 before | peak | end | lua5.5 before | peak | end |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1451.lp | 6.5 | 6.8 | 6.5 | 5.3 | 5.7 | 5.3 | 8.4 | 8.9 | 8.4 | 6.2 | 6.5 | 6.2 |
| 2122.lp | 5.8 | 60.7 | 7.1 | 5.6 | 57.0 | 5.6 | 9.0 | 93.1 | 8.9 | 6.5 | 43.7 | 6.5 |
| 2171 | 6.4 | 16.4 | 6.3 | 5.3 | 13.8 | 5.3 | 8.5 | 25.7 | 8.5 | 6.2 | 11.1 | 6.2 |
| 3359 | 5.9 | 12.9 | 6.2 | 5.3 | 11.1 | 5.3 | 8.5 | 15.4 | 8.5 | 6.2 | 7.1 | 6.2 |
| bell5 | 6.4 | 34.5 | 5.9 | 5.3 | 29.6 | 5.3 | 8.5 | 49.7 | 8.5 | 6.2 | 28.4 | 6.2 |
| bound_implied | 6.2 | 8.9 | 6.6 | 5.3 | 8.3 | 5.3 | 8.5 | 19.5 | 8.5 | 6.2 | 8.1 | 6.2 |
| dcmulti | 5.8 | 112.7 | 6.9 | 5.5 | 104.3 | 5.4 | - | - | - | 6.4 | 88.5 | 6.4 |
| dominated-cols-container-overflow | 6.0 | 8.8 | 6.1 | 5.3 | 7.1 | 5.3 | - | - | - | 6.2 | 6.8 | 6.2 |
| egout | 6.3 | 18.3 | 6.2 | 5.3 | 13.1 | 5.3 | - | - | - | 6.3 | 13.8 | 6.3 |
| fixed-binary.lp | 6.3 | 6.6 | 6.3 | 5.3 | 5.6 | 5.3 | - | - | - | 6.2 | 6.5 | 6.2 |
| flugpl | 5.6 | 22.4 | 7.0 | 5.3 | 18.2 | 5.3 | - | - | - | 6.2 | 12.8 | 6.2 |
| gesa2 | 6.2 | 108.3 | 6.5 | 5.9 | 101.7 | 5.8 | - | - | - | 6.7 | 86.4 | 6.7 |
| gt2 | 6.7 | 30.9 | 6.6 | 5.4 | 24.7 | 5.4 | - | - | - | 6.3 | 21.7 | 6.3 |
| issue-2095 | 6.1 | 14.0 | 6.2 | 5.4 | 8.7 | 5.4 | - | - | - | 6.3 | 9.7 | 6.3 |
| issue-2173 | 6.7 | 30.1 | 6.6 | 5.5 | 20.4 | 5.4 | - | - | - | 6.4 | 23.7 | 6.4 |
| issue-2204 | 6.4 | 13.1 | 6.7 | 5.3 | 13.0 | 5.3 | - | - | - | 6.3 | 7.4 | 6.3 |
| issue-2290 | 6.6 | 14.2 | 6.0 | 5.4 | 9.3 | 5.4 | - | - | - | 6.3 | 7.6 | 6.3 |
| issue-2388.lp | 6.9 | 8.8 | 5.7 | 5.4 | 7.1 | 5.4 | - | - | - | 6.3 | 7.0 | 6.3 |
| issue-2446 | 7.4 | 58.8 | 7.4 | 6.1 | 55.2 | 6.0 | - | - | - | 7.2 | 37.8 | 7.2 |
| issue-2585.lp | 5.8 | 8.3 | 5.9 | 5.4 | 6.4 | 5.4 | - | - | - | 6.5 | 7.4 | 6.5 |
| issue-2900 | 6.6 | 15.0 | 6.1 | 5.4 | 12.5 | 5.4 | - | - | - | 6.5 | 8.2 | 6.5 |
| issue-3170 | 6.4 | 14.1 | 6.3 | 5.4 | 9.6 | 5.4 | - | - | - | 6.5 | 9.4 | 6.5 |
| issue-3171 | 6.7 | 24.4 | 6.5 | 5.4 | 23.0 | 5.4 | - | - | - | 6.6 | 19.9 | 6.6 |
| issue-3433 | 6.6 | 32.3 | 6.3 | 5.4 | 28.8 | 5.4 | - | - | - | 6.6 | 23.1 | 6.6 |
| issue-3451 | 6.4 | 106.4 | 6.2 | 5.4 | 103.0 | 5.4 | - | - | - | 6.5 | 90.0 | 6.5 |
| issue-3461 | 6.2 | 26.8 | 6.0 | 5.4 | 24.8 | 5.4 | - | - | - | 6.6 | 16.8 | 6.6 |
| issue-3478.lp | 7.1 | 18.6 | 5.8 | 5.4 | 14.4 | 5.4 | - | - | - | 6.6 | 11.2 | 6.6 |
| large-int-bounds.lp | 6.9 | 57.1 | 6.8 | 5.4 | 48.6 | 5.4 | - | - | - | 6.6 | 16.7 | 6.6 |
| lseu | 5.9 | 35.1 | 6.7 | 5.4 | 33.7 | 5.4 | - | - | - | 6.6 | 26.0 | 6.6 |
| p01 | 6.6 | 17.3 | 6.3 | 5.4 | 14.5 | 5.4 | - | - | - | 6.6 | 11.0 | 6.6 |
| p0548 | 6.4 | 37.1 | 6.0 | 5.6 | 31.5 | 5.5 | - | - | - | 6.7 | 24.7 | 6.7 |
| rgn | 6.2 | 49.5 | 6.0 | 5.4 | 48.5 | 5.4 | - | - | - | 6.6 | 39.6 | 6.6 |
| semi-continuous.lp | 6.7 | 17.5 | 6.8 | 5.4 | 14.4 | 5.4 | - | - | - | 6.6 | 9.4 | 6.6 |
| semi-continuous | 5.6 | 17.7 | 5.8 | 5.4 | 14.4 | 5.4 | - | - | - | 6.6 | 9.4 | 6.6 |
| semi-integer.lp | 6.7 | 12.2 | 7.1 | 5.4 | 12.2 | 5.4 | - | - | - | 6.6 | 7.5 | 6.6 |
| semi-integer | 6.3 | 13.8 | 6.7 | 5.4 | 12.2 | 5.4 | - | - | - | 6.6 | 7.5 | 6.6 |
| small_mip | 6.8 | 7.4 | 6.9 | 5.4 | 5.9 | 5.4 | - | - | - | 6.6 | 7.0 | 6.6 |
| sp150x300d | 6.0 | 29.0 | 6.0 | 5.6 | 20.9 | 5.6 | - | - | - | 6.7 | 20.0 | 6.7 |
| lot_small_s1 | 6.4 | 33.7 | 6.3 | 5.4 | 25.5 | 5.3 | 8.6 | 46.6 | 8.6 | 6.3 | 24.6 | 6.3 |
| lot_small_s2 | 5.7 | 37.3 | 6.5 | 5.4 | 29.3 | 5.3 | 8.6 | 49.4 | 8.6 | 6.3 | 27.6 | 6.3 |
| lot_small_s3 | 6.5 | 54.0 | 6.6 | 5.4 | 45.2 | 5.4 | 8.6 | 81.7 | 8.6 | 6.3 | 47.6 | 6.3 |
| lot_medium_s1 | 6.2 | 142.3 | 6.6 | 5.6 | 126.0 | 5.5 | - | - | - | 6.6 | 116.3 | 6.7 |
| lot_medium_s2 | 7.3 | 108.1 | 6.9 | 5.6 | 98.6 | 5.5 | - | - | - | 6.7 | 82.9 | 6.7 |
| lot_medium_s3 | 6.0 | 93.7 | 6.5 | 5.6 | 86.6 | 5.5 | - | - | - | 6.7 | 78.3 | 6.7 |
| lot_large_s1 | 8.2 | 248.1 | 6.8 | 6.5 | 242.4 | 6.4 | - | - | - | - | - | - |
| lot_large_s2 | 8.7 | 232.8 | 7.6 | - | - | - | - | - | - | - | - | - |
| lot_large_s4 | 6.9 | 268.5 | 6.6 | 6.6 | 270.8 | 6.4 | - | - | - | - | - | - |
| knap_small_s1 | 6.1 | 123.3 | 6.1 | 5.4 | 110.9 | 5.4 | - | - | - | 6.3 | 96.9 | 6.3 |
| knap_medium_s1 | 6.4 | 183.7 | 5.8 | 5.6 | 163.3 | 5.5 | - | - | - | 6.4 | 128.1 | 6.5 |
| knap_large_s1 | 7.4 | 158.9 | 6.9 | 6.2 | 145.9 | 6.1 | - | - | - | 7.3 | 99.9 | 7.4 |
| cfl_small_s1 | 7.1 | 37.3 | 6.8 | 5.5 | 31.0 | 5.5 | - | - | - | 6.7 | 31.1 | 6.7 |
| cfl_medium_s1 | 6.8 | 84.7 | 6.6 | 5.8 | 74.3 | 5.7 | - | - | - | 6.9 | 55.0 | 6.9 |
| cfl_large_s1 | 6.9 | 192.1 | 6.9 | 6.3 | 169.5 | 6.0 | - | - | - | 7.2 | 146.8 | 7.2 |

### Presolve off (three representative problems)

| problem | column | presolve default (s) | nodes / LP iter | presolve off (s) | nodes / LP iter | ratio to native 1 thr, off |
|---|---|---|---|---|---|---|
| lseu | native-threads1 | 0.169 | 9 / 1669 | 0.178 | 9 / 1432 | - |
| lseu | luajit | 16.0 | 9 / 1669 | 12.0 | 9 / 1432 | 67.5 |
| lseu | luajit-joff | 13.0 | 9 / 1669 | 7.67 | 9 / 1432 | 43.0 |
| lseu | lua5.5 | 25.4 | 7 / 1769 | 8.21 | 9 / 1428 | 46.1 (*) |
| lot_small_s3 | native-threads1 | 1.39 | 9 / 4669 | 0.768 | 12 / 2852 | - |
| lot_small_s3 | luajit | 59.8 | 9 / 4669 | 28.3 | 12 / 2852 | 36.8 |
| lot_small_s3 | luajit-joff | 53.5 | 9 / 4669 | 22.5 | 12 / 2852 | 29.3 |
| lot_small_s3 | lua5.5 | 106 | 9 / 4669 | 29.9 | 12 / 2852 | 39.0 |
| cfl_medium_s1 | native-threads1 | 0.480 | 1 / 2447 | 0.270 | 1 / 1723 | - |
| cfl_medium_s1 | luajit | 26.5 | 1 / 2447 | 14.7 | 1 / 1723 | 54.3 |
| cfl_medium_s1 | luajit-joff | 25.6 | 1 / 2447 | 14.5 | 1 / 1723 | 53.6 |
| cfl_medium_s1 | lua5.5 | 41.5 | 1 / 2447 | 17.2 | 1 / 1723 | 63.8 |

### Spread over frames: highs:runAsync driven by LibILP.pump, default budget

| problem | column | synchronous (s) | frames | work in pump (CPU s) | spread total (wall s) | mean frame (ms) | max frame (ms) | work / synchronous | same work | calculated in game at 60 fps: frames / 60 (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| lseu | luajit | 16.0 | 1860 | 15.5 | 15.5 | 8.36 | 21.39 | 0.977 | yes | 31.0 |
| lseu | luajit-joff | 13.0 | 1196 | 10.7 | 11.0 | 8.96 | 19.97 | 0.847 | yes | 19.9 |
| lseu | lua5.5 | 25.4 | 2572 | 21.3 | 21.4 | 8.29 | 15.51 | 0.846 | NO | 42.9 |
| lot_small_s3 | luajit | 59.8 | 7357 | 61.7 | 64.7 | 8.38 | 20.07 | 1.037 | yes | 123 |
| lot_small_s3 | luajit-joff | 53.5 | 5292 | 45.8 | 52.3 | 8.65 | 37.68 | 0.860 | yes | 88.2 |
| lot_small_s3 | lua5.5 | 106 | 10440 | 87.8 | 88.3 | 8.41 | 44.83 | 0.846 | yes | 174 |
| cfl_medium_s1 | luajit | 26.5 | 3260 | 27.9 | 28.1 | 8.55 | 43.02 | 1.059 | yes | 54.3 |
| cfl_medium_s1 | luajit-joff | 25.6 | 2307 | 20.5 | 21.0 | 8.89 | 38.06 | 0.805 | yes | 38.5 |
| cfl_medium_s1 | lua5.5 | 41.5 | 4100 | 34.9 | 36.6 | 8.51 | 31.37 | 0.846 | yes | 68.3 |

### Lua 5.1: estimated share of tests/bit51.lua (a `bit` written in Lua) in the time

Per-call CPU cost measured by tests/bench/bitcost.lua under lua-5.1 (microseconds): arshift 0.181, band 0.618, bnot 0.090, bor 0.572, bxor 0.456, lshift 0.132, rshift 0.142; a call of a C function of the same shape (math.max): 0.055. Calls counted by a run of bench.lua --count-bit (the counting wrapper slows that run, so its time is not used). Estimated cost of bit51 = sum over functions of calls x per-call cost; estimated saving with a C library = sum of calls x (per-call cost - C call cost).

| problem | bit calls (by function) | Lua 5.1 synchronous wall (s) | estimated bit51 time (s) | share | estimated saving with a C bit (s) |
|---|---|---|---|---|---|
| cfl_medium_s1 | band 4033263, bnot 83719, bor 871979, bxor 14705503, lshift 1772762, rshift 1722209 | - | 10.18 | - | 8.92 |
| lot_small_s3 | band 1542943, bnot 70015, bor 729188, bxor 15559195, lshift 677052, rshift 629790 | 135 | 8.65 | 6.4 % | 7.60 |
| lseu | band 1623285, bnot 4201, bor 50418, bxor 2972569, lshift 721918, rshift 722041 | - | 2.59 | - | 2.25 |

### luajit -joff before and after the added yield points (H.tick() sites)

| problem | before: tick sites | wall (s) | nodes / LP iter | after: tick sites | wall (s) | nodes / LP iter | after / before |
|---|---|---|---|---|---|---|---|
| lseu | 33 (not recorded; count at the start) | 13.0 | 9 / 1669 | 231 | 15.0 | 9 / 1669 | 1.15 |

### Result files

| column | file | started (UTC) | finished (UTC) | H.tick() sites in src when loaded | problems |
|---|---|---|---|---|---|
| lua5.1 | lua5.1.gen1.json | 2026-11-24T19:00:21Z | None | 231 | 3 |
| lua5.1 | lua5.1.inst.json | 2026-11-24T19:00:21Z | None | 231 | 6 |
| lua5.1 | lua5.1.seq.json | 2026-11-24T19:08:05Z | None | 231 | 1 |
| lua5.5 | lua5.5.gen1.json | 2026-11-24T17:56:06Z | 2026-11-24T18:17:19Z | not recorded | 9 |
| lua5.5 | lua5.5.inst.json | 2026-11-24T17:56:06Z | 2026-11-24T18:17:50Z | not recorded | 38 |
| lua5.5 | lua5.5.medium.json | 2026-11-24T17:56:06Z | 2026-11-24T18:12:09Z | not recorded | 3 |
| lua5.5-async | lua5.5.async.json | 2026-11-24T18:20:45Z | 2026-11-24T18:27:59Z | not recorded | 3 |
| lua5.5-nosample | lua5.5.nosample.json | 2026-11-24T18:27:59Z | 2026-11-24T18:57:50Z | not recorded | 2 |
| lua5.5-presolve-off | lua5.5.presolve.json | 2026-11-24T18:17:55Z | 2026-11-24T18:20:44Z | not recorded | 3 |
| luajit | luajit.gen1.json | 2026-11-24T18:16:49Z | 2026-11-24T19:01:21Z | not recorded | 9 |
| luajit | luajit.inst.json | 2026-11-24T17:56:06Z | 2026-11-24T18:16:42Z | not recorded | 38 |
| luajit | luajit.large.json | 2026-11-24T18:04:00Z | 2026-11-24T18:25:09Z | not recorded | 3 |
| luajit | luajit.medium.json | 2026-11-24T18:06:19Z | 2026-11-24T18:16:40Z | not recorded | 3 |
| luajit-async | luajit.async.json | 2026-11-24T18:28:00Z | 2026-11-24T18:58:22Z | not recorded | 3 |
| luajit-joff | luajit-joff.gen1.json | 2026-11-24T17:56:06Z | 2026-11-24T18:15:10Z | not recorded | 9 |
| luajit-joff | luajit-joff.inst.json | 2026-11-24T17:56:06Z | 2026-11-24T18:12:01Z | not recorded | 38 |
| luajit-joff | luajit-joff.large.json | 2026-11-24T18:15:10Z | 2026-11-24T19:03:41Z | not recorded | 2 |
| luajit-joff | luajit-joff.medium.json | 2026-11-24T17:56:06Z | 2026-11-24T18:05:54Z | not recorded | 3 |
| luajit-joff-async | luajit-joff.async.json | 2026-11-24T18:14:21Z | 2026-11-24T18:18:29Z | not recorded | 3 |
| luajit-joff-nosample | luajit-joff.nosample.json | 2026-11-24T18:18:30Z | 2026-11-24T18:21:16Z | not recorded | 2 |
| luajit-joff-presolve-off | luajit-joff.presolve.json | 2026-11-24T18:12:05Z | 2026-11-24T18:14:21Z | not recorded | 3 |
| luajit-nosample | luajit.nosample.json | 2026-11-24T18:58:23Z | 2026-11-24T19:03:30Z | not recorded | 2 |
| luajit-presolve-off | luajit.presolve.json | 2026-11-24T18:25:15Z | 2026-11-24T18:27:59Z | not recorded | 3 |
| native-threads1 | native-threads1.json | 2026-11-24T17:55:43Z | 2026-11-24T17:59:03Z | not recorded | 53 |
| native-threads1-presolve-off | native-threads1-presolve-off.json | 2026-11-24T18:03:55Z | 2026-11-24T18:03:59Z | not recorded | 3 |
| native-threadsdefault | native-threadsdefault.json | 2026-11-24T17:59:03Z | 2026-11-24T18:03:38Z | not recorded | 53 |

Runs discarded because they spanned the suspension of 19:31:38 to 19:56:52 local time (wall time more than 1000 s above CPU time):

- lua5.5 (lua5.5.nosample.json), lot_small_s3: 1 run(s) discarded, 2 left
- luajit-joff (luajit-joff.large.json), lot_large_s2: 1 run(s) discarded, 0 left
- luajit (luajit.async.json), lot_small_s3: 1 run(s) discarded, 2 left
- luajit (luajit.gen1.json), knap_large_s1: 1 run(s) discarded, 2 left

Memory sampling cost, luajit, lot_small_s3: with sampling 59.8 s, without 89.2 s.

Memory sampling cost, luajit, lseu: with sampling 16.0 s, without 16.2 s.

Memory sampling cost, luajit-joff, lot_small_s3: with sampling 53.5 s, without 45.6 s.

Memory sampling cost, luajit-joff, lseu: with sampling 13.0 s, without 9.47 s.

Memory sampling cost, lua5.5, lot_small_s3: with sampling 106 s, without 73.8 s.

Memory sampling cost, lua5.5, lseu: with sampling 25.4 s, without 23.2 s.

