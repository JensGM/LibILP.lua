# State of opt/all (2026-11-26, about 11:30)

Desktop work folder: `~/projects/warcraft/scratch/all/` (scripts there; `main-tree` is main
at 5dc0a55's source, `det-tree` is this worktree as of ec27d49).

## Merged and committed

- opt/simplex, search, presolve, cuts, build, alloc, factor, domain (e34e4da); the earlier
  commits of this branch (audits, profile, symmetry exports, solver vector pool).
- 4d6b4ea: `tests/bench/interleave.lua` (solves interleaved as runAsync jobs).
- f41251a: xprofile.txt remade after opt/domain.
- ec27d49: the build made reproducible (passes2 `opairs`, tie-break of hot candidates,
  `tools/reprocheck.sh`, header of build.lua).
- PORTING.md: domain entries 34 to 48 and the interleave proof added; the combined table
  and cost-model paragraph still show the numbers from before opt/domain (to be replaced).

## Finished, all passed (after the domain merge, f41251a; old builds)

- Traces (tr/ref against tr/all-src, all-build, xicp, xic20): 14 of 14 identical each
  (bench: all but the clock's primal_dual_integral).
- Suite: 1009 case lines identical (source, plain, xicp, xic20).
- lua-5.1 test files: 546 case lines identical. conform: no errors on all four.
- Interleave test (il/main, il/all-src, il/xicp; 8 runs each): all ok.
- Coroutine audit: see PORTING.md, "Solves interleaved"; nothing to fix.
- Cost model (cnt/, report via gamecost.lua): bench predicted 11.4 / 10.4 / 9.85 / 9.04 /
  7.75 / 7.64 s (main src, main build, opt/all src, plain, xicp, xic20); planner_2 ratios
  1 / 0.918 / 0.782 / 0.724 / 0.672 / 0.676.
- Determinism: reprocheck identical for plain, xicp, xic20 (det/rc*, 4 builds each).
  Canonical comparison (scratch/all/canon.lua; CANON_EXPAND=1 also expands aliases):
  the coordinator's nondeterministic builds (verify-all/det-*) equal up to names; new xicp
  equal to the proven v-xicp up to names; new xic20 equal to v-xic20 once aliases are
  expanded (3 files read a fixed value through another file-level local). Plain identical.

## Running on the desktop

- Timing A (CPU 3): tim/A.txt, then tim/Afix.txt and tim/Afix-bs1.txt (repeats of samples
  disturbed 10:20-10:27: round 3 planner_1/planner_2 of all trees, round 2 bs-1 of all-b);
  marker `afix-done` in p4.log. Summarise with `lua-5.1 timsum.lua tim/A.txt main-src`
  after replacing those samples.
- proof5.sh (CPUs 22-24): deterministic builds v2-plain, v2-xicp, v2-xic20 from det-tree,
  their traces (tr/v2-*), suites (suite/v2-*.txt), conform (conform/v2-*.txt), interleave
  on v2-xicp (il/v2-xicp); marker `proof5-done` in p5.log.

## Left to do

1. Check proof5 results; copy v2-plain, v2-xicp, v2-xic20 and the source into
   lib_ilp-opt/all-out/{plain,xicp,xic20,src} with VARIANT.txt (keep the unpack line).
2. Put timing A (with the repeated samples) and the cost model into PORTING.md's table.
3. Report to the coordinator, leading with what changed since the last report.
