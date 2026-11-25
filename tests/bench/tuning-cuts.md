# Tunings of cut separation and the MIP's LP relaxation (branch opt/cuts)

Entries in the form of PORTING.md's "Hand-tuned code" list, numbered on
from its seven. Each was proven on the branch against `main` (5dc0a55):
solve traces byte-identical on planner_1, planner_2, lot_small_s1,
knap_small_s1, 25fv47 and bell5 (HiGHS's default options), on planner_1,
planner_2 and the two alchemy models under the planner's options, and on
bs-1 under the planner's options with `mip_max_nodes=200`, from the source
and from the build output; every case line of `tests/ported.lua`
identical; `tests/conform.lua` clean under lua-5.1; TestCliqueCutOracle,
TestDomainOracle, TestHighsGFkSolve and TestMipSolver on lua-5.1 identical.

Times: lua-5.1, the planner's options, CPU seconds, three rounds with the
trees alternated, as a share of `main`'s time. The times of tunings 9 to
12 were taken before tuning 8 was taken in from opt/simplex, with this
branch's own copy of the same addRow loop (the same code for a number
weight, without tuning 8's type test of the weight, one test per row).

8. **HighsLpAggregator.addRow: the vector sum's add written out.** (Made
   on opt/simplex, commit 21637f4, and taken into this branch; its entry
   from that branch's tuning-simplex.md.)
   - What changed: the loop that adds `weight * vals[i]` runs the double
     overload of `HighsSparseVectorSum.add` in place: HighsCDouble's `+=`
     (the body of `pairAddNum`) and `operator=(double)` on the entry's two
     fields, and the push of a new nonzero index. A weight that is not a
     number still goes through the method.
   - Why it is equivalent: the same operations in the same order on the
     same entry. The entry's fields are written once per step instead of
     twice, and nothing reads them in between. `add` is not virtual in
     HiGHS, and no test replaces it.
   - Time (measured on opt/simplex against 37fcce4, Craftfolio's settings):
     alchemy B 100.6 s to 97.3 s (0.968); planner_2 48.0 s to 46.8 s
     (0.976).
9. **The aggregation's cleanup and row_ap's add written out.**
   - What changed:
     - `getCurrentAggregation` runs `cleanup`, its lambda and
       `H.termIsZero` in place, and reads `getValue` as `hi + lo`.
     - `computeBasicDegenerateDuals` writes out `row_ap:add` for its
       number values the way tuning 8 does in `addRow`.
   - Why it is equivalent: the same reads, comparisons and operations in
     the same order on the same tables; the bounds are read only where
     `termIsZero` would use them (a read has no effect). The sums are always
     the real `HighsSparseVectorSum` the constructor made, never a stand-in.
   - Coupling: tunings 8 and 9 know `HighsSparseVectorSum`'s layout
     (`values[i]` a HighsCDouble table, `nonzeroinds` a vector). A change of
     that layout must change these places too.
   - Time, tunings 8 and 9 together: planner_2 42.8 s to 42.2 s (0.986;
     the three runs spread 40.1 to 44.1 s, so within noise there); alchemy
     B 99.8 s to 95.2 s (0.954).
10. **transform's bound reads and removals written out; shared default
   variable bounds.**
   - What changed:
     - In `HighsTransformedLp.transform` the closures `getLb`, `getUb` and
       `remove` and the `tmpRhs` subtractions of the first and last loops
       run in place; `bestVub[col]`, `bestVlb[col]` are read once per column
       into locals (the same tables; only their fields change); the
       domain's bound vectors and `small_matrix_value` are read once.
     - The constructor fills `bestVlb` and `bestVub` with one shared
       `{ first = -1, second = VarBound() }` per vector instead of two new
       tables per transformed column.
   - Why it is equivalent: `slackLower` and `slackUpper` are still called,
     in the same order, wherever the C++ calls them. Nothing writes to an
     entry whose column is -1 (the constructor replaces such an entry
     before changing it, transform writes only where the column is not -1,
     no other file sees the vectors), so the shared entry reads as the
     C++'s copies.
   - Time, with tunings 8 and 9: planner_2 0.949, alchemy B 0.941.
11. **Lifted mixed-integer cover and cMIR temporaries held as pairs.**
    - What changed:
      - `separateLiftedMixedIntegerCover` keeps the vectors `a`, `u`, `m`
        as pairs of number arrays and every HighsCDouble local (`al`,
        `mlu`, `mu`, `r`, `ulminusetaplusone`, `cplusthreshold`) and every
        temporary of `phi_l` and `gamma_l` as two numbers; `al - r` and
        `al:double()` are computed once.
      - The end of `cmirCutGenerationHeuristic` (scale, rhs, the
        coefficient loop) runs on pairs.
      - `updateViolationAndNorm` and `fast_floor` are written out in the
        cMIR efficacy loop and in `tryGenerateCut`.
    - Why it is equivalent: the pair argument of tuning 2. Each operator
      is replaced by the pair form of the same operator with the operands
      in the same order (`k * al` is `times(al, k)`, `z - x` is
      `pairNumMinus`, `x / al` is `pairDiv` on a copy); a value computed
      twice in the C++ from unchanged operands is computed once.
    - Time, with tunings 8 to 10: planner_2 0.912, alchemy B 0.914.
12. **The cut pool's sort buffer reuses its pairs.**
    - What changed: `HighsCutPool.addCut` fills the pair tables left in
      `sortBuffer` by earlier calls instead of making `Rlen` new ones.
    - Why it is equivalent: the buffer is private to the pool, every pair
      is written before the sort reads it, and only the first `Rlen` are
      sorted and read.
    - Time: within noise (with tunings 8 to 11: planner_2 0.910, alchemy B
      0.923). It removes one table per cut coefficient added to the pool,
      which counts more in the game than offline.
    - Tunings 8 to 12 together, lua-5.1, the planner's options, three runs
      each, main to this branch: planner_2 42.8 s to 39.0 s (0.910),
      alchemy B 99.8 s to 92.1 s (0.923). Build output
      (`tools/build.lua`, main's against this branch's, alternated): planner_2
      42.2 s to 37.6 s (0.891; per round 0.90, 0.86, 0.93), alchemy B 104.1 s
      to 91.1 s (0.874; per round 0.93, 0.78, 0.92). The second round was
      disturbed (main's build ran 117.6 s on alchemy B against 91.6 to
      103.2 s in the others), so the per-round ratios of 0.90 to 0.93 are
      the safer figure.
