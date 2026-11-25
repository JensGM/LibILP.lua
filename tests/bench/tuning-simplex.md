# Hand-tuned code: branch opt/simplex

Entries for PORTING.md's "Hand-tuned code" list, numbered on from its
seven, in that list's form. Kept here so that the branches of the engine
round do not collide in PORTING.md.

Proof and times for these entries: against main at `37fcce4`, on the
desktop (Ryzen 9 7950X3D). Solve traces from the source and from the build
output on planner_1, planner_2, lot_small_s1, knap_small_s1, 25fv47 and
bell5, and on planner_1, planner_2 and the two Craftfolio alchemy cases
(`alchemy-150-225-commit-200s-B` and `-cumplan`) under Craftfolio's
settings; the build's pass counts; every case line of `tests/ported.lua`;
`tests/conform.lua`; and the lua-5.1 case lines of TestHighsHash,
TestPackage5a, TestMipSolver, TestPackage1, TestPackage2, TestSymmetry,
TestCliqueCutOracle and TestDomainOracle (212 lines). Times are lua-5.1 CPU
seconds under Craftfolio's settings, the mean of three rounds with the
trees alternated on one CPU.

8. **HighsLpAggregator.addRow: the vector sum's add written out.**
   - What changed: the loop that adds `weight * vals[i]` runs the double
     overload of `HighsSparseVectorSum.add` in place: HighsCDouble's `+=`
     (the body of `pairAddNum`) and `operator=(double)` on the entry's two
     fields, and the push of a new nonzero index. A weight that is not a
     number still goes through the method.
   - Why it is equivalent: the same operations in the same order on the
     same entry. The entry's fields are written once per step instead of
     twice, and nothing reads them in between. `add` is not virtual in
     HiGHS, and no test replaces it.
   - Time: alchemy B 100.6 s to 97.3 s (0.968); planner_2 48.0 s to 46.8 s
     (0.976).
