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
9. **HEkk: scratch vectors of computePrimal, computeDual and
   factorSolveError kept between calls.**
   - What changed: the C++ makes and sets up local vectors on every call
     (`primal_col`; `dual_col` and `dual_row`; `btran_rhs`, `ftran_rhs`
     and three `std::vector`s of `factorSolveError`). In Lua each new
     HVector grows seven tables from empty, about 8 x size + 6400 entries,
     on every call. Each call site now keeps its vector in a table keyed
     weakly by the HEkk and sets it up again: `setup()` is still called
     (it assigns array, cwork and iwork in full and resets the scalars),
     and index, packIndex and packValue, which `setup()` only resizes,
     are zeroed as a new vector's are. A `vecNew(n, fill)` becomes
     `vecAssign` on the kept table. A different size gets a new vector.
   - Why it is equivalent: the vector handed out holds what a new one
     holds, key for key, and it never leaves the function that uses it
     (none of these functions calls itself, and nothing stores the
     vectors), so no value, order or aliasing changes. `setup()` still
     calls `H.tick()` as before.
   - Extra check: a copy of the tree that compared every reused vector,
     key for key and with its metatable, against a newly made one ran
     all the traces and the whole suite without a difference. bs-1 with
     40 nodes under Craftfolio's settings traced identical too.
   - Allocation (collector stopped, lua-5.1): planner_2 4616 MB to
     4141 MB per solve (0.897); alchemy B 7055 MB to 5909 MB (0.838).
   - Time: within noise offline (alchemy B 98.6 s to 98.2 s, planner_2
     47.6 s to 47.7 s); the gain is in the game, where an allocation
     costs 173 ns and the collector walks the heap.
