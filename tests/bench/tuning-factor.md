# Hand-tuned code: the factor, the vectors and PRICE (branch opt/factor)

Entries in the form of PORTING.md's "Hand-tuned code" list, for merging
there. Proven against `main` as the round's brief says (traces, suite,
conformance, the long test files on lua-5.1, the build).

1. **The solves and HVector without math.abs.**
   - What changed: in HFactor's solves (ftranL, btranL, ftranU, btranU,
     solveHyper, solveMatrixT, ftranFT, btranFT, ftranPF, btranPF) and in
     HVector's tight and saxpy, `abs(x) < kHighsTiny` is written
     `x < kHighsTiny and x > kMinusHighsTiny`, `abs(x) > kHighsTiny` is
     written `x > kHighsTiny or x < kMinusHighsTiny`, and
     `abs(x) >= kHighsTiny` is written
     `x >= kHighsTiny or x <= kMinusHighsTiny`, with
     `kMinusHighsTiny = -kHighsTiny` set when the file loads. The two
     constants are copied into locals at the head of the functions whose
     loops use them.
   - Why it is equivalent: for every number x, |x| < t holds exactly when
     -t < x < t, and |x| > t exactly when x > t or x < -t (t = 1e-14 > 0;
     -0, the infinities and subnormals included). For a NaN both forms are
     false under IEEE comparisons (LuaJIT, lua-5.1) and both true in the
     game, whose every comparison with a NaN is true; so every decision is
     the one HiGHS makes wherever the old form made it. No value is
     computed differently: the tested x is the same number.
   - Extra check: a differential test of the three forms against
     `math.abs` over 1.4 million (x, t) pairs (±0, ±infinity, NaN,
     subnormals, the neighbours of each threshold, random magnitudes; t in
     {1e-14, 1e-10, 0, inf, NaN, 0.5, 1e-300}) on lua-5.1 and LuaJIT found
     no difference.
   - Time on 25fv47 (LP, lua-5.1): 4.08 s to 3.92 s.
2. **PRICE, collectAj and the scaling loops tightened.**
   - What changed: priceByColumn, priceByRowWithSwitch,
     priceByRowDenseResult and collectAj test against kHighsTiny as in
     tuning 1, and keep the result's count in a local while their loops
     run, writing it back before anything reads it. priceByRowWithSwitch
     makes its SparseVectorSum (four tables) only when quad_precision.
     applyScale and unapplyScale read the outer vector's scale once per
     vector.
   - Why it is equivalent: the sum is used only when quad_precision (the
     C++ object is empty otherwise); nothing reads result.count while the
     local holds it; the scale product is the same operands in the same
     order.
   - Build step: inlinefn inlines one call fewer (the sumNew statement
     became an expression); no pass is switched off.
   - Time on 25fv47: 4.07 s to 3.81 s (with tuning 1).
3. **buildKernel's helpers and pushes written out.**
   - What changed: in buildKernel's elimination (2.2 to 2.6), buildSimple's
     kernel set-up and singleton stores and updateFT's new U column and R
     row, colDelete, colStoreN, colInsert, colFixMax, rowDelete,
     rowInsert, clinkDel/Add, rlinkDel/Add and vecPush become their
     bodies, with sizes and a column's counts in locals while a loop runs.
     The column search and the cancellation test drop math.abs: |v| >= m
     is v >= m or v <= -m, true for every v and m (the differential test
     above covers it).
   - Why it is equivalent: the helpers are file locals (no test or
     subclass can replace them); the same reads and writes happen in the
     same order. zeroCol stays a method call; colFixMax's body reads
     self.pivot_threshold and self.pivot_tolerance at each use, as before.
   - Build step: 4 fewer vecPush inlinings, 2 fewer inlinefn, 1 more
     stdmax inlined (the calls are gone from the source); no pass off.
   - Time on 25fv47: 4.09 s to 3.75 s (with tunings 1 and 2).
4. **HVector:renew and a pool (inert until a caller uses it).**
   - What changed: `v:renew()` puts a vector back into HVector.new()'s
     state keeping its six tables (other keys removed, scalars reset,
     each table's n set to 0, its old length noted in a weak side table);
     the next setup() removes what the tables held past what it writes.
     `HVector.fromPool`, `toPool` and `poolFor(owner)` let callers reuse
     vectors. Nothing in src/ calls renew yet.
   - Why it is equivalent: setup() from n = 0 writes every entry a new
     vector's setup writes, with the same values, and the tail is
     removed, so renew + setup(size) = new + setup(size), key for key.
   - Extra check: a copy in which HEkkDual and HEkkPrimal take their 7 and
     6 vectors from a pool per HEkk (given back after each solve) and in
     which every setup after renew was compared key for key, by pairs over
     the vector and its six tables, with a new vector: 5131 reuses on
     bell5 alone, no difference; traces of all proof models and the
     suite's case lines identical.
   - Gain with those callers (not committed: src/simplex is not this
     branch's): allocation bell5 4174 to 3457 MB, knap_small_s1 18394 to
     15075 MB; time bell5 15.70 to 15.49 s, knap_small_s1 58.05 to 57.17 s.

Tunings 1 to 4, lua-5.1, CPU 0, three alternating rounds each (mean, range):

| Model | Source | Build output |
|---|---|---|
| 25fv47 | 4.00 to 3.68 s (0.921) | 3.71 to 3.40 s (0.917) |
| planner_1 (planner options) | 5.44 to 5.42 s (0.996) | 4.93 to 4.87 s (0.989) |
| planner_2 (planner options) | 41.97 to 41.78 s (0.996) | 39.89 to 39.53 s (0.991) |
| alchemy B (planner options) | 97.90 to 96.84 s (0.989) | 94.26 to 93.01 s (0.987) |
