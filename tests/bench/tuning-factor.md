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
