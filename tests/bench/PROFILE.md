# Where the time goes on Lua 5.1, and what a build step does about it

Measured 2026-11-24, 20:30 to 22:00, on the development laptop (i9-13900HX)
**under load**: other agents' test runs and the benchmark agent were running,
the 1-minute load average was 12 to 20 and the CPU at 89 to 95 C throughout.
Absolute times are therefore not quiet-machine figures; shares and
back-to-back ratios are. Every figure says where it came from; the raw outputs
are in `tests/bench/profile/`. The source tree was copied to a snapshot at
20:47 (`src/` was being edited by another agent) and every comparison of src
against a build was made on that snapshot.

Interpreter: `/usr/bin/lua-5.1` (PUC-Rio 5.1.5) with `tests/bit51.lua`, a
`bit` library written in Lua that is much slower than the game's C one: its
share (shown as `tests/bit51.lua`) is an artefact and is left out of every
conclusion below.

Tools written for this:

- `tests/profile.lua` — the profiler (count-hook sampling, call counts,
  allocation counts, phase times); `lua-5.1 -e "dofile('tests/bit51.lua')" tests/profile.lua model.mps [seconds] [--mode sample|calls|alloc|phases]`.
- `tests/bench/micro.lua` — the micro-benchmarks (forms in alternation, best of 5).
- `tools/build.lua` — the build step (`lua-5.1 tools/build.lua [--only|--skip list] [--report] [--verify] [--members]`).
- `tools/cxxfacts.lua` — reads HiGHS's headers into `tools/cxxfacts.out.lua`
  (420 classes: member types, methods) for the type-driven transformations.
- `tests/bench/buildcompare.sh` — solve times of several library trees in
  alternation on one CPU.
- `tests/bench/buildcheck.lua` — a solve's trace (every MIP callback event,
  every simplex interrupt check, the info record, the solution, all numbers to
  17 digits) for comparing src with a build line by line.

## Part 1: profiles

### plan-2.mps (656 x 2303 planner model), lua-5.1, sample mode

`tests/bench/profile/plan2-sample.txt`; 20:46-20:53, load 12-18, 91-93 C.
Optimal, objective 0.245359754771, 1 node, 591 simplex iterations, 4.33
million H.tick calls. Solve 404.5 s CPU with the hook, 365.7 s without it
(the sampling hook every 20,000 VM instructions; its own time is measured and
left out of the sampled figures).

| phase | seconds | share | of which in the simplex |
|---|---:|---:|---:|
| presolve | 110.3 | 30.2% | 0 |
| setup (clique table, symmetry) | 3.6 | 1.0% | 0 |
| heuristics: feasibility jump | 34.1 | 9.3% | 0 |
| root LP | 6.9 | 1.9% | 0.5 |
| cuts / separation | 45.8 | 12.5% | 3.2 |
| heuristics: LP-based (rounding, RENS, RINS ...) | 16.4 | 4.5% | 0 |
| heuristics: sub-MIPs (whole sub-solves) | 141.1 | 38.6% | 2.1 |
| analytic centre (IPX) | 7.6 | 2.1% | 0 |
| branch and bound, postsolve, other | 0.1 | 0.0% | 0 |
| total | 365.7 | | 5.8 |

The simplex is 1.6% of the run. The sub-MIP time is all in one heuristic
(`rootReducedCost` starts the sub-MIP: 38.7% total time), and of the presolve
time 44% is `HPresolve.run` with probing (`HighsImplications.runProbing`
16.9%) and `strengthenInequalities` (9.3%).

Ten hottest functions by self time (share of 365.7 s):

| # | function | self | what the interpreter spends it on |
|---|---|---:|---|
| 1 | `HighsCDouble.new` | 7.4% | a table constructor and `setmetatable` per value: every `a + b`, `a * b` on a HighsCDouble allocates one (and the GC later frees it) |
| 2 | `tests/bit51.lua` xor | 5.0% | artefact (a Lua `bit`; the game's is C) |
| 3 | `HighsCDouble.two_sum` | 4.4% | a call (about 30-40 ns) for six flops |
| 4 | `HighsCDouble:add` | 3.4% | `type(v)` (a global call), `self.hi`/`self.lo` field loads and stores, the call of two_sum |
| 5 | `isnan` (HighsVec) | 3.4% | a call for one or two comparisons; called twice by every stdmax/stdmin |
| 6 | `stdmax` (HighsVec) | 3.3% | a call plus two isnan calls for one comparison |
| 7 | FJ `modifyMove` | 2.9% | four method calls `c:score(...)` per call, each with a stdmax |
| 8 | FJ `Constraint.score` | 2.8% | `self.sense` comparisons and `stdmax(0., lhs - self.rhs)` |
| 9 | `HighsCDouble.two_product` | 2.3% | two calls of `split` and a call overhead for 17 flops |
| 10 | `times` (HighsCDouble.lua:165) | 2.2% | a `new()` (allocation) and a method call `res:add` |

By file: HighsCDouble.lua 33.9%, feasibilityjump.lua 16.2%, bit51 10.1%
(artefact), HighsVec.lua 7.8%, HighsDomain.lua 5.6%, HighsHash.lua 5.3%,
HighsHashTree 2.0%, HighsImplications 2.0%. Leaving bit51 out (and charging a
C `bit` at the cost of a plain addition, 0.9 ns against 313 ns), the
HighsCDouble share is 37.7% and the feasibility jump 18.0%.

Top lines: `HighsCDouble.lua:72` (the table constructor of `new`) 5.1%,
`HighsVec.lua:113` (isnan) 3.4%, `HighsVec.lua:126` (stdmax) 2.7%,
`HighsCDouble.lua:71` 2.3%, two_sum's lines 40/41 3.5%,
`feasibilityjump.lua:142` (score's stdmax) 1.6%. Full tables (40 rows) are in
the text file.

### The other profiles

| model | file | solve (hook excluded) | phases | hottest |
|---|---|---:|---|---|
| plan-1.mps (783 x 2817) | plan1-sample.txt | 17.6 s | presolve 99.3% (solved by presolve, as natively) | HighsCDouble.lua 63.2% of the run: new 12.5%, add 7.6%, two_sum 7.0%, two_product 5.6%, times 5.5%, split 5.3%; enumerateSolutions 39% total |
| lot_medium_s3 | lotmed3-sample.txt | 272.1 s | sub-MIP 73.6%, separation 17.0%, LP-based heuristics 4.5%, B&B 1.8% | HighsCDouble.lua 18.3%, HighsVec 13.2% (vecAssign 3.7%, isnan 3.6%, stdmax 3.4%), bit51 11.6%, FJ 9.4%, HighsHash 7.0%, HighsTransformedLp 6.0%, HighsCutGeneration 6.0% |
| 25fv47 (LP) | 25fv47-sample.txt | 5.1 s | simplex 84.8%, presolve 14.6% | HFactor 32.5% (ftranU 11.5%, ftranL 5.7%, btranL 4.1%), HighsSparseMatrix 14.5%, HighsVec 10.5% (stdmax 4.6%), HEkkDualRow 9.7% |

plan-2 on lua-5.1 in alloc mode (`plan2-alloc.txt`; stopped at the 1500 s
time limit, with the collector run by hand, before the end of the solve):
119.9 million HighsCDouble objects, 1.7 million hash-table entries, 1.1
million VarBounds; 25 GB allocated (presolve 11.2 GB, sub-MIPs 5.5 GB,
feasibility jump 3.3 GB, separation 3.2 GB); 22.3 million `bit.band`, 5.4
million `bit.bxor`. In calls mode (`plan2-calls.txt`, stopped at 400 s): 802
million calls, of which `type` 198.5 million (24.8%: nearly all the
`type(v) == "number"` tests of HighsCDouble), setmetatable 50.7 million,
`HighsCDouble.new` 49.1 million, math.floor 45.7 million, two_sum 40.7
million, HighsCDouble's local `double` 37.8 million.

Allocation (lot_small_s1, LuaJIT, alloc mode): 2.49 million HighsCDouble
objects and 922 MB allocated for one 6 s solve (sub-MIP 496 MB, feasibility
jump 146 MB, separation 92 MB); 74,250 `H.vec`, 7,390 `H.vecNew`, 8,146
`H.vecCopy`; about 0.95 million closures, nearly all in the feasibility jump
(`bestMove`'s lambda 469,464, `doVariableMove`'s 280,654, `resetMoves`'
146,294 on lot_small). Calls: isnan 4.07 million, `type` 1.94 million, stdmax
1.89 million of 25.4 million calls in all.

## Micro-benchmarks (lua-5.1, `tests/bench/micro.lua`, 20:49, load 15, 92 C)

One million iterations per form, best of 5, the forms in alternation; the
empty loop (3.9 ns) subtracted.

| operation | first form | ns | second form | ns | (third) | ns |
|---|---|---:|---|---:|---|---:|
| constant | `H.kHighsTiny` | 15.7 | upvalue | 7.4 | literal | 4.0 |
| enum | `H.HighsStatus.kOk` | 30.4 | literal | 9.8 | | |
| library function | `math.floor(x)` | 25.6 | upvalue `floor(x)` | 18.3 | | |
| std::max | `H.stdmax(a, b)` | 85.5 | upvalue `stdmax(a, b)` | 83.0 | inlined NaN-safe expression | 24.5 |
| isnan | `H.isnan(x)` | 34.2 | upvalue | 28.6 | inlined | 8.0 |
| push_back | `H.vecPush(v, x)` | 57.5 | upvalue | 50.5 | inlined | 32.1 |
| member in a loop | `self.tol` | 6.0 | hoisted local | 1.0 | | |
| vector member element | `self.values[i]` | 16.0 | hoisted `values[i]` | 11.1 | | |
| method call | `obj:get(i)` | 38.9 | `get(obj, i)` (upvalue) | 31.8 | | |
| tick counter | `i % 64 == 0` | 7.2 | countdown | 6.5 | | |
| yield point | `H.tick()` | 18.2 | nothing | 0 | | |
| HighsCDouble add | `s = s + x` (new table) | 223.7 | `s:add(x)` | 88.6 | two locals, `two_sum` call | 46.1 |
| (same) | | | | | two locals, two_sum inlined | 20.6 |
| temporary table | `{ first =, second = }` per iteration | 95.9 | reused | 14.0 | | |
| closure | `function ... end` per iteration | 83.3 | hoisted, value as argument | 19.8 | | |
| sparse entries | `v[k].index` (table of tables) | 29.9 | parallel arrays | 25.5 | | |
| table key | `hi .. ":" .. lo` | 374.3 | `hi * 2^20 + lo` | 19.6 | | |
| vector constructor | `H.vec(a, b)` (varargs, select) | 375.0 | `{ [0] = a, b, n = 2 }` | 116.3 | | |
| bit (test library) | `bit.bxor` (bit51, Lua) | 312.6 | plain addition | 0.9 | | |

So: inlining a call saves 25-60 ns; a table read 5-20 ns; a global or `H.`
lookup about 8 ns; the `%` tick counter and `H.tick()` are not worth touching;
allocation (a table, a closure, a string key, varargs) costs 80-350 ns and is
where the big differences are.

## Part 2: the build step

`tools/build.lua` reads LibILP.toc, parses every file with its own Lua 5.1
parser (an AST with every name resolved to its declaration, after
lparser.c), applies the transformations, prints the AST back with every token
on its original line (so error messages and profiles name the source lines),
and writes `build/` with `LibILP.lua`, `LibILP.toc` and `src/` (files not in
the TOC are copied unchanged). It runs under lua-5.1 or LuaJIT in 4 to 20 s.

**The printer is proven, not assumed:** with `--verify` every one of the 337
files is printed back without transformation and must compile to the same
Lua 5.1 bytecode as the source, byte for byte (`string.dump`, which includes
line numbers, local names and constants), plain and stripped. Result: 337 of
337 identical.

**The analysis of H is whole-program and partly observed:** the tool loads
the library from src/ in TOC order and snapshots `H` after every file (which
file first sets each name, whether any later file changes it); it scans every
function body for `H.x = ...` (written after load), for `H[expr] = ...`
outside load-time helpers (a computed-key write; the helpers in HConst,
HStruct and others are accepted only if they are local functions called from
the main chunk alone), and every test file for names the tests or the host set
(stand-ins such as `H.HighsTimer`, `H.Highs`, `H.blas`; hooks such as
`H.tick`, `H.readFile`). A name is localised or folded only if it is set by
an earlier file, never changed afterwards and written by nothing that can run
after load.

### Transformations

| name | what | sites | proof of exactness |
|---|---|---:|---|
| strip | comments and indentation dropped, tokens kept on their lines | 337 files, 6.2 MB to 3.6 MB | same bytecode (verified) |
| localise | `H.x` read in a function becomes a file-level local read at load, for x fixed after load (above); not H.tick, not anything hosts write; respects 180 main-chunk locals and 60 upvalues per function | 1,505 reads, 765 locals | the value read at load equals the value at every later read (established for each name) |
| fold | `H.k`, `H.Enum.k`, `Enum.k` (local alias) numbers to literals (round-trip-exact text; not inf, NaN, -0); an enum table only if never written through and never handed to code as a value; a field only if set before the file loads | 1,117 + 50 + 469 | as above |
| inline | `isnan`, `stdmax`, `stdmin`, `vecPush` (their text in HighsVec.lua is checked) replaced by their bodies; stdmax(a, b) is `(not (ISNAN(a) or ISNAN(b) or not (a < b)) and b or a)`: the same comparisons in the same order, nil and NaN included; an argument that is not a local or a literal first goes to a new local where the call is the first thing its statement evaluates | 55 isnan, 402 stdmax, 188 stdmin, 531 vecPush, 479 arguments moved | the same operations in the same order; arguments evaluated once, in their order, nothing with an effect evaluated before them |
| devirt | in a method of class C, `self:m()` becomes `C.m(self)` when C alone owns m (observed on the loaded classes), C has no subclass, and no field m is set anywhere else (src and tests); a getter (`return E` of self, parameters, literals and operators) is inlined there, and at `self.member:m()` for members HiGHS declares as objects of a class and the port never replaces | 2,023 calls, 162 getters | `C.m` is looked up at call time, so a test replacing it still takes effect |
| hoist | in a method of C, a loop's reads of `self.m`, for m declared a vector or object member of C in HiGHS's headers and never replaced (below), become one read before the loop | 213 reads, 172 locals | the member's table is the same throughout the loop |
| inlinefn | a call of a small local function of the same file (no varargs, no closure, one return at the end, at most 15 statements), made as a statement, becomes its body in a do block with renamed locals; free names must mean the same at the call site | 755 | the same statements on the same values |
| cdscalar | scalar replacement of HighsCDouble (next section) | 50 locals, 364 statements (with the guarded ones), 48 reads | the bodies of the HighsCDouble methods written out on pairs of numbers, in the same order of operations; the source of src/util/HighsCDouble.lua is fingerprinted, a change switches it off |

Not implemented, measured not to pay: rewriting `x % n == k` tick counters
(0.6 ns of 7.2 ns per test).

### The port's rule "members are assigned into, never replaced", checked

`lua-5.1 tools/build.lua --members` lists every class member HiGHS declares
as a vector or an object that the port replaces after construction: 496 never
replaced, 427 replaced (`tests/bench/profile/members.txt`). Construction is
an assignment to a fresh object (a local made by `{}`, `setmetatable({...})`,
`X.new(...)` or a local constructor function, or the `self` of a `struct`
initialiser); `x.m = H.vecResize(x.m, ...)` keeps the table; anything else is
a replacement. Whole-object copies (`for k, v in pairs(other) do self[k] = v
end`) replace every member of their class: HPresolve (89 members),
HighsCliqueTable, Highs, HighsPseudocost, HighsMipSolverData, HighsLpMods,
HEkkDualRow, Symbolic, HighsSimplexAnalysis, HighsCutPool, HighsLp,
HighsDynamicRowMatrix, HighsConflictPool and others. Many replacements are
`self.v = vecCopy(other.v)` in copy and assign methods (for example
HighsDomain's `copy`, CutpoolPropagation:assign) and `self.v = vec()` in
setup methods. Each is a deviation from PORTING.md's rule that someone
should look at; the hoisting simply skips those members.

### Scalar replacement of HighsCDouble (cdscalar)

A local `x` of a function qualifies if it is declared `local x = E` (or `local
x`) and assigned only `x = E`, with E a HighsCDouble expression (a qualifying
local, `HighsCDouble.new(a[, b])` with any a and b, `A + v`, `A - v`, `A *
v`, `A / v` with A such an expression and v anything, the same with a number
literal on the left, unary minus, parentheses), and is otherwise used only in
`x:add(e)`, `x:sub(e)`, `x:mul(e)`, `x:div(e)`, `x:set(e)`,
`x:renormalize()` as statements, `x:double()`, `HighsCDouble.double(x)`,
`x:lt(e)` ... `x:ne(e)` (e a local or a literal), or inside such an E: never
stored, passed, returned, compared with `<` or `==`, or seen by a closure.
Such an x becomes `x_hi, x_lo`, and each statement on it becomes, in a `do`
block of temporaries, the HighsCDouble functions it calls written out on
numbers: two_sum, split, two_product, add, sub, mul, div, plus, minus,
times, new, the metamethods, with every floating-point operation in the
method's order. An operand of unknown type gets the method's own
`type(v) == "number"` test. A read is `(x_hi + x_lo)` as `double` computes
it. Further, any statement `r:add(e)` (sub, mul, div, set, renormalize) in a
file that has the class's local alias runs the same written-out body on
`r.hi`, `r.lo` under the guard `getmetatable(r) == HighsCDouble` (and
`type(n) == "number"` for a local n on the left of an operator in e), and
the original call otherwise: exact whatever r and n turn out to be. Likewise
a statement `y = E`, `local y = E` or `return E` whose E is arithmetic on
locals, number literals and `HighsCDouble.new(...)` of them runs on pairs
under a guard on its locals (each guessed a HighsCDouble or a number from how
the function uses it; a wrong guess only means the original statement runs),
and its result is made exactly as `new(hi, lo)` makes one
(`setmetatable({ hi = , lo = }, HighsCDouble)`), so that `a - b - c` makes
one object instead of two and calls nothing. A function is left as it is when the pairs and temporaries would pass 190
active locals. A read of an expression that is not a local, first in the
condition of an `if`, is computed on pairs before the `if`.

What it does not do yet (and would cover most of the remaining HighsCDouble
time): values that escape (passed to `HighsCDouble.min`, stored in vectors,
returned) are not materialised at the escape point, so their local stays an
object; the `std::vector<HighsCDouble>` members (HighsDomain's
`activitymin_`/`activitymax_`, HighsLinearSumBounds' sums,
HighsCutGeneration) are not split; functions taking and returning
HighsCDouble get no second entry point on pairs.

### Speed-ups, under load (lua-5.1, back to back)

`tests/bench/buildcompare.sh` on CPU 8, the trees in alternation, 2 or 3
rounds, means; load 15 to 20, 89 to 95 C. Same objective, iterations and
nodes in every run. Noise between rounds is about 3 to 5%.

| tree | 25fv47 (LP) | lot_small_s1 | plan-1 | source |
|---|---:|---:|---:|---|
| src | 1.000 | 1.000 | 1.000 | |
| strip only | 0.971 | 1.003 | 1.000 | compare1 (no code change: noise) |
| localise | 0.978 | 1.007 | 1.009 | compare1 |
| fold | 0.980 | 0.995 | 0.996 | compare1 |
| inline v1 (simple arguments) | 0.933 | 0.949 | 0.981 | compare1 |
| the four together | 0.928 | 0.940 | 0.988 | compare1 |
| inline v2 (with argument hoisting) | 0.988 | 0.936 | 0.953 | compare2 |
| the four with inline v2 | 0.950 | 0.950 | 0.956 | compare2 |
| devirt | 0.966 | 0.996 | 0.893 * | compare3 |
| hoist | 0.974 | 0.988 | 0.881 * | compare3 |
| the six together | 0.925 | 0.913 | 0.871 * | compare3 |
| inlinefn | 0.998 | 1.007 | 0.939 | compare4 |
| the seven together | 0.935 | 0.915 | 0.926 | compare4 |
| cdscalar v1 alone (locals only) | 0.991 | 0.987 | 0.839 | compare5 |
| all eight with cdscalar v1 | 0.972 | 0.880 | 0.795 | compare5 |
| cdscalar v2 alone (+ guarded statements and expressions) | 0.988 | 0.955 | 0.804 | compare6 (load 12-14) |
| all eight with cdscalar v2 | 0.924 | 0.867 | 0.777 | compare6 |

(*) compare3's src mean for plan-1 contains one slow outlier (17.96 s against
15.5 to 15.7 s in the other comparisons); against 15.6 s the plan-1 ratios of
compare3 are about 1.00 (devirt, hoist) and 0.99 (six together).

plan-2.mps on lua-5.1, the whole solve in `--mode phases` (wrappers on
the phase functions only), src and the build back to back on CPU 4:

| phase | src (21:36, load 16.7, 93 C) | all eight, cdscalar v1 (21:41, load 14.8, 89 C) | ratio |
|---|---:|---:|---:|
| presolve | 71.90 | 64.65 | 0.90 |
| setup | 1.53 | 1.37 | 0.90 |
| feasibility jump | 18.63 | 14.69 | 0.79 |
| root LP | 3.51 | 2.48 | 0.71 |
| cuts / separation | 24.17 | 21.98 | 0.91 |
| LP-based heuristics | 8.12 | 7.88 | 0.97 |
| sub-MIPs | 72.54 | 61.66 | 0.85 |
| analytic centre | 3.58 | 3.46 | 0.97 |
| total | 204.06 | 178.25 | 0.874 |

Same objective (0.245359754771), 1 node, 591 iterations, 4,332,752
H.tick calls in both. (In sample mode the same solve took 366 s without the
hook's own time: sampling with `debug.getinfo` allocates and disturbs the run
far beyond its measured time, so the sampled seconds above are good for
shares, not for absolute time.)

Again with all eight and cdscalar v2, back to back on CPU 4:

| phase | src (21:49, load 10.9, 83 C) | all eight, cdscalar v2 (21:52, load 9.3, 84 C) | ratio |
|---|---:|---:|---:|
| presolve | 66.16 | 58.43 | 0.88 |
| setup | 1.45 | 1.29 | 0.89 |
| feasibility jump | 17.31 | 13.37 | 0.77 |
| root LP | 3.44 | 2.32 | 0.67 |
| cuts / separation | 22.86 | 19.45 | 0.85 |
| LP-based heuristics | 7.72 | 4.80 | 0.62 |
| sub-MIPs | 67.99 | 55.68 | 0.82 |
| analytic centre | 3.58 | 3.30 | 0.92 |
| total | 190.59 | 158.70 | 0.833 |

Same objective, node, iteration and H.tick counts.

What is left on plan-2 with the final build (`plan2-build6-sample.txt`, 21:57,
load 4.2, 73 C; 162.8 s without the hook, sampling every 50,000
instructions): HighsCDouble.lua 27.2% (new 6.7%, times 4.4%), feasibility
jump 18.4% (Constraint.score 7.4%, modifyMove 4.6%: method calls and
closures), HighsDomain 11.4%, bit51 10.7% (artefact), HighsHash 5.4%.

What is left of HighsCDouble after the build: on plan-1 with all eight (v1),
`tests/bench/profile/plan1-build5-sample.txt`, HighsCDouble.lua is still 51.7%
of the run (new 12.4%, times 8.5%, minus 6.1%, double 4.9%, add 5.5%): the
values that escape (activities passed to and returned from functions, vector
elements, arguments of `HighsCDouble.min`/`abs`) still go through objects.

Library load, all 337 files, best of 10 in one process (lua-5.1, CPU 8,
22:22, load 10.7, 85 C): src 0.092 s, strip only 0.084 s, the four simple
transformations 0.086 s, all eight 0.094 s CPU. Memory after load and a full
collection: src 8,344 KiB, strip only 8,348 KiB, the four simple ones 8,358
KiB, all eight 8,924 KiB (inlinefn and cdscalar make the code larger). The
source text is not kept after compiling, so stripping comments saves
nothing in memory and 8% of the load time.

### Proof on the test suite

Each build was made from the 20:47 snapshot and the whole suite run on it
with LuaJIT (`luajit -e 'dofile("tests/load.lua")()' tests/ported.lua` in the
tree, the whole library loaded first in TOC order, as the build requires),
and compared case by case, with each case's check count, with the same run
on the snapshot's src:

- strip+localise+fold+inline v1: identical (474 HiGHS cases pass, 45
  skipped; the port's own 479 pass, 6 fail, 2 skipped: the 6 are
  TestPackage4a's known failures, in src too).
- with inline v2, with devirt and hoist, and with inlinefn: identical except
  three `TestInterface` cases (`interface-runAsync-mip-progress*`), which
  passed in the 20:47 src run but fail on the unchanged src when TestInterface
  runs alone, and failed in a second whole-suite run of the unchanged src at
  21:32: they depend on the real clock (the run is spread over frames by
  time), not on the build.
- all eight with cdscalar v1, run side by side with that second src run
  (21:32): identical case by case, check counts included (474 HiGHS cases
  pass, 45 skipped; the port's own 479 pass, 9 fail, 2 skipped in both; the
  oracle files TestDualOracle, TestPrimalOracle, TestIpxOracle,
  TestPdlpOracle, TestQuassOracle, TestHipoOracle, TestFactorDirect,
  TestHighsCDouble, TestMipSolver, TestPresolve, TestDomainOracle,
  TestCliqueCutOracle all pass unchanged).
- all eight with cdscalar v2 (the final build, `build6`): identical case by
  case to the 21:32 src run (474 HiGHS cases pass, 45 skipped; own 479
  pass, 9 fail, 2 skipped; the 9 are the 6 TestPackage4a and 3 TestInterface
  failures of src itself).
- Traces (`tests/bench/buildcheck.lua`, LuaJIT): src and all eight with
  cdscalar v2 print identical traces, line for line and to 17 digits, for
  plan-1 (47 lines), plan-2 (71 lines: 25 MIP callback events with bounds,
  gap and LP iterations, the info record, every solution value),
  lot_small_s1 (63), knap_small_s1 (3,305: a 1,120-node branch and bound)
  and 25fv47 (2,521: every simplex interrupt check with iteration count and
  objective).

`luajit tests/conform.lua` run inside each build tree: no errors (the same 2
warnings and 50 notes as the source).

## Part 3: what a build step cannot fix

Shares of plan-2's 365.7 s (bit51 left out where it matters), with what a
Lua-specific rewrite of that one piece would be and what it must keep.

| piece | share | the rewrite | must keep |
|---|---:|---|---|
| HighsCDouble as a table per value: allocation in every operator, method calls for every operation (two_sum, split, two_product) | 33.9% of plan-2 (37.7% without bit51), 63% of plan-1, 18% of lot_medium | the build's cdscalar covers locals; the rest needs the data to change: `std::vector<HighsCDouble>` members (activities in HighsDomain, HighsLinearSumBounds' sums, cut generation's vectors) as two parallel number vectors `x_hi[i]`, `x_lo[i]`, and helpers taking and returning pairs | the same operations in the same order (two_sum, two_product, the renormalisation), so that every result is bit-identical and the iteration and node counts still match HiGHS |
| closures for C++ lambdas created per call (feasibility jump `forEachMove(varIdx, function(move) ... end)` in `bestMove`, `doVariableMove`, `resetMoves`; cut generation; transformed LP) | FJ 16.2% of plan-2 (feasibility jump phase 9.3%, plus FJ inside sub-MIPs); about 1 million closures per lot_small solve | lambda lifting: a file-level function taking the captured values as arguments (83 ns against 20 ns per iteration in the micro-benchmark); mechanical where the lambda only reads its captures | the same calls in the same order; captures that the lambda assigns must stay shared |
| 64-bit hashes as pairs of numbers, with the multiply-shift in 16-bit pieces and `bit` calls; table keys made as strings of two numbers | HighsHash 5.3%, HighsHashTree 2.0% (plus most of bit51's 10.1%) | a 52-bit-safe split (two 26-bit halves) or numeric keys instead of `hi .. ":" .. lo` (374 ns against 20 ns) | the same hash values bit for bit (the order of hash-table iteration and so the run depend on them) |
| per-call temporary vectors (`H.vecNew`, `H.vecAssign` of work vectors, `H.vec(...)` varargs) | vecAssign 3.7% of lot_medium; H.vec 375 ns per call against 116 ns | keep work vectors in the object and reset only the used part; table constructors instead of the varargs `H.vec` | the vector contents seen by the algorithm |
| sets as sorted vectors, NodeSet and the node queue's multimaps | below 1% here (B&B is 0% of plan-2) | not worth it for these models | the iteration order |
| the simplex inner loops (HFactor ftran/btran, price) | 1.6% of plan-2; 85% of an LP (25fv47: HFactor 32.5%) | already locals-heavy; little left that is not the interpreter | iteration counts |

## Quieter-machine timings (22:02-22:11)

After the benchmark agent had finished; two other agents' LuaJIT test runs
were still on the machine. A fresh snapshot of src at 22:02 and its build
with the eight transformations; lua-5.1 on CPU 4, one process at a time
(`tests/bench/profile/quiet1/`).

| model | src (s) | all eight (s) | ratio | load, temperature |
|---|---:|---:|---:|---|
| plan-1 | 13.10, 13.07, 13.32 | 10.17, 10.25, 10.35 | 0.780 | 2.6-3.9, 68-82 C |
| 25fv47 | 4.17, 4.18, 4.23 | 3.85, 3.91, 3.89 | 0.930 | 2.7-4.0, 70-78 C |
| lot_small_s1 | 6.62, 6.68, 6.55 | 5.75, 5.87, 5.97 | 0.885 | 2.9-4.5, 71-87 C |
| plan-2 (phases mode) | 182.66 | 158.60 | 0.868 | 4.5 and 5.3 (above 4: other agents' tests), 84-88 C |

plan-2 per phase, src then all eight: presolve 65.63 / 58.83, feasibility
jump 17.29 / 14.16, root LP 3.40 / 2.50, separation 22.44 / 20.81, LP-based
heuristics 9.05 / 6.89, sub-MIPs 59.96 / 50.79, analytic centre 3.36 / 3.22.
Library load best of 10: 0.089 s src, 0.092 s build; memory after load 8,354
and 8,934 KiB. Micro-benchmarks (`quiet1/micro.txt`) on the quieter machine
give the same ratios as the table above at about 85% of its nanoseconds
(e.g. H.stdmax 75.1 against inline 21.6 ns; H.kHighsTiny 7.3, literal 1.5).

## Lambda inlining (the `lambda` transformation)

Implemented as inlining rather than lifting, because it removes the closures
and the calls together: (1) a function literal called in place as a
statement, `(function(p) BODY end)(args)`, becomes `do local p = args BODY
end` when BODY has no return and no varargs (the same statements at the same
moment on the same variables); (2) a method call made as a statement, on a
receiver of known class (self in a method, a member HiGHS declares as an
object and the port never replaces, a local of known class), with a function
literal among its arguments, becomes the method's body (no return, at most
15 statements, no closure of its own) with the parameter that receives the
literal replaced by the literal, if that parameter is used once, as the
function of a call or as an argument. Repeated, `self:forEachMove(v,
function(move) ... end)` goes through `forEachMove` and
`JumpMove:forEachVarMove` to `f(self.moves[v])` and ends in (1): no closure,
three calls fewer per move. Applied: 10 method calls and 5 literals, all in
`mip/feasibilityjump.lua` (bestMove, resetMoves, updateWeights twice,
doVariableMove's inner lambda; doVariableMove's outer lambda, passed to
`Problem:setValue` whose body has a return value used in an expression,
stays a closure).

Measured (`compare7.txt`, lua-5.1 CPU 4, load 6.3-9.4): lambda alone
lot_small_s1 0.922, plan-1 0.989 (no feasibility jump runs there), 25fv47
0.996; all nine 0.797 on lot_small_s1 against 0.878 for the eight before.
Feasibility jump phase of lot_small_s1 (phases mode): 0.78 s to 0.62 s.

plan-2, src against all nine (`plan2-phases-s2-*.txt`, CPU 4, 22:17 and
22:20, load 6.8 and 8.5, 69-86 C): 183.41 s against 149.42 s (0.815); the
feasibility jump phase 17.09 s against 9.63 s (0.56), sub-MIPs 62.40 against
46.84 (0.75, they run the feasibility jump too), presolve 63.66 against
58.07 (0.91), separation 22.76 against 21.06, LP-based heuristics 9.28
against 6.82.

The suite caught a fault in the first version of this pass: it gave the
`self` of every method a class from where its function is stored, and the
methods of `Interface.lua` are defined on a table `M` and copied into
`Highs` (and applied to stand-ins by the tests), so `self:getNumCol()` in
`M:numVariables` was inlined with Highs's body and 8 TestInterface cases
failed. Fixed: a method's self has a class only if the method is defined on
the class table itself, under one of its names, and only if no other table
reachable from the library holds the same function; the same condition now
guards hoisting.

Proof of the final build (all nine, snapshot of 22:02, `build11`):
the whole suite identical case by case, check counts included, to the same
snapshot's src (474 HiGHS cases pass, 45 skipped; the port's own 482 pass, 6
fail, 2 skipped in both: the 6 are TestPackage4a's; the TestInterface
runAsync cases pass in both this time); `tests/conform.lua` clean; traces
identical for plan-1 (47 lines), plan-2 (74), lot_small_s1 (63),
knap_small_s1 (3,120), 25fv47 (2,521) and bell5 (666, a branch and bound
with real branching); the build is the same text from lua-5.1 twice and
from LuaJIT.

Final timings, src against the final build (`quiet2/`, 22:49-22:59, CPU 4;
the machine was loaded again: load 7.2 rising to 11.1, 91-94 C, so these
are not quiet figures): plan-1 13.95 s to 10.77 s (0.772), 25fv47 4.29 to
3.97 (0.925), lot_small_s1 6.93 to 5.47 (0.789), means of 3 alternating
rounds. plan-2 (this snapshot does 663 simplex iterations, as native HiGHS
does) 230.32 s to 202.14 s (0.878) with the load rising from 8.0 to 11.1
during the second run; per phase: feasibility jump 21.89 to 12.96 (0.59),
sub-MIPs 85.55 to 63.40 (0.74), LP-based heuristics 13.28 to 9.27 (0.70),
separation 31.68 to 28.41 (0.90), root LP 4.77 to 3.17 (0.66), presolve
67.36 to 78.98 (1.17: the load spike fell in that phase; it was 0.88 to
0.91 in every earlier pair). The pair at 22:17-22:23 (load 6.8 and 8.5,
all nine before the Interface fix) gave 0.815. Library load 0.111 against
0.117 s; memory after load 8,354 against 9,124 KiB.

Other closures. The call-count mode on plan-2 (`plan2-calls.txt`) counts
174,297 closures made in the first 400 s, the largest groups 58,132 at
`HPresolve.lua:1192`, 15,968 at `HPresolveStrengthenIneq.lua:157` (a sort
comparator, called 14.7 million times), 15,766 at `:184`, 5,528 in
HighsMatrixSlice, 5,148 in HighsImplications; at about 60 to 80 ns to make a
closure, all of them together cost about 15 ms of the solve. Outside the
feasibility jump, closures are not where the time goes; what is expensive is
calling through them (the comparator), which inlining a sort cannot remove.

## HighsCDouble across function boundaries: what was found

- Materialising at escape points is exact only where the receiving code is
  known not to keep or mutate the object: a HighsCDouble passed to a function
  is a C++ `HighsCDouble&` in most places (HighsLinearSumBounds' `update`
  changes its argument in place), so a fresh copy is not the same thing. The
  guarded forms above already cover the commonest escape, the activity
  argument of `update`, by running the method body on `activity.hi`,
  `activity.lo` under `getmetatable(activity) == HighsCDouble`.
- Pair entry points (a second `g__pair` returning hi, lo) for the small
  functions that return HighsCDouble (`activityContributionMin/Max`,
  `computeDelta` in HighsDomain): their returns are `coef * CD(ub)` with a
  parameter on the left. The fast path is exact under a guard
  `type(coef) == "number"`, but the fallback cannot return a pair: other
  classes do define arithmetic metamethods (`Interface.lua`'s expressions,
  QpVector), so with a coef of another kind the original returns whatever
  that class makes, which a pair cannot carry. A pair entry is exact only if
  the C++ parameter types are taken as facts (`double coef` is a Lua number,
  which the port's rules promise). Not implemented: it rests on that
  assumption, which is the owner's to accept.
- Splitting `std::vector<HighsCDouble>` members into two number vectors: the
  members (HighsDomain `activitymin_`, `activitymax_`, CutpoolPropagation
  `activitycuts_`, HighsLinearSumBounds' sums) are all replaced somewhere
  (copy and assign methods) and their elements are passed to functions
  (`update(..., self.sumUpper[sum], ...)`), so not every access is a plain
  element read or method call the tool could rewrite. Not done.

## 64-bit hashes and string keys

There is one string key built from two numbers: `hashKey(hi, lo) = hi ..
":" .. lo` in `HPresolveParallelRowsAndCols.lua` (two uses). hi and lo are
the two 32-bit halves of a 64-bit hash, so one number cannot hold both
exactly (2^64 > 2^53); a nested table `t[hi][lo]` would be exact for
lookups, but the table's iteration (if any) and its emptiness tests would
have to be rewritten too, and it is used in two loops only (not in the
profile's top 40). The arithmetic of HighsHash (`mullo32` with 16-bit pieces,
`pair_hash`) is exact integer arithmetic on doubles; doing it with fewer,
larger pieces would be a hand rewrite with the same results, not a
mechanical transformation. Most of the 5-7% is `bit` calls, which in the
game are C. Nothing implemented.

## Members the port replaces after construction

`lua-5.1 tools/build.lua --members` (after the facts file also read `.hh`
headers): 590 members HiGHS declares as vectors or objects are never
replaced, 467 are (`tests/bench/profile/members.txt`, one line per member
with up to four places). By class, the ten largest: HPresolve 45,
HighsMipSolverData 27, HighsSimplexAnalysis 21, Highs 20, HighsCliqueTable
17, HMpsFF 15, HighsPseudocost 14, HighsLpMods 13, HighsLp 13,
HighsDynamicRowMatrix 12 (then Analyse 12, Symbolic 11, HighsCutPool 9,
HighsIis 8; 106 classes in all). 274 of the 467 come from whole-object copies
(`for k, v in pairs(other) do self[k] = v end`), 178 from writes through an
object whose class the tool cannot tell (`x.m = ...` with x not a method's
self).

## Shipping the build output in the game

- `lua-5.1 tools/build.lua` (or `luajit tools/build.lua`) from the addon
  folder writes `build/`: `LibILP.toc` (the same lines as the source TOC),
  `LibILP.lua` and `src/...` with every file the TOC lists. That folder, renamed
  `LibILP`, is the addon: the game needs nothing else. The tool also copies
  the files under src/ that the TOC does not list (for tests that load them
  by name); they can be left out of a package.
- `tests/`, `tools/`, `reference/` and the source `src/` stay out of the
  shipped folder. The tool needs `tests/` (it reads the test files for the
  names tests write into H) and `tools/cxxfacts.out.lua` (committed; made
  again with `lua-5.1 tools/cxxfacts.lua` when the headers in reference/
  change) at build time only.
- Before shipping: `LIBILP_BUILD=build luajit tests/ported.lua` (the whole
  suite on the build), `cd build && luajit ../tests/conform.lua` (the game's
  limits and globals), and `tests/bench/tracecompare.sh . build tests/tmp/t
  <models>` (identical traces). The build is deterministic: the same src
  gives the same build/.
- A developer rebuilds with the one command above after any change to src/;
  `build/` is in .gitignore.

## Commands for the timings

One at a time, recording load and temperature (the commands print both):

    P=<folder of plan-1.mps and plan-2.mps>
    lua-5.1 tools/build.lua --out build
    CPU=8 REPS=3 tests/bench/buildcompare.sh "$P/plan-1.mps tests/instances/25fv47.mps tests/bench/models/lot_small_s1.mps" "src=$PWD all=$PWD/build"
    taskset -c 8 lua-5.1 -e "dofile('tests/bit51.lua')" tests/profile.lua $P/plan-2.mps --mode phases
    LIBILP_BUILD=build taskset -c 8 lua-5.1 -e "dofile('tests/bit51.lua')" tests/profile.lua $P/plan-2.mps --mode phases
    taskset -c 8 lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/micro.lua 5
    (the load time and memory: the loop in this file's "Library load" paragraph, best of 10 per tree)
