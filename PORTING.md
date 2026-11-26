# Porting HiGHS to Lua

LibILP is a port of [HiGHS](https://github.com/ERGO-Code/HiGHS) to Lua, for
use inside World of Warcraft addons. This file is the guide for that work:
what is ported, how the Lua code is laid out, the rules every ported file
follows, and how each piece is proven against the original.

- **Reference:** HiGHS 1.16.0, commit `f3f113d` (2026-11-11). A copy of its
  source is expected at `reference/HiGHS/` (not committed; clone it from
  GitHub at that commit).
- **Licence and credit:** HiGHS is MIT-licensed. The port carries the same
  licence and HiGHS's copyright notice (`LICENSE`). Every ported file names
  the HiGHS file it comes from.
- **Oracle:** `tests/.venv` holds `highspy`, the reference solver itself, for
  comparing answers on model files the port writes.

## Method: tests first

HiGHS's own test suite (`reference/HiGHS/check/Test*.cpp`, Catch2) is ported
with the code, and comes first:

1. Port the test file for the module to `tests/ported/Test<Name>.lua`, case
   by case, keeping the case names. Run it: it fails.
2. Port the module until those tests pass.
3. Where the module produces answers HiGHS also produces (a factorisation, an
   LP optimum, a presolved model, a MIP optimum), also compare against
   `highspy` on generated problems.
4. A test case that cannot apply (it tests something out of scope, or a C++
   detail) is kept as `SKIP("reason")`, never silently dropped.

**HiGHS's cases are the tests.** Most of them go through the `Highs` class,
so that class comes early, as the real class with the parts that are not
ported yet raising `not ported: <what>`. A case then runs and fails at the
piece that is missing, instead of being skipped.

**The port's own checks are few** (decided with the maintainer on
2026-11-24). A check that is not from HiGHS is written only for:

- what exists only in the Lua port, as HiGHS has tests for its C and Fortran
  interfaces: `H.vec`, the 64-bit arithmetic on two numbers, the run spread
  over frames, the interface for addons, the test support itself;
- comparison with the reference solver (step 3).

Checks written to bring up a layer before the `Highs` class could reach it
(`TestPackage*.lua`, most of `TestFactorDirect.lua`) are scaffolding: once
HiGHS's cases run through that layer and pass, what they duplicate is
deleted. The runner counts HiGHS's cases and the port's own apart.

Run the ported tests with `luajit tests/ported.lua [name filter]`.

## Scope

All of HiGHS, and the whole of its test suite (58 files, 508 cases) is the
definition of done: every `check/Test*.cpp` is ported, and the port is
finished when they all pass. The order is by what depends on what: utilities
and LP data, the factorisation, the simplex solvers, the `Highs` class,
presolve, the MIP solver; then ranging, IIS, rays and the other features of
the `Highs` class; then the QP solver, the interior point solvers (IPX with
BASICLU, HiPO) and PDLP.

Not applicable (confirmed by the maintainer on 2026-11-24: the port's only
runtime is Lua, and these test other runtimes rather than the solver). Their
cases are kept, skipped with this reason:

- `TestCAPI.c`, `TestFortranAPI.f90`: the C and Fortran interfaces.
- `cublas_example.cpp`, `cublas_gpu_start.cpp`: GPU examples.
- `TestHighsExternalDeps.cpp`: loading external native libraries.
- `TestHighsParallel.cpp`: the task scheduler on OS threads. The port runs on
  one thread; where HiGHS spawns tasks, they run in order.

Everything else is in scope. A case is skipped only with a stated reason, and
the skips are counted in every test run.

## Layout

Lua files mirror the HiGHS tree under `src/`, one Lua file per `.cpp`/`.h`
pair, same name:

| HiGHS | Lua |
|---|---|
| `highs/util/HFactor.{h,cpp}`, `HFactorRefactor.cpp`, … | `src/util/HFactor.lua` |
| `highs/simplex/HEkkDual.{h,cpp}` | `src/simplex/HEkkDual.lua` |
| `highs/mip/HighsSearch.{h,cpp}` | `src/mip/HighsSearch.lua` |
| `highs/presolve/HPresolve.{h,cpp}` | `src/presolve/HPresolve.lua` |
| `highs/lp_data/Highs.cpp`, `Highs.h` | `src/lp_data/Highs.lua` |
| `check/TestFactor.cpp` | `tests/ported/TestFactor.lua` |
| `check/instances/afiro.mps` | `tests/instances/afiro.mps` (copy what a test uses) |

## The interface for addons

The interface addons use is HiGHS's own, in Lua form: the `Highs` class with
its methods (`addCol`/`addVar`, `addRow`, `changeObjectiveSense`,
`setOptionValue`, `run`, `getModelStatus`, `getSolution`, `getInfo`, …),
called the Lua way (a colon, extra return values instead of out-parameters,
tables for structs), plus what the game needs and HiGHS does not have: a run
that is spread over frames, can be cancelled and reports progress.

A column or row is named by the index HiGHS gives it, which the adding call
returns; an addon keeps that handle and never does index arithmetic, so the
zero base of the port does not concern it. Where HiGHS's own modelling layer
in `highspy` has a convenience over the raw call (a row given as a map from
column to coefficient, `minimize`/`maximize`, reading a value by handle), the
Lua interface has the same, under the same name.

Craftfolio is the first addon to use it: its models are written against this
interface once the port is ready (package 14).

## Rules for ported code

**The language is Lua 5.1 as World of Warcraft runs it.** No `goto`, no
integer division or bitwise operators (use `math.floor`, and `bit.band` etc.
from the `bit` library, which the game and LuaJIT both have), no `table.unpack`
(it is `unpack`), no `require`, `io`, `os` or `debug` in `src/`. A coroutine
cannot yield across `pcall`, a metamethod or an iterator function written in
C, so no solver code runs inside `pcall` or a `table.sort` comparator that
could yield.

**Namespace.** Nothing is global except `LibILP`. Internals live in
`LibILP.highs`, called `H` in every file:

```lua
-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HFactor.cpp and HFactor.h, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

local HFactor = {}
HFactor.__index = HFactor
H.HFactor = HFactor

function HFactor.new() return setmetatable({ ... }, HFactor) end
```

A file reads what it needs from `H` at the top (`local HVector = H.HVector`);
load order is the order of the TOC.

**Arrays are zero-based, as in HiGHS.** This is the one deliberate departure
from Lua habit: index arithmetic is copied from the C++ unchanged, which is
what makes the port checkable line against line. So `a[0]` is the first
entry, loops run `for i = 0, n - 1`, and a compressed column is
`for k = start[j], start[j + 1] - 1`. Never use `#` or `ipairs` on such an
array. The public API in `LibILP.lua` stays one-based and converts at the
boundary.

**`std::vector` is a table with its length in the field `n`**
(`src/util/HighsVec.lua`): `H.vec(1, 2)`, `H.vecNew(n, fill)`, `v.n` for
`size()`, `H.vecResize`, `H.vecAssign`, `H.vecPush`, `H.vecPop`, `H.vecClear`,
`H.vecCopy`, `H.vecEqual`. Use these everywhere a C++ vector is a member, an
argument or a return value, so that every file agrees. A raw pointer plus a
count (as many `Highs` methods take) is such a table plus the count argument.

**Calling conventions, so that tests and code written apart fit together:**

- A method is called with a colon: `highs.run()` is `highs:run()`.
- A C++ out-parameter becomes an extra return value, after the declared one,
  in the order of the parameter list: `HighsStatus getInfoValue(name, value)`
  is `local status, value = highs:getInfoValue(name)`. An in-out parameter
  that is a struct or a vector is passed in and changed in place, as in C++.
- A method that returns a reference to a struct (`getLp()`, `getSolution()`,
  `getInfo()`, `getBasis()`, `getOptions()`, `getModel()`) returns the table.
- Overloads that Lua cannot tell apart by argument type get the suffix HiGHS
  uses in its own C interface where there is one, otherwise a suffix naming
  the difference; the port's file says so next to the method.
- Enumerators are fields of a table in `H` named as the enum:
  `H.HighsStatus.kOk`, `H.HighsModelStatus.kOptimal`, `H.ObjSense.kMaximize`,
  `H.HighsVarType.kInteger`, `H.MatrixFormat.kColwise`, with HiGHS's numeric
  values. Free constants are fields of `H`: `H.kHighsInf`.
- A struct is a table made by `H.<Struct>.new()`, with HiGHS's field names:
  `local lp = H.HighsLp.new(); lp.num_col_ = 2; lp.col_cost_ = H.vec(1, 2)`.
- Files: `readModel(path)` and `writeModel(path)` keep their signatures and
  go through `H.readFile(path)` (returns the text, or nil) and
  `H.writeFile(path, text)`. The test support sets them; in the game they are
  not there and the methods return an error status.

Settled when the tests were ported (the tests are written this way, so the
code must be):

- **Overloads.** One name, told apart by the Lua type or the number of the
  arguments: `setOptionValue` (a string, a boolean, or a number: a whole
  number or an infinity is the `HighsInt` overload, any other number the
  `double` one), the by-range / by-set / by-mask families (`getCols`,
  `getRows`, `deleteCols`, `deleteRows`, `deleteVars`, `changeColsCost`,
  `changeColsBounds`, `changeRowsBounds`, …), `passModel`, `setSolution`,
  `setBasis`, `passHessian`, `HighsSparseMatrix:assess`. The one renamed
  overload is `setCallbackC(fn, data)` for the C-style callback.
- **Typed getters return the value in its own type:** `getOptionValue`,
  `getInfoValue`, `getRunDataValue` return `status, value`; `getOptionType`
  returns `status, type`.
- **Enumerators and macros that are bare in C++ are bare in `H`:**
  `H.kSimplexStrategyDual`, `H.HIGHS_VERSION_MAJOR`. Only `X::kY` is
  `H.X.kY`.
- **Static methods use a dot:** `Highs.resetThreadScheduler(true)`.
- **Arrays that C++ fills through a raw pointer stay arguments,** filled in
  place with their `n` left alone (nil where C++ passes `nullptr`). Scalars
  that C++ returns through a pointer or reference are returned:
  `local status, num_nz = highs:getBasisSolve(rhs, solution, indices)`.
- **A struct that a method only fills is returned,** also on an error or a
  warning: `getRanging()`, `getIis()`, `getIllConditioning(...)`,
  `getFixedLp()`.
- **Structs returned by reference are live.** A test keeps the table from
  `getLp()`, `getInfo()`, `getSolution()` or `getBasis()` across runs and
  `readModel`, so the class updates those tables in place and never replaces
  them. What C++ passes by value is copied.
- **`operator==`** on `HighsLp`, `HighsModel`, `HighsSparseMatrix` and
  `HighsHessian` is `==`: their metatables have `__eq`.
- **A callback** is `function(callback_type, message, data_out, data_in, user_data)`.
- **Constructors** are `X.new(...)` with the C++ constructor's arguments:
  `Highs.new()`, `H.HighsCallback.new(highs)`,
  `H.HighsMipSolver.new(callback, options, lp, solution)`,
  `H.HighsMipSolverData.new(mipsolver)`, `H.HighsCliqueTable.new(n)`,
  `H.HighsCliqueTable.CliqueVar.new(col, val)`. A nested type is a field of
  its class (`H.HighsDomain.Reason.branching()`).
- **A C++ namespace is a table:** `ipx::LpSolver` is `H.Ipx.LpSolver`. Free
  functions keep their names in `H` (`H.FactorHighs_inertia`).
- **A template parameter comes first as an argument:**
  `HighsGFkSolve:fromCSC(k, ...)`, `:setRhs(k, ...)`, `:solve(k, fn)`.
- **What a method receives by value it copies:** `passModel`,
  `passHessian(hessian)`, `setSolution`, `addLinearObjective`.
- **`operator()`** is `__call` (`orbitope(row, col)`).
- **`std::pair`:** one that a function returns becomes two return values; one
  that is stored (an element of a vector, a field) is `{ first = , second = }`.
- **Plain enums** are reachable both ways: `H.kX` and `H.Enum.kX`.
- **Copying and comparing a struct:** `x:copy()` (a new deep copy),
  `x:assign(y)` (deep copy into the same table, for live references),
  `x:equal(y)`, and `__eq` for `==`.
- **`std::unordered_map` and `std::map` with plain keys** are Lua tables.
- **64-bit integers** (`uint64_t` in hashes and the random generator) are two
  numbers, high and low, with exact arithmetic in `H.u64`.
- **An in-out scalar** is passed in and returned:
  `_, numBoundChgs = implications:runProbing(0, numBoundChgs)`.
  When a function has several reference scalars and reads any of them, the
  parameter list is kept whole and all of them come back in parameter order:
  `out_from, out_to, in_from, in_to, entry = H.updateOutInIndex(collection, out_from, out_to, in_from, in_to, entry)`.
- **A method returning a pointer that may be null** returns the table or nil.
- **A getter for a wrong type cannot exist:** the `getInfoValue` and
  `getOptionValue` checks that pass a variable of the wrong C++ type are
  kept as comments in the ported tests.
- **Options that only concern threads** (`threads`, `parallel`,
  `mip_search_simulate_concurrency`) are accepted and stored; the run is on
  one thread whatever they say.
- **Build macros** (`#ifdef HIPO`) are booleans in `H` (`H.HIPO`). The
  ported tests ask for HiPO in two ways, so the package that ports it sets
  both: `H.Hipo` (its table) and `H.HIPO = true`.
- **`H.ZLIB_FOUND` is not set.** HiGHS reads compressed model files only when
  built with zlib, and its tests of that are inside `#ifdef ZLIB_FOUND`. The
  port has no zlib, so those branches do not run, as in a HiGHS built
  without it.
- **A `std::string&` that a function fills** is returned after the declared
  return value, like any other scalar (`local status, log = readLp(...)`).
- **The `presolve::` namespace is flattened:** `H.HPresolve`,
  `H.HighsPostsolveStack`; nested enums stay nested
  (`H.HPresolve.Result`, `H.HighsPostsolveStack.OrigRowType.kCut`).
- **Timers and profiling are not passed around:** where C++ hands a
  `HighsTimer*` to a method (`HPresolve:setInput`), the Lua method has no
  such argument.
- **Bit flags:** `1 << k` is `2 ^ k`, and an `|` of distinct bits is their
  sum; tests on a flag use `bit.band`.
- **More live references:** `getPresolvedModel()`, `getPresolvedLp()`,
  `getRunData()` and `getPresolveLog()` return tables that stay the same
  across `presolve()` and `run()`.
- **Files a test writes** go to `tests/tmp/` and are removed by the test.
- **Guards** used by the ported tests, each of which the named part must set
  when it exists: `H.Highs`, `H.HighsMipSolver`, `H.HFactor`,
  `H.HighsOptions`, `H.HighsLogOptions`, `H.highsStatusToString`, the methods
  `H.Highs.getRanging`, `getIis`, `getDualRay`, `crossover`,
  `getICrashInfo`, and `H.Quass` (QP), `H.Ipx`, `H.Hipo`, `H.Pdlp`,
  `H.HPresolve`, `H.HighsGFkSolve`.

Settled when the code was ported (general rules; each file's header lists
its own cases):

- **A pointer into the middle of an array** is the array and an offset
  (`a, ao`); nil for the offset means 0. Where the offsets go in the
  argument list is not settled: see "Conventions still to reconcile".
- **A pointer to a scalar used as an array** is a one-entry vector
  (`&domchg, 1` is `H.vec(domchg), 1`).
- **A pointer or reference out of the middle of an array that a function
  returns** comes back as the array and the offset:
  `len, inds, vals, offset = cutpool:getCut(i)`, the same for
  `lprelaxation:getRow(row)` and `mipdata_:getRow(row)`.
- **A C++ destructor that matters** (one that unregisters, resets a flag)
  is an explicit method the owner calls at every exit of the scope:
  `dom:destroy()` (`HighsDomain`), `Playground:destroy()` (`HighsSearch`).
  A destructor that only frees memory is dropped.
- **`std::move`** leaves the source empty, as in C++: the moved-to table
  takes the members, the moved-from one gets fresh empty members of its own,
  so two objects never share a vector (`HighsLp:moveAssign`, used by
  `HEkk:moveLp` and `moveBackLpAndUnapplyScaling`). Where the target is a
  table others hold (`PreprocessorPoint`, `permuteSym`), its contents are
  replaced in place.
- **Copy constructor and `operator=`** of a class with live parts are
  `x:copy()` and `x:assign(y)`, as for structs; what C++ does not copy is
  not copied (`HighsDomain` `operator=` skips `infeasible_pos`, its copy
  constructor `redundantRows_`).
- **`std::set` and `std::multimap`** that are iterated in order are sorted
  vectors with binary search. Methods, as on `NodeSet`: `size`, `empty`,
  `lower_bound`, `upper_bound` (return positions), `get(pos)`, `emplace`,
  `erase`, `iter`. An iterator is a position; one kept across changes is
  the element or its key instead (`eqiters` in `HPresolve`). A set that is
  never iterated in order may be a keyed table with a `size` field
  (`freeList` in `HEkkDualRow`).
- **`std::set<std::pair<…>>`** is `H.StdPairSet` (`mip/HighsDynamicRowMatrix.lua`).
- **`std::map` with ordered use** (`lower_bound`) is a sorted list of keys
  with their values (`possibleScales` in `HPresolveSparsify`).
- **`std::unordered_map` / `std::unordered_set` walked in hash order**
  become Lua tables walked in increasing key order; this is a listed
  difference where the order can change the result.
- **`std::unordered_multimap`** is a table from key to a list of entries in
  libstdc++'s order (`HPresolveParallelRowsAndCols`).
- **A matrix slice** (`util/HighsMatrixSlice.lua`) is walked one way:
  `for index, value, pos in slice:iter() do`, in the C++ iterator's order;
  `pos` is the node for the list, tree and position slices, nil otherwise.
  The iterator classes and `HighsSliceNonzero` have no Lua form.
- **`operator[]` of a class** that is not a struct or vector is a method
  `at(p)` (`ipx::Basis`).
- **C++ library random engines** (`default_random_engine`,
  `uniform_int_distribution`) reproduce libstdc++ (IPX).
- **A struct with a field named `end`** keeps the name: `c["end"]`
  (`Clique` in `HighsCliqueTable`).
- **64-bit hashes** are passed as two numbers `hi, lo`
  (`isDuplicate(hi, lo, …)`) and stored as `{ hi = , lo = }`
  (`basis_.hash`, `vertexHash`). A `uint64_t` key of a Lua table is the
  string of the two. `HighsHashHelpers::hash` of an `int64_t` is
  `hash_u64` of its two halves.
- **Hash keys:** C++ hashes the key's bytes, so the caller states the
  layout: `hash(int | vector | {first, second})`, `hash_u64`, `hash_words`;
  other key types pass `{ hash = , equal = }` to the table or tree. `find`
  returns the entry (`.value_`), `operator[]` is `index(key)`, and
  `for_each` stops on any return that is not nil or false (0 stops it).
- **`uint32_t` bit sets** are numbers handled with `bit`; only their bits
  are compared (the results of `bit` are signed). `uint8` flags wrap mod 256.
- **`HighsCDouble` against a plain number** is `x:lt(v)` and friends (a Lua
  5.1 limit); `+=` and the like are `add`, `sub`, `mul`, `div`.
- **`int64` values** are doubles, exact below 2^53.
- **Sorting.** `pdqsort` (and `pdqsort_branchless`, `std::partial_sort`)
  may be a stable sort or `table.sort` only where the comparator is a total
  order on the elements sorted: then every correct sort gives HiGHS's
  result, and the file says so. Where it is not total, the order of ties
  can change the run; such a use is a listed difference (see below).
  `table.sort` runs on a one-based copy, and its comparator must not yield.
  `std::sort`, `std::partition`, `priority_queue`/`push_heap` and
  `nth_element`, where ties matter, follow libstdc++'s steps
  (`Analyse.lua`'s `stdSort`, `HighsDomain.lua`).
- **Random numbers from the C++ library** (`std::mt19937`,
  `uniform_real_distribution` as libstdc++'s `generate_canonical`) are
  carried over bit for bit (`mip/feasibilityjump.lua`).
- **Overloads that Lua cannot tell apart by type** are told apart by the
  number of arguments (`debugHighsSolution` with 5, 7 or 9; the ray methods
  of `HighsInterface`, so that a nil first argument still works); only where
  both type and count agree does the second get a suffix
  (`PushPrimalFromZ`, `PushDualFromX` in IPX `crossover`;
  `HPresolve:substituteRowColRhs`).
- **A template parameter that is a function** (`F` in `setValue`) is a Lua
  function; one that is a type (`Int` or `Int64`) needs no argument.
- **Tuples** are tables; the form is not settled (see "Conventions still to
  reconcile").
- **`int64_t&` counters returned by a getter** cannot be written through:
  the caller writes the member the reference is to
  (`worker.heur_stats.lp_iterations`, `cliquetable.numNeighbourhoodQueries`).
- **A function returning `Int` status** returns a number (0 for success),
  never a boolean: test it with `~= 0` (HiPO, BASICLU, AMD, RCM).
- **`char` arguments** are one-character strings (`trans` = `"N"`, `"T"`;
  IPX `constr_type` `"<"`, `"="`, `">"`).
- **C truncation** of a double to an integer is `trunc` toward zero
  (`lu_def.lua`, `M.idx_t` in METIS); C integer division truncates
  (`M.idiv`).
- **`float` (`real_t` in METIS)** is rounded to single precision where C
  stores it or computes in float.
- **Memory allocation cannot fail:** `malloc`/`realloc` are `H.vecNew` /
  `H.vecResize`; out-of-memory branches are dead.
- **`goto`** becomes a loop around the part from the label (`goto retry`
  in RENS and RINS, the state machine of `mmdupd`).
- **Exceptions:** `std::logic_error` and `exit(1)` are Lua errors;
  `REQUIRE_NOTHROW(f())` is `REQUIRE(pcall(f))` in tests only.
- **A pure virtual method** raises if the derived class lacks it; a derived
  class sets the base as `__index` of its own class table
  (`H.HighsSeparator`, `Hipo.LinearSolver`).
- **A C++ namespace that is not `ipx`, `hipo` or `presolve`** keeps its
  name as a table: `H.external_feasibilityjump`, `H.basiclu`, `H.metis`,
  `H.amd`, `H.rcm`, `H.blas`. `hipo::` is `H.Hipo`.
- **Members C++ leaves uninitialised** start at 0, false or the "unknown"
  enumerator, so nothing reads nil.
- **No clock in the game.** Time is read through `H.getWallTime()` when it
  is set, else it is 0; a timer argument may be nil and then reads 0, so
  `time_limit` has no effect without a clock. `H.HighsTimer` is used when
  it exists.
- **Cancellation:** every solver loop that checks a time limit or an
  interrupt also calls `H.tick()`; a cancelled run ends as `kInterrupt`
  (simplex, MIP, QP, IPX) or as a time limit (PDLP, symmetry detection).
- **Files of another package that are needed** are read from `H` at call
  time, and a missing one raises `not ported: <name>`. Some files carry a
  private fallback for a missing helper; these are listed under "Not
  ported" and go when the owner's file loads.
- **Files:** `FILE*` is anything with `write`; `H.fopen(path, "w"|"a")`
  ends in `H.writeFile`, `H.stdout` is a sink in game, `H.istringstream(text)`
  reads like the C++ stream.
- **Do not write `local X = H.X or {}`** for a class another file defines:
  it adopts whatever stand-in a test left there.

Conventions still to reconcile (two forms in use; neither is the rule yet):

- **Where the offset of a pointer argument goes.** Right after its array
  (`cblas_daxpy(n, alpha, x, xo, incx, y, yo, incy)` in
  `extern/blas/mycblas.lua`; METIS `libmetis/gklib.lua`; BASICLU;
  `hipo/factorhighs/DgemmParallel.lua`) against one optional offset at the
  end of the argument list (`propagateRowUpper`, `conflictAnalysis` in
  `mip/HighsDomain.lua`; `addConstraint(…, [offset])` in
  `mip/feasibilityjump.lua`; cuPDLP-C in `pdlp/cupdlp/`).
- **A pointer into an array as an argument: offset or copy.** The array and
  an offset (as above) against a copy of the entries into a new vector that
  starts at 0 (`removedModelFixedCol` in `presolve/HPresolveInitialSweep.lua`;
  the clique and cut in `mip/HighsMachineSchedSeparator.lua`; the FTRAN
  right-hand side in `ipm/ipx/`; the test
  `efficient-add-row` in `tests/ported/TestLpModification.lua`).
- **Replacing a destructor.** `destroy()` (`mip/HighsDomain.lua`,
  `mip/HighsSearch.lua`, `mip/HighsPrimalHeuristics.lua`) against `close()`
  (`PresolveProbingScope` in `presolve/HPresolveUtils.lua`).
- **Tuples.** One-based `{ [1] = , [2] = , [3] = }`
  (`presolve/HighsSymmetry.lua`, `jobOrder` in
  `mip/HighsMachineSchedSeparator.lua`) against zero-based `[0], [1], [2]`
  (`getInfeasibleRows` and `solutions_` in `mip/HighsMipSolverData.lua`,
  read so in `mip/HighsPrimalHeuristics.lua`) against named fields
  (`adjacency` values `{ p = , binCol = , t = }` in
  `mip/HighsMachineSchedSeparator.lua`).
- **pdqsort where the order is not total.** A stable sort
  (`mip/HighsCliqueTable.lua`, `mip/HighsCutGeneration.lua`,
  `presolve/HighsSymmetry.lua`, `mip/HighsTableauSeparator.lua`,
  `mip/HighsPrimalHeuristics.lua`, `mip/HighsMachineSchedSeparator.lua`,
  `presolve/HPresolveFourierMotzkin.lua`) against reproducing the library's
  own algorithm so ties come out as in HiGHS (`stdSort` in
  `hipo/factorhighs/Analyse.lua`, `std::partition` and `push_heap` in
  `mip/HighsDomain.lua`). HiGHS's own `pdqsort` is now ported
  (`src/extern/pdqsort/pdqsort.lua`: `H.pdqsort(v, first, last[, comp])`,
  `H.pdqsort_branchless`, ties as in HiGHS), but none of the files above
  calls it yet; whether they all should is not decided. The presolve rule
  files use a stable merge sort (`HPresolveUtils.lua`).
- **Sorted-set implementations.** Each file has its own: `H.StdPairSet`
  (`mip/HighsDynamicRowMatrix.lua`), `LocalDomChgSet` (`mip/HighsDomain.lua`),
  `NodeSet` (`mip/HighsNodeQueue.lua`), `HPresolve.IntSet`
  (`presolve/HPresolve.lua`), a set in `presolve/HPresolveFourierMotzkin.lua`,
  `freespaces` in `mip/HighsCliqueTable.lua`, `freeList` in
  `simplex/HEkkDualRow.lua`. Not yet one shared class.
- **`TaskGroup` twice.** `H.parallel.TaskGroup` in
  `parallel/HighsParallel.lua` (with `destroy()` for `~TaskGroup`) and a
  local stand-in in `mip/HighsMipSolverData.lua`; no other file uses
  `H.parallel` yet.
- **Where a namespace's helpers go.** `pdlp/hipdlp/logger.lua` puts
  `format`, `integer`, `sci`, `fix` in `H` itself (as `H.x = H.x or …`,
  because HiPO has helpers of the same names), while
  `ipm/hipo/auxiliary/Logger.lua` puts its own in `H.Hipo`
  (`Hipo.format`, `Hipo.sci`).

**Names are HiGHS's.** Classes, methods, fields (`num_row_`, `a_matrix_`,
`baseIndex`), enumerators (`kHighsInf`, `HighsStatus.kOk`) and constants keep
their names, so that a search in the reference finds the original. Enums are
tables of numbers in `H`; `kHighsInf` is `math.huge`.

**Follow the original line by line.** The port is a translation, not a
rewrite: same control flow, same tolerances, same order of operations. Where
the C++ cannot be carried over (templates, references, iterators, threads),
do the plain thing and leave a one-line comment saying what the original did.
Do not "improve" an algorithm; a difference from HiGHS is a bug unless this
file lists it.

**Numbers.** `double` is Lua's number. `HighsInt` values are whole doubles;
use `math.floor` where C++ truncates. `HighsCDouble` (compensated arithmetic)
is ported as `H.HighsCDouble` and used wherever the original uses it.

**Cooperation.** A solve can take long, and the game must stay responsive.
Long loops call `H.tick()` (it may yield; it returns true if the solve was
cancelled) at the points where HiGHS checks its time limit or interrupt.
There is no time limit unless the caller sets one.

**No output.** HiGHS's logging, timers and analysis records are dropped;
`highsLogDev`/`highsLogUser` calls become nothing. Debug checks
(`HighsDebugStatus`) are kept where a test relies on them.

## Speed comes last, and from a compile step

Decided by the maintainer on 2026-11-24:

1. **No optimisation before the tests pass.** Until a package passes its
   ported tests, its code is the plain translation and nothing else.
2. **Then a compile step, not hand-tuning.** The files under `src/` stay the
   readable, line-for-line port and remain the reference. A build script
   produces the files the addon ships from them: small functions inlined
   (the compensated-arithmetic helpers, vector helpers), constants folded,
   fields and functions hoisted into locals. The shipped files are run
   through the same ported tests as the source.
3. **Lua-specific rewrites of hot code only later, if the benchmark still
   shows a need,** and each one checked against the plain version.

Measured on the development machine for the simplex's inner loop (a sparse
column added into a dense vector, 100 million updates): C 0.036 s, LuaJIT
0.14 s, LuaJIT without its JIT 1.23 s, Lua 5.5 1.55 s. The game runs a Lua 5.1
interpreter, so the port is expected to run 50 to 100 times slower than HiGHS
for the same steps, and it works in part of each frame only.

### Hand-tuned code

Allowed by the maintainer on 2026-11-24: equivalent rewrites of hot code
into faster Lua, made on branches and merged only when proven equivalent.
The rewrite must keep HiGHS's arithmetic, the same floating-point operations
in the same order. It must also keep every call that a test or a subclass
can override. It may drop helper calls, temporary tables and repeated reads
of values that cannot change in between.

Each tuning below was proven on its branch against the snapshot it started
from (branch `snapshot/2026-11-24`):

- **Traces:** solve traces (`tests/bench/tracecompare.sh`) byte-identical
  on planner_1, planner_2, lot_small_s1, knap_small_s1, 25fv47 and bell5,
  from the source and from the build output. From `Write out
  propagateRowUpper/Lower on pairs` on, planner_1 and planner_2 were also
  traced under Craftfolio's settings.
- **Suite:** every case line of `tests/ported.lua` identical, check counts
  included, from the source and from the build output.
- **Conformance:** `tests/conform.lua` clean.
- **Lua 5.1:** the long test files on `/usr/bin/lua-5.1`: 178 case lines,
  identical.

Times are on lua-5.1, as a share of the snapshot's time for the faithful
source.

1. **HighsCDouble: two_sum, split and two_product written out.**
   - What changed: the operators and methods compute the error-free
     transformations in place. They build their results with a table
     constructor and `setmetatable` instead of calling `new`.
   - Why it is equivalent: the same operations in the same order give the
     same bits, and the result table has the same fields and metatable.
   - Extra check: a differential test of every operation against the old
     file, over 7 million operands with -0, infinities and NaN, found no
     difference.
   - Build step: `local function double` stays, because the build's
     cdscalar pass checks the text of the functions it copies;
     `CD_FINGERPRINT` in `tools/build.lua` holds the new text.
   - Time on planner_1: 13.8 s to 10.5 s.
2. **HighsCDouble temporaries held as pairs in callers.**
   - What changed: HighsCDouble gets pair forms of its operations
     (`pairAdd`, `pairTimesNum`, `pairDiv` and the rest). Each takes and
     returns hi, lo as two numbers, and its body is the method or operator
     it names. HighsDomain, HighsLinearSumBounds, HPresolve,
     strengthenInequalities, extractCliques and the VarBound code use them
     where C++ keeps a HighsCDouble local or vector element that is never
     handed out as an object.
   - Why it is equivalent: the operations are the same, only the storage
     changes. A value is turned back into a table wherever the C++ passes it
     on, and `x:add(x)` keeps the method form, because it reads `x.lo`
     after changing it.
   - Time on planner_1: 10.5 s to 5.6 s.
3. **HighsDomain: fewer allocations and repeated reads.**
   - What changed:
     - Propagation reuses its per-row tables of changed bounds; every entry
       is written before it is read.
     - The redundancy checks build a RowSide only when they store it.
     - The cut-mark test works on pairs.
     - Member reads that a loop never writes are read once before it.
   - Why it is equivalent: nothing a later step reads is different.
     `feastol()` is still called, once per call where the C++ calls it
     once, so an override is honoured.
   - Left out: a direct read of `integrality_` in place of
     `variableType()`. `TestCliqueCutOracle` overrides that method, so the
     rewrite would have changed behaviour.
   - Time: within noise on these models.
4. **Feasibility jump: lambdas and score written out.**
   - What changed:
     - The `forEachMove` lambdas become their bodies, run on
       `self.jumpMove.moves[v]`. A lambda called at once with the same
       arguments does the same thing as its body in place.
     - `bestMove` reads a move's score without building a Move table.
     - `score`'s `stdmax(0., d)` is written out with its tests in C++'s
       order. NaN is tested with the game-safe form of `H.isnan`; the test
       on the constant 0 is dropped, because 0 is never NaN.
     - `updateValue` reuses its pair tables and bound scratch.
   - Time on planner_2: 0.61 to 0.50; lot_small_s1: 0.88 to 0.70.
5. **propagateRowUpper/Lower written out on pairs.**
   - What changed: each entry's contribution, residual and bound (minus,
     divide, abs, times `kHighsTiny`) are written out in place: one helper
     call per entry instead of six. `propagate`'s per-round lambdas are
     inlined.
   - Why it is equivalent: the same reasons as tunings 2 and 4.
   - Times from here on were taken under Craftfolio's settings.
   - Time per entry: 483 ns to 355 ns.
   - Time on planner_2: 0.561 to 0.555 of the snapshot.
6. **Cut generation's HighsCDouble temporaries held as pairs.**
   - What changed:
     - `transform` and `untransform` keep `tmpRhs` as two numbers.
     - The lifted cover's partial sums and candidate tests run on pairs.
     - `HighsSparseVectorSum.add` writes `entry:add` out.
   - Why it is equivalent: the pair argument of tuning 2.
     `HighsSparseVectorSum.add` keeps the method call when the value added
     is the entry itself. That test uses `rawequal`, because `~=` between
     two HighsCDoubles compares their values.
   - Time on planner_2: 0.555 to 0.546 of the snapshot.
7. **adjustedUb/Lb and the cover loop's pairs written out.**
   - What changed:
     - `adjustedUbPair` and `adjustedLbPair` compute
       `floor/ceil(boundVal ± feastol)` in place.
     - The cover loop in `strengthenInequalities` runs `pairTimes`,
       `pairMinus` and `pairSub` written out, with lambda held in two
       locals.
   - Why it is equivalent: the same operations in the same order.
   - Time on planner_2: 0.546 to 0.539 of the snapshot; planner_1: 0.411
     to 0.404.
   - Tunings 1 to 7 together, on Lua 5.1 under Craftfolio's settings:

     | Model | Faithful source | Build output |
     |---|---|---|
     | planner_2 | 104.4 s to 56.3 s | 81.3 s to 53.9 s |
     | planner_1 | 11.6 s to 4.7 s | 7.8 s to 4.4 s |

Tunings 8 to 48 come from the engine round of 2026-11-25, made on the
branches opt/simplex, opt/search, opt/presolve, opt/cuts, opt/alloc,
opt/factor, opt/build and opt/domain, each from main at `5dc0a55`
(opt/simplex from `37fcce4`, the same `src/`), and merged on opt/all.
Each branch's notes, with its own proofs and times, are in
`tests/bench/tuning-<name>.md`. Each was proven on its branch, and the
merge was proven again against main, after the first five branches,
after opt/alloc, after opt/factor, after opt/domain and after each
change made on opt/all itself:

- **Traces:** byte-identical, from the source and from the build output,
  on planner_1, planner_2, lot_small_s1, knap_small_s1, 25fv47 and bell5;
  under the planner's options (`presolve` off, `presolve_mode` 2, no
  feasibility jump, no restart, gaps 0) on planner_1, planner_2, bell5,
  both alchemy models and bs-1 to 30 and to 200 nodes; and Bench.lua's
  MIP (`/libilp bench`), except for its `primal_dual_integral`, which is
  computed from the clock and differs from one run of main to the next.
- **Suite:** every case line of `tests/ported.lua` identical (474 of
  HiGHS's cases, 482 of the port's, the 6 known TestPackage4a failures),
  from the source and from the build output.
- **Conformance:** `tests/conform.lua` under lua-5.1 clean.
- **Lua 5.1:** the long test files of the areas (TestHighsHash,
  TestPackage5a, TestMipSolver, TestPackage1, TestPackage2, TestSymmetry,
  TestSymmetryOracle, TestCliqueCutOracle, TestDomainOracle,
  TestHighsGFkSolve, TestPresolve, TestPresolveRules,
  TestPresolveUtilCheck, TestPostsolveOracle, TestICrash,
  TestNodeQueueOracle; and for the factor and the simplex TestFactor,
  TestFactorDirect, TestFactorHighsCheck, TestBasisSolves, TestEkk,
  TestDualOracle, TestPrimalOracle, TestHighsSparseMatrix, TestLpSolvers,
  TestSpecialLps, TestRays, TestRanging, TestAlienBasis, TestBasis,
  TestLpModification) on `/usr/bin/lua-5.1`: 546 case lines, identical.
- **Build:** `tools/build.lua --report` runs every pass, passes2 included;
  the build variants `xicp` and `xic20` (tunings 30 to 33) give the same
  traces and case lines.
- **Solves interleaved:** `tests/bench/interleave.lua` solves models
  alone and then at once as runAsync jobs that switch at every call of
  H.tick (or every third, or at the clock through `LibILP.pump`), and
  compares each solve's trace with its solo trace: planner_1 with
  lot_small_s1, the bench's MIP with planner_1, planner_1 twice (the
  second with `random_seed` 7) with lot_small_s1, the bench twice,
  planner_2 twice and three at once through `LibILP.pump`; on LuaJIT and
  lua-5.1, on main, on opt/all's source and on its `xicp` build: all
  identical. The state these tunings keep across calls was checked to be
  safe that way: the HEkk scratch vectors and the HVector pool are kept
  per HEkk, and a pooled vector belongs to one solver until it is given
  back; propagate's table of changed bounds is taken from its domain for
  the call; the memoised hashes and powers are pure functions of their
  key; vecNew's fill tables are never handed out; pdqsort's offset
  blocks are taken out of the pool while a sort uses them; the clique
  table's lookup edge is filled and read inside one hash table lookup,
  which never calls H.tick; and no Reason is ever changed after it is
  made, so a shared one reads the same everywhere.

Times of tunings 8 to 48 are each branch's, on lua-5.1 (under the
planner's options where a planner model is named), as a share of main's
time.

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
   - Time: alchemy B 0.968; planner_2 0.976.
9. **HEkk: scratch vectors of computePrimal, computeDual and
   factorSolveError kept between calls.**
   - What changed: the C++ makes local vectors on every call
     (`primal_col`; `dual_col` and `dual_row`; `btran_rhs`, `ftran_rhs`
     and three `std::vector`s of `factorSolveError`). Each call site now
     keeps its vector in a table keyed weakly by the HEkk and sets it up
     again: `setup()` is still called, and index, packIndex and
     packValue, which `setup()` only resizes, are zeroed as a new
     vector's are. A `vecNew(n, fill)` becomes `vecAssign` on the kept
     table; a different size gets a new vector.
   - Why it is equivalent: the vector handed out holds what a new one
     holds, key for key, and it never leaves the function that uses it,
     so no value, order or aliasing changes.
   - Extra check: a copy of the tree that compared every reused vector,
     key for key and with its metatable, against a new one ran all the
     traces and the suite without a difference.
   - Build step: the weak table's `__mode` line is in passes2's audited
     list of metamethod lines (`P2.METAMETHODS`), as Interface.lua's
     `jobOf` is: its text matches `__mod`, and without the entry passes2
     switched itself off on the merged source.
   - Allocation (collector stopped): planner_2 0.897, alchemy B 0.838.
     Time within noise offline; the gain is in the game, where a table
     costs 173 ns and the collector walks the heap.
10. **findLurkingBounds uses the order of the stored lurking bounds.**
    - What changed (`HighsRedcostFixing.addRootRedcost`): the "useful"
      scan from `pos` to the end of the map is the test of the entry at
      `pos`; the dominated entries before the new one are found by
      walking back from it and erased with one `mm_erase_range`; the
      binary searches compute `floor((hi - lo) / 2)` as
      `(d - d % 2) / 2`.
    - Why it is equivalent: in every map `direction * second` increases
      strictly from one entry to the next (shown from every place that
      writes the maps), so the C++ scan has the answer of its first entry
      and the entries it erases are the last ones before the new one.
      `d` is a whole number.
    - Extra check: every `addRootRedcost` call of eight solves was
      repeated by the original function on a copy of the maps, and the
      maps compared entry by entry (773 calls): no difference.
    - Time of `addRootRedcost`: bell5 0.41 (2.4 % of its solve),
      planner_2 0.89, alchemy B 0.85.
11. **Symmetry hashes: the factor of a cell computed once.**
    - What changed: `initializeHashValues` and `updateCellMembership`
      compute `modexp_M61(c[cell & 63] & M61, (cell >> 6) + 1)` once per
      vertex instead of once per edge, and run the rest of
      `sparse_combine` per edge in its order. On opt/all the file's own
      copy of the two parts is replaced by HighsHash's exports of them
      (tunings 23 and 25): `sparse_power(cell)` and
      `sparse_combine_power(h, l, thi, tlo, 0, value)`.
    - Why it is equivalent: exact integer arithmetic on the same inputs.
      A differential test of 60,280 (hash, cell, value) triples against
      `sparse_combine` found no difference; on the merged tree, before the
      copy was replaced, the copy against `sparse_combine` and against the
      two exports: 6 million checks (lua-5.1 and LuaJIT; hashes below M61
      and over 64 bits, chained, cells inside and outside the memo's
      range), no difference.
    - Time on planner_1: 0.75 (symmetry detection was a third of that
      solve).
12. **HighsLinearSumBounds: the handlers written out.**
    - What changed: `add`, `remove`, `updatedVarUpper/Lower` and
      `updatedImplVar*` call one in-place `updateAt` per handler;
      `getImplVarUpper/Lower` and their `std::min`/`std::max` are written
      out (NaN tests through the game-safe form of `H.isnan`);
      `updatePair` has its pair operations written out.
      `std::abs(bound) != kHighsInf` is two comparisons with the
      infinities: the same answer for every number, NaN included, in the
      game and under IEEE comparisons.
    - Why it is equivalent: the same operations in the same order. A
      differential test of 900,000 random operations (infinities, NaN,
      signed zeros, huge values) compared every sum, count and return
      value bit for bit: no difference.
    - Build step: `update` loses its type annotations (its replacement
      takes the sum's vectors), so the report counts one annotated
      function fewer, and the handlers' calls, now written out, are no
      longer counted by inlinefn and devirt (7 and 8 fewer).
    - Time on planner_1 (default options): 4.74 s to 4.59 s.
13. **highs_splay: the header links held in locals.**
    - What changed: the top-down splay's `Nleft`, `Nright` and its two
      pointers are locals (the node whose link they point to, -1 for the
      header), so no table is made per splay.
    - Why it is equivalent: the same writes in the same order. A
      differential test of 1.2 million link, unlink and splay operations
      compared both link arrays and the root after every step.
    - Time on planner_1 (default options): 4.59 s to 4.54 s.
14. **Presolve's per-call lambdas made once.**
    - What changed: `checkImpliedBound` (of `updateColImpliedBounds` and
      `updateRowDualImpliedBounds`), the checks of `rowPresolve` and
      `modifyImpliedRowDualBound` of `colPresolve` are file-level
      functions that take what they captured as arguments.
    - Why it is equivalent: the captured locals are never assigned after
      the lambda is made; the bodies are unchanged.
    - Closures per planner_1 solve: 216,883 to 73,922. Time on planner_1
      (default options): 4.35 s to 4.29 s.
    - Tunings 11 to 14 together: planner_1 0.76 (build output 0.74),
      planner_2 0.98.
15. **The aggregation's cleanup and row_ap's add written out.**
    - What changed: `getCurrentAggregation` runs `cleanup`, its lambda
      and `H.termIsZero` in place and reads `getValue` as `hi + lo`;
      `computeBasicDegenerateDuals` writes out `row_ap:add` for number
      values as tuning 8 does.
    - Why it is equivalent: the same reads, comparisons and operations in
      the same order on the same tables; the bounds are read only where
      `termIsZero` would use them. The sums are always the real
      `HighsSparseVectorSum`.
    - Coupling: tunings 8 and 15 know `HighsSparseVectorSum`'s layout
      (`values[i]` a HighsCDouble table, `nonzeroinds` a vector).
    - Time, with tuning 8: planner_2 0.986, alchemy B 0.954.
16. **transform's bound reads and removals written out; shared default
    variable bounds.**
    - What changed: in `HighsTransformedLp.transform` the closures
      `getLb`, `getUb` and `remove` and the `tmpRhs` subtractions run in
      place, and per-column and per-call reads are made once; the
      constructor fills `bestVlb` and `bestVub` with one shared
      `{ first = -1, second = VarBound() }` per vector.
    - Why it is equivalent: `slackLower` and `slackUpper` are still
      called wherever the C++ calls them. Nothing writes to an entry whose
      column is -1, so the shared entry reads as the C++'s copies.
    - Time, with tunings 8 and 15: planner_2 0.949, alchemy B 0.941.
17. **Lifted mixed-integer cover and cMIR temporaries held as pairs.**
    - What changed: `separateLiftedMixedIntegerCover` keeps `a`, `u`, `m`
      as pairs of number arrays and every HighsCDouble local and
      temporary of `phi_l` and `gamma_l` as two numbers; the end of
      `cmirCutGenerationHeuristic` runs on pairs; `updateViolationAndNorm`
      and `fast_floor` are written out in the cMIR efficacy loop and in
      `tryGenerateCut`.
    - Why it is equivalent: the pair argument of tuning 2, each operator
      replaced by the pair form of the same operator with the operands in
      the same order; a value the C++ computes twice from unchanged
      operands is computed once.
    - Time, with tunings 8, 15 and 16: planner_2 0.912, alchemy B 0.914.
18. **The cut pool's sort buffer reuses its pairs.**
    - What changed: `HighsCutPool.addCut` fills the pair tables left in
      `sortBuffer` by earlier calls instead of making `Rlen` new ones.
    - Why it is equivalent: the buffer is private to the pool, every pair
      is written before the sort reads it, and only the first `Rlen` are
      read.
    - Time: within noise offline; one table fewer per cut coefficient.
    - Tunings 8 and 15 to 18 together: planner_2 0.910, alchemy B 0.923
      (build output 0.90 to 0.93 per round).
19. **New vectors sized once.**
    - What changed: `H.vec`, `H.vecNew` and `H.vecCopy` build the table
      with one constructor whose last item is `select(2, ...)` or
      `unpack(...)`, so Lua sizes the array part once. `vecNew` unpacks
      from a kept table of its fill value (0, -1, 1, false, true, the two
      infinities; NaN and -0 are tested before the lookup); `unpack` gives
      at most 4000 values (`UNPACK_MAX`), a longer vector ends with the
      loop.
    - Why it is equivalent: the same keys and values; only the split
      between array and hash part differs, which no code observes.
    - Extra check: a differential test, every key and value compared, over
      sizes 0 to 9000 and fills of every kind.
    - The game: stock Lua 5.1 unpacks about 8000 values; the client's limit
      is not verified. Before a build with this tuning is used in the game,
      `/run local t={} for i=1,4000 do t[i]=0 end
      print(select('#',unpack(t,1,4000)))` must print 4000 there.
    - Allocation: planner_2 0.983, bench 0.982.
20. **integralScale and denominator on pairs.**
    - What changed: their HighsCDouble locals are pairs, each operator
      replaced by the pair form that is its body; `m[4]` is four locals.
    - Why it is equivalent: the arguments of tuning 2. A differential test
      against the old file: 15.8 million calls, no difference.
21. **HighsHashTree's constructor without `root = nil`.**
    - What changed: a field given as nil in a table constructor still
      takes a hash slot; leaving it out makes an empty tree 136 bytes
      instead of 216. Most trees stay empty.
    - Why it is equivalent: `root` reads nil either way, and a nil field
      is invisible to `pairs` and `next`.
22. **pdqsort's offset blocks reused.**
    - What changed: `partition_right_branchless` takes its two offset
      blocks from a small pool and gives them back.
    - Why it is equivalent: every entry of a block is written before it is
      read; a sort suspended at `H.tick` keeps its blocks. A differential
      test of 36,000 sorts, run four at a time in coroutines yielding at
      every `H.tick`: no difference.
23. **pair_hash and multiply_modM61 with the u64 helpers written out.**
    - What changed: the two functions of HighsHash do the 64-bit helper
      arithmetic in place (made on opt/simplex-hash, taken by opt/alloc).
    - Why it is equivalent: the same integer operations on the same
      operands; exact.
24. **Hashing and random draws with fewer C calls.**
    - What changed: `popcnt32` counts bytes by a 256-entry table; in
      `multiply_modM61` the `|` of two halves with no common bits is a
      `+`; `hash_int` writes out its two `pair_hash` calls with `b = 0`;
      `floor(x / 2^k)` of a whole `x` is `(x - x % 2^k) / 2^k`, and
      `floor(x / p) % 2 == 0` is `x % 2p < p`, in `log2i`, HighsRandom and
      HighsHashTree's chunk and occupation helpers. True xors keep
      `bit.bxor`.
    - Why it is equivalent: every operand is a whole number in the range
      the helper takes, where these forms are exact. A differential test
      against main's HighsHash, HighsRandom and HighsHashTree: 10.2 million
      checks on LuaJIT, 3.4 million on lua-5.1; `popcnt32` over every
      32-bit value.
25. **Hash of small integer keys and per-index powers kept.**
    - What changed: `hash_int` and the power that `sparse_combine` and
      `sparse_inverse_combine` take for an index are kept once computed,
      in plain arrays, for keys and indices 0 to 32767. The power and the
      rest of `sparse_combine` are exported as `sparse_power` and
      `sparse_combine_power` (used by tuning 11).
    - Why it is equivalent: both are pure functions of the key or index.
      94 to 99 % of the calls repeat an earlier argument.
    - Tunings 19 to 25 together (opt/alloc), lua-5.1: planner_1 0.66,
      planner_2 0.93, bench 0.86, alchemy B 0.93; allocation planner_2
      0.95, bench 0.97. (A tuning that made a vector sum's entries on
      their first add was reverted on the branch: tunings 8 and 15 rely on
      the entry tables.)
26. **The factor's solves and HVector without math.abs.**
    - What changed: in HFactor's solves and HVector's tight and saxpy,
      `abs(x) < kHighsTiny` is `x < kHighsTiny and x > kMinusHighsTiny`,
      `abs(x) > kHighsTiny` is `x > kHighsTiny or x < kMinusHighsTiny`,
      `abs(x) >= kHighsTiny` is `x >= kHighsTiny or x <= kMinusHighsTiny`.
    - Why it is equivalent: for every number the same answer, -0, the
      infinities and subnormals included; for a NaN both forms are false
      under IEEE comparisons and both true in the game. A differential test
      over 1.4 million (x, t) pairs: no difference.
    - Time on 25fv47: 4.08 s to 3.92 s.
27. **PRICE, collectAj and the scaling loops tightened.**
    - What changed: the PRICE loops and collectAj test as in tuning 26 and
      keep the result's count in a local while their loops run;
      priceByRowWithSwitch makes its SparseVectorSum only when
      quad_precision; applyScale and unapplyScale read the outer vector's
      scale once per vector.
    - Why it is equivalent: the sum is used only when quad_precision;
      nothing reads the count while the local holds it; the same operands
      in the same order.
28. **buildKernel's helpers and pushes written out.**
    - What changed: in buildKernel, buildSimple and updateFT the file-local
      helpers (colDelete, colStoreN, colInsert, colFixMax, rowDelete,
      rowInsert, the link helpers) and vecPush become their bodies; the
      column search and the cancellation test drop math.abs as in tuning
      26.
    - Why it is equivalent: the helpers are file locals, so nothing can
      replace them; the same reads and writes in the same order.
    - Tunings 26 to 28 (opt/factor): 25fv47 0.92 (build output 0.92),
      planner_1 and planner_2 0.99 to 1.00, alchemy B 0.99.
29. **The simplex solvers' HVectors taken from a pool.**
    - What changed: `HVector:renew()` puts a vector back into the state
      of `HVector.new()` keeping its six tables, and the next `setup()`
      removes what they held past what it writes (opt/factor);
      `HVector.fromPool`, `toPool` and `poolFor(owner)` keep renewed
      vectors per HEkk. On opt/all, `HEkkDual.new` takes its seven and
      `HEkkPrimal.new` its six vectors from the pool of their HEkk, and
      `releaseVectors()` gives them back right after each `solve()`
      returns (three calls in `HEkk:solve`, one in each solver).
    - Why it is equivalent: renew and setup(size) leave exactly what new
      and setup(size) leave, key for key. The solvers are locals of the
      calling function and are not used after `solve()`, and no other
      object keeps one of the thirteen vectors; a solver made while
      another is alive gets other vectors. A solve that raises an error
      keeps its vectors, which only costs the reuse.
    - Extra check: a copy of the tree that compared every setup after a
      renew, key for key (`%.17g`) over the vector and its six tables, with
      a new vector, and emptied every vector between its release and its
      next use (so that a read after the release would fail), ran all the
      traces and the suite: 68,366 renewed setups in the traces, no
      difference, no error.
    - The build step: HVector's two weak tables (`renewLength`,
      `poolByOwner`) are in passes2's audited list, as tuning 9's is.
    - Allocation (opt/factor's scratch copy): bell5 0.83, knap_small_s1
      0.82.
    - Left out: HighsTableauSeparator's per-call `rowEpBuffer` could use
      the pool too; it is 0.3 % (bench) and 0.5 % (planner_2) of the
      solve's allocation on lua-5.1.
30. **passes2 back on (audited metamethod line).**
    - What changed: `P2.METAMETHODS` in `tools/passes2.lua` holds the text
      of `HighsCDouble.__unm` as tuning 1 rewrote it; that one line had
      switched cse, fwd and ginline off since.
    - Why it is equivalent: the audit's condition holds for the new text
      (it reads its operand and returns a table it makes).
31. **xinline: calls inlined across files, guarded where the callee can
    be replaced.**
    - What changed: `--passes2=xinline,...` inlines methods and functions
      of any file at their calls, under a guard `if looked_up == F then
      BODY else looked_up(args) end` (F the function itself), and calls of
      local functions never assigned and of `H.x` fixed after load
      unguarded; bodies of up to 12 statements (20 with `xmax=20`).
    - Why it is equivalent: the body runs exactly when the call would have
      run that very function, with the arguments evaluated once, in the
      call's order and after the lookup; the call runs otherwise. Free
      names of the body are the same variables, or values fixed once the
      library has loaded. The header of the pass has the full conditions.
32. **cmath: math.abs, math.floor and math.ceil written out.**
    - What changed: `--passes2=...,cmath` (with xinline) writes the three
      out in Lua; the C function is still called where the formula would
      give NaN.
    - Why it is equivalent: exact for every double (the proof is above
      `CMATH_TEXT`); `tools/cmathdiff.lua` checked the formulas against
      the C functions on 9.1 million values, NaN signs included, under
      lua-5.1 and the game-like `lua51game`: no difference.
    - Offline abs is slower written out (14.3 ns against 11.6); in the
      game a C call costs 54 ns.
33. **xinline chooses its sites by a call profile.**
    - What changed: `xprofile=FILE` restricts xinline to functions called
      at least `xhot` (10,000) times in the profile, hottest guard first.
      `tools/xprofile.txt` holds the calls of the bench MIP and of
      planner_1 and planner_2 under the planner's options, by the line of
      each function's definition; on opt/all it was made again after each
      merge, because the tunings moved lines (with the stale profile xicp
      inlined a fifth fewer method calls).
    - Why it is equivalent: the profile decides only where xinline works,
      not how.
    - Memory after load: 10.3 MB, against 15.1 MB for xinline everywhere
      and 7.3 MB for the source.
    - The cost model (`tools/gamecost.lua` with the counting interpreter
      of `tools/lcount/`) predicts, on main's source, 0.769 of the
      source's game time on the bench for this build (`xicp`), 0.908 for
      the default build.
34. **The activity updates of a bound change written out.**
    - What changed: `updateActivityLbChange`/`UbChange` compute the delta
      of `computeDeltaPair` once for both branches (they differed only in
      the infinity count they change) and write out `pairAdd`,
      `updateThreshold*Change` and `isRow*Infeasible`; `feastol()` is
      read once per call; `stdmax` is written out as the build inlines it.
      The same in `recomputeCapacityThreshold` and
      `updateThreshold*Change`. CutpoolPropagation's lambdas run as loops
      over HighsDynamicRowMatrix's column lists.
    - Why it is equivalent: the same operations in the same order, the
      same comparisons; every mipsolver method is still called.
    - Time on planner_2: 40.39 s to 39.24 s.
35. **changeBound's and backtrack's temporaries dropped.**
    - What changed: changeBound takes a domain change that is its own
      (propagate hands over the ones propagateRowUpper/Lower made, which
      nothing reads again, instead of copying them); doChangeBound works
      on the three fields, so backtrack makes no HighsDomainChange per
      undone change; isBinary, isFixed, isChangedCol and vecPush are
      written out; backtrack calls markPropagateCut only for the reason
      types it does not return from at once.
    - Why it is equivalent: no table handed over is read or changed by its
      maker afterwards; the same writes in the same order.
36. **The clique table's neighbourhood query written out.**
    - What changed: queryNeighbourhood runs haveCommonClique and
      findCommonCliqueId in place, with what depends on the queried vertex
      read once; the size-two lookups use one file-level edge table.
    - Why it is equivalent: HighsHashTable.find hashes and compares the
      key and keeps nothing of it, and it never calls H.tick, so no other
      solve can refill the edge between the fill and the lookup.
37. **rowBoundVal written out in propagateRowUpper/Lower**, with the split
    of val made once per entry (pairTimesNum and pairDivNum made the same
    split of the same number).
38. **propagate's table of changed bounds reused.**
    - What changed: the table is taken from the domain while a call runs
      (a call made from inside it, or from another solve, gets a new one)
      and given back at its end.
    - Why it is equivalent: every slot is written before it is read, and
      the slots keep nothing a later read could see.
39. **markPropagate's redundancy checks written out**, rowLower/rowUpper
    and feastol() asked once per side.
40. **The objective bound's updates on pairs**
    (ObjectivePropagation's updateActivity*Change): pairTimesNum and
    pairSub/pairAdd on objectiveLower's fields.
41. **isActive written out in propagateConflict**, the two inactive
    positions held in two locals instead of a new table.
42. **tightenCoefficients on pairs**: the pair argument of tuning 2.
43. **extractCliquesFromCut on pairs**; rhs - minact made once; one
    Reason::unspecified() shared by the calls of one cut.
44. **Repeated questions asked once in changeBound** (isColIntegral) and
    adjustedUb/LbPair (feastol).
45. **applyImplications reads the domain's state directly** (its only
    caller is HighsDomain:changeBound with the domain itself).
46. **One Reason shared by the changes of one source** (a row or a cut in
    propagate, a fixing in addImplications and applyImplications).
    - Why it is equivalent (also for 43): nothing in the port changes a
      Reason after it is made (no write to a Reason's `type` or `index`
      anywhere in src/ or the tests), and main already shares Reasons
      between a domain and its copies.
47. **Conflict candidates made only when kept** (explainBoundChange* and
    explainInfeasibility*).
48. **getBestVub/Vlb copy the best variable bound once**, with
    isVubBetter/isVlbBetter written out.
    - Left as calls on purpose (tunings 34 to 48): `mipsolver:
      isColIntegral`, `rowLower`, `rowUpper`, `variableType`,
      `isColContinuous`, and every call on `globaldom` in the clique
      table: TestDomainOracle and TestCliqueCutOracle replace them.
    - Build step: the report counts fewer sites in these files where the
      source now does the work itself (inlinefn 12, stdmax 14, cdscalar
      statements 12, devirt 7 fewer); no pass is switched off.
    - Tunings 34 to 48 (opt/domain), lua-5.1: planner_2 0.951 (build
      output 0.947), alchemy B 0.952 (0.949), bs-1 to 100 nodes 0.910
      (0.927); allocation on planner_2 0.91.

Tunings 8 to 48 together (opt/all against main at `5dc0a55`), lua-5.1,
the planner's options, CPU seconds of the solve, mean of three rounds with
the trees alternated on one core, and the share of main's faithful source;
bs-1 is its first 200 nodes, bench Bench.lua's MIP (`tests/benchgame.lua`,
the synchronous solve):

| Model | main source | opt/all source | main build | opt/all build |
|---|---|---|---|---|
| planner_1 | 5.26 s | 3.09 s (0.586) | 4.75 s (0.902) | 2.75 s (0.523) |
| planner_2 | 40.96 s | 32.00 s (0.781) | 38.50 s (0.940) | 30.28 s (0.739) |
| alchemy B | 94.18 s | 71.30 s (0.757) | 91.49 s (0.971) | 68.92 s (0.732) |
| alchemy cumplan | 99.14 s | 69.85 s (0.705) | 91.90 s (0.927) | 66.56 s (0.671) |
| bench | 5.19 s | 4.29 s (0.828) | 4.89 s (0.943) | 4.08 s (0.787) |
| bs-1, 200 nodes | 963.0 s | 697.8 s (0.725) | 908.5 s (0.943) | 655.2 s (0.680) |

The cost model of the game (`tools/gamecost.lua`, calibrated by the
11.4 s the game measured for main's source on the bench) predicts for the
bench 11.4 s (main source), 10.4 s (main build), 9.85 s (opt/all source),
9.04 s (opt/all build), 7.75 s (`xicp`) and 7.64 s (`xic20`); for
planner_2 the ratios 1, 0.918, 0.782, 0.724, 0.672 and 0.676. (For the
source before the domain merge it predicted 10.0 s; the game measured
9.69 s.) Offline the passes2 variants are within 2 % of the plain build:
their gain is in the game's calls (Lua calls on the bench: 47.4 million
in main's source, 29.5 million in the opt/all build, 11.3 million in
`xicp`).

The build is reproducible (tools/reprocheck.sh): `make`, which writes
target/ (the folder the game loads) with the `xicp` passes, gives the
same bytes on every run and under LuaJIT and Lua 5.1. The proofs above
were run again on that output.

## Listed differences from HiGHS

- One thread: parallel strong branching, PAMI and task spawning run in order.
- File readers take the file's text, not a path (there is no `io` in game);
  the test support opens the file.
- `HFactor::updateMPF` reads `u_last_p[p]` where HiGHS reads `u_start[p + 1]`,
  which for the last pivot is one past the end of the vector. Same value.
- `HFactor::rebuild` treats a recorded pivot that is missing from its column
  as too small; HiGHS reads `a_value[-1]` there.
- `HFactor::buildKernel` calls `H.tick()` every 100 pivots and ignores what
  it returns: a cancelled solve is noticed by the caller, because the
  timeout code of `build` would be read by the simplex as rank deficiency.
- `HFactor::setTimeLimit` has an effect only when `H.HighsTimer` exists.
- `assert` is dropped. (Three asserts in `HFactor` forbid the update methods
  PF, MPF and APF, which work.) `HVectorQuad` is never instantiated in HiGHS
  and is not ported.
- Readers and writers have a twin that works on text, next to the function
  that takes a file name: `reader:readModelFromString(options, text, model,
  filename)` and `reader:writeModelToString(options, model)` (returns status
  and text). The file-name forms go through `H.readFile` and `H.writeFile`.
- The fixed-format MPS reader returns `kParserError` on an empty line, where
  HiGHS loops for ever (`sctest.mps`, `test.mps`); its buffer starts as
  zeros where HiGHS's is uninitialised (`issue-2300.mps` gives `kOk`, HiGHS
  `kOk` or `kWarning` from run to run); its scan for the integrality marker
  stops at the end of the buffer.
- The "RHS section contains row" message prints the line, where HiGHS
  prints "(null)".
- The LP reader sorts Hessian entries with a stable sort.
- `highsLogDev` calls are dropped; `highsLogUser` calls are kept where tests
  read what is logged.
- The readers read the clock through `H.getWallTime()` if it is there;
  without it `time_limit` has no effect on reading. `HMpsFF:timeout()` also
  calls `H.tick()`.

By package (each also in the header of its file):

Utilities and LP data (1):

- `HighsSparseMatrix:assessMatrix` finds duplicates with a plain Lua table.
- `HighsSparseMatrix` once carried a private copy of `HighsSparseVectorSum`;
  `util/HighsSparseVectorSum.lua` now exists.
- `highsAssert` raises an error; `HSet::in` is `in_` (keyword).
- `HighsRbTree`: parent and colour are two fields, a root reference is
  (table, key), tuple keys override `keyLess`.
- Hash values and `HighsRandom` sequences match a second implementation of
  the header formulas (`tests/oracle/hashref.py`), not a compiled HiGHS.

Support of the `Highs` class (5a):

- `loadOptionsFromFile` and `HighsLoadOptionsStatus` (`io/LoadOptions`) are
  in `HighsOptions.lua`: no listed file fits.
- A pointer field of a record holds `owner` and the field name; a
  `HighsOptions`' log options read `output_flag`, `log_to_console`,
  `log_dev_level` from the options.
- `readSolutionFile` rejects the file with `kError` where `std::stoi` would
  throw.
- `getLocalOptionValues`, `getLocalInfoValue`, `getLocalRunDataValue` take
  an optional type argument that reproduces the wrong-type error.
- `"hipo"` is a legal `solver` value only if
  `H.HighsExternalApi.isAvailable(H.HighsExtras.hipo)` says so.
- `highsTimeToString` follows the release build.
- `H.kLogBufferSize` exists beside `H.kIoBufferSize`, which the tests read.

Simplex core (4a):

- `bailout()` also calls `H.tick()`; a cancelled solve ends as `kInterrupt`.
- `analyse_simplex_time` and `analyse_factor_time` are always false.
- A missing engine raises `not ported: HEkkDual` or `HEkkPrimal`.

Dual engine (4b):

- SIP and PAMI run on one thread: spawned tasks run in order where they
  are spawned; a parallel `for_each` is a loop.
- `nth_element` in `HEkkDualRHS` is a sort of the range; the value at the
  nth place, the only one read, is the same.
- `correctDualInfeasibilities(count)` returns the count.
- In SIP a spawned task runs at the following sync, as HiGHS's scheduler
  does on one thread (FTRAN-DSE reads `rebuild_reason` and copies `row_ep`
  after `chooseColumn`, so the order matters).
- `work_devex_index` and the other pointers into HEkk are HEkk's live
  tables; in C++ the pointer can go stale after `devex_index_` is resized.

Primal engine (4c):

- `shiftBound` returns `bound, shift`.
- The two `debugPrimalSteepestEdgeWeights` overloads are told apart by type.
- The duals are copied into `primal_phase1_dual_` in place.

The `Highs` class (5b, 5c):

- `optimizeModelTryCatch` and the QP call run without `pcall`, so a
  coroutine can yield.
- `initializeMultiThreading` sets one thread and skips the comparison with
  the `threads` option.
- Without `H.HighsTimer` every clock reads 0; `HighsProfiling` has one
  thread (count 1, number 0).
- `HighsIis` copies, and restored options and info, use `copy()` and
  `assign()`, so tables others hold stay live.
- Streamed numbers in messages are written with `%g`.
- `presolve_:init(lp)` takes no timer.

Ranging and IIS (9):

- `HighsIis.new()` sets `status_` to `kIisModelStatusUnknown`.
- `debugNoInfo` drops a self-comparison `printf` that never fires.

Presolve (6):

- Rules that walk an `std::unordered_map` (`liftingOpportunities`,
  `rowAncestry`) walk it in increasing row order, where HiGHS walks it in
  hash order.
- In the Fourier-Motzkin block, candidates with equal counts keep their
  collection order (stable sort for `pdqsort`).
- `HighsPostsolveStack` records are tables; their undo is called as
  `FixedCol.undo(rec, …)`, so a popped value need not keep its metatable.
- A basis status passed by reference (`computeStatus`) is returned and
  stored.
- The thread-safe undo copies the stack with `stack:copy()`, or shallowly.
- `HPresolveAnalysis:setup` reads the deletion counters from a function, a
  table or a number; it and `PresolveComponent:init(lp [, mip])` take no
  timer.
- `HPresolve` reads `this->timer` only if there is one (none: no time
  limit); the dependent-rows rule does not read it at all (log only).
  `checkTimeLimit` returns `kStopped` when `H.tick()` reports a cancel, or
  when the wall clock since `setInput` passes `time_limit` (only with
  `H.getWallTime`).
- `run` has no try/catch (no `pcall` around solver code), so `kException`
  never arises.
- Copy-assigning the MIP members (domain, cut pool, conflict pool,
  objective function) uses `:assign` where the object has it, otherwise
  replaces it.
- The vector form of `addToMatrix` is also `addRowsToMatrix`.
- `debugPrintRow` does nothing.
- `prepareProbing` reads `getDomain()` again after
  `setupDomainPropagation`, because `HighsMipSolverData.lua` replaces the
  domain object where C++ assigns into it.

Presolve utilities (6d):

- `HighsDataStack` holds values, not bytes, one entry per push, copied one
  level deep on push and pop; popping a vector where a value was pushed
  (or the other way) raises, where C++ would misread. No `clear` (1.16.0
  has none).
- The slice iterator classes and `HighsSliceNonzero` are replaced by
  `iter()`; `start` stands in for pointer offsets; values are read when an
  entry is reached, not when the body reads them.
- `HighsLinearSumBounds`' private overloads are local functions with names
  of their own (`implVarUpperOf`, `updateBound`, `updatedImplVarUpperFrom`).

ICrash (6):

- `ICrash` calls `H.tick()` once per minimisation sweep; times come from
  `H.getWallTime()`.
- `ICrashX` uses a plain table when `H.IpxSolution` is missing.

MIP data structures (7):

- `assert` and `NDEBUG` checks are dropped; `debugCheckObjectiveLower` is
  empty.
- `ObjectivePropagation::updateActivity{Lb,Ub}Change`'s two identical
  clique-partition branches are shared helpers.
- `pdqsort` and `std::partial_sort` in `HighsCliqueTable` and
  `HighsCutGeneration` are a stable sort: below 24 elements this is
  pdqsort's own insertion sort, above it ties may come out in another order.
- The parallel neighbourhood query of `HighsCliqueTable` is the sequential
  loop (same result); `addClique` reads the node ids from the two `NodeSet`
  ranges before pruning (same result).
- `HighsDebugSol` checks, profiling timers and the efficacy check of debug
  builds are left out, as in a release build without `HIGHS_DEBUGSOL`.

MIP search (8a):

- `NodeSet` and the `std::multimap` of `HighsNodeQueue` are sorted vectors;
  tree keys are compared field by field in `keyLess`; `freeslots` is a
  binary min-heap.
- `changeBound` is given `branchingdecision:copy()`, because the node
  changes it afterwards.
- The fixed solution is copied into the live `sol.col_value`.
- The static status tests also accept a colon call.

MIP driver (8b):

- One thread: `getMaxNumWorkers()` is 1, `runTask` runs in order.
- `TaskGroup` is a local stand-in with one-thread behaviour: spawn queues,
  sync runs the newest, cancel drops, leaving scope drops. The analytic
  centre (IPX) therefore runs only at `finishAnalyticCenterComputation`.
- `checkLimits` calls `H.tick()`; a cancelled run gets `kInterrupt`.
- Profiling clocks and MIP-Timing lines are dropped; the improving-solution
  file uses `H.fopen`.

MIP heuristics, separators, symmetry (8c):

- `pdqsort` is a stable sort in `HighsPrimalHeuristics` (the lurking bounds
  of `rootReducedCost`, by cutoff bound, are not a total order),
  `HighsTableauSeparator` (`FractionalInteger::operator<` by score),
  `HighsMachineSchedSeparator` (neighbours by degree) and `HighsSymmetry`.
  Equal elements keep their order, where `pdqsort` uses its own.
- The `std::unordered_set` of reference points in the feasibility pump is a
  table keyed by the points as strings.
- `mipdata_.debugSolution.checkRowAggregation` is not called (it does
  nothing without `HIGHS_DEBUGSOL`).
- `HighsSymmetryDetection:run(symmetries[, timer][, timeLimit])`: a timer
  is optional, because `HighsMipSolverData` passes the time limit second;
  `checkInterrupt()` is `H.tick()`, and a cancelled run stops as the time
  limit does.
- `HighsSearch` has no `destroy()`, so the heuristics destroy its local
  domain instead.
- `computeStabilizerOrbits` returns the table, not a `shared_ptr`.
- Feasibility jump: `effortAtLastLogging` starts at `-kMinEffortToLogging`
  where C++ wraps around (same comparisons); `user_terminate` also calls
  `H.tick()`.
- `HighsFeasibilityJump`: the `HIGHSINT64` branch that skips the heuristic
  is not taken (32-bit `HighsInt`, HiGHS's default).
- `std::exp2(std::ceil(std::log2(x)))` in `HighsPathSeparator` is computed
  from `math.frexp` (exact).

QP solver (10):

- `ReducedGradient` keeps one `HVector` copied from `vec2hvec(rhs)`;
  `cwork` and `iwork` are not copied (the solves leave them clean).
- Asserts are dropped; the oracle calls HiGHS makes only for an assert are
  still made, their answer unused.
- `getColumn` returns 0 where C++ leaves the count unset.
- The oracle function in the test reads the Hessian instead of copying it;
  the supplied or phase-1 basis and solution are read in place.

PDLP (12):

- `getTimeStamp` is whole seconds of `H.getWallTime()` (C: `time(NULL)`).
- A cancelled solve stops as a time limit: cuPDLP-C sets its limit to -1,
  HiPDLP returns `TIMEOUT`.
- The scaling struct starts with `ifScaled = 0` (C: uninitialised).
- `exit(1)` and the Malitsky-Pock stub raise errors.
- `powerMethod` skips the `mt19937` draws that HiGHS overwrites before use.
- Objectives differ from `highspy` by up to 6e-11 (summation order);
  iteration counts agree.

Interior point: IPX and BASICLU (11a, 11b):

- `InterruptCheck` also calls `H.tick()`: a cancelled run is a user
  interrupt. No task-scheduler interrupt check (one thread).
- `Control` output is dropped; `Debug(level)` returns a boolean instead of
  a stream; the log file is not opened.
- `basiclu_wallclock()` and `luTime()` read `H.getWallTime()` or 0;
  `luTime()` also calls `H.tick()`.
- `BASICLU_ERROR_out_of_memory` is never returned.
- `basiclu_solve_for_update` takes no `p_nzlhs` argument: it computes the
  solution when `ilhs` and `lhs` are given and returns `nzlhs` after the
  status.
- The FTRAN right-hand side, a pointer into `AI` in C++, is copied into
  vectors.
- `table.sort` where IPX sorts: the keys are unique, so the order is the
  same.
- `std::log2` is `log(x)/log(2)` (statistics only); `Info.dualized` is 0
  or 1.

Orderings and BLAS (11c, 11d):

- `amd_1` gives each part of the `S` workspace its own vector; `S` may be
  nil.
- The AMD hash is unsigned 32-bit (wraps mod 2^32).
- BLAS follows Netlib reference BLAS and CBLAS without argument checks and
  without the skip-if-zero tests of `dgemv`, `dger`, `dgemm`, `dsyrk`
  (they matter only with Inf or NaN); the triangular solves keep theirs.
- `highs_openblas_set_num_threads` returns -1.
- The `Highs_` prefix is dropped from names; RCM's static helpers are
  file-local.
- `genmmd` copies its arrays into one-based tables and back (the C shifts
  its pointers).
- METIS: `real_t` (float) is emulated by rounding every float operation;
  `cadjwgt[0]`, read uninitialised in C, is set to 0 first; an empty graph
  raises an error where C divides by zero; the compression key is exact
  where C would wrap past 2^31; the workspace hands out new tables; ties in
  sorts follow libstdc++ (a HiGHS built with libc++ or MSVC would order
  them otherwise). The orderings were not compared with the C itself (no
  build of the reference).

FactorHiGHS and HiPO (11e, 11f):

- One thread: parallel solves run children before the parent (forward) or
  after (backward); `dgemmParallel` is one call over all rows.
- `DataCollector` is the build without `HIPO_COLLECT_EXPENSIVE_DATA`: it
  keeps the record of iterations, collects nothing, has no mutex.
- `Analyse.lua` has local copies of `std::sort` (libstdc++'s) and of
  `HighsDisjointSets`.
- The 32-bit overflow in `relaxSnNetOps` is not reproduced.
- `factorise` with a matrix whose size is not `S`'s returns failure, where
  HiGHS reads past empty vectors; `Gmres` raises where HiGHS reads past the
  end of its arrays; `inertia` with no factor returns nothing.
- `H.tick()` after each supernode, result ignored.
- `H.Hipo` is replaced only if it is the shell; the IPM files keep an
  existing namespace, so either load order works.

The interface for addons (13), against `highspy/highs.py`:

- Comparisons are methods: `lb <= e <= ub` is `e:range(lb, ub)`; also
  `:le`, `:ge`, `:eq`.
- Keyword arguments are a last table, recognised by its key names;
  properties are methods (`numVariables()`, `h:name([value])`).
- Shapes given by numbers return zero-based `H.vec`s (nested for 2-D),
  keeping `highspy`'s indices and names (`x0`, `y(0,1)`); key lists return
  keyed tables; a mapping passed to `addConstrs` is visited in sorted key
  order.
- Dropped: the `HighspyArray` operations, the `cb*` callbacks, the
  thread-based calls (`startSolve`, `joinSolve`, `wait`).
- Error messages are `highspy`'s text without position, multi-line ones
  joined.
- Progress reads the live `ekk_instance_.iteration_count_`, because the
  info record is filled only at the end of a run.

- (add to this list, with the reason, whenever a difference is unavoidable)

Found in HiGHS and ported as it is, not corrected:

- `HFactor::addRows` is not called anywhere, and is wrong for FTRAN unless
  INVERT pivoted in row order.
- With the update method APF, `HFactor::update` reads the leaving variable
  from `basic_index`, so `basic_index` must be changed after `update()`;
  `HEkk` changes it before. (APF is not HiGHS's default.)
- Erasing the last node of a `HighsHashTree` collision list leaves the key
  findable; a branch node that loses its only child becomes an empty leaf.
- `HighsHashHelpers::modexp_M61` and `modexp_M31` are not true powers (for
  e = 5 they give a^6).
- `HessianOracle` applies multiplier and shift twice when it falls back on
  the product call.
- Changing a `HighsSparseMatrix`'s format clears its `name_`.
- The fixed-format MPS reader loops for ever on an empty line, and reads an
  uninitialised buffer (`issue-2300.mps` gives `kOk` or `kWarning` from run
  to run). Not kept: see the differences above.
- `HEkk::getScalePointer` is declared in `HEkk.h` and never defined.
- `undualize()` after a dual LP that was optimal with a fresh factor leaves
  the primal LP without a factor, because `computeFactor` returns early.
- `HEkkPrimal`'s hyper-sparse column choice is switched off in HiGHS; it is
  ported, and off.
- In `getRangingData`, the "Decrease c_j" else-branch writes `c_up_*`
  instead of `c_dn_*`.
- `HighsIis::setLp` pushes matrix starts only in the column loop, so a
  row-wise IIS LP with more than one row gets wrong starts; with zero IIS
  columns `lpDataOk` reads past the end (a nil error here). Not reachable
  through `passModel`, which makes the matrix column-wise.
- `basisSolveInterface`'s `*solution_num_nz++` dereferences a null pointer
  in HiGHS; the port keeps the reading of the inherited code.
- `HighsDomain` `operator=` does not copy `infeasible_pos`; the copy
  constructor does not copy `redundantRows_`.
- `HighsCliqueTable::separateCliques(sol, globaldom, feastol)` calls
  `exit(0)` and is called by nothing.
- `HighsSearch::evalUnreliableBranchCands`, `HighsSearch::printDisplayLine`
  and `HighsTerminator::terminated()` are declared and never defined.
- `presolveReductionTypeToString`, `HighsComponent::setOptions` and
  `minimizeComponentBreakpoints` are declared and never defined.
- HiGHS 1.16.0's `HighsPostsolveStack` has no `SlackColSubstitution` and no
  `undoUntil`; `HighsIis.cpp` has no elastic filter and no `getData` (they
  are in `HighsInterface.cpp`).
- `PdlpIterate`'s methods are declared in `defs.hpp` and defined nowhere.
- `HEkkDualRow::reportWorkDataAndGroup` and `compareWorkDataAndGroup`,
  `HighsSymmetryDetection::isomorphicToFirstLeave` are declared and never
  defined.
- Symmetry detection finds no generators for interchangeable general-integer
  columns: after the first leaf it backtracks only to nodes that branched on
  binary columns.
- FactorHiGHS: `inertia` does `neg -= 2`; static regularisation reaches the
  pivot twice but is recorded once, and its sign is `+reg_p` for positive
  pivots, the opposite of what `FactorHighs.h` says.
- The dual simplex with PAMI combined with explicit Dantzig or Devex
  weights did not finish in `highspy` (even with `threads=1`) nor in the
  port; with default threads `highspy`'s PAMI did not finish at all. Not
  resolved.
- QP solver: `ReducedGradient::expand` pushes the new value past the end of
  the array instead of writing it at `rg.dim`; `largestpoweroftwo` always
  returns 1; `remove()` always returns false; `buffered_p` is never set
  (`btran` sets `buffered_q`); `eliminate` loops to the member `current_k`.
- HiGHS 1.16.0 has the LP reader in `io/LpReader.*`, not `extern/`, and no
  `FilereaderEms`.

## Not ported

### Left out on purpose

These are empty, dropped or raise `not ported` by decision; they are not
oversights.

- Output everywhere: `highsLogDev`, `printf`, report and print functions,
  timing reports (see "No output").
- `lp_data/HighsLpUtils`: `reportLp*`, `reportMatrix`, `analyseLp`,
  `analyseModelBounds`, `reportPresolveReductions`, `warnSolverInvalid`
  are empty; the static `getBoundType` is absent. Lines 1826-2086 of
  `HighsLpUtils.cpp` (the report bodies) were not read.
- `io/FilereaderMps`: `hasNamesWithSpaces` is not called (development log
  only).
- `util/HFactor`: reports and `HFactorDebug` are no-ops; `HVectorQuad` is
  never instantiated in HiGHS.
- `simplex/HighsSimplexAnalysis`: clocks, reports, iteration and operation
  records are no-ops. `HSimplexNla` `report*`, `HighsSimplexStats:report`,
  `debugReportInitialBasis`, `debugReportReinvertOnNumericalTrouble`: no-ops.
  `HApp`'s profiling clocks.
- `HEkk::getScalePointer`: never defined in HiGHS.
- Dual engine: `debugReportBfrtVar`, the `debugDualChuzcFail*` calls, the
  report of `assessOptimality`.
- `lp_data/HighsIis`: `report` does nothing. `HighsSolutionDebug`:
  `debugReportHighsSolution` is empty.
- `presolve/`: `presolveReductionTypeToString`,
  `HighsComponent::setOptions`, `minimizeComponentBreakpoints` raise
  `not ported` (never defined in HiGHS); `report_col` logging,
  `DEBUG_EXTRA`, presolve timing are dropped.
- `mip/HighsNodeQueue`: the chunk allocator (memory only).
- `mip/HighsSearch`: the `#if 0` variant of `computeDualProof`;
  `evalUnreliableBranchCands` and `printDisplayLine` raise `not ported`
  (never defined in HiGHS).
- `mip/HighsMipSolver`: `HighsTerminator::terminated()` (never defined).
- `mip/HighsDebugSol`: only the empty release struct; the `HIGHS_DEBUGSOL`
  version and its `#ifdef` blocks are dropped.
- `mip/HighsCliqueTable`: `separateCliques(sol, globaldom, feastol)` raises
  `not ported` (HiGHS calls `exit(0)` there; nothing calls it).
- `pdlp/`: `writeJson` and `writeSol` (they write files) and
  `analysePdlpSolution` (prints under `CUPDLP_DEBUG`) raise `not ported`;
  Print, Dump and the Logger's output do nothing. Not compiled in HiGHS
  either: the GPU code, `HiPdlpTimer.h` (`PDLP_PROFILE` 0), the debug log
  (`PDLP_DEBUG_LOG` 0). `PdlpIterate`'s methods (never defined).
- `extern/amd`: the recursive `post_tree` under `#if 0`; debug printing in
  `amd_control`, `amd_info`; RCM's error messages.
- `extern/metis`: `HIGHS_ORDERING_PRINT`, the `IFSET(dbglvl, …)` reports
  and the `Print*` functions are empty.
- `ipm/ipx`: `PrintSummary`, `PrintHeader`, `PrintOutput`, the debug
  output; `multistream.h`, the `Format` helpers, `Textline`, info's
  `operator<<`; `Basis::reportBasisData` and `BasicLu::logFactorization`
  do nothing. `ipm/IpxWrapper`: `reportSolveData` does nothing.
- `ipm/hipo`: the `HIPO_CLOCK_*` macros (`HIPO_TIMING_LEVEL` 0); the
  collecting and printing functions of `DataCollector`;
  `FactorHighs_c_api_example.c`; `IntConfig.h` and `DenseFact.h` (typedefs
  and declarations only). HiGHS 1.16.0 has only the hybrid-hybrid format,
  so there are no Full or HybridPacked handlers.
- `simplex/HEkkDualRow`: `reportWorkDataAndGroup`,
  `compareWorkDataAndGroup` (never defined in HiGHS).
- `presolve/HighsSymmetry`: `isomorphicToFirstLeave` (never defined).
- `initialize_scheduler()`, `HighsTaskExecutor::initialize/shutdown` (one
  thread).
- In the ported tests: the log-only helpers `HighsStatusReport`,
  `messageReportLp`, `reportRay` have empty bodies; `ThrowCatch` uses
  `pcall` for every handler.

### Still to do

Status on 2026-11-24 from the files on disk and the reports.

- HiPO (11f): `ipm/hipo/ipm/` and `ipm/HipoWrapper.lua` are on disk but
  not in `LibILP.toc`, and no report has come; `Refine.cpp` has no Lua file
  of its name (not established whether it is inside another). In
  `IpxWrapper.lua` the HiPO functions (`solveLpHipo`, `solveQpHipo`,
  `solveHipo`, `reportHipo*`, `getHipoNonVertexSolution`) still raise
  `not ported`.
- Not in `LibILP.toc` though on disk: `util/HighsTimer`, `FactorTimer`,
  `HighsMatrixPic`, `HighsMemoryAllocation`, `simplex/SimplexTimer`,
  `lp_data/HighsAnalysis`, `parallel/HighsParallel`,
  `extern/pdqsort/pdqsort`. Until `HighsTimer` loads, every clock reads 0
  and `time_limit` has no effect.
- Not on disk, in no part: `mip/MipTimer` (`kToMipClock`,
  `initialiseMipProfilingNames`, which `HighsInterface:reportProfiling`
  needs), `HighsExternalApi` (`H.HighsExternalApi`, `H.HighsExtras`, which
  decide whether `"hipo"` is a legal `solver`).
- Stand-ins to remove when the owner's file loads: `HFactor`'s fallback
  constants; `HEkk`'s local copies of `debugHighsBasisConsistent`,
  `debugWorseStatus`, `debugDebugToHighsStatus`; the readers' fallbacks
  (`findModelObjectiveName`, `maxNameLength`, `kKeepNRows*`,
  `getFilenameExt`, `fopen`); the local `DisjointSets` of
  `hipo/factorhighs/Analyse.lua` and the one in `TestSymmetryOracle.lua`
  (`util/HighsDisjointSets` now exists); `Highs.lua`'s stand-ins for the
  `HighsSolutionDebug` and `HighsInfoDebug` functions (those files now
  exist); the local `TaskGroup` of `HighsMipSolverData.lua`.
- `HighsMipSolverData.lua` replaces the domain object where C++ assigns
  into the existing one; `HPresolveProbingUtil` works round it by reading
  `getDomain()` again. Fix in `HighsMipSolverData.lua`.
- `HighsImplications.lua` near line 1307 did arithmetic on a boolean `val`
  (reported by the presolve and MIP driver authors); whether it is fixed
  is not established.
- The MIP `issue-2874-3` presolves to `kReduced` where HiGHS gives
  `kInfeasible`; the split is in the domain propagation of
  `prepareProbing`/`enumerateSolutions`. Owner not established.
- `TestPackage4a` (6 cases) and `TestRangingOracle` (6 of 9) fail with nil
  arithmetic in `HighsSparseMatrix.lua` since they were reported passing;
  cause not established.
- `ipx::Parameters.new()` keeps IPX's default `time_limit` of -1; anyone
  driving IPX directly must set it, or the crash factorisation stops at
  once with a time interrupt.
- `H.HIPO` is truthy before HiPO can run: `src/Shells.lua` sets
  `H.HIPO = H.HIPO or H.Hipo` (a shell), and now `hipo/auxiliary/Auxiliary.lua`,
  which is in the TOC while the IPM is not, sets it to the namespace.
  `solver-string`, `mip-lp-solver-string`, `hipo-ipx-pdlp-no-crossover` and
  `qp-unbounded` (which then also runs a "hipo" pass) fail for that reason.
- `TestEkk`'s "Excessive primal value" check reads a log line that is a
  dropped `highsLogDev` call: not decided.
- `TestQuassOracle`: `qpinfeasible` (twice) and `phase1-qptestnw` wait for
  phase 1 through the `Highs` class.

## Test support

- `tests/catch.lua`: `TEST_CASE(name, tags, fn)`, `SECTION(name, fn)`,
  `REQUIRE(cond)`, `REQUIRE_FALSE(cond)`, `CHECK(cond)`, `SKIP(reason)`,
  `Approx(value, margin)`.
- `tests/load.lua`: `local H = dofile("tests/load.lua")("util/HVector", "util/HFactor")`
  loads `LibILP.lua`, `src/util/HighsVec.lua`, and then the named `src` files
  in that order, once each. It also sets `H.readFile` and `H.writeFile`.
- Called with no names, `tests/load.lua` loads every file of `LibILP.toc` in
  its order: the whole library, as the game loads it. A new source file is
  added to `LibILP.toc` at its place in the load order.
- **What is not ported fails, it is not skipped.** Every class the tests use
  exists: `src/lp_data/Highs.lua` holds every public method of `Highs.h`, and
  `src/Shells.lua` the other classes that have no file yet. A method or class
  that is not ported raises `not ported: <name>` (`H.notPorted(name)`), so a
  case runs up to the first missing piece and fails there. Porting a method
  takes it out of the list in `Highs.lua`; writing a class's own file takes
  its line out of `Shells.lua`. The guards at the top of the cases
  (`if not H.Highs then SKIP("pending: ...") end`) no longer fire and go
  when their file is next touched. `SKIP` is for a case that cannot apply.
- Problem files are in `tests/instances/` (copied from `check/instances/`).
- `tests/ported.lua`: runs every `tests/ported/Test*.lua` (or those matching
  the argument) and prints passed, failed and skipped cases.
- To compare with the reference solver, write the model with the port's own
  MPS writer and solve the file with `highspy` (`tests/.venv/bin/python`).
- `tests/oracle/`: the Python scripts that made the fixtures taken from the
  reference solver (factorisations of random, singular and non-square bases,
  replays of the dual simplex) and `hashref.py`, a second implementation of
  the hash and random-number formulas. A script that produces a fixture for
  a ported test is kept here.
- `tests/ported.lua` counts as the port's own every file whose name has
  `TestPackage`, `TestFactorDirect`, `TestSelf`, `TestInterface`, or ends
  in `Oracle.lua` or `Check.lua`. Name a new own check file that way.

The port's own check files. Those marked scaffolding go when HiGHS's own
cases cover the same code and pass; the rest test what exists only in the
port, or compare with `highspy`.

- `TestSelf.lua`: the test support (`tests/catch.lua`).
- `TestInterface.lua`: the interface for addons (`src/Interface.lua`):
  entry point, the `highspy` conveniences against calls recorded from
  `highspy` 1.16.0, the run over frames with a fake clock.
- `TestPackage1.lua`: utilities and LP data, by hand. Scaffolding.
- `TestPackage2.lua`: readers and writers; runs `TestLpFileFormat` against a
  stand-in `Highs`. Scaffolding.
- `TestFactorDirect.lua`: `HFactor` directly, with fixtures from `highspy`
  (bases, dual simplex replays). Mostly scaffolding.
- `TestPackage4a.lua`: the simplex core; one case against `highspy`'s
  numbers at given bases. Scaffolding.
- `TestPackage5a.lua`: the support of the `Highs` class; files compared
  byte for byte with `highspy`'s. Scaffolding.
- `TestPrimalOracle.lua`: primal simplex against `highspy` (status,
  objective to 1e-9, iteration count). Script `oracle_primal.py`.
- `TestDualOracle.lua`: dual simplex against `highspy` (status, objective
  to 1e-9, iteration count). Script `dual_oracle.py`.
- `TestRangingOracle.lua`: ranging against `highspy` (values to 1e-9,
  entering and leaving variables exactly). Script `oracle_ranging.py`.
- `TestQuassOracle.lua`: the QP solver against `highspy` (primal values,
  objective, QP iterations). Script `quass_oracle.py`.
- `TestPdlpOracle.lua`: cuPDLP-C and HiPDLP against `highspy` (status,
  objective, iteration count). Script `oracle_pdlp.py`.
- `TestPostsolveOracle.lua`: one case per postsolve record against
  `highspy` solutions of the reduced LP. Script `oracle_postsolve.py`.
- `TestIpxOracle.lua`: IPX against `highspy` (status, objective with and
  without crossover, IPM iterations, crossover updates). Script
  `oracle_ipx.py`.
- `TestHipoOracle.lua`: HiPO against `highspy`'s IPX (LPs) and QP solver
  (QPs): status, objective to 1e-6 (the `highspy` build has no HiPO).
  Script `hipo_oracle.py`.
- `TestDomainOracle.lua`: `HighsDomain`, pools and conflicts against
  brute-force enumeration of small IPs.
- `TestCliqueCutOracle.lua`: clique table and cut generation against
  enumeration (every cut valid and violated).
- `TestNodeQueueOracle.lua`: `HighsNodeQueue` and `HighsPseudocost` against
  plain second implementations.
- `TestSymmetryOracle.lua`: symmetry detection on hand-built IPs with known
  groups. Scaffolding until `TestSymmetry` and `TestMipSolver` pass.
- `TestOrderingCheck.lua`: AMD against a symbolic Cholesky, RCM bandwidth
  against `scipy` (numbers in the file), BLAS.
- `TestBasicluCheck.lua`: BASICLU against dense Gaussian elimination.
  Scaffolding until `TestIpx` passes.
- `TestMetisCheck.lua`: METIS orderings (permutation, repeatability, fill
  against nested dissection). Scaffolding until the HiPO tests pass.
- `TestFactorHighsCheck.lua`: FactorHiGHS `LDL^T` on generated matrices.
  Scaffolding until the HiPO tests pass.
- `TestPresolveUtilCheck.lua`: `HighsDataStack`, the matrix slices,
  `HighsDisjointSets`, `HighsLinearSumBounds` against plain versions.
  Scaffolding until the presolve tests pass.

The scripts in `tests/oracle/` (run with `tests/.venv/bin/python`):

- `oracle.py`, `oracle_singular.py`, `oracle_alien.py`, `oracle_defer.py`:
  factorisations and repaired bases from `highspy` for `TestFactorDirect`
  (`oracle_defer.py`: nearly dependent and equal columns).
- `oracle_ft.py`, `oracle_long.py`, `oracle_long_fixture.py`: replays of
  HiGHS's dual simplex, iteration by iteration, for `TestFactorDirect`.
- `hashref.py`: the hash and random-number formulas in Python integers.
- `oracle_primal.py`, `dual_oracle.py`, `oracle_ranging.py`,
  `quass_oracle.py`, `oracle_pdlp.py`, `oracle_postsolve.py`,
  `oracle_ipx.py`, `hipo_oracle.py`: the expected numbers of the oracle
  file of the same subject.

Whole suite on 2026-11-24, with other parts still being written: a run
made for this guide gave HiGHS's cases 161 passed, 313 failed, 45
skipped, the port's own 420 passed, 19 failed, 5 skipped, 3 files not
loading; the latest run in a part's report (before the four presolve
utilities were in the TOC) gave HiGHS's cases 245 passed, 229 failed,
45 skipped, the port's own 454 passed, 16 failed, 3 skipped, 1 file not
loading (`TestHipoOracle`).

## Work packages

Which HiGHS source file is ported, being written or not applicable:
`COVERAGE.md`. (`CONFORMANCE.md`, from the conformance tool, is not on
disk yet.)

The parts as the work was divided, with their state on 2026-11-24. Lines
are Lua against C++ (`.h` and `.cpp`) as the parts' reports or a count of
the files give them. "Checked" names HiGHS's own cases where they reach
the part, otherwise the port's own file and what it compares with
`highspy`. State: **done** (reported done, and its checks pass);
**reported done, not yet running with the rest** (its files load but
HiGHS's cases do not reach it yet); **being written**; **not started**.
Where no report was found the state is read from the files on disk and
says so.

| # | Part | HiGHS sources | Lua files | Lines Lua / C++ | Checked | State |
|---|---|---|---|---|---|---|
| 1 | Utilities and LP data | `util/HighsCDouble`, `HighsIntegers`, `HighsSort`, `HSet`, `HighsRandom`, `HighsHash*`, `HighsRbTree`, `HighsSparseMatrix`, `HighsMatrixUtils`, `HighsUtils`; `lp_data/HConst`, `HStruct`, `HighsLp`, `HighsStatus`; `model/HighsHessian`, `HighsModel` | 17 files of the same names | 8,800 / 11,815 | its 7 HiGHS test files pass; hashes against `hashref.py` | **done** |
| 2 | Readers and writers | `io/Filereader*`, `HMPSIO`, `HMpsFF`, `LpReader`; `util/stringutil` | 7 files | 5,316 / 5,675 | `TestPackage2`; `highspy`: all instances read the same, written files byte-identical for 213 of 220 | **done** |
| 3 | Factorisation | `util/HVector*`, `HFactor*` | `util/HVector.lua`, `util/HFactor.lua` | 3,794 / 4,743 | `TestFactorDirect`; `highspy`: 128 bases and 24 dual simplex replays bit-identical | **done** |
| 4a | Simplex core | `simplex/HEkk`, `HEkkControl`, `HEkkInterface`, `HEkkDebug`, `HApp`, `HSimplex*`, `HSimplexNla*`, `SimplexConst`, `SimplexStruct`, `HighsSimplexAnalysis` | 10 files | 7,708 / 11,357 | `TestPackage4a`; `highspy`: objective, infeasibilities, solution, basis at given bases | **done**; see below for a later regression |
| 4b | Dual engine | `simplex/HEkkDual`, `HEkkDualRow`, `HEkkDualRHS`, `HEkkDualMulti` | 4 files | 5,004 / 6,107 | `TestDualOracle`: status, objective (1e-9), iteration count on 20 LPs; beyond it 24 more LPs, SIP on 15, PAMI on 5 | **done** |
| 4c | Primal engine | `simplex/HEkkPrimal` | `simplex/HEkkPrimal.lua` | 2,666 / 3,175 | `TestPrimalOracle`: status, objective (1e-9), iteration count on 58 LPs | **done** |
| 5a | Support of the `Highs` class | `lp_data/HighsOptions`, `HighsInfo`, `HighsLpUtils`, `HighsSolution`, `HighsModelUtils`, `HighsCallback*`, `HighsRunData`, `HighsDebug`; `model/HighsHessianUtils`; `util/HighsSparseVectorSum`; `io/HighsIO`, `LoadOptions` | 12 files | 10,370 / about 15,000 | `TestPackage5a`; `TestHighsHessian`; `highspy`: options, info, basis and solution files byte-identical | **done** |
| 5b | `Highs`, public half | `lp_data/Highs.cpp`, `Highs.h` inline methods, `HighsDeprecated.cpp` | `lp_data/Highs.lua`, `HighsDeprecated.lua` | 4,867 / 5,394 and the inline methods | HiGHS's cases (`TestOptions`, `TestHighsVersion`, `TestSetup`, `TestThrow`, `TestHighsSparseMatrix`, `TestLpFileFormat` pass) | **done** |
| 5c | `Highs`, private half and dispatch | `lp_data/HighsInterface.cpp`, `HighsSolve.{h,cpp}`, `HighsLpSolverObject.h`, `HighsMipSolverObject.h`, `HighsQpSolverObject.h` | `lp_data/HighsInterface.lua`, `HighsSolve.lua`, `HighsLpSolverObject.lua` | 5,381 / 5,904 | direct calls against `highspy` (column and row changes, basis solves) | **done** |
| 6a | Presolve core | `presolve/HPresolve.{h,cpp}` | `presolve/HPresolve.lua` | 5,106 / 5,668 | `TestPresolveRules` 24 of 24 and `TestPresolve` 52 of 53 with 6b and 6d loaded; `highspy`: presolved size and status equal on all 52 LP instances | **done** |
| 6b | Presolve rule files | the other `presolve/HPresolve*.cpp` (19, not `HPresolveAnalysis`) | 19 files of the same names | 6,893 / 6,859 | as 6a | **done** |
| 6c | Postsolve stack and ICrash | `presolve/HighsPostsolveStack`, `HPresolveAnalysis`, `PresolveComponent`, `ICrash`, `ICrashUtil`, `ICrashX` | 6 files | 3,843 / 4,820 | `TestPostsolveOracle`: one case per record against `highspy`; `TestICrash`'s log on qap04 identical to `highspy`'s | **done** |
| 6d | Presolve utilities | `util/HighsDataStack.h`, `HighsMatrixSlice.h`, `HighsDisjointSets.h`, `HighsLinearSumBounds.*` | 4 files of the same names | 866 / 1,241 | `TestPresolveUtilCheck` (against plain versions, 7 of 7) | **done** |
| 7a | MIP data structures | `mip/HighsGFkSolve`, `HighsDomainChange`, `HighsDynamicRowMatrix`, `HighsCutPool`, `HighsConflictPool`, `HighsObjectiveFunction`, `HighsDomain`; `util/HighsSplay` | 8 files | 6,973 / 7,539 | `TestHighsGFkSolve` passes; `TestDomainOracle` against enumeration | **done** |
| 7b | Cliques and cuts | `mip/HighsCliqueTable`, `HighsImplications`, `HighsLpAggregator`, `HighsTransformedLp`, `HighsCutGeneration` | 5 files | 6,251 / 6,553 | one `TestMipSolver` case; `TestCliqueCutOracle` against enumeration | **done** |
| 8a | MIP search | `mip/HighsPseudocost`, `HighsNodeQueue`, `HighsRedcostFixing`, `HighsLpRelaxation`, `HighsSearch` | 5 files | 5,259 / 6,024 | `TestNodeQueueOracle` against second implementations; `HighsLpRelaxation`, `HighsSearch` not run yet | **reported done, not yet running with the rest** |
| 8b | MIP driver | `mip/HighsMipSolver`, `HighsMipSolverData`, `HighsMipWorker`, `HighsDebugSol` | 4 files | 4,842 / 6,122 | `TestMipSolver` (two cases ran with stand-ins) | **reported done, not yet running with the rest** |
| 8c | Heuristics, separators, symmetry | `mip/HighsPrimalHeuristics`, `feasibilityjump.hh`, `HighsFeasibilityJump`, `HighsSeparator`, `HighsSeparation`, `HighsTableauSeparator`, `HighsPathSeparator`, `HighsModkSeparator`, `HighsMachineSchedSeparator`; `presolve/HighsSymmetry` | 11 files | 6,971 / 7,067 | `TestSymmetryOracle` (known groups, 8 of 8); three `TestSymmetry` cases; `mt19937` bit for bit | **reported done, not yet running with the rest** (`TestMipSolver` did not reach it) |
| 9 | Ranging and IIS | `lp_data/HighsRanging`, `HighsIis`, `HighsInfoDebug`, `HighsSolutionDebug` | 4 files | 2,560 / 2,984 | `TestRangingOracle`: values (1e-9), entering and leaving variables | **done**; see below for a later regression |
| 10 | QP solver | `qpsolver/*`, `QpAsmWrapper` | 26 files in `src/qpsolver/` | 4,251 / about 4,940 | `TestQuassOracle`: primal values bit-identical, objective, QP iterations | **done** (3 oracle cases wait for phase 1 through `Highs`) |
| 11a | BASICLU | `ipm/basiclu/*` | 31 files in `src/ipm/basiclu/` | 6,502 / 8,391 | `TestBasicluCheck` against dense elimination | no report found; `TestBasicluCheck` 10 of 10 pass |
| 11b | IPX | `ipm/ipx/*`, `ipm/IpxWrapper`, `IpxSolution.h` | 36 files in `src/ipm/ipx/`, `ipm/IpxWrapper.lua` | 10,450 / 14,615 | `TestIpx` passes; `TestIpxOracle` (12 LPs): status, objective, IPM iterations and crossover updates equal | **done** |
| 11c | AMD, RCM, BLAS | `extern/amd/*`, `extern/rcm/*`, `extern/blas/mycblas.h`, `myblas.cpp` | 16 files in `src/extern/amd`, `rcm`, `blas` | 3,151 / 4,640 | `TestOrderingCheck`: symbolic Cholesky, `scipy` bandwidths | **done** |
| 11d | METIS | `extern/metis/*` | 28 files in `src/extern/metis/` | 6,336 / 7,834 | `TestMetisCheck` (permutations, repeatability, fill within 1.5 times geometric nested dissection); not compared with the C | **done**; 14 of 14 alone, one case failed in a whole-suite run |
| 11e | FactorHiGHS | `ipm/hipo/factorhighs/*`, `ipm/hipo/auxiliary/*` | 26 files | 5,921 / 7,260 | `TestFactorHighsCheck` (written after the code): residuals, inertia, with AMD, RCM, METIS | **done**; 7 of 7 alone, one case failed in a whole-suite run |
| 11f | HiPO | `ipm/hipo/ipm/*`, the HiPO functions of `IpxWrapper.cpp` | 14 files in `src/ipm/hipo/ipm/`, `ipm/HipoWrapper.lua` | not established / 6,480 for `ipm/hipo/ipm/` | `TestHipoOracle` against `highspy`'s IPX and QP solver | **being written** (files on disk, not in the TOC, no report) |
| — | `pdqsort` | `extern/pdqsort/pdqsort.h` | `src/extern/pdqsort/pdqsort.lua` | 578 / 532 | not established | no report found; on disk, not in the TOC, not used yet |
| — | Timers, parallel layer, small utilities | `util/HighsTimer.h`, `FactorTimer.h`, `simplex/SimplexTimer.h`, `lp_data/HighsAnalysis.h`, `parallel/HighsParallel.h` and its mutexes, `util/HighsMatrixPic`, `HighsMemoryAllocation.h` | files of the same names | not established | not established | no report found; on disk, not in the TOC |
| 12 | PDLP | `pdlp/cupdlp/*`, `CupdlpWrapper`, `pdlp/hipdlp/*`, `HiPdlpWrapper` | 19 files in `src/pdlp/` | 6,109 / 12,364 | `TestPdlp`, `TestHiPdlp` (all but 3 cases that need presolve); `TestPdlpOracle`: status, objective, iteration count | **done** |
| 13 | The interface for addons | `highspy/highs.py` (the conveniences); the run over frames is the port's own | `src/Interface.lua` | 1,565 / not applicable | `TestInterface`: calls recorded from `highspy` 1.16.0; jobs with a fake clock (19 of 20, 1 waits for presolve) | **done**; in the TOC |
| 15 | Integration of the LP path | `LibILP.toc`, removing shells and stand-ins | — | — | HiGHS's LP cases through `Highs:run` | **being written** |
| 16 | Integration of the MIP solver | as 15, for `mip/` and `presolve/` | — | — | `TestMipSolver` and the other MIP files | **being written** |
| 17 | Coverage audit | every HiGHS file and function against the port | `COVERAGE.md` | — | — | **done**: `COVERAGE.md` lists every HiGHS source file and its state (audit of 2026-11-24) |
| 18 | Conformance tool | comparing the port with `highspy` | `CONFORMANCE.md` | — | — | **being written** (no file on disk) |
| 14 | Craftfolio | Craftfolio's models against the interface of 13 | — | — | Craftfolio's own suite | **not started** (waits for 13) |

The plan as first drawn up, with the tests each part comes with and what it
needs (the state is in the table above):

| # | Package | HiGHS sources | Tests first | Needs | Status |
|---|---|---|---|---|---|
| 1 | Utilities and LP data | `util/HighsCDouble.h`, `HighsIntegers.h`, `HighsSort.*`, `HSet.*`, `HighsRandom.h`, `HighsHash*.{h,cpp}`, `HighsRbTree.h`, `HighsSparseMatrix.*`, `HighsMatrixUtils.*`, `HighsUtils.*`, `lp_data/HConst.h`, `HStruct.h`, `HighsLp.*`, `HighsStatus.*`, `model/HighsHessian.*`, `HighsModel.*` | `TestHighsCDouble`, `TestHighsIntegers`, `TestSort`, `TestHSet`, `TestHighsHash`, `TestHighsRbTree`, `TestHighsHessian` | none | 1 |
| 2 | File readers and writers | `io/FilereaderMps.*`, `HMPSIO.*`, `HMpsFF.*`, `FilereaderLp.*`, `Filereader.*`, `extern/filereaderlp`, `io/HighsIO.*` (as far as tests need) | reading and writing through plain functions first; then `TestFilereader`, `TestLpFileFormat`, `TestIO`, `TestNames` once the `Highs` class exists | the `HighsLp` structure of 1 | 2 |
| 3 | Factorisation | `util/HVector*.{h,cpp}`, `HFactor*.{h,cpp}`, `HFactorConst.h` | `TestFactor` (needs the `Highs` class: until then, the same checks on the instances through `HFactor` directly) | none | 3 |
| 4 | Simplex | `simplex/HEkk*.{h,cpp}`, `HSimplex*.{h,cpp}`, `HSimplexNla*.cpp`, `SimplexConst.h`, `SimplexStruct.h`, `HighsSimplexAnalysis.*` (what the solver needs) | `TestEkk`, `TestBasisSolves`, `TestBasis`, `TestAlienBasis`, `TestSpecialLps`, `TestLpSolvers` | 1, 3 | 4a, 4b, 4c |
| 5 | The `Highs` class | First its support, which needs only 1: `lp_data/HighsOptions.*`, `HighsInfo.*`, `HighsLpUtils.*`, `HighsSolution.*`, `HighsModelUtils.*`, `HighsCallback.*`, `HighsCallbackStruct.h`, `HighsRunData.*`, `HighsDebug.*`, `model/HighsHessianUtils.*`, `util/HighsSparseVectorSum.h`, `io/HighsIO.*`. Then the class: `lp_data/Highs.cpp`, `HighsInterface.cpp`, `HighsSolve.cpp`, `HighsLpSolverObject.h` | `TestHighsSparseMatrix`, `TestHighsModel`, `TestLpValidation`, `TestLpModification`, `TestLpOrientation`, `TestCheckSolution`, `TestOptions`, `TestInfo`, `TestModelProperties`, `TestHighsVersion`, `TestSetup`, `TestThrow`, `TestLogging`, `TestRunData`, `TestCallbacks`, `TestUserScale` | 1, 2, 4 | 5a, 5b, 5c |
| 6 | Presolve | `presolve/*`, `util/HighsLinearSumBounds.*`, `HighsMatrixSlice.h`, `HighsDataStack.h`, `HighsDisjointSets.h`, `HighsSplay.h` | `TestPresolve`, `TestPresolveRules` | 5 | 6a to 6d (`HighsSplay` went to 7a) |
| 7 | MIP: domains and cuts | `mip/HighsDomain*`, `HighsCliqueTable.*`, `HighsImplications.*`, `HighsConflictPool.*`, `HighsCutPool.*`, `HighsDynamicRowMatrix.*`, `HighsCutGeneration.*`, `HighsTransformedLp.*`, `HighsLpAggregator.*`, `HighsObjectiveFunction.*`, `HighsGFkSolve.*` | `TestHighsGFkSolve`; the rest through `TestMipSolver` | 1 | 7a, 7b (the four `util/` files planned for 7a went to 6d) |
| 8 | MIP: search and driver | `mip/HighsLpRelaxation.*`, `HighsPseudocost.*`, `HighsNodeQueue.*`, `HighsSearch.*`, `HighsRedcostFixing.*`, `HighsSeparation.*` and the separators, `HighsPrimalHeuristics.*`, `HighsFeasibilityJump.cpp`, `HighsMipSolver*.{h,cpp}`, `HighsMipWorker.*`, `HighsDebugSol.*`, symmetry detection | `TestMipSolver`, `TestSemiVariables`, `TestSymmetry`, `TestTspSolver`, `TestMultiObjective` | 5, 6, 7 | 8a, 8b, 8c |
| 9 | More of the `Highs` class | `lp_data/HighsRanging.*`, `HighsIis.*`, rays, `simplex` crossover hooks, `HighsDualize`, ICrash | `TestRanging`, `TestIis`, `TestRays`, `TestDualize`, `TestICrash`, `TestCrossover` | 5 | 9; ICrash in 6c; rays and the elasticity filter in 5c |
| 10 | QP solver | `qpsolver/*` | `TestQpSolver`, `TestQpOracle` | 5 | 10 |
| 11 | Interior point | `ipm/ipx/*`, `ipm/basiclu/*`, `ipm/hipo/*`, `IpxWrapper.*` | `TestIpx`, `TestIpm`, `TestHipo` | 5 | 11a to 11f |
| 12 | PDLP | `pdlp/*` | `TestPdlp`, `TestHiPdlp` | 5 | 12 |
| 13 | The interface for addons | `LibILP.lua`: the `Highs` class as addons see it (see "The interface for addons"), the run spread over frames, and the conveniences of `highspy`'s modelling layer (`highspy/highs.py`) | tests of the interface written first; a benchmark against `highspy` | 8 | 13 (written into `src/Interface.lua`, not `LibILP.lua`) |
| 14 | Craftfolio | Craftfolio's two models (the route, and the plan with the time in it) written against the interface of 13 | Craftfolio's own suite | 13 | 14 |

Notes on the parts:

- **1.** Load order as in `LibILP.toc`. `TestHighsHessian` passes since 5a
  brought `HighsHessianUtils` and `HighsOptions`. Hash values and random
  sequences match a second implementation, not a compiled HiGHS (a build was
  not possible on the development machine).
- **2.** HiGHS 1.16.0 has the LP reader in `io/LpReader.*`. Against
  `highspy`: all 118 instances read the same in free format (111 read, 7
  parser errors as in HiGHS) and all 95 `.mps` files in fixed format; the 7
  written files that differ, differ by what `Highs::passModel` does to a
  model (names normalised, 12 tiny values of `gas11` dropped).
  `TestPackage2.lua` runs `TestLpFileFormat` against a stand-in for `Highs`;
  `TestLpFileFormat` itself now passes, so that part is scaffolding to go.
- **3.** 24 replays of HiGHS's dual simplex of up to 450 iterations give the
  same basis order after every iteration, bit-identical solves and
  reinversion at the same iterations. Largest relative residual 6.5e-12.
  Of `TestFactor`, `study-factor` passes; one case (`Factor-dense-tran`)
  failed in the last whole-suite run.
- **4a.** In the whole-suite run and alone on 2026-11-24 (late),
  `TestPackage4a` fails 6 cases with "attempt to perform arithmetic on a nil
  value" in `HighsSparseMatrix.lua` and in the test, and `TestRangingOracle`
  fails 6 of 9 the same way (`HighsSparseMatrix.lua:1623` from
  `getRangingData`). Both passed when reported. The cause is not
  established; `HighsLp:moveAssign` (std::move leaving the source empty)
  changed in the meantime.
- **4c.** `greenbea` also matches (24,085 iterations, 15.4 s under LuaJIT)
  but is left out of `TestPrimalOracle` to keep the run short: the
  maintainer's call. `issue669Lp` is left out (empty matrix, no simplex).
- **5b, 5c.** When reported, every remaining failure of their test files
  stopped at a `not ported` in another part; the most common stop was
  `PresolveComponent`, later `HighsLinearSumBounds` (6d).
- **6a, 6b.** The reported results were reached with 6d's files and an
  alias for `slice:iter()` in a scratch runner;
  `HighsPostsolveStack.lua` has since been changed to walk slices with
  `iter()`. The one `TestPresolve` failure is the HiPO run of
  `hipo-ipx-pdlp-no-crossover`. Against `highspy` on 14 LPs the run
  objectives match.
- **6c.** `TestICrash` stopped at `fillInIpxData` (11b) when reported.
- **8a, 8b.** `Highs:run` on a MIP stopped at `PresolveComponent`, then at
  the heuristics and presolve utilities, so `HighsLpRelaxation`,
  `HighsSearch` and the driver are untested beyond loading, two cases run
  with stand-ins (`MIP-unbounded` with presolve off,
  `IP-with-fract-bounds-no-presolve`).
- **10.** `qp-unbounded` fails only because the HiPO shell makes `H.Hipo`
  truthy (see "Not ported").
- **12.** HiPDLP has no infeasibility detection: on infeasible, unbounded
  and `test-1966` both sides run with an iteration limit of 2000. The oracle
  file was written after the port, so it was never seen failing.

## Hand-over notes

What the author of one part told the authors of the parts that use it, where
it does not follow from the HiGHS source alone.

### The simplex core (`HEkk`), for the engines and the `Highs` class

- Create and feed: `ekk = H.HEkk.new()`, then `ekk:moveLp(solver_object)`
  (`lp_`, `options_`, `callback_`, `timer_`), optionally
  `ekk:setBasis(highs_basis)`, then `ekk:solve(force_phase2)`; or
  `H.solveLpSimplex(solver_object)`.
- `solve()` calls `initialiseForSolve`, then
  `H.HEkkDual.new(ekk):solve(force_phase2)` or the primal equivalent. A
  missing engine raises `not ported: HEkkDual` or `HEkkPrimal`.
- The engine sizes `dual_edge_weight_`, `scattered_dual_edge_weight_` and
  `info_.backtracking_basis_edge_weight_`, sets `exit_algorithm_` and
  `model_status_`, increments `iteration_count_`, and calls
  `ekk:returnFromSolve(status)` once.
- `ekk.lp_`, `basis_`, `info_` and their vectors are never replaced, so
  locals may be held. `simplex_nla_.scale_` is the LP's `scale_` table: call
  `setNlaPointersForLpAndScale` again if that table is replaced.
- Out-parameters returned: `hint = ekk:updateFactor(col, row_ep, iRow, hint)`
  (also `nla:update`); `use_col, use_switch = ekk:choosePriceTechnique(strategy, density)`;
  `reinvert, measure = ekk:reinvertOnNumericalTrouble(name, alpha_col, alpha_row, tol)`;
  `density = ekk:updateOperationResultDensity(local_density, density)`;
  `norm = ekk:unitBtranResidual(row, row_ep, residual)`;
  `use_indices, to_entry = nla:sparseLoopStyle(count, dim)`.
- `row_out` and `iRow` are plain numbers; `nonbasicFlag_` holds 0 or 1, not
  booleans; after FTRAN or BTRAN `packFlag` is false; `basis_.hash` is
  `{ hi = , lo = }`; `==` on two `HighsLp` compares data (use `rawequal`
  for identity).
- `bailout()` also calls `H.tick()`: a cancelled solve ends as `kInterrupt`.
- `lp_data/HighsSolution` loads before `simplex/HSimplex`: both define
  `H.isBasisRightSize`, and the simplex one takes both kinds of basis.
- Kept from HiGHS: `undualize()` after a dual LP that was optimal with a
  fresh factor leaves the primal LP without a factor.
- `moveLp` hands the incumbent's members to `ekk.lp_`; each move leaves the
  moved-from LP with fresh empty members (`HighsLp:moveAssign`).
- `dual_steepest_edge_array` is the vector `HVector.array`;
  `transformForUpdate` puts `col_aq.array[row_out]` in the scaled space.
- `analysis_` accepts any field write; `pointer_serial_factor_clocks` is
  nil; the `SimplexTimer` clock ids do not exist.
- Read from other files when called, raising `not ported` if absent:
  `appendColsToLpVectors`, `appendRowsToLpVectors`, `considerScaling`,
  `unscaleSolution`, `resetModelStatusAndHighsInfo`,
  `formSimplexLpBasisAndFactor`, `refineBasis`,
  `highsStatusFromHighsModelStatus`.

### Utilities and LP data (package 1)

- Load order: `lp_data/HConst`, `HighsStatus`, `HStruct`, `util/HighsCDouble`,
  `HighsHash`, `HighsHashTree`, `HighsRandom`, `HighsIntegers`,
  `HighsSort`, `HSet`, `HighsRbTree`, `HighsUtils`, `HighsMatrixUtils`,
  `HighsSparseMatrix`, `lp_data/HighsLp`, `model/HighsHessian`, `HighsModel`.
- Helpers in `H`: `H.u64`, `H.HighsHashHelpers`, `H.HighsHashTableEntry`,
  `H.increasingSetOkDouble`, `HighsIntegers.modDouble`.
- `HighsLp:assess` needs `H.assessLp`; `HighsHessian:assess` needs
  `H.assessHessian` (both read when called).
- `HighsSparseMatrix` reads an `HVector`'s `size, count, index, array` and
  calls `tight()`.
- `HStruct` methods defined in other packages' `.cpp` files are left to
  them; the list is in `HStruct.lua`. The `HessianOracle` callback
  signature is in `HighsHessian.lua`.

### The factorisation (`HFactor`), for the simplex

- Load: `HighsVec`, optionally `HConst` and `HStruct`, then `util/HVector`,
  `util/HFactor`.
- `H.HVector.new()` then `v:setup(n)`; `next` is nil for null.
- `H.HFactor.new()`, then `factor:setup(a_matrix, basic_index[, pivot_threshold,
  pivot_tolerance, debug_level, log_options])`, or the long form with
  arrays (`num_col, num_row, a_start, a_index, a_value, basic_index, …,
  use_original_logic, update_method`), or `setupGeneral` with `num_basic`.
- Tables are held by reference; `build()` permutes `basic_index` in place
  and returns the rank deficiency. Then read `row_with_no_pivot`,
  `col_with_no_pivot`, `var_with_no_pivot`, `build_synthetic_tick`,
  `refactor_info_` (copy it, do not alias).
- `ftranCall(hvector, expected_density)`, `btranCall` likewise; a plain
  vector uses the dense overload.
- `hint = factor:update(aq, ep, iRow, hint)`: `iRow` a number, or a vector
  when `aq.next` links several updates. Set `packFlag = true` on `aq` and
  `ep` before their solves.
- Also: `setPivotThreshold`, `setTimeLimit`, `setupMatrix`,
  `getInvert`/`setInvert`, `addCols`, `deleteNonbasicCols`. Constants are
  on `H` (`H.kUpdateMethodFt`, `H.kDefaultPivotThreshold`).

### Readers and writers (package 2), for the `Highs` class

- Load: `util/stringutil`, `io/Filereader`, `HMPSIO`, `HMpsFF`,
  `FilereaderMps`, `LpReader`, `FilereaderLp`, after `io/HighsIO`.
- `H.Filereader.getFilereader(log_options, filename)` returns a reader or
  nil; `reader:readModelFromFile(options, filename, model)` returns an
  `H.FilereaderRetcode`; `reader:writeModelToFile(options, filename, model)`
  a `HighsStatus`; the text twins are under "Listed differences".
- `H.interpretFilereaderRetcode(log_options, filename, code)`,
  `H.extractModelName(filename)`; lower level `H.readLpFile`,
  `H.readLpFromString`, `H.HMpsFF`, `H.readMps`, `H.writeMps`,
  `H.writeModelAsMps`; `H.atof` is in `stringutil.lua`.
- `options` must have `mps_parser_type_free`, `time_limit`, `keep_n_rows`,
  `log_options`.
- The MPS readers leave `a_matrix_.num_col_` and `num_row_` unset: call
  `lp:setMatrixDimensions()` after reading, as `passModel` does.
- Writers need names present and a triangular Hessian; they do not
  normalise.

### Support of the `Highs` class (package 5a)

- Load in any order among themselves, after package 1.
- Out-parameters returned: `status, has_infinite_cost = assessCosts(...)`,
  `model_status = lpKktCheck(model_status, ...)`,
  `ok, dual_objective = computeDualObjectiveValue(...)`; each file's head
  lists its own.
- `setLocalOptionValue(log, name, records, bool|number)` or
  `(log, name, log_options, records, string)`.
- Solution files: `writeSolutionFile`, then for raw style `"\n# Basis\n"`
  and `writeBasisFile`.
- `copy()`/`assign()` on `HighsSolution`, `HighsBasis`, `HighsOptions`,
  `HighsInfo`, `HighsRunData`.
- `Highs.new()` needs `getNumCol` before it constructs its `HighsCallback`.
- Read when called: SimplexConst and HFactorConst constants (with HiGHS's
  values as fallback), `H.HFactor` in `accommodateAlienBasis`, `HEkk`,
  `HighsLpSolverObject` and `IpxSolution` duck-typed, `H.Highs` in
  `repairSolution`.

### The engines (`HEkkPrimal`, `HEkkDual`)

- `H.HEkkPrimal.new(ekk):solve(force_phase2)`,
  `H.HEkkDual.new(ekk):solve(force_phase2)`. Each reads the other from `H`
  when it needs it (primal clean-up after dual, dual clean-up after primal).
- `H.HEkkDualRow.new(ekk)`, `H.HEkkDualRHS.new(ekk)`; `row_out =
  dual_rhs:chooseNormal()`; `chCount = dual_rhs:chooseMultiGlobal(chIndex,
  chLimit)` fills `chIndex`; `breakIndex, breakGroup =
  dual_row:chooseFinalLargeAlpha(...)`.
- The engines hold HEkk's vectors (`workDual`, `baseValue`, …) as locals;
  HEkk never replaces them.
- To solve an LP outside the `Highs` class, as the oracles do: the
  preparation of `passModel` (`setMatrixDimensions`, `resetScale`,
  `assessLp`, `ensureColwise`), then `H.solveLpSimplex(solver_object)`.

### The `Highs` class (packages 5b and 5c)

- `Highs.lua` (with `HighsDeprecated.lua` after it) holds `Highs.cpp`;
  `HighsInterface.lua`, `HighsSolve.lua`, `HighsLpSolverObject.lua` hold
  the private half and the dispatch. `HighsSolve.lua` also holds the
  solver objects of `HighsMipSolverObject.h` and `HighsQpSolverObject.h`.
- The solvers are called from `HighsSolve.lua` as `need("<name>")(solver_object)`:
  `solveLpCupdlp`, `solveLpHiPdlp`, `solveLpIpx`, `solveLpHipo`,
  `solveQpHipo`, `solveQpAsm`, and `H.solveMip` for the MIP solver.
- `ranging_` and `iis_` are built from `H.HighsRanging.new()` and
  `H.HighsIis.new()`; `getRanging` returns `ranging_:copy()`, `getIis`
  `iis_:copy()`; `getRangingInterface` calls
  `H.getRangingData(self.ranging_, solver_object)`.
- `processBoundRelaxation` returns
  `lower, upper, iis_status, search_return_status`.
- The `HighsSolutionDebug` and `HighsInfoDebug` functions are read from
  `H`; while missing, their first line stands in (`kNotChecked` below
  `kHighsDebugLevelCheap`).

### Ranging and IIS (package 9)

- Load `HighsRanging` after `HVector` and `HEkk`; `HighsIis` after
  `HighsModel` and `HConst`; `HighsInfoDebug` after `HighsInfo`;
  `HighsSolutionDebug` after `HighsSolution` and `HighsDebug`; all before
  `lp_data/Highs.lua`.
- `debugHighsSolution` overloads go by argument count (5, 7 or 9).
- `copy()`/`assign()` on `HighsRanging`, `HighsRangingRecord`, `HighsIis`,
  `HighsIisInfo`.
- Ranging is compared with `highspy` after a re-solve from the optimal
  basis (0 iterations), so both sides factorise the same way; from the
  first solve ties in the ratio tests broke differently on afiro, adlittle
  and avgas.

### The QP solver (package 10)

- Load the 26 files of `src/qpsolver/` in the order of the TOC, after
  `HighsHessian`, `HFactor`, `HighsCallback`, `HighsIO`, before `Shells.lua`.
- `H.solveQpAsm(solver_object)` writes `model_status_`. The object needs
  `options_`, `timer_` (nil or with `:read()`), a column-wise `model_.lp_`,
  `model_.hessian_` (triangular with zero diagonal entries completed, or an
  oracle), `basis_`, `solution_`, `highs_info_` (filled in place),
  `callback_`.
- Long form: `status, model_status = H.solveQpAsm(options, timer, lp,
  hessian, basis, solution, info, callback)`.
- Phase 1 runs the LP solver through a `Highs` object (`setOptionValue`,
  `passModel`, `run`, `getModelStatus`, `getInfo().simplex_iteration_count`,
  `getBasis`, `getSolution`, `setBasis`).

### PDLP (package 12)

- Load: `lp_data/HighsSolution`, then `pdlp/cupdlp/` (`glbopts`,
  `cupdlp_defs`, `cupdlp_cs`, `cupdlp_linalg`, `cupdlp_utils`,
  `cupdlp_scaling`, `cupdlp_restart`, `cupdlp_step`, `cupdlp_proj`,
  `cupdlp_solver`), `CupdlpWrapper`, then `pdlp/hipdlp/`
  (`solver_results`, `defs`, `linalg`, `logger`, `restart`, `scaling`,
  `pdhg`), `HiPdlpWrapper`; all before `Shells.lua`.
- The wrappers set `H.Pdlp = { solveLpCupdlp, solveLpHiPdlp }`. Each takes
  the `HighsLpSolverObject`, writes `model_status_`, fills `solution_`,
  sets `basis_.valid = false` and `highs_info_.pdlp_iteration_count`, and
  returns the `HighsStatus`. The LP must be column-wise. cuPDLP-C
  hot-starts when `solution_` arrives with `value_valid` and `dual_valid`.
- HiPDLP has no infeasibility detection.

### The interface for addons (package 13)

- `src/Interface.lua` loads last. `LibILP.Highs` is `H.Highs`;
  `LibILP.kHighsInf`, `HighsStatus`, `HighsModelStatus`, `ObjSense`,
  `HighsVarType`, `HighsBasisStatus` are the tables of `H`.
- On `LibILP` also: `highs_var`, `highs_cons`,
  `highs_linear_expression.new(x)`, `qsum(items, initial)`.
- Added to `Highs`, as in `highs.py`: `addVariable`, `addIntegral`,
  `addBinary`, `addVariables`, `addIntegrals`, `addBinaries`,
  `deleteVariable`, `getVariables`, `numVariables`, `numConstrs`, `inf`,
  `addConstr`, `addConstrs`, `getExpr`, `chgCoeff`, `getConstrs`,
  `removeConstr`, `expr`, `setObjective`, `getObjective` (expr, sense),
  `minimize`, `maximize`, `setMinimize`, `setMaximize`, `setInteger`,
  `setContinuous`, `silent`, `solve`, `optimize`, the value and dual
  readers (`val`, `vals`, `variableValue(s)`, `allVariableValues`, …).
- Over frames: `job = highs:runAsync(opts)`, `highs:cancelSolve()`;
  `LibILP.spawn(fn, opts)` returns a job, `LibILP.pump(seconds)` returns how
  many remain; a job has `status()`, `cancel()`, `step(seconds)` (returns
  finished), `result()`. Test hook: `H.Interface.setClock(fn)`.

### MIP data structures (package 7)

- Load: `util/HighsSplay`, `mip/HighsGFkSolve`, `HighsDomainChange`,
  `HighsDynamicRowMatrix`, `HighsCutPool`, `HighsConflictPool`,
  `HighsObjectiveFunction`, `HighsDomain`; then `HighsCliqueTable`,
  `HighsImplications`, `HighsLpAggregator`, `HighsTransformedLp`,
  `HighsCutGeneration`.
- `dom:copy()` is the copy constructor, `dom:assign(o)` `operator=`; call
  `dom:destroy()` where a C++ domain leaves scope, or its propagation
  objects stay registered with the pools.
- Pointer arguments are the array plus an optional offset at the end:
  `propagateRowUpper`/`Lower`, `conflictAnalysis` (3 or 7 arguments),
  `conflictAnalyzeReconvergence`, `addConflictFromOtherPool(entries, len, offset)`.
- Returned out-parameters: `computeMin/MaxActivity` → `ninf, act` (a
  `HighsCDouble`); `getColLower/UpperPos` → `bound, pos`; `walkBoundChain`
  → `found, pos`; `adjustedUb/Lb` → `bound, accept`;
  `tightenCoefficients(inds, vals, len, rhs)` → new rhs;
  `getCutoffConstraint()`, `getPropagationConstraint(size, col)` →
  `vals, inds, len, rhs`; `getBestVub` → `col, vub, bestUb`;
  `runProbing` → result and `numReductions`; `transform` →
  `ok, rhs, integersPositive`; `generateCut`, `generateConflict`,
  `finalizeAndAddCut` → `ok, rhs`.
- `isDuplicate` takes the hash as `hi, lo`; `cutpool:addCut(...)` returns
  the cut index.
- `CliqueVar` is a table `{ col, val }`; stored ones are never changed;
  `resolveSubstitution(v)` changes `v` in place, so pass a copy.
  `findCommonClique` returns a copied entries vector and its length.
- `separateCliques` returns the new `localNumNeighbourhoodQueries`;
  `getNumNeighbourhoodQueries()` returns the value; add to the
  `numNeighbourhoodQueries` field to change it.
- Read when called: `H.HighsBoundType`, `H.HighsSubstitution` (from
  `HighsDomainChange`), `H.HighsDomain.Reason`, `H.HighsVarType`; the
  `mipdata_` members are listed at the top of `HighsDomain.lua`.

### MIP search (package 8a)

- Load after `mip/HighsDomainChange`: `HighsPseudocost`, `HighsNodeQueue`,
  `HighsRedcostFixing`, `HighsLpRelaxation`, `HighsSearch`.
- Returned out-parameters: `getRow` → `len, inds, vals, offset`;
  `computeDualProof`, `computeDualInfProof` → `ok, rhs`; `checkSol` →
  `obj, integerfeasible`; `selectBranchingCandidate` →
  `cand, downNodeLb, upNodeLb`; `getCutPool(lower, upper, matrix)` →
  `num_col, num_cut`.
- `NodeSet` is used as `empty()`, `lower_bound(a, b)`, `upper_bound(a, b)`
  (positions), `get(pos)` (first, second); `pruneNode` returns a number;
  `pruned_treeweight` and `treeweight` are `HighsCDouble` (`:add`).
- `processedNodes` entries are `{ first = OpenNode, second = bool }`;
  `getFractionalIntegers()` returns a vector of `{ first, second }`.
- `cutpools` is zero-based; `worker_lp_iterations_stop` is a plain number.
- The names each class calls on the others are listed in its file's
  header.

### MIP driver (package 8b)

- Load `HighsDebugSol`, `HighsMipWorker`, `HighsMipSolverData`,
  `HighsMipSolver` after every other mip and presolve file.
  `HighsFeasibilityJump` loads after `HighsMipSolverData` or keeps the table
  it finds (both files keep an existing `H.HighsMipSolverData`).
- `H.solveMip` (in `HighsSolve.lua`) does `new(callback, options, lp,
  solution)`, `setProfiling` (nil is fine), `run()`, then reads
  `modelstatus_`, `solution_objective_`, `solution_`,
  `saved_objective_and_solution_`, `node_count_`, `dual_bound_`, `gap_`,
  `primal_dual_integral_`, `total_lp_iterations_`, `integrality_violation_`.
- `runPresolve` uses `runMipPresolve`, `getPresolveStatus`,
  `getPresolvedModel` and `getPostsolveStack` (`:copy()` if it exists).
- `mipdata_:getRow` returns `len, ARindex_, ARvalue_, start`.
  `getInfeasibleRows` and `solutions_` tuples are indexed `[0]`, `[1]`, `[2]`.
- Until IPX is in, a root node that reaches the analytic centre raises.

### MIP heuristics, separators, symmetry (package 8c)

- `H.HighsPrimalHeuristics.new(mipsolver)`; `ok, maxfixingrate, targetdepth
  = heuristics:subMipShouldRetry(worker, heur, fixingrate, maxfixingrate,
  targetdepth)`; `solveSubMip(worker, lp, basis, fixingRate, colLower,
  colUpper, maxleaves, maxnodes, stallnodes)` copies `colLower`, `colUpper`.
- `H.fractionality(x)` returns the fractionality and the rounded value.
- `HighsSeparation.new(mipworker)`; `ncuts, status =
  separation:separationRound(propdomain, status)`; `separate(propdomain)`;
  `setLpRelaxation(lp)`. A separator derives from `H.HighsSeparator`
  (`HighsSeparator.new(mipsolver, name)`, then its own metatable).
- Feasibility jump: `fj = H.external_feasibilityjump`;
  `fj.FeasibilityJumpSolver.new(logOptions[, seed[, equalityTolerance[,
  violationTolerance[, weightUpdateDecay]]]])`; `addVar(vartype, lb, ub,
  objCoeff)`; `addConstraint(sense, rhs, numCoeffs, rowVarIdxs, rowCoeffs,
  relax_continuous[, offset])`; `solve(initialValues, callback)`, the
  callback gets an `FJStatus` table and returns `fj.Terminate` or
  `fj.Continue`.
- Load: `presolve/HighsSymmetry`, `mip/HighsSeparator`,
  `HighsTableauSeparator`, `HighsPathSeparator`, `HighsModkSeparator`,
  `HighsMachineSchedSeparator`, `HighsSeparation`, `HighsPrimalHeuristics`,
  `feasibilityjump`, `HighsFeasibilityJump`; all read other classes when
  called.
- Symmetry: `HighsSymmetryDetection` `loadModelAsGraph`,
  `initializeDetection`, `run(symmetries[, timer][, timeLimit])`;
  `computeStabilizerOrbits` returns the `StabilizerOrbits` table;
  `orbitope(i, j)` is `__call`; `mergeOrbits` and `getOrbit` take the
  arrays as optional trailing arguments.

### Presolve (package 6)

- `H.HPresolve`: the methods of the other `HPresolve*.cpp` files are added
  to the same table by the Lua files of those names, which load after
  `HPresolve.lua`.
- `setInput(model, options, limit)` or `setInput(mipsolver, limit)`, no
  timer; `run(postsolve_stack)`.
- `HPresolve.Result`; `HPresolve.StatusResult.new(flag | result)`,
  `s:flag()`, `s:result()`; helpers in `HPresolveUtils.lua`.
- Vectors are changed in place, never replaced (except where C++ swaps),
  so `HighsLinearSumBounds` can keep the bound vectors given to
  `setBoundArrays`.
- `HPRESOLVE_CHECKED_CALL(call)` is
  `local result = call; if result ~= Result.kOk then return result end`.
- `PresolveProbingScope.new(cliquetable)` sets the probing flag;
  `:close()` on every exit.
- `H.HPresolveInitialSweep.new(lp, options, allow_rule, primal_feastol)`,
  `sweep:run(postsolve_stack)`, `numDeletedRows()`, `numDeletedCols()`.
- The matrix slices come from `util/HighsMatrixSlice.lua` with the C++
  constructor arguments: `H.HighsTripletListSlice`,
  `HighsTripletTreeSlicePreOrder`, `HighsTripletTreeSliceInOrder`,
  `HighsTripletPositionSlice`, `HighsEmptySlice`,
  `H.HighsCompressedSlice.new(index, value, len[, start])`,
  `H.HighsIndexedSlice.new(index, dense, len[, start])`; walk with
  `slice:iter()`.
- Load `HPresolve.lua`, then `HPresolveUtils`, then the other 18 in any
  order; `HPresolveDualFixing` captures its helpers at load time;
  `HPresolveCliqueTable` loads before `HPresolve.new()`.
- `H.StdPairSet` `equations` gets an `iter()` added by `HPresolve.lua`;
  the rule files rely on it. `HPresolveUtils.lua` also adds port-only
  `H.HPresolve*` helpers (column and row walks, sort, `StatusResult`
  access, the empty slice).
- `applyConflictGraphSubstitutions`, `fourierMotzkin`,
  `strengthenInequalities` return `result, count`; `computeColBounds`
  takes four "want" flags and returns four bounds.

### Presolve utilities (package 6d)

- Load `HighsLinearSumBounds` after `util/HighsCDouble`; the other three
  need only `HighsVec`; all before the presolve, mip and hipo files.
- Data stack: `stack:push(x)` (number, boolean or struct, copied),
  `stack:push(v)` (a vector, copied), `x = stack:pop()`, `stack:pop(s)`
  (fills struct `s`), `stack:pop(v)` (fills vector `v`),
  `getCurrentDataSize`, `setPosition`, `resetPosition`, `copy`.
- `H.HighsDisjointSets.new([kMinimalRepresentative[, n]])`: `reset`,
  `getSet`, `getSetSize`, `merge`.
- `H.HighsLinearSumBounds.new()`; `setBoundArrays(varLower, varUpper,
  implVarLower, implVarUpper, implVarLowerSource, implVarUpperSource)` keeps
  the six vectors; `getSumLower(sum[, offset])` (offset a number or a
  `HighsCDouble`); `getResidualSumLower(sum, var, coefficient[, boundVar[,
  boundVarCoefficient[, boundVarValue]]])`.

### Postsolve and ICrash (package 6c), for `HPresolve`

- Load after `HighsOptions`, `HighsSolution`, `HighsLpUtils` and
  `util/HighsDataStack`: `HighsPostsolveStack`, `HPresolveAnalysis`,
  `PresolveComponent`, `ICrashUtil`, `ICrash`, `ICrashX`.
  `PresolveComponent` loads before the first `Highs.new()`.
- The stack is written against `HighsDataStack`'s interface (`push`, `pop`,
  `setPosition`, `resetPosition`, `getCurrentDataSize`); `pop` may return
  the value or fill the table passed.
- Pass `self` (or a function) to `analysis_:setup` for the deletion
  counters; plain numbers leave the rule log at zero.
- Slices: anything with `begin`/`end_` (or `["end"]`), `slice:iterate(fn)`,
  or a vector of `{ index, value }`.
- `removedModelFixedCol(col, v, cost, nnz, indexVec, valueVec)` takes
  vectors (nil when `nnz` is 0); `equalityRowAdditions` takes a vector of
  `{ index, value }`; `duplicateColumn` returns a boolean; `appendToModel`
  returns the new `numRows`.
- `ICrashX` calls `num_col, num_row, offset = H.fillInIpxData(lp, objective,
  col_lb, col_ub, Ap, Ai, Av, rhs, constraint_type)`.

### AMD, RCM and BLAS (package 11c), for HiPO

- Load: `SuiteSparse_config`, `amd`, `amd_defaults`, `amd_control`,
  `amd_info`, `amd_valid`, `amd_preprocess`, `amd_aat`, `amd_post_tree`,
  `amd_postorder`, `amd_2`, `amd_1`, `amd_order`, `rcm`, `mycblas`, `myblas`.
- `H.amd.amd_defaults(Control)`;
  `status = H.amd.amd_order(n, Ap, Ai, P, Control, Info)` (`Control`, `Info`
  may be nil; constants `H.amd.AMD_*`).
- `status = H.rcm.genrcm(node_num, adj_num, adj_row, adj, perm)`: 0 on
  success, 1 on error.
- BLAS in `H.blas`, every array followed by its offset (nil is 0):
  `cblas_daxpy(n, alpha, x, xo, incx, y, yo, incy)`, `cblas_dcopy`,
  `cblas_dscal`, `cblas_dswap`, `cblas_dgemv(order, trans, m, n, alpha, a,
  ao, lda, x, xo, incx, beta, y, yo, incy)`, `cblas_dtpsv`, `cblas_dtrsv`,
  `cblas_dger`, `cblas_dgemm`, `cblas_dsyrk`, `cblas_dtrsm`,
  `highs_openblas_set_num_threads(t)`; enums `H.blas.CblasColMajor`, ….
- The internal AMD functions are public in `H.amd` too.

### BASICLU and IPX (packages 11a, 11b)

- BASICLU lives in `H.basiclu` under its C names. A caller makes `{}` and
  calls `basiclu_obj_initialize(obj, m)`, then `basiclu_obj_factorize(obj,
  Bbegin, Bend, Bi, Bx)`, `_solve_dense(obj, rhs, lhs, trans)`,
  `_solve_sparse`, `_solve_for_update(…, want_solution)`, `_update(obj,
  xtbl)`, `_get_factors`, `_free`; each returns the status. Read only
  `xstore`, `lhs`, `ilhs`, `nzlhs`, `realloc_factor`.
- `struct lu` pointers into `istore`/`xstore` are offsets.
- IPX: `lps = H.Ipx.LpSolver.new()`; `lps:SetParameters(p)` (copied),
  `SetCallback(callback)`, `errflag = lps:LoadModel(num_var, offset, obj,
  lb, ub, num_constr, Ap, Ai, Ax, rhs, constr_type)`, `status = lps:Solve()`,
  `info = lps:GetInfo()` (a copy), `GetInteriorSolution(x, xl, xu, slack,
  y, zl, zu)`, `GetBasicSolution(x, slack, y, z, cbasis, vbasis)`.
- `H.Ipx.Info.new()`, `H.Ipx.Parameters.new([p])`, both with `copy`,
  `assign`.
- `status = H.solveLpIpx(solver_object)`, or `status, model_status =
  H.solveLpIpx(options, timer, lp, highs_basis, highs_solution,
  model_status, highs_info, callback)`; `H.fillInIpxData`,
  `H.fillInRhsAndConstraints(lp, rhs, constraint_type)`,
  `H.IpxSolution.new()`. The solver object needs `options_`, `timer_` (nil
  or with `:read()`), `lp_`, `basis_`, `solution_`, `model_status_` (set in
  place), `highs_info_`, `callback_`.
- Load BASICLU (in the order of the TOC), then the 36 IPX files in the
  order of the TOC, then `IpxWrapper`.
- `H.Ipx.Parameters.new()` keeps IPX's default `time_limit` of -1: set it
  when driving IPX directly, as `solveLpIpx` does.

### METIS, FactorHiGHS and HiPO (packages 11d to 11f)

- METIS lives in `H.metis` under the C names; the public ones also as
  `METIS_NodeND` and `METIS_SetDefaultOptions`; constants as fields.
  `status = H.metis.METIS_SetDefaultOptions(options)` fills entries 0-12;
  `status = H.metis.METIS_NodeND(nvtxs, xadj, adjncy, vwgt, options, perm,
  iperm)`, `vwgt` and `options` may be nil, `perm` and `iperm` filled at 0
  to n-1; status `METIS_OK` (1) or `METIS_ERROR_INPUT` (-2). Load
  `extern/metis/metis`, the GKlib files, then libmetis, in the TOC's order.
- FactorHiGHS load order: `auxiliary/Auxiliary`, `Logger`,
  `VectorOperations`, `KrylovMethods`, then `factorhighs/` in the TOC's
  order. `analyse` returns a `RetValue`, `factorise` 1 or 0, `solve` 0 on
  success: test all with `~= 0`. `S:copy()`, `S:assign(o)`;
  `FH:setLogger(Hipo.Logger.new(use_printf))`, then
  `logger:setOptions(log_options)`. It calls BLAS with the CBLAS enums as
  numbers (102 column-major, 111/112, …), `METIS_NodeND` expecting 1,
  `amd_order` and `genrcm` expecting 0.
- `S = H.Hipo.Symbolic.new()`, `FH = H.Hipo.FHsolver.new()`;
  `FH:analyse(S, n, nz, rows, ptr, signs, perm)`, `FH:factorise(S, n, nz,
  rows, ptr, vals)`, `FH:solve(x[, k])`; `pos, neg, zero =
  FH:inertia([tol])`; `reorderMetis`, `reorderAmd`, `reorderRcm` fill
  `perm` and return 0 on success. The matrix is the lower triangle, CSC,
  every diagonal entry present.
- `ipm/hipo/auxiliary/Auxiliary.lua` loads first of HiPO: it replaces the
  shell in `H.Hipo` with the namespace and sets `H.HIPO`.
- `Hipo.Model.new()`, `model:init(lp, Q)`; `Hipo.Preprocessor.new()` with
  `apply(model)`, `undo(point, model, it)`;
  `Hipo.PreprocessorPoint.new(x, xl, xu, slack, y, zl, zu)` keeps the
  caller's tables.
