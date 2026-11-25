# Hand tuning: presolve and postsolve (branch opt/presolve)

Entries in the form of PORTING.md's "Hand-tuned code" list, to be numbered
on from there. Each commit was proven against main (5dc0a55):

- **Traces:** solve traces byte-identical, from the source and from the
  build output, on planner_1, planner_2, lot_small_s1, knap_small_s1,
  25fv47 and bell5 under default options; planner_1, planner_2, both
  alchemy models (`...-B-lua51`, `...-cumplan-lua51`) and bs-1 to 60 nodes
  under the planner's options (`presolve` off, `presolve_mode` 2, no
  feasibility jump, no restart, gaps 0); planner_1 with `presolve_mode` 2.
- **Suite:** every case line of `tests/ported.lua` identical (956 ok, the
  6 known TestPackage4a failures).
- **Conformance:** `tests/conform.lua` on lua-5.1: no errors.
- **Lua 5.1:** TestPresolve, TestPresolveRules, TestPresolveUtilCheck,
  TestPostsolveOracle, TestSymmetry, TestSymmetryOracle, TestICrash and
  TestMipSolver on `/usr/bin/lua-5.1`: 186 case lines, identical.
- **Build:** `tools/build.lua --report` runs every pass; the counts of
  `inlinefn`, `localise H.x read` and `localise: file-level locals` rise by
  a few (the new local functions), none falls.

Times on lua-5.1 (desktop, one CPU, three rounds, trees alternated), as
seconds of `h:run()`.

1. **Symmetry hashes: the factor of a cell computed once.**
   - What changed: `initializeHashValues` and `updateCellMembership` call
     `sparse_combine(hash, cell, value)` for every edge of a vertex, all with
     the same cell. The factor `modexp_M61(c[cell & 63] & M61, (cell >> 6) +
     1)` depends on the cell alone: it is computed once per vertex (in
     `updateCellMembership` at the first edge that needs it), and each edge
     runs the rest of `sparse_combine` (value shift, `multiply_modM61`,
     add and reduce), copied in its order.
   - Why it is equivalent: exact integer arithmetic on the same inputs gives
     the same bits. A differential test of 60,280 (hash, cell, value)
     triples against `sparse_combine` found no difference.
   - Time on planner_1 under the planner's options: 5.58 s to 4.20 s (0.75).
     Symmetry detection was a third of that solve.
2. **HighsLinearSumBounds: the handlers written out.**
   - What changed: `add`, `remove`, `updatedVarUpper/Lower` and
     `updatedImplVar*` pick the sum by the sign of the coefficient and call
     one in-place `update` (`updateAt`) per handler, where they called a
     handler that called `update`; `getImplVarUpper/Lower` and their
     `std::min`/`std::max` are written out (NaN tests in the game-safe form
     of `H.isnan`); `updatePair` has its pair operations written out; the
     residual sums call it directly when there is no `boundVar`.
     `std::abs(bound) != kHighsInf` is two comparisons with the infinities:
     the same answer for every number, a NaN included, in the game and
     under IEEE comparisons.
   - Why it is equivalent: the same operations in the same order; each
     handler changes a sum of its own, so the order of the four is kept but
     could not matter. A differential test of 900,000 random operations
     (infinities, NaN, signed zeros, huge values) against the old file
     compared every sum, count and return value bit for bit: no difference
     (and a planted change in one error term was found at once).
   - Calls per planner_1 solve: 73.5 million to 66.5 million.
   - Time on planner_1 (default options, full presolve): 4.74 s to 4.59 s.
3. **highs_splay: the header links held in locals.**
   - What changed: the top-down splay kept `Nleft`, `Nright` in a table and
     its two pointers as (table, key); the pointers are now the node whose
     link they point to, -1 standing for the header, so no table is made
     per splay.
   - Why it is equivalent: the same writes in the same order. A
     differential test of 1.2 million link, unlink and splay operations on
     random trees (distinct keys, as every caller has) compared both link
     arrays and the root after every step: no difference.
   - Time on planner_1 (default options): 4.59 s to 4.54 s.
4. **Presolve's per-call lambdas made once.**
   - What changed: `checkImpliedBound` of `updateColImpliedBounds` and of
     `updateRowDualImpliedBounds`, the checks of `rowPresolve`
     (`checkRowPrimalInfeasible`, `checkRowDualInfeasible`,
     `checkRowRedundant`, `checkRedundantBounds`, and `computeOffset`,
     `degree1Tests`, made for every binary entry of a row), and
     `modifyImpliedRowDualBound` of `colPresolve` are file-level functions
     that take what they captured as arguments.
   - Why it is equivalent: the captured locals are never assigned after the
     lambda is made, so the arguments are the values the closure would see;
     the bodies are unchanged.
   - Closures made per planner_1 solve: 216,883 to 73,922.
   - Time on planner_1 (default options): 4.35 s to 4.29 s (in the game a
     closure costs a table allocation, 173 ns).

Tunings 1 to 4 together, lua-5.1, means of three rounds (a second session
of rounds, so main's times differ a little from the per-tuning ones above):

| Model | Options | Faithful source | Build output |
|---|---|---|---|
| planner_1 | planner's | 5.37 s to 4.07 s (0.76) | 4.92 s to 3.62 s (0.74) |
| planner_1 | default | 4.57 s to 4.29 s (0.94) | 4.38 s to 4.18 s (0.95) |
| planner_2 | planner's | 43.9 s to 43.0 s (0.98) | 40.1 s to 39.3 s (0.98) |

Tried and dropped: `strengthenInequalities`' row walk with its vector
helpers and pair operations written out (proven equivalent by traces; it
removed 0.2 % of the calls on planner_1 and no time measurably), kept on
branch `backup/strengthen-row-walk`.
