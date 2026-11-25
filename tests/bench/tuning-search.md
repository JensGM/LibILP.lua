# Tuning notes: tree search, branching, primal heuristics (branch opt/search)

Entries in the form of PORTING.md's "Hand-tuned code" list, for the
maintainer to merge there.

1. **findLurkingBounds uses the order of the stored lurking bounds.**
   - What changed (`src/mip/HighsRedcostFixing.lua`, `addRootRedcost`):
     - The "useful" scan from `pos` to the end of the map is replaced by
       the test of the entry at `pos`.
     - The dominated entries before the new one are found by walking back
       from it and erased with one `mm_erase_range`, not one `mm_erase`
       (a shift of the rest of the map) each.
     - The binary searches of the multimap compute `floor((hi - lo) / 2)`
       as `(d - d % 2) / 2`, without a `math.floor` call.
   - Why it is equivalent: in every map, `direction * second` increases
     strictly from one entry to the next (lurkingColUpper is filled with
     direction 1, lurkingColLower with -1). It holds for an empty map and
     for the single entry of the infinite case; `propagateRootRedcost`
     only erases a first part; `findLurkingBounds` stores `(c, b)` only
     if every entry from `pos` on is at least `b + step` in direction
     (more than `b`, as `step` has the sign of direction) and then erases
     every entry before it that is at least `b`. So the C++ scan, which
     stops at the first failing entry, has the answer of its first entry,
     and the entries it erases are the last ones before the new one. No
     other code writes these maps. `d` is a whole number, so the mid of the
     binary search is the same.
   - Extra check: every `addRootRedcost` call of a solve was repeated by
     the original function on a copy of the maps from before the call,
     with the same arguments, and the maps compared entry by entry
     (`%.17g`): 773 calls on planner_1, planner_2, lot_small_s1,
     knap_small_s1, 25fv47, bell5 (default options) and the same plus the
     two alchemy models (planner's options), no difference.
   - Proof against main: traces identical (14 runs: planner_1, planner_2,
     lot_small_s1, knap_small_s1 with default and planner's options,
     25fv47, bell5, bell5 under the planner's options, both alchemy models
     and bs-1 with mip_max_nodes=30 under the planner's options), from the
     source and from the build output; tests/ported.lua case lines
     identical (474 / 482 + 6 known failures); conform.lua under lua-5.1
     clean; TestMipSolver, TestPackage1, TestPackage2 on lua-5.1 identical.
   - Time of addRootRedcost inside the solve (os.clock around the call),
     lua-5.1, planner's options, three alternated rounds on one core:

     | Model | main source | this source | main build | this build |
     |---|---|---|---|---|
     | bell5 | 1.36-1.86 s | 0.56-0.70 s | 1.35-1.45 s | 0.56-0.60 s |
     | planner_2 | 1.36-1.47 s | 1.25-1.28 s | 1.68-1.73 s | 1.54-1.62 s |
     | alchemy B | 3.36-3.50 s | 2.87-2.99 s | 3.48-3.67 s (one 5.3) | 2.95-3.13 s |

     On bell5 that is about 2.4 % of the solve (34 s); on planner_2 and
     alchemy B 0.3 % and 0.5 %. Whole-solve times moved within their
     spread (about 3 %).
