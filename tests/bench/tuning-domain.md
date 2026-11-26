# Hand-tuned code: domain propagation, clique table, implications

Entries in the form of PORTING.md's "Hand-tuned code" list, for the
tunings of branch `opt/domain` (HighsDomain, HighsCliqueTable,
HighsImplications). Each was proven against `main` (5dc0a55): solve
traces byte-identical on planner_1, planner_2, lot_small_s1,
knap_small_s1, 25fv47 and bell5, and under the planner's options on
planner_1, planner_2, the two alchemy models and the first 100 nodes of
bs-1, from the source and from the build output; every case line of
`tests/ported.lua` identical; `tests/conform.lua` clean under lua-5.1;
TestDomainOracle, TestCliqueCutOracle, TestNodeQueueOracle and
TestMipSolver identical on lua-5.1.

1. **The activity updates of a bound change written out.**
   - What changed: `updateActivityLbChange`/`UbChange` compute the
     delta of `computeDeltaPair` once for both branches (the two
     branches computed the same delta and differed only in the infinity
     count they change) and write out `pairAdd`,
     `updateThreshold*Change` and `isRow*Infeasible`; `feastol()` is
     read once per call, `variableType` goes to
     `mipsolver:variableType` as HighsDomain's method does, `stdmax` is
     written out as tools/build.lua inlines it. The same in
     `recomputeCapacityThreshold` and `updateThreshold*Change`.
     CutpoolPropagation's lambdas run as the loops over
     HighsDynamicRowMatrix's column lists (no closure per call).
   - Why it is equivalent: the same operations in the same order, the
     same comparisons; every mipsolver method is still called.
2. **changeBound's and backtrack's temporaries dropped.**
   - What changed: changeBound's body takes a domain change that is its
     own; propagate hands over the ones propagateRowUpper/Lower made
     (nothing reads them there again) instead of copying them.
     doChangeBound's body works on the three fields, so backtrack makes
     no HighsDomainChange per undone change. isBinary, isFixed,
     isChangedCol and vecPush are written out; backtrack calls
     markPropagateCut only for the reason types it does not return from
     at once.
3. **The clique table's neighbourhood query written out.**
   - What changed: queryNeighbourhood runs haveCommonClique and
     findCommonCliqueId in place, with what depends on the queried
     vertex read once; the size-two lookups use one reused edge table
     (HighsHashTable.find keeps nothing of its key).
4. **rowBoundVal written out in propagateRowUpper/Lower**, with the
   split of val made once per entry (pairTimesNum and pairDivNum made
   the same split of the same number).
5. **propagate's table of changed bounds reused**: taken from the domain
   while a call runs and given back at its end; every slot is written
   before it is read.
6. **markPropagate's redundancy checks written out**, rowLower/rowUpper
   and feastol() asked once per side.
7. **The objective bound's updates on pairs** (ObjectivePropagation's
   updateActivity*Change): pairTimesNum and pairSub/pairAdd on
   objectiveLower's fields.
8. **isActive written out in propagateConflict**, the two inactive
   positions held in two locals instead of a new table.
9. **tightenCoefficients on pairs.**
10. **extractCliquesFromCut on pairs**; rhs - minact made once; one
    Reason::unspecified() shared by its calls (a Reason is never changed
    after it is made).
11. **Repeated questions asked once in changeBound**
    (isColIntegral) and adjustedUb/LbPair (feastol).
12. **applyImplications reads the domain's state directly** (its only
    caller is HighsDomain:changeBound with the domain itself).
13. **One Reason shared by the changes of one source** (a row or cut in
    propagate, a fixing in addImplications and applyImplications): a
    Reason is never changed after it is made.
14. **Conflict candidates made only when kept** (explainBoundChange* and
    explainInfeasibility*).
15. **getBestVub/Vlb copy the best variable bound once**, with
    isVubBetter/isVlbBetter written out.

Left as calls on purpose: `mipsolver:isColIntegral`, `rowLower`,
`rowUpper`, `variableType`, `isColContinuous` (TestDomainOracle and
TestCliqueCutOracle replace them on their stand-in solvers), and every
call on `globaldom` in the clique table (TestCliqueCutOracle's stand-in
domain replaces isFixed, isBinary, changeBound, feastol, epsilon,
infeasible, variableType).
