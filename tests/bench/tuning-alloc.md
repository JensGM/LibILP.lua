# Tunings of branch opt/alloc (the basic data structures)

Entries in the form of PORTING.md's "Hand-tuned code" list, for merging
there. Each was proven against main on its own commit: solve traces from the
source and from the build output byte-identical (planner_1, planner_2,
lot_small_s1, knap_small_s1, 25fv47, bell5; planner_1, planner_2, both
alchemy models and bs-1 to 100 nodes under Craftfolio's settings), every
case line of `tests/ported.lua` identical, `tests/conform.lua` clean on
lua-5.1, and the long test files of the area on lua-5.1 (TestPackage1,
TestPackage5a, TestPresolveUtilCheck, TestCliqueCutOracle,
TestDomainOracle, TestNodeQueueOracle, TestMipSolver: 172 case lines)
identical.

Allocation is MB per solve with the collector stopped, on lua-5.1
(`tests/bench/vecprof.lua` with `VECPROF=0`), planner_2 under Craftfolio's
settings and the in-game benchmark's model (`bench`). main: planner_2
4050.0 MB, bench 493.0 MB.

1. **New vectors sized once.**
   - What changed: `H.vec`, `H.vecNew` and `H.vecCopy` build the table with
     one constructor whose last item is `select(2, ...)` or `unpack(...)`,
     so Lua sizes the array part once instead of reallocating it at every
     power of two. `vecNew` unpacks from a table of its fill value, kept for
     0, -1, 1, false, true and the two infinities (NaN and -0 are tested
     before the lookup); `unpack` gives at most 4000 values, a longer
     vector ends with the loop. HighsHashTable's metadata is made by
     `vecNew`, without its `n`.
   - Why it is equivalent: the table has the same keys and values; only
     the split between array and hash part differs, which no code observes.
   - Extra check: a differential test against the old file, every key and
     value compared, over sizes 0 to 9000 and fills of every kind.
   - Allocation: planner_2 4050.0 to 3982.8 MB, bench 493.0 to 484.0.
2. **integralScale and denominator on pairs.**
   - What changed: their HighsCDouble locals are pairs, each operator
     replaced by the pair form that is its body; `m[4]` is four locals.
   - Why it is equivalent: the arguments of tuning 2.
   - Extra check: a differential test against the old file, 15.8 million
     calls.
   - Allocation: planner_2 3982.8 to 3905.0 MB, bench unchanged.
3. **HighsHashTree's constructor without `root = nil`.**
   - What changed: a field given as nil in a table constructor still takes
     a hash slot; leaving it out makes an empty tree 136 bytes instead of
     216. Most trees stay empty (bench: 107 339 of 125 206).
   - Why it is equivalent: `root` reads nil either way; a nil field is
     invisible to `pairs` and `next`.
   - Allocation: planner_2 3905.0 to 3896.3 MB, bench 484.0 to 475.9.
4. **HighsSparseVectorSum makes an entry on its first add.**
   - What changed: an entry that is nil is zero; `add`, `getValue`,
     `getValueCDouble`, `clear` and `setDimension` treat it so.
   - Why it is equivalent: every method returns what it returned for a
     zero entry; nothing outside the file reads the entries (only
     `values.n`).
   - Extra check: a differential test over 45 000 random operation
     sequences, 4.5 million checks.
   - Allocation: planner_2 3896.3 to 3884.7 MB, bench 475.9 to 474.8.
   - **Reverted** at the end of the branch: other branches write `add` and
     `cleanup` out in HighsLpAggregator and HighsLpRelaxation on the
     present layout (a table per entry), and nil entries would break them.
     To be redone after the merge, together with them (or as two number
     arrays hi and lo, which would save the whole table per entry).
5. **pdqsort's offset blocks reused.**
   - What changed: `partition_right_branchless` takes its two offset
     blocks from a small pool and gives them back.
   - Why it is equivalent: every entry of a block is written before it is
     read; a sort suspended at `H.tick` keeps its blocks.
   - Extra check: a differential test over 36 000 sorts, the new file's
     run four at a time in coroutines yielding at every `H.tick`.
   - Allocation: planner_2 3884.7 to 3842.0 MB, bench unchanged.
6. **pair_hash and multiply_modM61 with the u64 helpers written out.**
   - The simplex agent's commit (opt/simplex-hash eba8cdf), taken here
     unchanged; its own message gives its proof.
7. **Hashing and random draws with fewer C calls.**
   - What changed: `popcnt32` counts bytes by a 256-entry table (was four
     `bit.band` and six `math.floor` calls); in `multiply_modM61` the `|`
     of two halves with no common bits is a `+` (two `bit.bor`);
     `hash_int` writes out its two `pair_hash` calls with `b = 0`;
     `floor(x / 2^k)` of a whole `x` is `(x - x % 2^k) / 2^k` and
     `floor(x / p) % 2 == 0` is `x % 2p < p` in `log2i`, HighsRandom and
     HighsHashTree's chunk and occupation helpers. True xors keep their
     `bit.bxor`.
   - Why it is equivalent: every operand is a whole number in the range
     the helper takes, where these forms are exact.
   - Extra check: a differential test against main's HighsHash,
     HighsRandom and HighsHashTree (helpers, random streams, tree
     operations compared by iteration order), 10.2 million checks on
     LuaJIT with native `bit`, 3.4 million on lua-5.1 with bit51;
     `popcnt32` over every 32-bit value.
   - Calls per operation, before and after (C calls are `bit.*` and
     `math.floor`; Lua calls are calls of other port functions):

     | Operation | C calls | Lua calls |
     |---|---|---|
     | hash_int | 1 to 1 | 6 to 0 (main), 2 after tuning 6 |
     | popcnt32 | 10 to 0 | 0 |
     | multiply_modM61 | 2 bor + 5 floor to 0 | 13 or 14 to 0 (tunings 6, 7) |
     | HighsRandom advance | 6 bxor + 6 floor to 6 bxor | 0 |
     | log2i (32-bit value) | up to 4 floor to 0 | 0 |
     | occupation test / set / count | 1 floor (+ popcnt) to 0 | 0 |

   - Also: every other `floor` of a whole number in HighsHash (shr64,
     shl64, multiply_modM31, addAndReduceM61, the sparse_combine family,
     hash_words, HighsHashTable's start slot and fill limit), and
     HighsRandom's draws call `advance` as a local function.
8. **Hash of small integer keys and per-index powers kept.**
   - What changed: `hash_int` and the power `sparse_combine` and
     `sparse_inverse_combine` take for an index are kept once computed, in
     plain arrays, for keys and indices 0 to 32767.
   - Why it is equivalent: both are pure functions of the key or index.
   - Repeat rates measured: 97.5 to 99.1 % of number-key hashes, 94.5 to
     98.5 % of `sparse_combine` calls (planner_1, planner_2, bench).
   - Extra check: the differential test, keys drawn at random so that the
     memo is filled and read in random order.

Times of the whole branch (tunings 1 to 3, 5 to 8; 4 reverted) on lua-5.1,
collector running, three rounds alternated on one core, mean (range), and
the share of main's time:

| Model | Faithful source | Build output |
|---|---|---|
| planner_1 | 5.77 s to 3.81 s (3.68-3.95), 0.66 | 5.42 s to 3.36 s, 0.62 |
| planner_2 | 44.81 s to 41.55 s (40.29-42.90), 0.93 | 43.10 s to 39.14 s, 0.91 |
| bench | 6.04 s to 5.18 s (5.06-5.34), 0.86 | 5.69 s to 4.85 s, 0.85 |
| alchemy B | 113.70 s to 105.76 s (104.3-107.3), 0.93 | |
| bell5 | 38.17 s to 37.59 s, 0.98 | |

Allocation of the whole branch: planner_2 4050.0 to 3853.9 MB, bench 493.0
to 476.0 MB (build output 472.5 to 455.5 MB).
