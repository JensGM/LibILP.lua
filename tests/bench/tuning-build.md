# Build step tuned for the game's call costs (branch opt/build)

Entries in the form of PORTING.md's "Hand-tuned code" list. Nothing under
src/ changed: everything here is in tools/ (build.lua, passes2.lua, and the
new gamecost.lua, cmathdiff.lua, lcount/).

## What the game charges, and how a variant is judged

`tools/gamecost.lua` with `lua51count` (tools/lcount/: Lua 5.1.5 that counts
every instruction by opcode, every call by callee, caller and line, tables,
closures and bytes, with a native `bit`) counts one solve and weights the
counts with the game's costs per operation (Bench.lua's micro-benchmarks in
the client, 2026-11-25, decomposed per instruction: Lua call 48.6 ns with its
return, C call 49, SELF 11.9, table read 11.1, write 14, arithmetic 4.9,
compare 5.5, a cheap instruction 2.5, a table 158). The model is a ratio
tool: it predicts 9.0 s for the source's `/libilp bench` solve where the game
measured 11.4 s, so predicted game times below are 11.4 s times the model's
ratio to the source.

## 1. passes2 back on (audit line updated)

- What changed: `P2.METAMETHODS` holds the new text of
  `HighsCDouble.__unm` (hand tuning 1 rewrote it to a table constructor);
  that one line had switched cse, fwd and ginline off since.
- Why it is equivalent: the audit's condition holds for the new text (it
  reads its operand and returns a table it makes), as for every other
  HighsCDouble metamethod, whose bodies were read again.

## 2. xinline: inlining at calls, guarded where the callee can be replaced

`--passes2=xinline,...` (replaces ginline). See the header of the pass in
tools/passes2.lua for the full conditions. In short:

- methods and functions `function A:m` / `A.m` of any file are inlined at
  `o:m(...)`, `B.m(...)`, and calls through a file-level local holding a
  field read at load (`local pairAdd = HighsCDouble.pairAdd`), under a guard
  `if looked_up == F then BODY else looked_up(args) end`, F the function
  itself (a local of the defining file set right after the definition, or an
  entry of a registry table shared by the build's files, written right after
  the definition, holding a sentinel until then; read into a file-level local
  when the defining file loads earlier);
- `local function f` and `local f = function` never assigned, and calls
  through a local holding `H.x` fixed after load (the localise facts, and the
  function's definition site checked against the loaded library), unguarded;
- bodies of up to 12 statements (20 in the `xic20` variant) after early
  returns are folded into if/else; one level of inlining inside inlined
  bodies; up to three guards per site; results kept as the call keeps them
  (one value, several for `local a, b = f()` and `a.x, b.y = f()`, all for
  `return f()`); `elseif` and one-line `while` conditions split so that a
  call in them is a site.
- Why it is equivalent: the body runs exactly when the call would have run
  that very function, with the arguments evaluated once, in the call's order
  and after the lookup; the call runs otherwise. Free names of the body are
  the same variables (same file), or globals not shadowed, constants, or
  values fixed when the library has loaded (other files).

## 3. cmath: math.abs, math.floor, math.ceil written out

`--passes2=...,cmath` (with xinline). Exact for every double; the C function
is called where the formula gives NaN (the argument is NaN or infinite for
floor and ceil). The proof is in the comment above `CMATH_TEXT`;
`tools/cmathdiff.lua` checks the formula text against the C functions on
9.1 million values (all edge cases, NaN sign included), 0 differences under
lua-5.1 and under the game-like build `lua51game` of tests/lua51/README.md.

## Results (2026-11-25, main 5dc0a55)

Bench = `/libilp bench`'s MIP. Predicted game = 11.4 s (measured in game
from source) x the model's ratio. Offline = tests/benchgame.lua on lua-5.1
(bit51), CPU 12, i1 solver seconds, median of 3 alternating rounds (spread
about 2 %). Memory = KiB after load and two full collections (lua51count).

| variant | build options | Lua calls | C calls | SELF | model ratio | predicted game | offline i1 | memory |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| source | | 47.4M | 16.0M | 8.5M | 1.000 | 11.4 s | 5.69 s | 7,343 |
| main | (default) | 33.3M | 15.8M | 4.3M | 0.908 | 10.4 s | 5.44 s | 8,069 |
| p2 | --passes2 | 32.2M | 15.8M | 3.7M | 0.893 | 10.2 s | 5.37 s | 8,824 |
| xi | --passes2=xinline,cse,fwd | 12.3M | 15.8M | 1.5M | 0.786 | 9.0 s | 5.20 s | 14,852 |
| xic | --passes2=xinline,cmath,cse,fwd | 12.3M | 9.1M | 1.5M | 0.771 | 8.8 s | 5.19 s | 15,070 |
| xic20 | xic,xmax=20 | 9.4M | 9.1M | 1.6M | 0.759 | 8.7 s | 5.26 s | 16,534 |
| xicp | xic,xprofile=tools/xprofile.txt | 12.2M | 8.9M | 1.7M | 0.769 | 8.8 s | 5.17 s | 10,325 |

real_2 under the tuned options (model): source 1.000, main ~0.90
(p2 0.903), xic 0.831, xicp 0.823; offline about 0.93 for all of them.

Proofs, every variant: traces identical to the source's on real_1,
real_2, lot_small_s1, knap_small_s1, 25fv47, bell5, real_1/2 and both
larger real models (real_3, real_4) under the tuned options, bs-1 to 200 nodes, and the bench
MIP; suite case lines identical (474 / 482 pass, the 6 TestPackage4a fail);
tests/conform.lua no errors (run in the build tree with tests/ beside it);
785 names localised; --verify under lua-5.1: 0 of 338 files differ (under
LuaJIT 3 files dump differently, as on main: LuaJIT's bytecode, not the
printer).

cmath offline (lua-5.1, ns per call): floor 13.4 called, 12.2 written out;
abs 11.6 called, 14.3 written out: offline abs is slower written out, the
game's call cost (54 ns) is what makes it pay.

addRootRedcost "slower in the build" (1.67 s against 1.35 s): the extra time
is the collector's. With the build's HighsLpRelaxation.lua swapped for the
cdscalar-free one it goes back to 1.40 s, but the hot code of
computeBasicDegenerateDuals is the same text in both and the counts are the
same; with `collectgarbage("setpause", 1000)` the build's time is 1.39 s
against the source's 1.32 s. Per-function timings with the collector at its
default settings charge collection steps to whatever allocates when one
falls due; compare functions with the pause raised.

