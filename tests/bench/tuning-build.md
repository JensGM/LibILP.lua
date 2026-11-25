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

## Results

See the report of the build agent (variants, proofs, times); the table is
repeated here once final.
