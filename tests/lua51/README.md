# Test interpreters for the game's Lua

The game runs a plain Lua 5.1 whose comparisons do not treat a NaN as
IEEE 754 says: every `<`, `<=` and `==` with a NaN operand is true there
(measured in the client on 2026-11-24; `~=` is false). LuaJIT and standard
Lua give false. Two builds of the official Lua 5.1.5 make that testable here.
Both come from `nan-compare.patch`, a diff against the official source
(`lvm.c` and `lmathlib.c`).

| Build | Made with | What it does |
|---|---|---|
| `lua51nan` | the patch | Standard comparisons. Every comparison with a NaN operand is logged, with the Lua source line, to the file named by `NANCMP_LOG`. |
| `lua51game` | the patch and `-DNANGAME` | Compares as the game does: any VM comparison with a NaN operand is true, the numeric `for` loop's limit test included. |

## Building

```
curl -LO https://www.lua.org/ftp/lua-5.1.5.tar.gz
tar xzf lua-5.1.5.tar.gz && cd lua-5.1.5
patch -p2 < ../nan-compare.patch        # the paths in the patch start with <dir>/lua-5.1.5/
cd src
FILES="lapi.c lcode.c ldebug.c ldo.c ldump.c lfunc.c lgc.c llex.c lmem.c lobject.c lopcodes.c lparser.c lstate.c lstring.c ltable.c ltm.c lundump.c lvm.c lzio.c lauxlib.c lbaselib.c ldblib.c liolib.c lmathlib.c loslib.c ltablib.c lstrlib.c loadlib.c linit.c lua.c"
gcc -O2 -DLUA_USE_POSIX -o ../../lua51nan $FILES -lm
gcc -O2 -DLUA_USE_POSIX -DNANGAME -o ../../lua51game $FILES -lm
```

If `patch` does not find the files, adjust `-p`: the diff was taken between
two directories each holding `lua-5.1.5/src/` or `build/src/`.

## Running the tests on them

Standard Lua 5.1 has no `bit` library; `tests/bit51.lua` is one that behaves
as the game's does (unsigned results, except `arshift`). `tests/lua51.sh`
runs the whole suite on `/usr/bin/lua-5.1` with it, in parallel. To use one
of the builds above instead, run a test file directly:

```
NANCMP_LOG=/tmp/nan.log ./lua51nan -e "dofile('tests/bit51.lua')" tests/ported.lua TestPresolve
./lua51game -e "dofile('tests/bit51.lua')" tests/ported.lua TestMipSolver
```

A line in the log under `src/` is a place where the port compares a NaN: in
the game that comparison gives the opposite answer to HiGHS's. Every NaN test
in the port goes through `H.isnan` (`src/util/HighsVec.lua`), whose own
comparison is the only one expected in the log.
