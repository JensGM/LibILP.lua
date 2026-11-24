# LibILP

A solver for linear, mixed-integer and quadratic programming for World of
Warcraft addons: a port to Lua of [HiGHS](https://highs.dev), the open-source
solver by the HiGHS team at the University of Edinburgh and its contributors
([github.com/ERGO-Code/HiGHS](https://github.com/ERGO-Code/HiGHS)).

Addons use it through HiGHS's own interface, the `Highs` class, in Lua form,
with a run that is spread over frames so the game stays responsive.

## Credit and licence

The algorithms, the structure of the code and the tests are HiGHS's. HiGHS is
distributed under the MIT licence, and so is this port; see `LICENSE`, which
carries HiGHS's copyright notice. LibILP is not an official HiGHS release and
is not endorsed by its authors. If you use it in work you publish, cite
HiGHS: Q. Huangfu and J. A. J. Hall, *Parallelizing the dual revised simplex
method*, Mathematical Programming Computation 10 (1), 119-142, 2018.

## How it is built

The port follows HiGHS 1.16.0 file by file and line by line, and is done
test-first against HiGHS's own test suite: every `check/Test*.cpp` is ported
to `tests/ported/`, and the code is written to pass it. `PORTING.md` is the
guide: the rules every ported file follows, how a C++ call reads in Lua, the
work packages and how far each has got.

| Folder | Holds |
|---|---|
| `src/` | The port, mirroring the HiGHS source tree (`src/util/HFactor.lua` is `highs/util/HFactor.cpp`). |
| `tests/ported/` | HiGHS's tests, case by case, under the same names. |
| `tests/instances/` | HiGHS's test problems. |
| `reference/HiGHS/` | The HiGHS source the port is made from (not committed; clone HiGHS 1.16.0 there). |

## Tests

```
luajit tests/ported.lua              # all of HiGHS's ported tests
luajit tests/ported.lua TestFactor   # the files, cases or tags containing that text
```

The last line counts the cases that pass, fail and are skipped. A skipped
case is either pending (it waits for a part that is not ported yet) or not
applicable (it tests a binding that does not exist in Lua: the C and Fortran
interfaces, native libraries, OS threads).
