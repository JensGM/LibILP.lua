#!/bin/sh
# Compares the solve traces (tests/bench/buildcheck.lua) of two library trees
# on the given models, with LuaJIT (the trace does not depend on the
# interpreter's speed). From the addon folder:
#
#   tests/bench/tracecompare.sh SRC_TREE BUILD_TREE OUT_DIR model.mps ...
#
# Prints one line per model: identical (and the trace's length) or DIFFERS.
A=$1; B=$2; OUT=$3; shift 3
mkdir -p "$OUT"
CPU=${CPU:-28}
for m in "$@"; do
  b=$(basename "$m" .mps)
  LIBILP_BUILD=$A taskset -c "$CPU" luajit -e "dofile('tests/bit51.lua')" tests/bench/buildcheck.lua "$m" > "$OUT/$b-a.txt" 2>&1
  LIBILP_BUILD=$B taskset -c "$CPU" luajit -e "dofile('tests/bit51.lua')" tests/bench/buildcheck.lua "$m" > "$OUT/$b-b.txt" 2>&1
  if cmp -s "$OUT/$b-a.txt" "$OUT/$b-b.txt"; then echo "$b identical ($(wc -l < "$OUT/$b-a.txt") lines)"; else echo "$b DIFFERS"; fi
done
