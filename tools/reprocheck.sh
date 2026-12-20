#!/bin/sh
# Checks that tools/build.lua is reproducible: the same source gives the same
# bytes on every run, under LuaJIT and under Lua 5.1. Builds twice with each
# interpreter and compares the four outputs file by file. From the addon
# folder:
#
#   tools/reprocheck.sh                      the build `make` makes (target/)
#   tools/reprocheck.sh --passes2=xinline,cmath,cse,fwd,xmax=20
#   tools/reprocheck.sh ""                   the default passes only
#
# The arguments are tools/build.lua's (default: those of the Makefile, the
# passes2 of PASSES2 below). Environment: LUAJIT (default luajit), LUA51
# (default lua-5.1), OUT (folder for the four builds; default a new one under
# /tmp). Prints one line and exits 0 when all four are identical; otherwise
# lists the files that differ and exits 1.
cd "$(dirname "$0")/.." || exit 2
LUAJIT=${LUAJIT:-luajit}
LUA51=${LUA51:-lua-5.1}
PASSES2=${PASSES2:-xinline,cmath,cse,fwd,xprofile=tools/xprofile.txt}
if [ $# -eq 0 ]; then set -- "--passes2=$PASSES2"; fi
OUT=${OUT:-$(mktemp -d "${TMPDIR:-/tmp}/reprocheck.XXXXXX")}
mkdir -p "$OUT"
for run in jit1 jit2 lua1 lua2; do
    case $run in jit*) lua=$LUAJIT;; *) lua=$LUA51;; esac
    rm -rf "$OUT/$run"
    # (an empty argument stands for no options)
    if [ -z "$*" ]; then
        "$lua" tools/build.lua --out "$OUT/$run" > "$OUT/$run.log" 2>&1
    else
        "$lua" tools/build.lua --out "$OUT/$run" "$@" > "$OUT/$run.log" 2>&1
    fi || { echo "reprocheck: the build with $lua failed, see $OUT/$run.log"; exit 2; }
done
bad=0
for run in jit2 lua1 lua2; do
    if ! diff -rq "$OUT/jit1" "$OUT/$run" > "$OUT/$run.diff"; then
        echo "reprocheck: $run differs from jit1 in $(wc -l < "$OUT/$run.diff") files (list in $OUT/$run.diff)"
        bad=1
    fi
done
if [ $bad = 0 ]; then
    echo "reprocheck: four builds identical ($(find "$OUT/jit1" -type f | wc -l) files; $LUAJIT twice, $LUA51 twice; args: $*)"
fi
exit $bad
