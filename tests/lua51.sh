#!/bin/sh
# Runs the ported tests under real Lua 5.1 (PUC-Rio, the game's language
# version), with tests/bit51.lua standing in for the game's `bit` library.
# One process per tests/ported/Test*.lua, JOBS of them at a time, then one
# summary. From anywhere:
#
#   tests/lua51.sh                 every test file
#   tests/lua51.sh TestPresolve    only the files whose name contains that text
#
# Environment: LUA (default lua-5.1), JOBS (default 16), TIMEOUT per file in
# seconds (default 7200), OUT (folder for one output file per test file;
# default a new folder under /tmp). With NANCMP=1 each process also gets
# NANCMP_LOG=$OUT/<file>.nan (for a Lua built to log NaN comparisons).
cd "$(dirname "$0")/.." || exit 2
LUA=${LUA:-lua-5.1}
JOBS=${JOBS:-16}
TIMEOUT=${TIMEOUT:-7200}
OUT=${OUT:-$(mktemp -d "${TMPDIR:-/tmp}/lua51.XXXXXX")}
mkdir -p "$OUT"
export LUA TIMEOUT OUT NANCMP
start=$(date +%s)

ls -S -r tests/ported/Test*${1:-}*.lua | xargs -P "$JOBS" -I{} sh -c '
    name=$(basename "{}" .lua)
    [ "$NANCMP" = 1 ] && export NANCMP_LOG="$OUT/$name.nan"
    t0=$(date +%s)
    # (the whole library is loaded first, as it is by the files before it in
    # one run of tests/ported.lua: some files test for H.Highs and skip without it)
    timeout "$TIMEOUT" "$LUA" -e "dofile(\"tests/bit51.lua\"); dofile(\"tests/load.lua\")()" tests/ported.lua "$name.lua" > "$OUT/$name.txt" 2>&1
    code=$?
    echo "exit $code, $(( $(date +%s) - t0 )) s" >> "$OUT/$name.txt"
'

# One line per file that did not end cleanly, then the totals.
for file in "$OUT"/Test*.txt; do
    name=$(basename "$file" .txt)
    last=$(tail -n 1 "$file")
    case "$last" in "exit 0,"*) ;; *) echo "$name: $last";; esac
    grep "^FAIL" "$file" | sed "s/^/    /"
done
cat "$OUT"/Test*.txt | awk '
    /^HiGHS.s cases:/ { gsub(/[,.]/, ""); hp += $3; hf += $5; hs += $7; op += $12; of += $14; os += $16 }
    END { printf "HiGHS'"'"'s cases: %d passed, %d failed, %d skipped. The port'"'"'s own: %d passed, %d failed, %d skipped.\n", hp, hf, hs, op, of, os }'
echo "Output in $OUT; $(( $(date +%s) - start )) s"
