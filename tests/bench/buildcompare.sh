#!/bin/sh
# Times the solve of each model under each library tree, the trees in
# alternation (A B C ... A B C ...) on one CPU, so that load and clock changes
# hit them alike. From the addon folder:
#
#   CPU=8 REPS=2 tests/bench/buildcompare.sh "model1.mps model2.mps" "label=tree label=tree ..."
#
# A tree is a directory holding LibILP.lua, LibILP.toc and src/ (the source
# itself, or an output of tools/build.lua). One line per run on stdout:
#   model label solve_seconds load_seconds KiB_after_load status iterations nodes loadavg temp
LUA=${LUA:-lua-5.1}
CPU=${CPU:-8}
REPS=${REPS:-2}
LIMIT=${LIMIT:-}
for rep in $(seq 1 "$REPS"); do
  for model in $1; do
    for pair in $2; do
      label=${pair%%=*}
      tree=${pair#*=}
      out=$(LIBILP_BUILD=$tree taskset -c "$CPU" "$LUA" -e "dofile('tests/bit51.lua')" tests/profile.lua "$model" $LIMIT --mode phases 2>&1)
      solve=$(echo "$out" | sed -n 's/^solve: \([0-9.]*\) s CPU.*model status \(.*\)$/\1 \2/p' | tr ' ' '_')
      load=$(echo "$out" | sed -n 's/^library load: \([0-9.]*\) s CPU, \([0-9]*\) KiB.*/\1 \2/p')
      work=$(echo "$out" | sed -n 's/^objective \(.*\), MIP nodes \(.*\), simplex iterations \([^,]*\),.*/\3 \2 \1/p')
      la=$(cut -d' ' -f1 /proc/loadavg)
      temp=$(cat /sys/class/thermal/thermal_zone6/temp 2>/dev/null)
      echo "$(basename "$model") $label $solve $load $work load=$la temp=$temp $(date +%H:%M:%S)"
    done
  done
done
