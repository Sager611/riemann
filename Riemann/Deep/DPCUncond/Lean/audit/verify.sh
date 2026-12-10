#!/bin/bash
# dpclean final verification: every module in dependency order, one at a time, lean -j1 directly,
# memcap  / 1800 s, /usr/bin/time -l; pplean's FinSum, Model, Liminf first (imported, unmodified).
cd $(git rev-parse --show-toplevel)
out=${RIEMANN_PATH_F9234F4866:-input-f9234f4866.log}; : > $out
for m in FinSum Model Liminf; do
  LINES_MAX=5 bash ${RIEMANN_PATH_C58182B808:-input-c58182b808.sh} $m Riemann/Deep/ExplorePointProc/Lean >> $out 2>&1
done
for m in Params Gaps Tail Phi Step7 TheoremU DLam Hairpin Fine Check; do
  LINES_MAX=200 bash ${RIEMANN_PATH_C58182B808:-input-c58182b808.sh} $m >> $out 2>&1
done
cat $out

