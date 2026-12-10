#!/bin/bash
# usage: bash Riemann/Deep/Gale7/Lean/audit/buildall.sh -- clean rebuild, one module at a time, each under the review
cd $(git rev-parse --show-toplevel)
rm -rf ${RIEMANN_PATH_71767894A5:-input-71767894a5}
for m in Lemma Desc Fam Defs Crit Simplex3 Simplex4 Q7 Q8 N7 N8 Main Check; do
  bash Riemann/Deep/Gale7/Lean/audit/mk.sh $m || { echo "FAILED at $m"; exit 1; }
done
echo "ALL OK"
