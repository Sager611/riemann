#!/bin/bash
# usage: [local file] Module  -- compile Riemann/Deep/OddRobin/Lean/Module.lean with lean directly (no lake process),
# LEAN_PATH = private olean dir + lake's LEAN_PATH (saved once in leanpath.txt); under the  review; peaks to peaks.log
cd $(git rev-parse --show-toplevel)
m=$1
O=${RIEMANN_PATH_23C640FC7E:-input-23c640fc7e}
mkdir -p $O/Riemann/Deep/OddRobin/Lean
LP="$O:$(lake env printenv LEAN_PATH)"
LEANBIN=${LEAN:-lean}
t0=$(date +%s)
LEAN_PATH="$LP" $LEANBIN -j1 -o $O/Riemann/Deep/OddRobin/Lean/$m.olean Riemann/Deep/OddRobin/Lean/$m.lean > ${RIEMANN_PATH_1B0E132BA8:-input-1b0e132ba8-$m} 2>&1
rc=$?
echo "$(date -u +%H:%M) $m rc=$rc $(( $(date +%s) - t0 ))s $(rg 'memcap:' ${RIEMANN_PATH_1B0E132BA8:-input-1b0e132ba8-$m})" >> ${RIEMANN_PATH_5586D9F0C4:-input-5586d9f0c4.log}
cat ${RIEMANN_PATH_1B0E132BA8:-input-1b0e132ba8-$m} | head -60
echo "mk $m rc=$rc $(( $(date +%s) - t0 ))s"
exit $rc

