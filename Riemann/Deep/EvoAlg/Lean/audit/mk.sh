#!/bin/bash
# usage: bash [local file] Module -- compile Riemann/Deep/EvoAlg/Lean/Module.lean with lean -j1 directly
# (LEAN_PATH = own olean dir + lake's LEAN_PATH, saved in leanpath.txt), under memcap ; olean to [local file]
cd $(git rev-parse --show-toplevel)
O=$${RIEMANN_PATH_8E5E5DE9FE:-input-8e5e5de9fe}
mkdir -p $O/Riemann/Deep/EvoAlg/Lean
m=$1
LOG=${RIEMANN_PATH_78D5AA38A1:-input-78d5aa38a1-$m}
LP=$(lake env printenv LEAN_PATH)
LEANBIN=${LEAN:-lean}
t0=$(date +%s)
LEAN_PATH="$O:$LP" $LEANBIN -j1 -o $O/Riemann/Deep/EvoAlg/Lean/$m.olean Riemann/Deep/EvoAlg/Lean/$m.lean > $LOG 2>&1
rc=$?
echo "rc=$rc" >> $LOG
echo "$(date -u +%H:%M) $m rc=$rc $(( $(date +%s) - t0 ))s $(rg 'memcap:' $LOG)" >> ${RIEMANN_PATH_AF54175F18:-input-af54175f18.log}
head -100 $LOG
echo "mk $m rc=$rc $(( $(date +%s) - t0 ))s"
exit $rc
