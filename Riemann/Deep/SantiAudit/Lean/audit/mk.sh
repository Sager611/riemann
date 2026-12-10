#!/bin/bash
# e1lean build: bash [local file] <Module>   (dir Riemann/Deep/SantiAudit/Lean)
# lean -j1 directly (no lake build), oleans to [local file], memcap  / 1800 s, /usr/bin/time -l.
cd $(git rev-parse --show-toplevel)
O=${RIEMANN_PATH_1947E5F62E:-input-1947e5f62e}
LP="$O:$(lake env printenv LEAN_PATH)"
LEANBIN=${LEAN:-lean}
m=$1; d=Riemann/Deep/SantiAudit/Lean
mkdir -p $O/$d
log=${RIEMANN_PATH_BB3DD91027:-input-bb3dd91027-$m}
t0=$(date +%s)
LEAN_PATH="$LP" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" /usr/bin/time -l $LEANBIN -j1 -o $O/$d/$m.olean $d/$m.lean > $log 2>&1
rc=$?
pk=$(rg -o '[0-9]+  peak memory footprint' $log | awk '{printf "%d", $1/1048576}')
mc=$(rg -o 'memcap: peak [0-9]+ MB.*' $log)
echo "$(date -u +%H:%M:%S) $m rc=$rc $(( $(date +%s) - t0 ))s footprint=${pk}MiB $mc" | tee -a ${RIEMANN_PATH_DFE5EDA752:-input-dfe5eda752.log}
awk '/^ *[0-9.]+ real /{exit} {print}' $log | rg -v '^memcap' | head -${LINES_MAX:-40} | cut -c1-220
exit $rc
