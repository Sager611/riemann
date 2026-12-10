#!/bin/bash
# dpclean build: bash [local file] <Module> [dir]   (default dir Riemann/Deep/DPCUncond/Lean)
# lean -j1 directly (no lake), oleans to [local file], under memcap  / 1800 s, /usr/bin/time -l.
cd $(git rev-parse --show-toplevel)
O=${RIEMANN_PATH_0BB51B1158:-input-0bb51b1158}
LP="$O:$(lake env printenv LEAN_PATH)"
LEANBIN=${LEAN:-lean}
m=$1; d=${2:-Riemann/Deep/DPCUncond/Lean}
mkdir -p $O/$d
log=${RIEMANN_PATH_FABAD0C8E2:-input-fabad0c8e2-$m}
t0=$(date +%s)
LEAN_PATH="$LP" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" /usr/bin/time -l $LEANBIN -j1 -o $O/$d/$m.olean $d/$m.lean > $log 2>&1
rc=$?
pk=$(rg -o '[0-9]+  peak memory footprint' $log | awk '{printf "%d", $1/1048576}')
mc=$(rg -o 'memcap: peak [0-9]+ MB.*' $log)
echo "$(date -u +%H:%M:%S) $m rc=$rc $(( $(date +%s) - t0 ))s footprint=${pk}MiB $mc" | tee -a ${RIEMANN_PATH_FFE67E708F:-input-ffe67e708f.log}
awk '/^ *[0-9.]+ real /{exit} {print}' $log | rg -v '^memcap' | head -${LINES_MAX:-80}
exit $rc

