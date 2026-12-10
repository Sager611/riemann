#!/bin/bash
# sunlean build: bash [local file] <Module> [dir]   (default dir Riemann/Deep/SunComplete/Lean)
# lean -j1 directly (no lake), oleans to [local file], under memcap  / 1800 s, /usr/bin/time -l.
cd $(git rev-parse --show-toplevel)
O=${RIEMANN_PATH_62F5B5517C:-input-62f5b5517c}
LP="$O:$(lake env printenv LEAN_PATH)"
LEANBIN=${LEAN:-lean}
m=$1; d=${2:-Riemann/Deep/SunComplete/Lean}
mkdir -p $O/$d
log=${RIEMANN_PATH_F84D29D94D:-input-f84d29d94d-$m}
t0=$(date +%s)
LEAN_PATH="$LP" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" /usr/bin/time -l $LEANBIN -j1 -o $O/$d/$m.olean $d/$m.lean > $log 2>&1
rc=$?
pk=$(rg -o '[0-9]+  peak memory footprint' $log | awk '{printf "%d", $1/1048576}')
mc=$(rg -o 'memcap: peak [0-9]+ MB.*' $log)
echo "$(date -u +%H:%M:%S) $m rc=$rc $(( $(date +%s) - t0 ))s footprint=${pk}MiB $mc" | tee -a ${RIEMANN_PATH_39464FAD33:-input-39464fad33.log}
awk '/^ *[0-9.]+ real /{exit} {print}' $log | rg -v '^memcap' | head -${LINES_MAX:-60}
exit $rc
