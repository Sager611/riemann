#!/bin/bash
# usage: bash [local file] <Module> [timeout_s]   (run from repo root)
cd $(git rev-parse --show-toplevel)
m=$1; to=${2:-1800}
LEANB=${LEAN:-lean}
OL=${RIEMANN_PATH_543231EBC8:-input-543231ebc8}; d=Riemann/Deep/Orders/Lean
mkdir -p $OL/$d
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
t0=$(date +%s)
LEAN_PATH=$OL /usr/bin/time -l $LEANB -j1 -o $OL/$d/$m.olean $d/$m.lean > ${RIEMANN_PATH_407893E3C5:-input-407893e3c5-$m} 2> ${RIEMANN_PATH_5DC3FAD8B9:-input-5dc3fad8b9-$m}
rc=$?
rss=$(rg -o '[0-9]+ +peak memory footprint' ${RIEMANN_PATH_5DC3FAD8B9:-input-5dc3fad8b9-$m} | awk '{printf "%d", $1/1048576}')
pk=$(rg -o 'memcap: peak [0-9]+ MB.*' ${RIEMANN_PATH_5DC3FAD8B9:-input-5dc3fad8b9-$m})
echo "$(date -u '+%H:%M') $m rc=$rc $(( $(date +%s) - t0 ))s footprint=${rss}MB $pk" | tee -a ${RIEMANN_PATH_58A064396F:-input-58a064396f.log}
head -c 6000 ${RIEMANN_PATH_407893E3C5:-input-407893e3c5-$m}

