#!/bin/bash
# usage: bash [local file] <file.lean> [olean-out]   (run from repo root)
f=$1; o=$2; name=$(basename $f .lean)
LP=${RIEMANN_PATH_ACD72F4713:-input-acd72f4713}:$(lake env printenv LEAN_PATH)
args="-j1"; [ -n "$o" ] && { mkdir -p $(dirname $o); args="$args -o $o"; }
t0=$(date +%s)
LEAN_PATH=$LP OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" /usr/bin/time -l ${LEAN:-lean} $args $f > ${RIEMANN_PATH_8862B92BAC:-input-8862b92bac-$name} 2> ${RIEMANN_PATH_936B23D615:-input-936b23d615-$name}
rc=$?
fp=$(rg -o '([0-9]+)  peak memory footprint' -r '$1' ${RIEMANN_PATH_936B23D615:-input-936b23d615-$name} | head -1)
pk=$(rg -o 'memcap: .*' ${RIEMANN_PATH_936B23D615:-input-936b23d615-$name})
echo "$(date -u +%H:%M:%S) $name rc=$rc $(( $(date +%s) - t0 ))s footprint=$(( ${fp:-0} / 1048576 ))MiB $pk" | tee -a ${RIEMANN_PATH_BAF1B9A1DB:-input-baf1b9a1db.log}
head -c 3000 ${RIEMANN_PATH_8862B92BAC:-input-8862b92bac-$name}

