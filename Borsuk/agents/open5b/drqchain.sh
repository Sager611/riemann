#!/bin/bash
# DRq continuation chain for FS_al (local)
cd $(git rev-parse --show-toplevel)/Borsuk/agents/open5b
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
prev=out/drqtest_best.json
for r in 0.371 0.3715 0.372 0.3725 0.373 0.3735 0.374 0.3742 0.3744 0.37449; do
  python run_drq.py $r out/drq_$r 30 0.01 3 $prev out/front_d0.03_best.json out/front_d0.04_best.json out/front_d0.06_best.json out/symE3.json > out/drq_$r.log 2>&1
  if [ -f out/drq_${r}_best.json ]; then prev=out/drq_${r}_best.json; fi
done
echo DONE > out/drq.done
