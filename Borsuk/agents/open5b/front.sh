#!/bin/bash
# frontier sweep (local, 2 parallel chains)
cd /Users/adriansager/playground/riemann/Borsuk/agents/open5b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
run() { for d in "$@"; do bash ../../../.scratch/memcap.sh 290 1800 uv run --no-project --with numpy --with scipy python run_seed.py out/front_d$d $d 300 0.01 7 seeds/cert_al_*.json seeds/cont_h3_d*.json > out/front_d$d.log 2>&1; done; }
run 0.145 0.14 0.13 0.12 0.10 0.08 &
run 0.06 0.04 0.03 0.02 0.01 0.005 &
wait
echo SWEEPDONE > out/front.done
