#!/bin/bash
# edm6 E1c: RV_6 margins for alpha <= 4 (n = 29) and alpha <= 5 (n = 36) counting configurations.
cd ~/riemann
O=Borsuk/agents/edm6/aws/e1
export OMP_NUM_THREADS=1
for m in 0.005 0.01 0.02 0.04; do GK_OUT=$O/gk29_m$m.npy timeout 20000 $PY Borsuk/agents/edm6/code/gk.py 29 6 4 300 31 0.16666666666666666 $m > $O/gk29_m$m.json 2> $O/gk29_m$m.err & done
for m in 0.0 0.01 0.03; do GK_OUT=$O/gk36_m$m.npy timeout 20000 $PY Borsuk/agents/edm6/code/gk.py 36 6 5 40 41 0.16666666666666666 $m > $O/gk36_m$m.json 2> $O/gk36_m$m.err & done
wait
