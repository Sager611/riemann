#!/bin/bash
# edm6 E3: realisation + RV_6 numerics on the 881 Lambda'-surviving alpha = 4 circulant classes (N = 29..42) in R^6.
cd ~/riemann
O=Borsuk/agents/edm6/aws/e3
mkdir -p $O
export OMP_NUM_THREADS=1
for p in 0 1 2 3 4 5 6 7; do timeout 30000 $PY Borsuk/agents/edm6/code/circ_num_batch.py Borsuk/agents/edm6/out/circ/surv_29_56.jsonl 6 30 10 7 $p 8 $O/num_$p.jsonl > $O/num_$p.log 2>&1 & done
wait
