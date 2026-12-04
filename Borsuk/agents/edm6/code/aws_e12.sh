#!/bin/bash
# edm6 E12 (n = 6): counting route with a K6 present: lazy CEGAR d = 6, N = 22, K6 fixed on {0..5} (KP, Schur, Lambda').
# Decision: UNSAT with few survivors => counting candidates in R^6 are K6-free (omega <= 5).
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e12
export OMP_NUM_THREADS=1
UVPY="$HOME/.local/bin/uv run --no-project --with python-sat python"
$UVPY code/kd_cegar.py 6 22 5000000 aws/e12/k6_surv.jsonl --fixclique 6 --log aws/e12/k6.log.jsonl --cnf aws/e12/k6.cnf > aws/e12/k6.out 2>&1
