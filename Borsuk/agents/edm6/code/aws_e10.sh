#!/bin/bash
# edm6 E10 (n = 6): CEGAR over 7-colourings + Lambda' + KP + Schur for 8-chromatic diameter graphs with alpha <= 3 on
# N = 13..16 points in R^6 (N <= 12 UNSAT locally). Decision: measure growth; all UNSAT up to N0 => alpha <= 3 counterexamples
# in R^6 have > N0 points. With logs + CNF for certification.
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e10
export OMP_NUM_THREADS=1
UVPY="$HOME/.local/bin/uv run --no-project --with python-sat python"
for N in 13 14 15 16; do $UVPY code/kd_col_cegar.py 6 $N 500000000 aws/e10/col6_$N.jsonl --log aws/e10/col6_$N.log.jsonl --cnf aws/e10/col6_$N.cnf > aws/e10/col6_$N.out 2>&1 & done
wait
