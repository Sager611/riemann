#!/bin/bash
# edm6 E7 (n = 4 counting route): DRAT certificate that the KP-CEGAR base formula at N = 16 has no models besides the 283
# survivors (base CNF + 283 blocking clauses UNSAT): kissat (DRAT proof) -> drat-trim.  (CNF already dumped by the first run.)
cd ~/riemann/Borsuk/agents/edm6
export OMP_NUM_THREADS=1
T=~/riemann/Borsuk/.scratch/tools
ls -la aws/e7/kp16_final.cnf || $PY code/k4_sat3kp.py 16 1 /dev/null --dump aws/e5/kp16_surv.jsonl aws/e7/kp16_final.cnf > aws/e7/dump.log 2>&1
/usr/bin/time -v $T/kissat/build/kissat --no-binary aws/e7/kp16_final.cnf aws/e7/kp16_final.drat > aws/e7/kissat.log 2>&1
/usr/bin/time -v $T/drat-trim/drat-trim aws/e7/kp16_final.cnf aws/e7/kp16_final.drat -t 80000 > aws/e7/drat.log 2>&1
ls -la aws/e7 >> aws/e7/drat.log
