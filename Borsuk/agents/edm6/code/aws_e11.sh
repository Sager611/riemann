#!/bin/bash
# edm6 E11 (n = 4, Theorem C4 certificate, lazy encoding): kd_cegar d = 4, N = 16 with clause log + final CNF; independent
# lemma check (kd_col_check.py); kissat DRAT + drat-trim; survivors must equal the 283 of E5 (checked separately).
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e11
export OMP_NUM_THREADS=1
T=~/riemann/Borsuk/.scratch/tools
UVPY="$HOME/.local/bin/uv run --no-project --with python-sat python"
$UVPY code/kd_cegar.py 4 16 5000000 aws/e11/c4_16_surv.jsonl --log aws/e11/c4_16.log.jsonl --cnf aws/e11/c4_16.cnf > aws/e11/c4_16.out 2>&1
$UVPY code/kd_col_check.py 4 16 aws/e11/c4_16.log.jsonl aws/e11/c4_16.cnf > aws/e11/check.out 2>&1
$T/kissat/build/kissat -q --no-binary aws/e11/c4_16.cnf aws/e11/c4_16.drat > aws/e11/kissat.out 2>&1; echo "rc=$?" >> aws/e11/kissat.out
$T/drat-trim/drat-trim aws/e11/c4_16.cnf aws/e11/c4_16.drat -t 80000 > aws/e11/drat.out 2>&1
gzip -f aws/e11/c4_16.log.jsonl
