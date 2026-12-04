#!/bin/bash
# edm6 E9 (n = 4): CEGAR over 5-colourings + Lambda' + KP + Schur for 6-chromatic diameter graphs with alpha <= 3 on N = 13, 14, 15
# points in R^4, with clause log, final CNF, independent lemma check, kissat DRAT and drat-trim.
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e9
export OMP_NUM_THREADS=1
T=~/riemann/Borsuk/.scratch/tools
UVPY="$HOME/.local/bin/uv run --no-project --with python-sat python"
one() {
  N=$1
  $UVPY code/kd_col_cegar.py 4 $N 50000000 aws/e9/col4_$N.jsonl --log aws/e9/col4_$N.log.jsonl --cnf aws/e9/col4_$N.cnf > aws/e9/col4_$N.out 2>&1
  $UVPY code/kd_col_check.py 4 $N aws/e9/col4_$N.log.jsonl aws/e9/col4_$N.cnf > aws/e9/check_$N.out 2>&1
  $T/kissat/build/kissat -q --no-binary aws/e9/col4_$N.cnf aws/e9/col4_$N.drat > aws/e9/kissat_$N.out 2>&1
  $T/drat-trim/drat-trim aws/e9/col4_$N.cnf aws/e9/col4_$N.drat -t 80000 > aws/e9/drat_$N.out 2>&1
  gzip -f aws/e9/col4_$N.log.jsonl
}
for N in 13 14 15; do one $N & done
wait
