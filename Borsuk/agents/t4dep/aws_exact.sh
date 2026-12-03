#!/bin/bash
# aws_exact.sh (agent t4dep): regenerate t4pd certificates (kept in ~/t4d/certs for the Lean data) and run the exact re-check
# in the Lean semantics (exact_check2.py) for the band cones (12 workers).
# Usage (on the AWS box from ~/riemann): bash Borsuk/agents/t4dep/aws_exact.sh BANDTAG R1 'c04 c05 ...'
TAG=$1; R1=$2; CONES=$3
mkdir -p $HOME/t4d/certs
gcc -O2 -o $HOME/t4d/t4pd Borsuk/agents/t4dep/t4pd.c -lm
$PY -c 'import gmpy2' 2>/dev/null || $HOME/venv/bin/pip install -q gmpy2 2>&1 | tail -1
D=Borsuk/agents/t4dep/aws/$TAG
work() { for b in "$@"; do
  c=$HOME/t4d/certs/${TAG}_$b.cert
  T4PD_R1=$R1 T4PD_CERT=$c $HOME/t4d/t4pd $D/$b.in > $D/recert2_$b.out 2>&1
  $PY Borsuk/agents/t4dep/exact_check2.py $D/$b.in $c $R1 > $D/exact2_$b.log 2>&1
done; }
set -- $CONES; i=0; declare -a L
for b in "$@"; do L[$((i % 12))]="${L[$((i % 12))]} $b"; i=$((i + 1)); done
for w in 0 1 2 3 4 5 6 7 8 9 10 11; do [ -n "${L[$w]}" ] && work ${L[$w]} & done
wait
echo ALLDONE
