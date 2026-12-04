#!/bin/bash
# edm6 E6b: exact rounding + independent verification of the 7 level-2 certificates (kappa_cert ~ 0.4 x numerical kappa).
cd ~/riemann/Borsuk/agents/edm6
export OMP_NUM_THREADS=1
UVPY="$HOME/.local/bin/uv run --no-project --with numpy --with scipy --with cvxpy --with clarabel --with sympy python"
one() {
  i=$1; k=$2
  $UVPY code/sos_round.py json:out/kp16_classes.jsonl:$i 4 aws/e6/c${i}.npz aws/e6/c${i}_C.json $k aws/e6/cert_c$i.json > aws/e6/round_c$i.log 2>&1
  $UVPY code/sos_verify.py aws/e6/cert_c$i.json > aws/e6/verify_c$i.log 2>&1
}
one 0 0.0013 &
one 1 0.0015 &
one 2 0.0011 &
one 3 0.0014 &
one 4 0.001 &
one 5 0.001 &
one 6 0.0014 &
wait
