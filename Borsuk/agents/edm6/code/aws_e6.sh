#!/bin/bash
# edm6 E6 (n = 4 counting route): level-2 SOS exclusion (graph agent's reviewed pipeline sos_dual -> sos_round -> sos_verify) of the
# 7 isomorphism classes left by the KP-CEGAR at 16 points (out/kp16_classes.jsonl), d = 4.  uv provides sympy.
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e6
export OMP_NUM_THREADS=1
UVPY="$HOME/.local/bin/uv run --no-project --with numpy --with scipy --with cvxpy --with clarabel --with sympy python"
one() {
  i=$1
  $UVPY code/sos_dual.py json:out/kp16_classes.jsonl:$i 4 1e-5 CLARABEL aws/e6/c${i}.npz > aws/e6/dual_c$i.log 2>&1
  $UVPY code/sos_round.py json:out/kp16_classes.jsonl:$i 4 aws/e6/c${i}.npz aws/e6/c${i}_C.json 0.9 aws/e6/cert_c$i.json > aws/e6/round_c$i.log 2>&1
  $UVPY code/sos_verify.py aws/e6/cert_c$i.json > aws/e6/verify_c$i.log 2>&1
}
for i in 0 1 2 3 4 5 6; do one $i & done
wait
