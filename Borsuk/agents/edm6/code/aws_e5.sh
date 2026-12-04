#!/bin/bash
# edm6 E5 (transfer to n = 4): counting route in R^4 — CEGAR SAT for 16-point K5-free alpha<=3 sets with a K4, graph agent's
# k4_sat3 model + Kupavskii–Polyanskii (two K4 share >= 2 vertices) + Schur (#K4 <= N). Controls N = 14, 15.
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e5
export OMP_NUM_THREADS=1
/usr/bin/time -v $PY code/k4_sat3kp.py 16 3000000 aws/e5/kp16_surv.jsonl > aws/e5/kp16.out 2> aws/e5/kp16.time &
/usr/bin/time -v $PY code/k4_sat3kp.py 15 3000000 aws/e5/kp15_surv.jsonl > aws/e5/kp15.out 2> aws/e5/kp15.time &
wait
