#!/bin/bash
# edm6 E8: lazy CEGAR counting route (alpha <= 3) — d = 4, N = 16 (validation: expect UNSAT, survivors = the 283 of E5 up to the
# extra screens), d = 5, N = 19 (n = 5 counting route), d = 6, N = 22 (n = 6 counting route; exploratory).
cd ~/riemann/Borsuk/agents/edm6
mkdir -p aws/e8
export OMP_NUM_THREADS=1
UVPY="$HOME/.local/bin/uv run --no-project --with python-sat python"
$UVPY code/kd_cegar.py 4 16 5000000 aws/e8/d4n16_surv.jsonl > aws/e8/d4n16.out 2>&1 &
$UVPY code/kd_cegar.py 5 19 5000000 aws/e8/d5n19_surv.jsonl > aws/e8/d5n19.out 2>&1 &
$UVPY code/kd_cegar.py 6 22 5000000 aws/e8/d6n22_surv.jsonl > aws/e8/d6n22.out 2>&1 &
wait
