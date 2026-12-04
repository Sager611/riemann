#!/bin/bash
# AWS job 4 (agent jointcap): psi grids at r = 0.313, 0.314, 0.315 (K_star crossing of Theorem L*'s charge = 1).
cd ~/riemann/Borsuk/agents/jointcap
mkdir -p aws
for r in 0.313 0.314 0.315; do
  ($PY psi_wide.py $r 150 80 > aws/psi_$r.out 2>&1; cp psi_$r.json aws/) &
done
wait
echo ALLDONE

