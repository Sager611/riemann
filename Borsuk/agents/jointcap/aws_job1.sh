#!/bin/bash
# AWS job 1 (agent jointcap): per-K local capture batch, psi at r = 0.316 (barrier check), cubic-harmonic adversary search.
cd ~/riemann/Borsuk/agents/jointcap
mkdir -p aws
for spec in "sigma_0.6 0.0" "sigma_0.6 0.01" "sigma_1.0 0.0" "lenz_0.6_0.5 0.0" "lenz_0.6_0.5 0.01" "lenz_0.6_0.25 0.0" "lenz_1.0_0.5 0.0" "hub_1.0 0.0" "hub_1.0 0.01"; do
  set -- $spec
  ($PY local_capture2.py 0.3101 $1 $2 1000 > aws/lc_$1_$2.out 2>&1 &)
done
($PY psi_wide.py 0.316 150 80 > aws/psi_0.316.out 2>&1; cp psi_0.316.json aws/) &
($PY adv_cubic.py 0.3121 40 1 > aws/advcubic_3121_1.out 2>&1; cp advcubic_0.3121_1.json aws/) &
($PY adv_cubic.py 0.3121 40 2 > aws/advcubic_3121_2.out 2>&1; cp advcubic_0.3121_2.json aws/) &
wait
echo ALLDONE

