#!/bin/bash
# AWS job 5 (agent jointcap): X_star certificate witness search (cert_box.py), coarse (s, ell) boxes, r = 0.315 then 0.3155; 12 processes.
cd ~/riemann/Borsuk/agents/jointcap
mkdir -p aws/kstar
for cfg in "63 200 0.315" "631 2000 0.3155"; do
  set -- $cfg
  for p in $(seq 0 11); do
    ($PY cert_box.py $1 $2 plan_$3_coarse.json $p 12 24 16 aws/kstar/cbox_$3_coarse_p$p.json > aws/kstar/cbox_$3_coarse_p$p.out 2>&1 &)
  done
  sleep 10
  while pgrep -f "cert_box.py $1 $2" > /dev/null; do sleep 20; done
done
echo ALLDONE

