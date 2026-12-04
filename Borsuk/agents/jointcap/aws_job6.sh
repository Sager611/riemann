#!/bin/bash
# AWS job 6 (agent jointcap): stop the superseded r = 0.3155 search (r = 0.315 certified), run r = 0.3145 coarse boxes; 12 processes.
cd ~/riemann/Borsuk/agents/jointcap
pkill -f "aws_job5.sh" ; pkill -f "cert_box.py 631 2000" ; sleep 2
mkdir -p aws/kstar
for p in $(seq 0 11); do
  ($PY cert_box.py 629 2000 plan_0.3145_coarse.json $p 12 24 16 aws/kstar/cbox_0.3145_coarse_p$p.json > aws/kstar/cbox_0.3145_coarse_p$p.out 2>&1 &)
done
sleep 10
while pgrep -f "cert_box.py 629 2000" > /dev/null; do sleep 20; done
echo ALLDONE

