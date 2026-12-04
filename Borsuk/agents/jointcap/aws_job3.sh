#!/bin/bash
# AWS job 3 (agent jointcap): certified inner rows for the translated-ball barrier (cert_barrier.py), r = 0.316 and 0.317, |c| = 0.12.
cd ~/riemann/Borsuk/agents/jointcap
mkdir -p aws/cert
for cfg in "79 250 r316" "317 1000 r317"; do
  set -- $cfg
  for k in $(seq 0 19); do echo "$1 $2 $3 $k"; done
done | xargs -P 12 -n 4 sh -c '$PY cert_barrier.py $0 $1 3 25 20 24 16 aws/cert/cb_$2_l12_row$3.json $3 > aws/cert/cb_$2_l12_row$3.out 2>&1'
echo ALLDONE

