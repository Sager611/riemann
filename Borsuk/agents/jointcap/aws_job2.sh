#!/bin/bash
# AWS job 2 (agent jointcap): psi slices for the translated-ball barrier X_c; 12 processes.
cd ~/riemann/Borsuk/agents/jointcap
mkdir -p aws
for r in 0.313 0.314 0.315; do
  for ell in 0.11 0.13 0.15 0.17; do
    ($PY psi_slice.py "$r" "$ell" 150 > "aws/slice_$r"_"$ell.out" 2>&1 &)
  done
done
sleep 5
while pgrep -f psi_slice.py > /dev/null; do sleep 20; done
echo ALLDONE

