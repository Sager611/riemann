#!/bin/bash
# AWS: compile the certifier and run the configuration branch and bound for several r0 in parallel, then verify each.
# usage (on the box, from ~/riemann): bash Borsuk/agents/p7cert/aws_drv.sh "R0 R0 ..." NPROC
set -e
cd ~/riemann
mkdir -p Borsuk/agents/p7cert/aws/bin
gcc -O2 -o Borsuk/agents/p7cert/aws/bin/p7cert Borsuk/agents/p7cert/p7cert.c -lm
export P7CERT_BIN=Borsuk/agents/p7cert/aws/bin/p7cert
for R in $1; do
  ( OMP_NUM_THREADS=1 $PY Borsuk/agents/p7cert/p7drive.py $R Borsuk/agents/p7cert/aws/drv_$R $2 100000000 60000 0.98 > Borsuk/agents/p7cert/aws/drv_$R.out 2>&1 ;
    OMP_NUM_THREADS=1 $PY Borsuk/agents/p7cert/verify_p7.py $R Borsuk/agents/p7cert/aws/drv_$R.jsonl $2 > Borsuk/agents/p7cert/aws/verify_$R.out 2>&1 ) &
done
wait
echo ALLDONE
