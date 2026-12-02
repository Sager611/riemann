#!/bin/bash
# AWS: verify finished runs with the current certifier.  usage: bash Borsuk/agents/p7cert/aws_verify.sh "R0 R0 ..." NPROC
set -e
cd ~/riemann
mkdir -p Borsuk/agents/p7cert/aws/bin
gcc -O2 -o Borsuk/agents/p7cert/aws/bin/p7cert Borsuk/agents/p7cert/p7cert.c -lm
export P7CERT_BIN=Borsuk/agents/p7cert/aws/bin/p7cert
for R in $1; do
  OMP_NUM_THREADS=1 $PY Borsuk/agents/p7cert/verify_p7.py $R Borsuk/agents/p7cert/aws/drv_$R.jsonl $2 > Borsuk/agents/p7cert/aws/verify_$R.out 2>&1 &
done
wait
echo ALLDONE
