#!/bin/bash
# AWS: compile the certifier and run the configuration branch and bound for several r0 in parallel.
# usage (on the box, from ~/riemann): bash Borsuk/agents/p7cert/aws_drv.sh "0.388 0.386 0.385 0.384" NPROC
set -e
cd ~/riemann
gcc -O2 -o Borsuk/agents/p7cert/p7cert Borsuk/agents/p7cert/p7cert.c -lm
mkdir -p Borsuk/agents/p7cert/aws
for R in $1; do
  OMP_NUM_THREADS=1 $PY Borsuk/agents/p7cert/p7drive.py $R Borsuk/agents/p7cert/aws/drv_$R $2 100000000 60000 0.98 > Borsuk/agents/p7cert/aws/drv_$R.out 2>&1 &
done
wait
echo ALLDONE
