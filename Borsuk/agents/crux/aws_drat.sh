#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_drat.sh  -- exact barrier certificate for the crux body at threshold 0.9899 with DRAT
export OMP_NUM_THREADS=1
D=Borsuk/agents/crux/aws/core; mkdir -p $D/w2
CRUX_TOOLS=$HOME/riemann/Borsuk/.scratch/tools timeout 86000 $PY Borsuk/agents/crux/crux_cert.py $D/s1_099.txt 9899 10000 $D/w2 > $D/cert_s1_drat.log 2>&1
ls -la $D/w2 >> $D/cert_s1_drat.log; echo ALLDONE >> $D/cert_s1_drat.log
