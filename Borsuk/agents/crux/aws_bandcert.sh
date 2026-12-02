#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_bandcert.sh NPY T TNUM TDEN TAG -- rationalise (scale 1-1e-4, grid 1e-6) and certify the band graph
export OMP_NUM_THREADS=1; W=Borsuk/agents/crux/aws/band/w_$5; mkdir -p $W; L=Borsuk/agents/crux/aws/band/cert_$5.log
$PY Borsuk/agents/crux/crux_rationalize.py $1 $W/points.txt 1e-4 1000000 $2 > $L 2>&1
CRUX_TOOLS=$HOME/riemann/Borsuk/.scratch/tools timeout 80000 $PY Borsuk/agents/crux/crux_cert.py $W/points.txt $3 $4 $W --band >> $L 2>&1
ls -la $W >> $L; echo ALLDONE >> $L
