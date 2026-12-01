#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_beta.sh JOBFILE OUTJSONL NPAR ; JOBFILE lines: R A12 A23 FRAME NRAY NSUP SEED THRS TAG
JOBS=$1; OUTJ=$2; NPAR=${3:-12}
mkdir -p Borsuk/agents/crux/aws/beta
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'timeout 14400 $PY Borsuk/agents/crux/crux_beta2.py $0 $1 $2 $3 $4 $5 $6 $7 Borsuk/agents/crux/aws/beta/$8 >> '"$OUTJ"' 2>>'"$OUTJ"'.err'
echo ALLDONE
