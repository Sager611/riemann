#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_jobs5b.sh JOBFILE OUTJSONL NPAR ; JOBFILE lines: R NS SEED PART SIDE WREG RULE
JOBS=$1; OUTJ=$2; NPAR=${3:-12}
export OUTDIR=Borsuk/agents/crux/aws/out OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p $OUTDIR
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'WREG=$5 RULE=$6 timeout 3600 $PY Borsuk/agents/crux/crux_adv5.py $0 $1 $2 $3 $4 1.0 0.0001 >> '"$OUTJ"' 2>>'"$OUTJ"'.err'
echo ALLDONE
