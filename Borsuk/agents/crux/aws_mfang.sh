#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_mfang.sh JOBFILE OUTJSONL NPAR ; JOBFILE lines: M NS SEED  (greedy adversary)
JOBS=$1; OUTJ=$2; NPAR=${3:-12}
export OUTDIR=Borsuk/agents/crux/aws/out OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GREEDY=1
mkdir -p $OUTDIR
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'timeout 21600 $PY Borsuk/agents/crux/crux_mfan.py "$@" 2>&1 | tail -1 >> '"$OUTJ" _
echo ALLDONE
