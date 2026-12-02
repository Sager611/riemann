#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_powopt.sh JOBFILE OUTJSONL NPAR ; JOBFILE lines: INSTANCE NS SEED
JOBS=$1; OUTJ=$2; NPAR=${3:-12}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'timeout 10800 $PY Borsuk/agents/crux/crux_powopt.py $0 $1 $2 >> '"$OUTJ"' 2>>'"$OUTJ"'.err'
echo ALLDONE
