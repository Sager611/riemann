#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_h.sh JOBFILE OUTJSONL NPAR
JOBS=$1; OUTJ=$2; NPAR=${3:-12}
export OMP_NUM_THREADS=1
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'timeout 3600 $PY Borsuk/agents/crux/crux_adv4h.py $0 $1 $2 $3 $4 $5 $6 $7 >> '"$OUTJ"' 2>>'"$OUTJ"'.err'
echo ALLDONE
