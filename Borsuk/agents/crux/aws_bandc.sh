#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_bandc.sh JOBFILE TAG NPAR ; job line = 'FRAME NRAY NSUP NINT SEED T'
JOBS=$1; TAG=$2; NPAR=${3:-3}; mkdir -p Borsuk/agents/crux/aws/band
export OMP_NUM_THREADS=1 CEGAR_TL=${CEGAR_TL:-21600}
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'timeout 23000 $PY Borsuk/agents/crux/crux_band.py $0 $1 $2 $3 $4 $5 Borsuk/agents/crux/aws/band/f$0_s$4 >> Borsuk/agents/crux/aws/'"$TAG"'.jsonl 2>&1'
echo ALLDONE
