#!/bin/bash
# usage (on AWS, from ~/riemann): bash Borsuk/agents/crux/aws_jobs.sh JOBFILE OUTJSONL NPAR
# JOBFILE lines: TYPE R NS SEED PART RULE  -> runs crux_adv.py with RULE env, appends JSON to OUTJSONL
JOBS=$1; OUTJ=$2; NPAR=${3:-12}
export OUTDIR=Borsuk/agents/crux/aws/out OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p $OUTDIR
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'RULE=$5 timeout 3600 $PY Borsuk/agents/crux/crux_adv.py $0 $1 $2 $3 $4 >> '"$OUTJ"' 2>/dev/null'
echo ALLDONE
