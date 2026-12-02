#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_beta_tl.sh JOBFILE OUTJSONL NPAR TL ; lines as aws_beta.sh (crux_beta2.py args + TAG)
JOBS=$1; OUTJ=$2; NPAR=${3:-12}; export CEGAR_TL=${4:-7200}
mkdir -p Borsuk/agents/crux/aws/beta
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'timeout 43200 $PY Borsuk/agents/crux/crux_beta2.py $0 $1 $2 $3 $4 $5 $6 $7 Borsuk/agents/crux/aws/beta/$8 >> '"$OUTJ"' 2>>'"$OUTJ"'.err'
echo ALLDONE
