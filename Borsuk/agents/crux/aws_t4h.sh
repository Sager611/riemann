#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_t4h.sh JOBFILE TAG NPAR ; job line = 'NAME r0 DMAX C ZT minsig maxpatch verbose HLO HHI'
JOBS=$1; TAG=$2; NPAR=${3:-4}
D=Borsuk/agents/crux/aws/t4h; mkdir -p $D; gcc -O2 -o $D/t4vert Borsuk/agents/crux/t4vert.c -lm || exit 1
cat $JOBS | xargs -P $NPAR -L 1 bash -c 'echo "$1 $2 $3 $4 $5 $6 $7 $8 $9" | timeout 20000 '"$D"'/t4vert > '"$D"'/$0.out 2>&1'
echo ALLDONE
