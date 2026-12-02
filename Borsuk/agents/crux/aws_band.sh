#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_band.sh  -- band colourability of the crux UNSAT cores
export OMP_NUM_THREADS=1; B=Borsuk/agents/crux/aws/beta
( timeout 14000 $PY Borsuk/agents/crux/band_test.py $B/r0.3333_f_s1_unsat_0.99.npy 0.99 > Borsuk/agents/crux/aws/band_s1.log 2>&1 ) &
( timeout 14000 $PY Borsuk/agents/crux/band_test.py $B/r0.3333_f_s3_unsat_0.99.npy 0.99 > Borsuk/agents/crux/aws/band_s3.log 2>&1 ) &
( timeout 14000 $PY Borsuk/agents/crux/band_test.py $B/r0.3333_120.0_120.0_unsat_0.98.npy 0.98 > Borsuk/agents/crux/aws/band_098.log 2>&1 ) &
wait; echo ALLDONE
