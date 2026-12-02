#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_core.sh  -- core minimisation + direct kissat on the crux UNSAT sets
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
D=Borsuk/agents/crux/aws/core; mkdir -p $D
( timeout 43200 $PY Borsuk/agents/crux/crux_core.py Borsuk/agents/crux/aws/beta/r0.3333_f_s1_unsat_0.99.npy 0.99 $D/core_s1_099.npy 900 > $D/core_s1.log 2>&1 ) &
( timeout 43200 $PY Borsuk/agents/crux/crux_core.py Borsuk/agents/crux/aws/beta/r0.3333_f_s3_unsat_0.99.npy 0.99 $D/core_s3_099.npy 900 > $D/core_s3.log 2>&1 ) &
( $PY Borsuk/agents/crux/crux_rationalize.py Borsuk/agents/crux/aws/beta/r0.3333_f_s1_unsat_0.99.npy $D/s1_099.txt 1e-4 10000000 0.99 > $D/rat_s1.log 2>&1; mkdir -p $D/w1; CRUX_TOOLS=$HOME/riemann/Borsuk/.scratch/tools timeout 43200 $PY Borsuk/agents/crux/crux_cert.py $D/s1_099.txt 9899 10000 $D/w1 --no-drat > $D/cert_s1.log 2>&1 ) &
wait; echo ALLDONE
