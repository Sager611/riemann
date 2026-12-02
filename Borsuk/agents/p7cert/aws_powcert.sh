#!/bin/bash
# AWS: generate (8 facets in parallel) and exactly check a P7Pow certificate.
# usage: bash Borsuk/agents/p7cert/aws_powcert.sh R0NUM R0DEN BNUM BDEN DNUM DEXP TAG MINHLOG2
P=Borsuk/agents/p7cert; O=$P/aws; TAG=$7
for k in -1 0 1 2 3 4 5 6 7; do $PY $P/powlean.py $1 $2 $3 $4 $5 $6 $k $O/pw_${TAG}_$k.txt $8 > $O/pw_${TAG}_$k.log 2>&1 & done; wait
cat $O/pw_${TAG}_-1.txt $O/pw_${TAG}_{0..7}.txt > $O/powcert_${TAG}.txt
tail -n 1 $O/pw_${TAG}_*.log
for k in -1 0 1 2 3 4 5 6 7; do python3 $P/powlean_check.py $O/powcert_${TAG}.txt $k > $O/powcheck_${TAG}_$k.out 2>&1 & done; wait
tail -n 2 $O/powcheck_${TAG}_*.out
