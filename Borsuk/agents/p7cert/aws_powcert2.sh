#!/bin/bash
# AWS: generate (4 facets sg = -1 in parallel, header SYM 1, rules B/Q/M) and exactly check a P7Pow certificate.
# usage: bash Borsuk/agents/p7cert/aws_powcert2.sh R0NUM R0DEN BNUM BDEN DNUM DEXP TAG MINHLOG2
P=Borsuk/agents/p7cert; O=$P/aws; TAG=$7
for k in -1 0 2 4 6; do $PY $P/powlean.py $1 $2 $3 $4 $5 $6 $k $O/pm_${TAG}_$k.txt $8 1 > $O/pm_${TAG}_$k.log 2>&1 & done; wait
cat $O/pm_${TAG}_-1.txt $O/pm_${TAG}_0.txt $O/pm_${TAG}_2.txt $O/pm_${TAG}_4.txt $O/pm_${TAG}_6.txt > $O/pmcert_${TAG}.txt
tail -n 1 $O/pm_${TAG}_*.log
for k in -1 0 2 4 6; do python3 $P/powlean_check.py $O/pmcert_${TAG}.txt $k > $O/pmcheck_${TAG}_$k.out 2>&1 & done; wait
tail -n 2 $O/pmcheck_${TAG}_*.out
