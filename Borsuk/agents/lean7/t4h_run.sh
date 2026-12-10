#!/bin/bash
# T4h' certificate run for one h-piece (agent lean7). Usage: bash Borsuk/agents/lean7/t4h_run.sh TAG HLO HHI C
# D = 529/8192 (instance (d) of R5_reduction.md Lemma P), ZT = 1/2, minsig 1/256; R0 0.3711 is informative (dmax(R0) <= D).
set -e
TAG=$1; HLO=$2; HHI=$3; C=$4
OUT=Borsuk/agents/lean7/aws
mkdir -p $OUT
BIN=${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/t4cert_lean7
[ -x $BIN ] || gcc -O2 -o $BIN Borsuk/agents/lean7/t4cert.c -lm
echo "0.3711 0.0645751953125 $C 0.5 0.00390625 4000000 0 $HLO $HHI" > $OUT/t4h_$TAG.in
start=$(date +%s)
T4CERT=$OUT/t4h_$TAG.cert $BIN < $OUT/t4h_$TAG.in > $OUT/t4h_$TAG.out
echo "seconds $(( $(date +%s) - start ))" >> $OUT/t4h_$TAG.out
gzip -f $OUT/t4h_$TAG.cert
