#!/bin/bash
# t4eta_jobs2.sh — like t4eta_jobs.sh but lines "tag XF r0 DMAX C MINSIG" (agent low5)
cd "$(dirname "$0")"; JOBS=$1; NPAR=${2:-6}
mkdir -p bin aws; gcc -O2 -o bin/t4eta_aws t4eta.c -lm || exit 1
awk 'NF==6' "$JOBS" | xargs -P "$NPAR" -L 1 sh -c 'T4XF=$1 ./bin/t4eta_aws > aws/t4eta_$0.out 2>&1 <<EOF
$2 $3 $4 0.5 $5 6000000 0
EOF'
echo ALLDONE2 >> aws/t4eta.done
