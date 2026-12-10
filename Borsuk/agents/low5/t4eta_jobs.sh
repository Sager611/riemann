#!/bin/bash
# t4eta_jobs.sh — run the explicit-margin T4 certificates (agent low5) on the remote box: compile, then each line of JOBS
# "tag XF r0 DMAX C" -> aws/t4eta_<tag>.out ; at most NPAR in parallel.
cd "$(dirname "$0")"; JOBS=$1; NPAR=${2:-6}
mkdir -p bin aws; gcc -O2 -o bin/t4eta_aws t4eta.c -lm || exit 1
awk 'NF==5' "$JOBS" | xargs -P "$NPAR" -L 1 sh -c 'T4XF=$1 ./bin/t4eta_aws > aws/t4eta_$0.out 2>&1 <<EOF
$2 $3 $4 0.5 0.00390625 4000000 0
EOF'
echo ALLDONE >> aws/t4eta.done
