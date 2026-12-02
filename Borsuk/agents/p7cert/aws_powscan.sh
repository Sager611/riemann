#!/bin/bash
# AWS: parallel powvert.py scan.  usage: bash Borsuk/agents/p7cert/aws_powscan.sh OUT NSAMP NREF NPROC "r0 beta circ" ...
OUT=$1; NS=$2; NR=$3; NP=$4; shift 4
echo "nproc $(nproc)"
printf '%s\n' "$@" | xargs -P $NP -I{} sh -c "$PY Borsuk/agents/p7cert/powvert.py {} $NS 1 $NR >> $OUT 2>&1"
echo done
