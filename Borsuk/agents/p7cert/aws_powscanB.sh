#!/bin/bash
# AWS: parallel powvertB.py scan.  usage: bash Borsuk/agents/p7cert/aws_powscanB.sh OUT NSAMP NREF NPROC "r0 beta sigma" ...
OUT=$1; NS=$2; NR=$3; NP=$4; shift 4
printf '%s\n' "$@" | xargs -P $NP -I{} sh -c "$PY Borsuk/agents/p7cert/powvertB.py {} $NS 1 $NR >> $OUT 2>/dev/null"
echo done
