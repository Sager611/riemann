#!/bin/bash
# AWS: five-contact reduction scans.  usage: bash Borsuk/agents/p7cert/aws_red5.sh OUT NPROC 'CMD1' 'CMD2' ...  (each CMD a python arg string; prefix 'T ' = t5cap_adv.py with env, 'D ' = adv5deep.py)
OUT=$1; NP=$2; shift 2; P=Borsuk/agents/p7cert
printf '%s\n' "$@" | xargs -P $NP -I{} sh -c "eval {} >> $OUT 2>/dev/null"
echo done
