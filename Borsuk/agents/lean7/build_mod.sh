#!/bin/bash
# Compile one lean7 module to an .olean (agent lean7). Usage (repo root): bash Borsuk/agents/lean7/build_mod.sh MOD [CAP_MB]
# MOD.lean lives in Borsuk/.scratch/lean7/mods/ (generated); output MOD.olean/.ilean and MOD.log there.
set -u
cd "$(dirname "$0")/../../.."
MODS=$PWD/Borsuk/.scratch/lean7/mods
M=$1
CAP=${2:-8000}
start=$(date +%s)
LEAN_PATH=$MODS bash .scratch/lean4/leanrun.sh $CAP -- lake env lean -o $MODS/$M.olean -i $MODS/$M.ilean $MODS/$M.lean > $MODS/$M.log 2>&1
rc=$?
end=$(date +%s)
echo "module $M rc=$rc seconds=$((end-start)) $(date -u +%FT%TZ)" >> $MODS/BUILD.txt
exit $rc

