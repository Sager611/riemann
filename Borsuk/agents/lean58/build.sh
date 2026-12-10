#!/bin/bash
# Compile one lean58 module to an .olean. Usage (repo root): bash Borsuk/agents/lean58/build.sh MOD [CAP_MB]
# Source Borsuk/agents/lean58/src/MOD.lean; outputs MOD.olean/.ilean/.log in [local file]
set -u
cd "$(dirname "$0")/../../.."
B=$${RIEMANN_PATH_7934ED42F3:-input-7934ed42f3}
S=$PWD/Borsuk/agents/lean58/src
M=$1
CAP=${2:-8000}
mkdir -p $B
start=$(date +%s)
LEAN_PATH=$B bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} $CAP -- lake env lean -o $B/$M.olean -i $B/$M.ilean $S/$M.lean > $B/$M.log 2>&1
rc=$?
end=$(date +%s)
echo "module $M rc=$rc seconds=$((end-start)) $(date -u +%FT%TZ)" >> $B/BUILD.txt
tail -1 $B/BUILD.txt
exit $rc

