#!/bin/bash
# lean7: build modules on the AWS box. Usage: bash Borsuk/agents/lean7/lk/aws_build.sh MOD...  (sources: lk/mods/MOD.lean)
# Modules are built in order; outputs ~/l7lean/mods/MOD.olean; logs and a copy of each .olean go to Borsuk/agents/lean7/aws/lk/.
export PATH=$HOME/.elan/bin:$PATH
LK=$HOME/riemann/Borsuk/agents/lean7/lk
OUT=$HOME/riemann/Borsuk/agents/lean7/aws/lk
mkdir -p $OUT $HOME/l7lean/mods
ln -sfn $LK/mods/data $HOME/l7lean/mods/data
cd $HOME/l7lean
for M in "$@"; do
  cp $LK/mods/$M.lean mods/$M.lean
  start=$(date +%s)
  LEAN_PATH=$HOME/l7lean/mods /usr/bin/time -v lake env lean -o mods/$M.olean -i mods/$M.ilean mods/$M.lean > $OUT/$M.log 2>&1
  rc=$?
  echo "module $M rc=$rc seconds=$(( $(date +%s) - start )) $(date -u +%FT%TZ)" >> $OUT/BUILD.txt
  [ $rc -eq 0 ] && cp mods/$M.olean mods/$M.ilean $OUT/
done
