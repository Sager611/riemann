#!/bin/bash
# aws_lean.sh (agent t4dep): build the Lean proof modules of T4Rule (365/1000) on the AWS box (lean7's ~/l7lean toolchain +
# Mathlib + oleans of L7T4 etc. in ~/l7lean/mods).  Work dir ~/l7lean/t4p (sources must lie under the lake root; data, oleans);
# logs copied to
# Borsuk/agents/t4dep/aws/lean/.  Usage (box, ~/riemann): bash Borsuk/agents/t4dep/lean/aws_lean.sh STAGE
#   STAGE gen   : regenerate data + modules from ~/t4d/certs (gen_mods.py)
#   STAGE base  : build T4PRed, T4PChk
#   STAGE certs : build T4PC_00..29 (12 lanes)
#   STAGE asm   : build T4PAsm
#   STAGE final : build T4PFinal (sources synced from the agent dir)
export PATH=$HOME/.elan/bin:$PATH
W=$HOME/l7lean/t4p; OUT=$HOME/riemann/Borsuk/agents/t4dep/aws/lean; SRC=$HOME/riemann/Borsuk/agents/t4dep/lean
mkdir -p $W $OUT
b() { for M in "$@"; do
  start=$(date +%s)
  (cd $HOME/l7lean && LEAN_PATH=$W:$HOME/l7lean/mods /usr/bin/time -v lake env lean -o $W/$M.olean -i $W/$M.ilean $W/$M.lean > $OUT/$M.log 2>&1)
  rc=$?
  echo "module $M rc=$rc seconds=$(( $(date +%s) - start )) $(date -u +%FT%TZ)" >> $OUT/BUILD.txt
done; }
case $1 in
  gen) python3 $SRC/gen_mods.py Borsuk/agents/t4dep/aws/band0365 $HOME/t4d/certs $W > $OUT/gen.log 2>&1; cp $W/DATA_SHA256.txt $OUT/ ;;
  base) cp $SRC/T4PRed.lean $SRC/T4PChk.lean $W/ && b T4PRed T4PChk ;;
  certs) for L in 0 1 2 3 4 5 6 7 8 9 10 11; do
      ( for c in $(seq $L 12 29); do b T4PC_$(printf %02d $c); done ) &
    done; wait; echo CERTSDONE $(date -u +%FT%TZ) >> $OUT/BUILD.txt ;;
  asm) cp $SRC/T4PAsm.lean $W/ && b T4PAsm ;;
  final) cp $SRC/T4PFinal.lean $W/ && b T4PFinal ;;
esac
