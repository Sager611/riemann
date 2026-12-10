#!/bin/bash
# exact_band.sh (agent t4dep): regenerate the t4pd certificate of each cone and re-check it exactly (local, NS streams).
# Usage: bash Borsuk/agents/t4dep/exact_band.sh DIR R1 STREAM NSTREAM   (from the repo root; logs DIR/exact_<cone>.log)
DIR=$1; R1=$2; S=$3; NS=$4
mkdir -p ${RIEMANN_PATH_611E8F8F85:-input-611e8f8f85}
i=0
for f in $(ls $DIR/c*.in | sort); do
  b=$(basename $f .in); i=$((i + 1))
  [ $((i % NS)) -eq $S ] || continue
  [ -f $DIR/exact_$b.log ] && rg -q 'EXACT CHECK OK' $DIR/exact_$b.log && continue
  c=${RIEMANN_PATH_56A25B8D0E:-input-56a25b8d0e}/$(basename $DIR)_$b.cert
  T4PD_R1=$R1 T4PD_CERT=$c ${RIEMANN_PATH_75243B8C56:-input-75243b8c56} $f > $DIR/recert_$b.out 2>&1
  python Borsuk/agents/t4dep/exact_check.py $f $c $R1 > $DIR/exact_$b.log 2>&1
  rm -f $c
done
echo STREAM $S DONE
