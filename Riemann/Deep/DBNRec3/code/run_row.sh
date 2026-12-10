#!/bin/bash
# dbnrec run_row.sh ROW T u0 u1 u2 ... : for each shell [u_j, u_{j+1}]: prep_end.py (Arb enclosures of Q^+) then bb_rec (thr = T + s u_j), sequentially,
# each process under memcap  / 1800 s, single thread. Logs: Riemann/Deep/DBNRec3/logs/r<ROW>_<j>.{prep.json,bb.out}, unres dump .unres.txt.
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
ARC=${RIEMANN_PATH_F821C12867:-input-f821c12867.json}
AFF=${RIEMANN_PATH_E74DCA769C:-input-e74dca769c.json}
L=Riemann/Deep/DBNRec3/logs; BB=${RIEMANN_PATH_294E99981D:-input-294e99981d}
row=$1; T=$2; shift 2
us=("$@"); n=${#us[@]}
for ((j=0; j<n-1; j++)); do
  a=${us[$j]}; b=${us[$((j+1))]}; tag=r${row}_$(printf %02d $j)
  [ -f $L/$tag.bb.out ] && rg -q '^CERT' $L/$tag.bb.out && continue
  [ -n "$SHELL_DEADLINE" ] && [ $(date +%s) -gt $SHELL_DEADLINE ] && { echo "$(date -u +%H:%M:%S) $tag skipped: shell deadline" >> $L/progress_r${row}.txt; break; }
  python-flint python3 Riemann/Deep/DBNRec3/code/prep_end.py $ARC $AFF $row $a $b $T ${RIEMANN_PATH_6B58E1C21E:-input-6b58e1c21e-$tag} > $L/$tag.prep.json 2> ${RIEMANN_PATH_772497E1CF:-input-772497e1cf-$tag}
  tail -1 ${RIEMANN_PATH_772497E1CF:-input-772497e1cf-$tag} >> $L/$tag.prep.json
  /usr/bin/time -l $BB ${RIEMANN_PATH_6B58E1C21E:-input-6b58e1c21e-$tag} 48 400 0 0 0.001 $L/$tag.unres.txt > $L/$tag.bb.out 2> ${RIEMANN_PATH_FCF1BB2E13:-input-fcf1bb2e13-$tag}
  rg 'memcap|maximum resident|peak memory' ${RIEMANN_PATH_FCF1BB2E13:-input-fcf1bb2e13-$tag} >> $L/$tag.bb.out
  echo "$(date -u +%H:%M:%S) $tag [$a,$b] $(rg -o 'CERT.*' $L/$tag.bb.out) $(rg -o 'unres [0-9]+ \| maxUB3' $L/$tag.bb.out) $(rg -o '[0-9]+ s$' $L/$tag.bb.out | tail -1)" >> $L/progress_r${row}.txt
done
echo "$(date -u +%H:%M:%S) row $row done" >> $L/progress_r${row}.txt
