#!/bin/bash
# dbnrec3 master3.sh: one sequential queue (at most one compute process at a time; every step under memcap ), functions as tranche 2's master2.sh.
# check.py (rows 8-15, 17-19); row 8: shells 00-05 = tranche 2's (regen_r8.sh: logs copied, .dat regenerated, prep lines compared), shells 06-10 at tranche 2's
# T = 0.913695 and shell list, certify 00-10. Then rows 9..15, 17, 18, 19 (dorow: shell 0 at T0, T from its dump, outer shells), each certified.
# Before each row: optional hook ([local file]); deadlines (epoch s: new row, new shell) re-read from [local file] Exact chain: chain3.sh.
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
L=Riemann/Deep/DBNRec3/logs; C=Riemann/Deep/DBNRec3/code; W=${RIEMANN_PATH_A6ADE8CB15:-input-a6ade8cb15}
ARC=${RIEMANN_PATH_F821C12867:-input-f821c12867.json}
AFF=${RIEMANN_PATH_E74DCA769C:-input-e74dca769c.json}
UVF="uv run --no-project --with mpmath --with python-flint"
NEWROW_DEADLINE=${NEWROW_DEADLINE:-0}; export SHELL_DEADLINE
log() { echo "$(date -u +%H:%M:%S) $*" >> $L/master.log; }
cert() { r=$1; tags=$(ls $L/r${r}_*.bb.out 2>/dev/null | sed 's#.*/##; s#.bb.out##' | sort | tr '\n' ' ')
  /usr/bin/time -l $UVF python3 $C/certify.py $r $tags > $L/cert_r$r.json 2> $L/cert_r$r.err
  log "cert row $r rc=$? $(python3 -c "import json;c=json.load(open('$L/cert_r$r.json'));print('A',c['A_new_float'],'B',c['B_new_float'],'dA',c['dA'],'dB',c['dB'])" 2>&1 | tail -1)"; }
dorow() { r=$1
  $UVF python3 $C/prep_end.py $ARC $AFF $r 0 0.01 0.7 ${RIEMANN_PATH_B6215BAF8C:-input-b6215baf8c.dat} > ${RIEMANN_PATH_A8CADC00A4:-input-a8cadc00a4.json} 2>/dev/null
  T0=$(python3 $C/plan_row.py t0 $r ${RIEMANN_PATH_A8CADC00A4:-input-a8cadc00a4.json}); log "row $r T0 $T0"
  bash $C/run_row.sh $r $T0 0 0.01
  if ! rg -q '^CERT' $L/r${r}_00.bb.out; then T0=$(python3 -c "print('%.6f'%($T0+0.003))"); rm -f $L/r${r}_00.*; log "row $r retry T0 $T0"; bash $C/run_row.sh $r $T0 0 0.01; fi
  T=$(python3 $C/plan_row.py T $r $L/r${r}_00.prep.json $L/r${r}_00.unres.txt)
  SH=$(python3 $C/plan_row.py shells $L/r${r}_00.prep.json $T); log "row $r T $T shells $SH"
  bash $C/run_row.sh $r $T 0 $SH
  cert $r; }
hook() { if [ -f ${RIEMANN_PATH_8536A3405A:-input-8536a3405a.sh} ]; then mv ${RIEMANN_PATH_8536A3405A:-input-8536a3405a.sh} ${RIEMANN_PATH_BFD8C657D8:-input-bfd8c657d8.run}; log "hook start"; bash ${RIEMANN_PATH_BFD8C657D8:-input-bfd8c657d8.run} >> $L/hook.log 2>&1; log "hook done rc=$?"; fi; }
rd() { [ -f ${RIEMANN_PATH_75AE327DF0:-input-75ae327df0} ] && read NEWROW_DEADLINE SHELL_DEADLINE < ${RIEMANN_PATH_75AE327DF0:-input-75ae327df0} && export SHELL_DEADLINE; }
rd; log "master3 start (NEWROW_DEADLINE $NEWROW_DEADLINE SHELL_DEADLINE $SHELL_DEADLINE)"
$UVF python3 $C/check.py 8 9 10 11 12 13 14 15 17 18 19 > $L/check.out 2>&1; log "check.py rc=$? $(tail -1 $L/check.out | cut -c1-200)"
[ -s $L/regen_r8.log ] || { bash $C/regen_r8.sh > $L/regen_r8.log 2>&1; log "regen_r8: $(rg -c IDENTICAL $L/regen_r8.log) of 6 prep lines identical"; }
log "row 8 T 0.913695 shells (tranche 2) 0.01 0.02 0.035 0.05 0.07 0.09 0.11 0.13 0.15 0.17 0.1868"
if [ ! -s $L/cert_r8.json ]; then bash $C/run_row.sh 8 0.913695 0 0.01 0.02 0.035 0.05 0.07 0.09 0.11 0.13 0.15 0.17 0.1868; cert 8; fi
for r in 9 10 11 12 13 14 15 17 18 19; do
  hook; rd
  [ -s $L/cert_r$r.json ] && continue
  [ $(date +%s) -gt $NEWROW_DEADLINE ] && { log "new-row deadline: stop before row $r"; break; }
  [ $(date +%s) -gt $SHELL_DEADLINE ] && { log "shell deadline: stop before row $r"; break; }
  dorow $r
done
log "master3 done"
