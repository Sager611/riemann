#!/bin/bash
# usage: bash [local file] Name  -- compile Riemann/Deep/SunPrim/Lean/Name.lean with lean -j1 (no lake process),
# LEAN_PATH = own olean dir + lake's LEAN_PATH (leanpath.txt), under the  review; olean to [local file]
# probe mode: bash [local file] -p path/to/file.lean   (no -o)
cd $(git rev-parse --show-toplevel)
O=$${RIEMANN_PATH_A29DF6796A:-input-a29df6796a}
LP="$O:$(lake env printenv LEAN_PATH)"
LEANBIN=${LEAN:-lean}
t0=$(date +%s)
if [ "$1" = "-p" ]; then
  f=$2; n=probe_$(basename $f .lean); LOG=${RIEMANN_PATH_DF3E8FC7B4:-input-df3e8fc7b4-$n}
  LEAN_PATH="$LP" /usr/bin/time -l $LEANBIN -j1 $f > $LOG 2>&1
else
  n=$1; LOG=${RIEMANN_PATH_DF3E8FC7B4:-input-df3e8fc7b4-$n}
  LEAN_PATH="$LP" /usr/bin/time -l $LEANBIN -j1 -o $O/Riemann/Deep/SunPrim/Lean/$n.olean Riemann/Deep/SunPrim/Lean/$n.lean > $LOG 2>&1
fi
rc=$?
PF=$(rg 'peak memory footprint' $LOG | awk '{printf "%d", $1/1048576}')
echo "$(date -u +%H:%M:%S) $n rc=$rc $(( $(date +%s) - t0 ))s $(rg 'memcap:' $LOG) footprint=${PF}MB" >> ${RIEMANN_PATH_39464FAD33:-input-39464fad33.log}
rg -v 'real |user |sys |maximum resident|average shared|average unshared|page reclaims|page faults|swaps|block input|block output|messages sent|messages received|signals received|voluntary context|involuntary context|instructions retired|cycles elapsed|peak memory' $LOG | head -c 6000
echo "footprint ${PF} MB"
echo "mk $n rc=$rc $(( $(date +%s) - t0 ))s"
exit $rc
