#!/bin/bash
# usage: bash [local file] Module [timeout] [lines]  (compiles Riemann/Deep/PrefixRev/Lean/Module.lean to an olean, under memcap)
m=$1; d=Riemann/Deep/PrefixRev/Lean; o=${RIEMANN_PATH_77D803B946:-input-77d803b946-$d}
LP=${RIEMANN_PATH_70B3222AEF:-input-70b3222aef}:$(lake env printenv LEAN_PATH)
L=${LEAN:-lean}
mkdir -p $o ${RIEMANN_PATH_42DB2956F9:-input-42db2956f9}
LEAN_PATH=$LP /usr/bin/time -l $L -j1 -o $o/$m.olean $d/$m.lean > ${RIEMANN_PATH_CF3CE0E0BB:-input-cf3ce0e0bb-$m} 2>&1
rc=$?
pk=$(rg "peak memory footprint|memcap|real" ${RIEMANN_PATH_CF3CE0E0BB:-input-cf3ce0e0bb-$m} | tr -s ' ' | tr '\n' ' ')
echo "$(date -u +%H:%M) $m rc=$rc $pk" | tee -a ${RIEMANN_PATH_98E500FB71:-input-98e500fb71.log}
rg -v "peak memory|memcap|real|resident|instructions|cycles|page|swaps|block|messages|signals|context|footprint|^\s*[0-9]+\s+[a-z ]+$" ${RIEMANN_PATH_CF3CE0E0BB:-input-cf3ce0e0bb-$m} | head -${3:-40}
