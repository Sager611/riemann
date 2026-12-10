#!/bin/bash
# usage: bash [local file] -- clean rebuild of Riemann/Deep/EvoAlg/Lean/*.lean, one module at a time,
# each under the  review (mk.sh); stops at the first failure; peaks to [local file]
cd $(git rev-parse --show-toplevel)
rm -rf ${RIEMANN_PATH_BD18B1B515:-input-bd18b1b515}
echo "$(date -u +%H:%M) CLEAN REBUILD" >> ${RIEMANN_PATH_AF54175F18:-input-af54175f18.log}
for m in Defs Basic Lemma2 Diag TwinI Cor41 TheoremA CorA Examples CorA2 CorA3 TheoremN TheoremI2 Lemma2M Check; do
  bash ${RIEMANN_PATH_EDD21C1663:-input-edd21c1663.sh} $m > /dev/null 2>&1
  rc=$?
  tail -1 ${RIEMANN_PATH_AF54175F18:-input-af54175f18.log}
  if [ $rc -ne 0 ]; then echo "FAILED at $m"; exit 1; fi
done
echo "ALL OK"
