#!/bin/bash
# e1lean clean rebuild of all modules, one at a time (memcap  / 1800 s each).
cd $(git rev-parse --show-toplevel)
rm -rf ${RIEMANN_PATH_1947E5F62E:-input-1947e5f62e} && mkdir -p ${RIEMANN_PATH_1947E5F62E:-input-1947e5f62e}
: > ${RIEMANN_PATH_076D02B282:-input-076d02b282.log}
for m in Defs Detector AlgebraH AlgebraC Numeric Kappa Arch Parity Bounds2 Check; do
  LINES_MAX=1 bash ${RIEMANN_PATH_F5D1485FD1:-input-f5d1485fd1.sh} $m >> ${RIEMANN_PATH_076D02B282:-input-076d02b282.log} 2>&1 || { echo "FAIL $m" >> ${RIEMANN_PATH_076D02B282:-input-076d02b282.log}; exit 1; }
done
echo "ALL OK" >> ${RIEMANN_PATH_076D02B282:-input-076d02b282.log}
