#!/bin/bash
# Clean rebuild of all FasiHigham Lean modules, one at a time, under memcap  (run from repo root).
set -e
rm -rf ${RIEMANN_PATH_ACD72F4713:-input-acd72f4713}
d=Riemann/Deep/FasiHigham/Lean
for m in Defs Core KeyIneq Bound Root PS Main MainPS Quant Quant2; do
  bash ${RIEMANN_PATH_78547C1179:-input-78547c1179.sh} $d/$m.lean ${RIEMANN_PATH_A8D24C255C:-input-a8d24c255c-$d-$m} > /dev/null
  tail -1 ${RIEMANN_PATH_BAF1B9A1DB:-input-baf1b9a1db.log}
  if rg -q 'error' ${RIEMANN_PATH_CDA48123E2:-input-cda48123e2-$m}; then echo "ERROR in $m"; exit 1; fi
done
bash ${RIEMANN_PATH_78547C1179:-input-78547c1179.sh} $d/Check.lean > ${RIEMANN_PATH_2298CCDAA2:-input-2298ccdaa2.txt}
tail -1 ${RIEMANN_PATH_BAF1B9A1DB:-input-baf1b9a1db.log}
rg -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]' ${RIEMANN_PATH_2298CCDAA2:-input-2298ccdaa2.txt}
