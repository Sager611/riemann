#!/bin/bash
# Clean rebuild of all Orders Lean modules, one compile at a time (run from repo root).
cd $(git rev-parse --show-toplevel)
export PYTHONDONTWRITEBYTECODE=1
d=Riemann/Deep/Orders/Lean
shasum $d/*.lean > ${RIEMANN_PATH_88D3972264:-input-88d3972264.txt}
OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" python3 $d/gen.py > /dev/null && OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" python3 $d/gen2.py > /dev/null
shasum $d/*.lean > ${RIEMANN_PATH_50DCFF506F:-input-50dcff506f.txt}
if cmp -s ${RIEMANN_PATH_88D3972264:-input-88d3972264.txt} ${RIEMANN_PATH_50DCFF506F:-input-50dcff506f.txt}; then echo "generators reproduce the data files"; else echo "GENERATED FILES DIFFER"; fi
rm -rf ${RIEMANN_PATH_543231EBC8:-input-543231ebc8}
for m in Defs Ext Bulk Patch Induct D_pxmd D_pxdm D_pdxm D_pdmx D_xpmd D_xpdm D_xdpm D_xdmp D_dxpm D_dpxm D_dpmx Search Fail Small1 Small2 Small3 Small4 Small5 Small6 Main Check; do
  bash ${RIEMANN_PATH_16F2CC6342:-input-16f2cc6342.sh} $m 1800 > /dev/null
  tail -1 ${RIEMANN_PATH_58A064396F:-input-58a064396f.log}
done
echo DONE

