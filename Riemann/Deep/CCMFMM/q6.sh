#!/bin/bash
# queue (ccmfmm): the window c = 40 (early-exit scan via ../WeilZeta/scan_zeta.py + rscan2.c, then run_ccm.py); one process at a time
cd "$(dirname "$0")"
S=${RIEMANN_PATH_0419E71A12:-input-0419e71a12}
UVP="uv run --no-project --with mpmath --with numpy --with python-flint python3"
export WZ_RSCAN=$PWD/$S/rscan WZ_SCAN=$PWD/$S/scan OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
echo "scan 40 start $(date -u +%H:%M:%S)"
( cd ../WeilZeta && PYTHONDONTWRITEBYTECODE=1 WZ_RSCAN2=$OLDPWD/$S/rscan2 WZ_SCAN=$OLDPWD/$S/scan /usr/bin/time -l perl -e 'alarm 1790; exec @ARGV' $UVP scan_zeta.py 40 - 8 ) > logs/scan40.out 2> logs/scan40.time
tail -1 logs/scan40.out
echo "int40 start $(date -u +%H:%M:%S)"
$UVP run_ccm.py logs/int.jsonl 40
echo "q6 done $(date -u +%H:%M:%S)"
