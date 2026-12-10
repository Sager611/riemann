#!/bin/bash
# dbnrecaudit queue8.sh: after queue7.sh (edges), the anchor scan of row 8 shell 0 with 16 offsets, 2-group held constant (the 32-offset run of
# queue6 was stopped at 17:33: ~30 min under load). memcap , one process.
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" NUMEXPR_NUM_THREADS=1
L=Riemann/Deep/DBNRecAudit/logs; C=Riemann/Deep/DBNRecAudit/code
while pgrep -f 'DBNRecAudit/code/queue7.sh' > /dev/null; do sleep 3; done
echo "$(date -u +%H:%M:%S) start scan_r8_16off" >> $L/queue.log
/usr/bin/time -l python-flint python3 $C/scan_wrap.py 8 300 16 > $L/scan_r8_16off.out 2> $L/scan_r8_16off.err
echo "$(date -u +%H:%M:%S) end scan_r8_16off rc=$? $(rg -o 'memcap: peak [0-9]+ MB.*' $L/scan_r8_16off.err | tail -1) $(rg -o '[0-9]+  maximum resident' $L/scan_r8_16off.err | tail -1)" >> $L/queue.log
