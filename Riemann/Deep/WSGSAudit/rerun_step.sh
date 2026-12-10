#!/bin/sh
# rerun_step.sh c eps NG bits K2: one chain step's two certificates at c (defl: U(c) and lambda_2^even >= eps; odd: lambda_1^odd >= eps)
# from the copy [local path] (never the repo folder), fresh scan cache, single-threaded, each under memcap .
c=$1; eps=$2; NG=$3; bits=$4; K2=$5
mkdir -p ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/wsgs_scan
for kind in defl odd; do
  OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" WS_NG=$NG WS_M=1 WZ_RSCAN=${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/ws_rscan WZ_SCAN=${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/wsgs_scan \
    /usr/bin/time -l uv run --no-project --with mpmath --with numpy --with python-flint python3 ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/wsgs_copy/cert_simple.py $c $kind $eps $bits $K2 2>${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/wsgs_err_$kind.txt
  rg -o "memcap.*|[0-9]+ +maximum resident set size" ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/wsgs_err_$kind.txt | tr '\n' ' '; echo
done
