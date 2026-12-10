#!/bin/bash
R=$(git rev-parse --show-toplevel)
MC="bash $${RIEMANN_PATH_880AAE1E7A:-input-880aae1e7a.sh}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
run() { local name=$1 lim=$2; shift 2; echo "== $name start $(date -u +%H:%M:%S)"; /usr/bin/time -l $MC 290 $lim "$@" > ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/logs/$name.log 2>&1; echo "rc=$? end $(date -u +%H:%M:%S)"; rg 'memcap:' ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/logs/$name.log; }
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/Ingham3 && run Ingham3 1400 uv run --no-project --with python-flint --with mpmath --with sympy python3 cert.py
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/RobinCH && run RobinCH_record 1200 uv run --no-project --with python-flint --with mpmath --with numpy python3 ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/robinch_record.py
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/RobinHeight && run RobinHeight_record 1200 uv run --no-project --with python-flint --with mpmath --with numpy python3 ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/robinheight_record.py
echo "== all done $(date -u +%H:%M:%S)"
