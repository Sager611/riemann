#!/bin/bash
# Rerun the four HSW-dependent certificates with 9.4926 in place of HSW's misprinted 9.3675 (copies in [local path]).
set -u
R=$(git rev-parse --show-toplevel)
MC="bash $${RIEMANN_PATH_880AAE1E7A:-input-880aae1e7a.sh}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
rm -rf ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2; mkdir -p ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/logs
for d in Ingham3 Li200k RobinHeight RobinCH; do cp -R $R/Riemann/Deep/$d ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/; done
python3 - <<'EOF'
import re, glob
for p in glob.glob("${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/*/*.py"):
    s = open(p).read(); s0 = s
    s = s.replace("arb('9.3675')", "arb('9.4926')").replace('9.3675', '9.4926').replace('r(93675, 10000)', 'r(94926, 10000)')
    if s != s0: open(p, 'w').write(s); print('patched', p)
EOF
rg -n '9\.3675|93675' ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2 --glob '*.py' && echo "LEFTOVER 9.3675" || echo "no 9.3675 left in .py"
run() { local name=$1 lim=$2; shift 2; echo "== $name start $(date -u +%H:%M:%S)"; /usr/bin/time -l $MC 290 $lim "$@" > ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/logs/$name.log 2>&1; echo "rc=$? end $(date -u +%H:%M:%S)"; rg 'memcap:|maximum resident' ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/logs/$name.log; }
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/Li200k && run Li200k 300 uv run --no-project --with python-flint python3 verify.py
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/RobinCH && run RobinCH_check_all2 900 uv run --no-project --with python-flint --with mpmath python3 check_all2.py
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/Ingham3 && run Ingham3 600 uv run --no-project --with python-flint --with mpmath --with sympy python3 cert.py
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/RobinHeight && run RobinHeight_check_all 900 uv run --no-project --with python-flint --with mpmath python3 check_all.py
cd ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/stc2/RobinHeight && run RobinHeight_certify 600 uv run --no-project --with python-flint --with mpmath python3 certify.py 7/8 0.87338196661320752 1
echo "== all done $(date -u +%H:%M:%S)"
