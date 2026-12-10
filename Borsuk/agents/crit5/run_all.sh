#!/bin/bash
# crit5: reproduce every check (run from anywhere). Exact rational arithmetic; each verify step plainly and under python -O.
# Fails (nonzero exit) on any missing artifact or failed check.
set -euo pipefail
cd "$(dirname "$0")"
PY="uv run --no-project python"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
need() { local g; for g in "$@"; do [ -f "$g" ] || { echo "MISSING $g"; exit 3; }; done; }
sameT() { python3 -c "import json,sys; from fractions import Fraction as F; a=F(json.load(open('$1'))['T']); b=F(json.load(open('$2'))['T']); print('T match:', a, '$1', '$2') if a == b else sys.exit('T MISMATCH $1 $2')"; }
for O in "" "-O"; do
  echo "=== python $O"
  need certs/x_T099_M36.json
  $PY $O general_check.py certs/x_T099_M36.json | tail -1 | cut -c1-330
  for p in "x_T95_M18 col_T95_M18" "x_T099_M36 col_T099_M36" "x_T999_M108 col_T999_M108" "y_T099_M36_K10 col_y_T099_M36_K10"; do
    set -- $p; need certs/$1.json certs/$2.json
    $PY $O verify.py certs/$1.json certs/$2.json | tail -7 | cut -c1-330
  done
  need certs/b0333_610_full.json certs/b0333_610_core099.json certs/b0333_610_full095.json certs/b0333_610_core095.json
  $PY $O verify.py certs/b0333_610_full.json --sub certs/b0333_610_core099.json --diam-le-1 | tail -6 | cut -c1-330
  $PY $O verify.py certs/b0333_610_full095.json --sub certs/b0333_610_core095.json --diam-le-1 | tail -6 | cut -c1-330
done
echo "=== R5 lock-everything certificates (solver-free) + domain and R1-R3 on the subset"
for tt in 905_1000 91_100 92_100 93_100 94_100 96_100 97_100; do
  f=certs/kpeel_crux5_$tt.json; [ "$tt" = 91_100 ] && f=certs/kpeel_crux5_091.json
  full=certs/crux5_full_$tt.json
  need "$f" "$full"
  sameT "$full" "$f"
  python3 -c "import json,sys; d=json.load(open('$f')); json.dump({'indices': d['indices']}, open("${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_sub.json",'w'))"
  $PY -O klock_check.py "$full" "$f" | tail -2
  $PY -O verify.py "$full" --sub ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_sub.json --diam-le-1 | rg '^A:|^C:|VERDICT' | cut -c1-220
  python3 tinterval.py "$full" "$f"
done
python3 tinterval.py certs/crux5_full_97_100.json certs/kpeel_crux5_97_100.json --exact | tail -1
need certs/b0333_610_full.json certs/klock_b0333_099.json
sameT certs/b0333_610_full.json certs/klock_b0333_099.json
python3 -c "import json; d=json.load(open('certs/klock_b0333_099.json')); json.dump({'indices': d['indices']}, open("${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_sub.json",'w'))"
$PY -O klock_check.py certs/b0333_610_full.json certs/klock_b0333_099.json | tail -2
$PY -O verify.py certs/b0333_610_full.json --sub ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_sub.json --diam-le-1 | rg '^A:|^C:|VERDICT' | cut -c1-220
python3 tinterval.py certs/b0333_610_full.json certs/klock_b0333_099.json --exact
need certs/b0333_full_992.json certs/klock_b0333_992.json
sameT certs/b0333_full_992.json certs/klock_b0333_992.json
python3 dilate_check.py
python3 -c "import json; d=json.load(open('certs/klock_b0333_992.json')); json.dump({'indices': d['indices']}, open("${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_sub.json",'w'))"
$PY -O klock_check.py certs/b0333_full_992.json certs/klock_b0333_992.json | tail -2
$PY -O verify.py certs/b0333_full_992.json --sub ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_sub.json --diam-le-1 | rg '^A:|^C:|VERDICT' | cut -c1-220
python3 tinterval.py certs/b0333_full_992.json certs/klock_b0333_992.json --exact
echo "=== DRAT checks of the four circle Kempe steps (CNF: kpeel.py --dump; proofs: kissat --no-binary)"
for f in drat/x95/kempe_1_0 drat/x95/kempe_2_1 drat/x099/kempe_1_0 drat/x099/kempe_2_1; do
  need $f.cnf $f.drat
  ${DRAT_TRIM:-drat-trim} $f.cnf $f.drat | tr -d '\r' > ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_dt.txt
  st=$(rg '^s ' ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/crit5_dt.txt || true)
  [ "$st" = "s VERIFIED" ] || { echo "$f: DRAT FAILED (status: $st)"; exit 4; }
  echo "$f: $st"
done
echo "ALL CHECKS PASSED"
# regenerate: build.py 19 20 18 / 99 100 36 / 999 1000 108; build2.py 99 100 36 10; convert_core.py ../low5/exact/crux5_r333.json T ...;
# kpeel.py certs/crux5_full_<T>.json T --sub certs/crux5_core_<T>.json --out certs/kpeel_crux5_<T>.json;
# kpeel.py certs/x_T95_M18.json 19/20 --dump drat/x95 (same for x_T099_M36 at 99/100), then kissat -q --no-binary F.cnf F.drat
