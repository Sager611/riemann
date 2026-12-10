#!/bin/bash
# run_jobs.sh JOBFILE OUT NPROC SCRIPT : run 'SCRIPT <line>' for every line of JOBFILE, NPROC at a time (agent low5; remote or local)
cd "$(dirname "$0")"
JOBS=$1; OUT=$2; NP=$3; SCRIPT=$4
PYB=${PY:-python3}
gcc -O2 -shared -fPIC -o bin/libfastdiam.so fastdiam.c -lm 2>/dev/null || clang -O2 -shared -fPIC -o bin/libfastdiam.so fastdiam.c -lm
mkdir -p aws
cat "$JOBS" | xargs -P "$NP" -L 1 sh -c 'OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" "$0" '"$SCRIPT"' "$@" >> '"$OUT"' 2>>aws/err.log' "$PYB"
echo ALLDONE >> "$OUT"
