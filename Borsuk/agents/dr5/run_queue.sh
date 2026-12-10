#!/bin/bash
# run_queue.sh TASKFILE NPROC: run task lines (with $PY) via xargs -P NPROC; no quote processing (agent dr5)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
PY=${PY:-${RIEMANN_PATH_DDC3024D91:-input-ddc3024d91-$HOME}}
sed "s#\$PY#$PY#g" "$1" | xargs -d '\n' -P "$2" -I{} bash -c {}
