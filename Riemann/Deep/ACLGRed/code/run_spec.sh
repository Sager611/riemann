#!/bin/bash
# full low spectra (both sectors, all eigenvalues) of QW_lambda^N for eigenvalue counts; one process at a time
cd $(git rev-parse --show-toplevel)/Riemann/Deep/ACLGFals/code
OUT=${RIEMANN_PATH_41FFC23967:-input-41ffc23967.jsonl}
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
for spec in "5 256 240" "10 320 240" "16 416 240" "20 512 240" "25 608 300" "30 704 300"; do
  set -- $spec
  /usr/bin/time -l perl -e 'alarm 900; exec @ARGV' uv run --no-project --with python-flint==0.9.0 python3 spec_small.py $1 $3 $2 400 >> $OUT 2> ${RIEMANN_PATH_61CCDB3BC6:-input-61ccdb3bc6.time}
  echo "c=$1 N=$3 done $(date +%H:%M:%S) rss=$(rg -o '[0-9]+  maximum resident' ${RIEMANN_PATH_61CCDB3BC6:-input-61ccdb3bc6.time})" >> ${RIEMANN_PATH_C92DE7D9C7:-input-c92de7d9c7.log}
done
echo ALLDONE >> ${RIEMANN_PATH_C92DE7D9C7:-input-c92de7d9c7.log}
