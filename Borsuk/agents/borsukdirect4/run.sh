#!/bin/bash
set -eu
mkdir -p work
c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off direct.cpp -o work/direct
python -B corpus.py
for code in 322 3277 331 333;do
  for ex in 0 1;do
    work/direct "$code-$ex-"{0,1,2,3}
  done
done >work/trials
