#!/bin/bash
set -eu
mkdir -p fits data work
for f in grow level audit support replayfit;do
 c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off "../borsukcomplete4/$f.cpp" -o "work/$f"
done
python -B sample.py >work/samples.log
