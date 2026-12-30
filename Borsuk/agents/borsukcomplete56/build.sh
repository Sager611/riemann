#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p work
for n in 5 6; do
  "${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -Wshadow -Werror -O3 -DN_DIM="$n" sample.cpp -o "work/run$n"
done
"${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -Wshadow -Werror -O3 check.cpp -o work/check
