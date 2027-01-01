#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p work
for file in search verify; do
  "${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -Wshadow -Werror -O3 "$file.cpp" -o "work/$file"
done
work/search 21 work/blend.bin blend
work/verify blend <work/blend.bin
work/search 23 work/pure.bin
work/verify <work/pure.bin
python3 -B mutate.py
