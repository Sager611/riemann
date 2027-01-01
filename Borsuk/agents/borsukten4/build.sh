#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p work
"${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -Wshadow -Werror -O3 -fPIC -shared local.cpp ../borsukweight4/pair.cpp ../borsukweight4/fan.cpp -o work/local.so
ln -sf local.so work/fan.so
