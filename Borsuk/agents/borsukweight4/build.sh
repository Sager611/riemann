#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p work
"${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -Wshadow -Werror -O3 -fPIC -shared fan.cpp pair.cpp analytic.cpp outer.cpp -o work/fan.so
