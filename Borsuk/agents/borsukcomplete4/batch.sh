#!/bin/bash
set -eu
mkdir -p data work
cxx="-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off"
for f in grow level audit replayfit;do c++ $cxx "$f.cpp" -o "work/$f";done
while read -r name;do
    kind=${name%-*}
    seed=${name##*-}
    if [[ ! -s work/$name-16384.n || ! -s data/$name-16384.col ]];then
        python3 map.py "$kind" "$seed" 1536 4096 8192 16384 >"work/$name.log"
        python3 freeze.py "$name" >"work/$name.freeze"
    fi
    if [[ ! -s work/$name.lower ]];then
        python3 lower.py "$name" >work/lower.tmp
        mv work/lower.tmp "work/$name.lower"
    fi
    echo "$name" "$(cat work/$name-16384.n)" "$(cut -d' ' -f2 work/$name.lower)"
done <seeds.txt
while read -r name;do cat "work/$name.lower"; done <seeds.txt >lower.tsv
wc -l lower.tsv
