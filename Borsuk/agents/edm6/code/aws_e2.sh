#!/bin/bash
# edm6 E2: complete enumeration of circulants Cay(Z_N, +-S) with omega <= 5 and alpha <= 4 for N = 61..87 (R(5,6) <= 85 window). 6 streams.
cd ~/riemann
O=Borsuk/agents/edm6/aws/e2
mkdir -p $O
gcc -O2 -o $O/circ_enum Borsuk/agents/edm6/code/circ_enum.c
run() { for N in "$@"; do timeout 80000 $O/circ_enum $N 5 4 > $O/c4_$N.txt 2> $O/c4_$N.err; done; }
run 61 67 73 79 85 &
run 62 68 74 80 86 &
run 63 69 75 81 87 &
run 64 70 76 82 &
run 65 71 77 83 &
run 66 72 78 84 &
wait
