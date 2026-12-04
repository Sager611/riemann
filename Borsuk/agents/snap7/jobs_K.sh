#!/bin/bash
# snap7 batch K (P4): feasible-homothety lower bounds lam_lb (SNAP+) on random row-4 / row-5 configurations. Numerical.
cd ~/riemann
pkill -f "cegar8.py" 
O=Borsuk/agents/snap7/aws
S=Borsuk/agents/snap7/plus_lb2.py
for r in 0.29 0.31 0.33 0.35 0.37; do $PY $S 4 $r 400 0.15 1 > $O/K_4_${r}_n15.jsonl 2>&1 & done
for r in 0.30 0.34 0.36; do $PY $S 4 $r 400 0.35 2 > $O/K_4_${r}_n35.jsonl 2>&1 & done
for r in 0.32 0.36 0.40; do $PY $S 5 $r 300 0.15 3 > $O/K_5_${r}_n15.jsonl 2>&1 & done
$PY $S 5 0.38 300 0.35 4 > $O/K_5_0.38_n35.jsonl 2>&1 &
wait
