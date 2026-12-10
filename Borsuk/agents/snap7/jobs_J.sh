#!/bin/bash
# snap7 batch J: SNAP+ barrier screening, random fat configurations of row 4 (and row 5), upper bounds lam_ub. Numerical.
cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/snap7/aws
S=Borsuk/agents/snap7/plus_rand.py
$PY $S 4 0.29 40 0.15 1 > $O/J_4_029.jsonl 2>&1 &
$PY $S 4 0.31 40 0.15 2 > $O/J_4_031.jsonl 2>&1 &
$PY $S 4 0.33 40 0.15 3 > $O/J_4_033.jsonl 2>&1 &
$PY $S 4 0.35 40 0.15 4 > $O/J_4_035.jsonl 2>&1 &
$PY $S 4 0.36 40 0.08 5 > $O/J_4_036.jsonl 2>&1 &
$PY $S 5 0.38 30 0.15 6 > $O/J_5_038.jsonl 2>&1 &
wait
