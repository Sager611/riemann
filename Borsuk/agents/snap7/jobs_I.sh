#!/bin/bash
# snap7 batch I: SNAP+ ratios at the row tops onto lower faces (k < m - 1). Numerical.
cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/snap7/aws
S=Borsuk/agents/snap7/snapplus3.py
$PY $S 5 3 2/5 > $O/I_5_3_top.json 2>&1 &
$PY $S 6 3 5/12 > $O/I_6_3_top.json 2>&1 &
$PY $S 6 4 5/12 > $O/I_6_4_top.json 2>&1 &
$PY $S 7 3 3/7 > $O/I_7_3_top.json 2>&1 &
$PY $S 7 4 3/7 > $O/I_7_4_top.json 2>&1 &
$PY $S 7 5 3/7 > $O/I_7_5_top.json 2>&1 &
wait
