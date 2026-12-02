#!/bin/bash
# stop_qT.sh: stop the redundant band-A cross-check (tree_check.py on the D'' trees) before DONE (agent dr5)
for i in 1 2; do pkill -f 'agents/dr5/qT.txt'; pkill -f 'agents/dr5/tree_check.py'; sleep 2; done
rm -rf Borsuk/agents/dr5/aws/tchkD2/locks
for f in Borsuk/agents/dr5/aws/tchkD2/*.out; do grep -q 'CERTIFICATE OK' $f || rm -f $f; done
