#!/bin/bash
# kill_all_q.sh: stop queues q3 (band B part) and qE2, clean unfinished certificate outputs and stale locks (agent dr5)
for i in 1 2; do pkill -f 'agents/dr5/q3.txt'; pkill -f 'agents/dr5/qE2.txt'; pkill -f 'agents/dr5/out/aggB_'; pkill -f 'agents/dr5/export_tree.py'; pkill -f 'agents/dr5/export_cover.py'; pkill -f 'agents/dr5/ref_check.py'; sleep 2; done
C=Borsuk/agents/dr5/aws/cert
for f in $C/DR5TREE_*.txt; do b=${f%.txt}; test -s $b.ok || rm -f $f $b.log $b.chk; done
for f in $C/DR5COVER_*.part*.txt; do test -s $f.done || rm -f $f $f.log; done
rm -rf $C/locks
