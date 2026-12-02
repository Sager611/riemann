#!/bin/bash
# kill_qB.sh: stop the band-B queue (export code updated: active-set LPs, lazy exact rows), clean unfinished outputs and locks (agent dr5)
for i in 1 2; do pkill -f 'agents/dr5/qB.txt'; pkill -f 'agents/dr5/out/aggB2_'; sleep 2; done
C=Borsuk/agents/dr5/aws/certB
for f in $C/DR5TREE_*.txt; do b=${f%.txt}; test -s $b.ok || rm -f $f $b.log $b.chk; done
for f in $C/DR5COVER_*.part*.txt; do test -s $f.done || rm -f $f $f.log; done
rm -rf $C/locks
