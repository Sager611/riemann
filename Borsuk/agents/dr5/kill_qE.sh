#!/bin/bash
# kill_qE.sh: stop the export queue qE (tree exports switch to DR5TREE 2) (agent dr5)
for i in 1 2; do pkill -f 'agents/dr5/qE.txt'; pkill -f 'agents/dr5/export_tree.py'; pkill -f 'agents/dr5/export_cover.py'; sleep 2; done
rm -f Borsuk/agents/dr5/aws/cert/DR5TREE_*.txt Borsuk/agents/dr5/aws/cert/DR5TREE_*.log
for f in Borsuk/agents/dr5/aws/cert/DR5COVER_*.part*.txt; do test -s $f.done || rm -f $f $f.log; done
