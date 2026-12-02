#!/bin/bash
# kill_q9.sh: stop the D'' v1/v2 tree_check runs (superseded by the export pipeline) (agent dr5)
for i in 1 2; do pkill -f 'agents/dr5/q9.txt'; pkill -f 'agents/dr5/tree_check.py'; pkill -f 'agents/dr5/c0job.sh'; sleep 2; done
