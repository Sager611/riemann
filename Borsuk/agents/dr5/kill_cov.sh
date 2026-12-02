#!/bin/bash
# kill_cov.sh: stop the float-cover tasks (coverbb2.py) of agent dr5
for i in 1 2; do pkill -f 'agents/dr5/coverbb2.py'; sleep 2; done
