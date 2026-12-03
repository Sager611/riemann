#!/bin/bash
# agent kern: stop all kern jobs on the AWS box (orchestrator review 0012) after saving partial build records.
B=$HOME/l7lean/kern
OUT=$HOME/riemann/Borsuk/agents/kern/aws
cp $B/logs/BUILD.txt $OUT/t4_BUILD_partial.txt
ls $B/mods/*.olean | wc -l > $OUT/t4_olean_count.txt
for f in $B/logs/*.log; do if awk '/error/{f=1} END{exit !f}' $f; then echo $f; fi; done > $OUT/t4_errors_partial.txt
pkill -f 'aws/p7build.sh'
pkill -f 'aws_p7.sh'
pkill -f 'aws/t4build.sh'
pkill -f 'aws_t4.sh'
pkill -f 'l7lean/kern/Makefile'
sleep 2
pkill -f 'l7lean/kern/mods'
sleep 3
ps -eo etimes,args | awk '/l7lean.kern|aws_t4|aws_p7|t4build|p7build/ && !/awk/ && !/aws_stop/' | head -5
echo KILLED
