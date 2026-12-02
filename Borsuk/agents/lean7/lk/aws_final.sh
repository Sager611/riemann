#!/bin/bash
# lean7: final assembly on the AWS box: current L7CovChk, the 15 cover modules, the soundness and real-side modules,
# L7Final (T4hAll, PowDelta5) and L7DRFinal (DRObl, Band5, Borsuk4 iff Open3, Open4, Open5(3/8)).
B=Borsuk/agents/lean7/lk/aws_build.sh
bash $B L7CovChk
(bash $B L7DRSound L7CovSound L7DRMain L7DRObl L7Final) &
(bash $B L7DRC_4 L7DRC_0 L7DRC_12) &
(bash $B L7DRC_5 L7DRC_1 L7DRC_13) &
(bash $B L7DRC_3 L7DRC_9 L7DRC_14) &
(bash $B L7DRC_6 L7DRC_8) &
(bash $B L7DRC_2 L7DRC_7) &
(bash $B L7DRC_10 L7DRC_11) &
wait
bash $B L7DRFinal
echo FINALDONE $(date -u +%FT%TZ) >> Borsuk/agents/lean7/aws/lk/BUILD.txt
