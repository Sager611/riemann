cd Borsuk/agents/normal4
a() { RR=$2 SCREEN=1 OUT=aws/x4_$1 $PY xang.py sets4/$1.npy 60 > aws/x4_$1.out 2>&1; }
( a lift_neardeg_0903 0.3333333333333333; a crux4_k6seed 0.3333333333333333; a ballseed_reg_0.3 0.3 ) &
( a lift_neardeg_0885 0.3333333333333333; a lift_crux4_0875 0.3333333333333333; a ballseed_short_0.365 0.365 ) &
( a lift_neardeg_fam_0886 0.3333333333333333; a ballseed_neardeg 0.3333333333333333; a ballseed_third 0.3333333333333333 ) &
wait; echo done