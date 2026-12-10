#!/bin/bash
# T3: exact single-configuration certificates (powone.py -> powone_check.py)
cd $(git rev-parse --show-toplevel)
mkdir -p Borsuk/agents/p7cert/one
run() { # conf tag W cell
  local conf=$1 tag=$2 W=$3 cell=$4
  local out=Borsuk/agents/p7cert/one/${tag}_c${cell}.txt
  OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" uv run --no-project --with numpy --with scipy python Borsuk/agents/p7cert/powone.py $conf $cell $W -1 $out.h > /dev/null 2>&1
  for k in 0 2 4 6; do OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" uv run --no-project --with numpy --with scipy python Borsuk/agents/p7cert/powone.py $conf $cell $W $k $out.$k 2>/dev/null | tail -1; done
  cat $out.h $out.0 $out.2 $out.4 $out.6 > $out; rm -f $out.h $out.0 $out.2 $out.4 $out.6
  python3 Borsuk/agents/p7cert/powone_check.py $out 2>&1 | tail -1
}
WF="0,-1442/100000,0,22324/100000,22323/100000"
WV="0,-1372/100000,-10228/100000,-2808/100000,-11246/100000"
for c in 0 1 2 3 4; do run Borsuk/agents/p7cert/powfals_DR.json fals "$WF" $c; done
for c in 0 1 2 3 4; do run Borsuk/agents/p7cert/conf_vshape.json vshape "$WV" $c; done
echo done
