cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/open5; mkdir -p $O/kkm/d5
for spec in "1/40 0 63/100 p1" "-1/40 0 8/13 m1" "1/20 0 16/25 p2" "-1/20 0 3/5 m2" "0 1/40 63/100 q1" "0 -1/40 8/13 n1"; do
  set -- $spec
  uv run --no-project --with numpy python $O/d5conf.py $1 $2 $3 $O/kkm/d5/d5_$4.json | tail -1
  for fr in given pow; do
    KKM_SLACK=1e-7 OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" uv run --no-project --with numpy --with scipy python $O/kkm_block.py $O/kkm/d5/d5_$4.json $fr 24 3 0.002 $O/kkm/d5/sol_$4_$fr.json 2>/dev/null | python3 -c "import sys,json
for l in sys.stdin:
  if l.startswith('{'): d=json.loads(l); print('   ', '$4', d['r'], d['frame'], 'gamma', d['gamma'], 'tau', d['tau'], d['sec'])"
  done
done
