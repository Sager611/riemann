cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/open5
for spec in "-3/20 0 121/200 h9" "-1/8 0 61/100 h10" "-7/40 0 3/5 h11" "-1/8 0 123/200 h12"; do
  set -- $spec
  uv run --no-project --with numpy python $O/d5conf.py $1 $2 $3 $O/kkm/d5/d5_$4.json | tail -1
  KKM_SLACK=1e-7 OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" uv run --no-project --with numpy --with scipy python $O/kkm_block.py $O/kkm/d5/d5_$4.json given 32 5 0.0005 $O/kkm/d5/sol_$4_given_g0.0005.json 2>/dev/null | python3 -c "import sys,json
for l in sys.stdin:
  if l.startswith('{'): d=json.loads(l); print('   ', '$4', d['r'], d['frame'], 'gamma', d['gamma'], 'tau', d['tau'], d['sec'])"
done
