cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/open5
for spec in "1/20 0 33/50 p2b" "-1/20 0 31/50 m2b" "1/10 0 17/25 p3b" "-1/10 0 3/5 m3b" "1/10 0 69/100 p3c" "-1/10 0 61/100 m3c"; do
  set -- $spec
  uv run --no-project --with numpy python $O/d5conf.py $1 $2 $3 $O/kkm/d5/d5_$4.json | tail -1
  KKM_SLACK=1e-7 OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" uv run --no-project --with numpy --with scipy python $O/kkm_block.py $O/kkm/d5/d5_$4.json given 32 5 0.0005 $O/kkm/d5/sol_$4_given_g0.0005.json 2>/dev/null | python3 -c "import sys,json
for l in sys.stdin:
  if l.startswith('{'): d=json.loads(l); print('   ', '$4', d['r'], d['frame'], 'gamma', d['gamma'], 'tau', d['tau'], d['sec'])"
done
