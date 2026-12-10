cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/open5
for c in m3c h3 p2; do
  for f in $(uv run --no-project --with numpy python $O/d5frames.py $O/kkm/d5/d5_$c.json $O/kkm/d5/eq_$c); do
    KKM_SLACK=1e-7 OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" uv run --no-project --with numpy --with scipy python $O/kkm_block.py $f given 32 5 0.0005 ${f%.json}_sol.json 2>/dev/null | python3 -c "import sys,json
for l in sys.stdin:
  if l.startswith('{'): d=json.loads(l); print('$c', '$f'.split('_')[-1], d['r'], 'tau', d['tau'], d['sec'])"
  done
done
