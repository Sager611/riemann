#!/usr/bin/env python3
"""Evidence digest for the harsh methodology reviewer (Adrian, 2026-12-01): writes Borsuk/.scratch/review_digest.md."""
import re, os, glob, json, collections, datetime, subprocess
B = 'Borsuk/'
out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))
P('# Evidence digest for the methodology review —', datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC'))
P('')
P('## Objective and rules')
P('- Goal (Adrian, 29 Nov 2026): for each n in {4,5,6,7,8} prove or disprove Borsuk: every bounded X in R^n with diam > 0 splits into n+1 parts of smaller diameter. A dimension counts only when Lean-checked. DONE = all five settled. No dimension is settled yet.')
P('- Disproof = explicit finite set with exact coordinates whose diameter graph is not (n+1)-colourable (DRAT/exhaustive certificate). Proof = rigorous with exact computer steps.')
P('- Rules: never assume a dead end without proof; falsify before improving; exploration share 3 of 8 scouts on remote fields; work loop: pick one tree node, stay until theorem/barrier/clean negative.')
P('- Resources: local Mac (10 CPUs, 300 MB cap per process); since 1 Dec 15:40 UTC AWS (computations only, never agents): spot 192 vCPU + on-demand 32 + 64 vCPU, ~$7/h.')
P('')
P('## Field context (state of the art, as recorded by the agent)')
P('- Counterexamples known in dimension >= 9 (OpenAI preprint #156: RP^3 embedded in trace-one Sym_4 = R^9, topological argument; before: 64 Jenrich, 65 Bondarenko). Open: 4 <= n <= 8.')
P('- n = 4: best bounds 5 <= b(4) <= 6 (Chalmers arXiv:2611.17375 Lean, Tolmachev arXiv:2611.16775). Finite subsets of spheres in R^4: open (Kupavskii arXiv:1306.3910 gives 4 parts when r > D/sqrt2).')
P('- n = 5..8: b(n) upper bounds far above n+1 (e.g. b(7) <= 45).')
P('')
# rounds: dates and nodes
rounds = {}
for f in sorted(glob.glob(B + 'rounds/R*.md')):
    t = open(f).read(); rid = os.path.basename(f)[:-3]
    m = re.search(r'Date:\s*([0-9-]+)', t); d = m.group(1) if m else '?'
    m2 = re.search(r'Nodes?:\s*([^\n]+)', t); nodes = m2.group(1) if m2 else ''
    title = t.split(chr(10))[0].lstrip('# ').strip()
    rounds[rid] = (d, nodes, title, len(t))
P('## Timeline: first commit of each round file (UTC), title')
when = {}
for rid in sorted(rounds):
    o = subprocess.run(['git', 'log', '--diff-filter=A', '--format=%ad', '--date=format-local:%Y-%m-%d %H:%M', '--', B + 'rounds/%s.md' % rid], capture_output=True, text=True, env=dict(os.environ, TZ='UTC')).stdout.strip().split(chr(10))
    when[rid] = o[-1] if o and o[-1] else '?'
for rid in sorted(rounds): P('- %s %s — %s' % (rid, when[rid], rounds[rid][2][:110]))
perday = collections.Counter(w[:10] for w in when.values())
P('- rounds per day:', ', '.join('%s: %d' % kv for kv in sorted(perday.items())))
tree = open(B + 'TREE.md').read(); noderounds = {}
for row in tree.split(chr(10)):
    c = [x.strip() for x in row.split('|')]
    if len(c) >= 7 and re.fullmatch(r'[PDQ][0-9]+b?', c[1] or ''):
        rs = set()
        for a, b2 in re.findall(r'R(\d{3})(?:[–-]R(\d{3}))?', c[5]):
            lo = int(a); hi = int(b2) if b2 else lo
            rs.update(range(lo, hi + 1))
        noderounds[c[1]] = (len(rs), c[3][:60])
P('- rounds listed per tree node (TREE.md rounds column, ranges expanded): ' + ', '.join('%s %d [%s]' % (k, v[0], v[1]) for k, v in sorted(noderounds.items(), key=lambda kv: -kv[1][0])))
pern = collections.Counter()
for rid, (d, nodes, title, L) in rounds.items():
    for tok in re.findall(r'\b([PDQ][0-9]+b?)\b', nodes): pern[tok] += 1
P('- rounds naming each node:', ', '.join('%s %d' % kv for kv in pern.most_common()))
P('- rounds with no Nodes line:', ', '.join(r for r, v in rounds.items() if not v[1]))
P('')
P('## Compute effort by search family (branch-and-bound lens logs only; CPU-hours)')
fam = collections.defaultdict(lambda: [0.0, 0, collections.Counter()])
for fn in [B + '.scratch/bnb.jsonl'] + glob.glob(B + '.scratch/aws*/bnb.jsonl'):
    if not os.path.exists(fn): continue
    for l in open(fn):
        try: r = json.loads(l)
        except Exception: continue
        k = r.get('tag', '?').split('_')[0]; fam[k][0] += (r.get('sec') or 0) / 3600; fam[k][1] += 1; fam[k][2][r.get('result')] += 1
for k, (h, c, res) in sorted(fam.items(), key=lambda kv: -kv[1][0]):
    P('- %s: %.1f CPU-h, %d lenses, %s' % (k, h, c, dict(res)))
P('- (earlier local CEGAR/SAT/tabu work, R001-R057, is not in these logs; it ran on the 10-CPU Mac for ~3 days)')
P('')
P('')
P('## Active Orca agents (parallel tree search since 2026-12-01 21:56 UTC; brief title + STATUS.md head)')
_act = set(k.replace('borsuk-', '') for k in json.load(open(B + '.scratch/agents.json'))) if os.path.exists(B + '.scratch/agents.json') else None
_closed = []
for a in sorted(glob.glob(B + 'agents/*/BRIEF.md')):
    name = a.split('/')[-2]; title = open(a).readline().strip()
    st_ = open(B + 'agents/%s/STATUS.md' % name).read().split(chr(10)) if os.path.exists(B + 'agents/%s/STATUS.md' % name) else ['(no STATUS)']
    if _act is not None and name not in _act:
        _closed.append('%s (%s)' % (name, st_[0].strip())); continue
    P('- **%s** — %s' % (name, title.lstrip('# ')))
    for l in st_[:8]:
        if l.strip(): P('    ' + l[:260])
if _closed: P('- Closed agents (tabs closed, not active capacity; results integrated in rounds): ' + ', '.join(_closed))
P('')
P('## Dependency ledger, all dimensions n = 4–8 (Borsuk/LEDGER.md, verbatim)')
out.append(open(B + 'LEDGER.md').read())
P('')
P('## Exploration tree (Borsuk/TREE.md node rows; round index omitted)')
out.extend([l for l in open(B + 'TREE.md').read().split(chr(10)) if re.match(r'^\| [PDQ][0-9]+b? \|', l) or l.startswith('#')])
P('')
P('## Barriers (Borsuk/NOGO.md, verbatim)')
out.append(open(B + 'NOGO.md').read())
P('')
st = open(B + 'STATUS.md').read()
P('## STATUS header and the last 45 decisions (Borsuk/STATUS.md)')
head, _, dec = st.partition('## Decisions')
out.append(head.strip())
dl = [l for l in dec.split(chr(10)) if l.startswith('- ')]
P('Decisions total:', len(dl))
out.extend(dl[-45:])
open(B + '.scratch/review_digest.md', 'w').write(chr(10).join(out) + chr(10))
print('digest chars', len(chr(10).join(out)), 'rounds', len(rounds))
