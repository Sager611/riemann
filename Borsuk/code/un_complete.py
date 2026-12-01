#!/usr/bin/env python3
"""Completeness check for un_bnb.py results: for every combination of un_jobs.txt, recompute (exactly, integers) the squared
distances whose graph has maximum degree >= n + 1 and check that each has a COLOURED or NONE row (rows of kind d with a
zero entry count only with orbit_fix).  Prints per n: combinations complete / total, thresholds, and any non-decided rows.
Usage: un_complete.py JOBS RESULTS.jsonl [n ...]"""
import sys, json, gzip, itertools, collections, numpy as np
jobs = [l.split() for l in open(sys.argv[1]) if l.strip()]; res = sys.argv[2]
want_n = {int(x) for x in sys.argv[3:]} or {5, 6, 7, 8}
src = open('Borsuk/code/un_bnb.py').read(); i = src.index('def orbit'); lines = src[i:].split(chr(10)); keep = [lines[0]]
for l in lines[1:]:
    if l.startswith(' ') or not l.strip(): keep.append(l)
    else: break
rec = collections.defaultdict(dict)
for l in (gzip.open(res, 'rt') if res.endswith('.gz') else open(res)):
    try: r = json.loads(l)
    except Exception: continue
    if r.get('kind') == 'd' and not r.get('orbit_fix') and (0 in r['v1'] or 0 in r['v2']): continue
    key = (r['kind'], tuple(r['v1']), tuple(r['v2']), r['p'], r['q'])
    if r['result'] in ('COLOURED', 'NONE'): rec[key][r['s']] = r['result']
    else: rec[key].setdefault(r['s'], r['result'])
stats = collections.defaultdict(collections.Counter); missing = collections.defaultdict(list)
for kind, a1, a2, p, q in jobs:
    v1 = tuple(int(x) for x in a1.split(',')); v2 = tuple(int(x) for x in a2.split(',')); p = int(p); q = int(q); n = len(v1)
    if n not in want_n: continue
    ns = {'np': np, 'itertools': itertools, 'kind': kind, 'n': n}; exec(chr(10).join(keep), ns)
    X = np.vstack([q * ns['orbit'](v1), p * ns['orbit'](v2)]).astype(np.int64); N = len(X); nr = (X * X).sum(1)
    maxdeg = collections.Counter()
    for c0 in range(0, N, 400):
        Dc = nr[c0:c0 + 400, None] + nr[None, :] - 2 * (X[c0:c0 + 400] @ X.T)
        for row in Dc:
            v, c = np.unique(row, return_counts=True)
            for s, k in zip(v.tolist(), c.tolist()):
                if k > maxdeg[s]: maxdeg[s] = k
    need = sorted(s for s, k in maxdeg.items() if s > 0 and k >= n + 1)
    got = rec.get((kind, v1, v2, p, q), {})
    miss = [s for s in need if got.get(s) not in ('COLOURED', 'NONE')]
    stats[n]['combos'] += 1; stats[n]['thresholds'] += len(need); stats[n]['none'] += sum(1 for s in need if got.get(s) == 'NONE')
    if miss: missing[n].append(((kind, a1, a2, p, q), miss[:6], [got.get(s) for s in miss[:6]]))
    else: stats[n]['complete'] += 1
for n in sorted(stats):
    st = stats[n]; print('n=%d complete %d/%d combos; thresholds %d (NONE %d)' % (n, st['complete'], st['combos'], st['thresholds'], st['none']))
    for m in missing[n][:4]: print('   incomplete', m)
    bad = [m for m in missing[n] if any(x not in (None,) for x in m[2])]
    if bad: print('   non-decided rows:', bad[:4])
