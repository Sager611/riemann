#!/usr/bin/env python3
"""Unequal K3-blow-ups of G13: remove one vertex from blocks in REM (list). Usage: mk_sub.py REM(comma) OUT.jsonl NAME"""
import sys, json
sys.path.insert(0, 'code')
from graphs import g13, blowup, alpha, omega
rem = [int(x) for x in sys.argv[1].split(',')] if sys.argv[1] else []
N, E = blowup(*g13(), 3)
drop = {3 * b + 2 for b in rem}
keep = [v for v in range(N) if v not in drop]; idx = {v: i for i, v in enumerate(keep)}
E2 = [(idx[a], idx[b]) for a, b in E if a in idx and b in idx]
rec = {'name': sys.argv[3], 'nv': len(keep), 'edges': [list(e) for e in E2], 'orig': keep}
open(sys.argv[2], 'w').write(json.dumps(rec) + '\n')
print(json.dumps({'name': sys.argv[3], 'N': len(keep), 'E': len(E2), 'alpha': alpha(len(keep), E2), 'omega': omega(len(keep), E2)}))
