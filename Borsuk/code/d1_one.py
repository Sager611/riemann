#!/usr/bin/env python3
"""Run the original subset CEGAR (d1_cegar.run, eager compatibility clauses) for ONE open D1 threshold (stable index into
the sorted list of 'hard' thresholds not resolved in d10_cegar.out).  Usage: python d1_one.py INDEX TL"""
import os as _paths_os
import sys, json, os
sys.path.insert(0, 'Borsuk/code')
import d1, d1_cegar
idx, TL = int(sys.argv[1]), int(sys.argv[2])
todo = []
for line in open((_paths_os.environ.get('RIEMANN_PATH_B73F000358', 'input-b73f000358.jsonl'))):
    r = json.loads(line)
    for b in r.get('bad', []): todo.append((r['set'], b['key'], b['s']))
done = set()
for line in open((_paths_os.environ.get('RIEMANN_PATH_A4DF059A85', 'input-a4df059a85.out'))):
    try: r = json.loads(line)
    except Exception: continue
    if r.get('result') == 'UNSAT': done.add((r['set'], round(r['s'], 4)))
todo = [t for t in sorted(todo) if (t[0], round(t[2], 4)) not in done]
name, key, sv = todo[idx]
g = name.split(':')[0]
for nm, field, pts, vt in d1.sets_for(g):
    if nm == name:
        d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]
        fv = lambda k, wf=wf: (lambda ab: ab[0] + ab[1] * wf)(d1.unkey(k))
        out = d1_cegar.run(name, X, key, fv, tl=TL); out['index'] = idx
        print(json.dumps(out), flush=True)
        with open((_paths_os.environ.get('RIEMANN_PATH_B5FBACD65F', 'input-b5fbacd65f.jsonl')), 'a') as f: f.write(json.dumps(out) + '\n')
        break
