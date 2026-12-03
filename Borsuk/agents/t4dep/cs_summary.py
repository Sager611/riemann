import json, glob, sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
from t4dlib import tet
res = {}
for f in sorted(glob.glob('Borsuk/agents/t4dep/aws/' + (sys.argv[1] if len(sys.argv) > 1 else 'cs1') + '_*.jsonl')):
    tag = f.split('_', 1)[1].split('.')[0]
    R = [json.loads(l) for l in open(f)]
    if not R: continue
    vals = sorted(R, key=lambda d: d['val'])
    best = vals[0]
    print(tag, 'n', len(R), 'r', round(best['r'], 4), 'best', round(best['val'], 5), best['kind'], 'K', best['K'], 'next', [round(v['val'], 4) for v in vals[1:6]])
    res[tag] = best

