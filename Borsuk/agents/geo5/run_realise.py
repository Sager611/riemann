"""run_realise.py (agent geo5): realise.solve on every system of a jsonl file (optionally a line range); m = 4 systems use clusters
[[0],[1],[2],[3,4]] (anchored colour 3 = the merged pair).  Usage: run_realise.py T FILE STARTS OUT [I0 I1]"""
import sys, json, time
import numpy as np
sys.path.insert(0, '.')
from realise import solve, unpack
T = float(sys.argv[1]); fn = sys.argv[2]; starts = int(sys.argv[3]); out = sys.argv[4]
R = [json.loads(l) for l in open(fn)]
i0, i1 = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, len(R))
CL = {5: None, 4: [[0], [1], [2], [3, 4]], 3: [[0], [1], [2, 3, 4]]}
with open(out, 'w') as fo:
    for idx in range(i0, min(i1, len(R))):
        rec = R[idx]; m = rec.get('m', 5)
        t0 = time.time(); b = solve(rec, T, starts=starts, seed=idx, clusters=CL[m])
        if b is None: res = {'idx': idx, 'k': rec['k'], 'm': m, 'best_t': None}
        else:
            t, z, s, rep = b; P, lam, r, X, _ = unpack(z, rec['k'])
            res = {'idx': idx, 'k': rec['k'], 'm': m, 'F': rec['F'], 'edges': rec['edges'], 'best_t': float(t), 'r': float(r),
                   'lam': [float(x) for x in lam], 'z': [float(x) for x in z], 'rep': [[i, a, c] for (i, a), c in rep.items()]}
        fo.write(json.dumps(res) + '\n'); fo.flush()
        print(idx, rec['k'], m, rec['F'], 'best_t', None if b is None else round(b[0], 5), '%.1fs' % (time.time() - t0), flush=True)

