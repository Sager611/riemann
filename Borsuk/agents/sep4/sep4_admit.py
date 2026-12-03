"""sep4_admit.py (agent sep4): E1 admission of rule SEP4 on the exact Open4 sets (crux3 cert/, ub_exact/).
Per set: r, weights, min contact distance, SEP4-1 / SEP4c(1/2) at T = 0.99, 0.97, 0.95, and (n <= VMAX) the values
val_COL (least t with G_t 5-colourable) and val_SEP4-1, val_SEP4c (least t with the rule colouring X).  numerical (float graph).
Usage: sep4_admit.py OUT.jsonl [VMAX]"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sep4lib as S
OUT = sys.argv[1]; VMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 1300
done = set()
if os.path.exists(OUT):
    for line in open(OUT):
        done.add(json.loads(line)['name'])
sets = [B for B in S.load_open4() if B['name'] not in done]
with open(OUT, 'a') as fo:
    for B in sets:
        t0 = time.time(); X = B['Xf']; n = len(X); m = 4
        lam = S.weights(X[:4]); dcc = min(np.linalg.norm(X[a] - X[b]) for a in range(4) for b in range(a))
        pairs = S.far_pairs(X, 0.84 if n <= VMAX else 0.95)
        diam = float(pairs[2].max()) if len(pairs[2]) else 0.0
        rec = dict(name=B['name'], r=B['rf'], n=n, w=[round(float(v), 4) for v in lam], dmin_cc=round(float(dcc), 4), diam=diam)
        for T in (0.99, 0.97, 0.95):
            rec['SEP4_1@%g' % T] = S.sep4_test(X, m, T, 0.0, pairs)[0]
            rec['SEP4c@%g' % T] = S.sep4_test(X, m, T, 0.5, pairs)[0]
        if n <= VMAX:
            rec['val_COL'] = round(S.value(lambda t: S.col_test(X, t, pairs), lo=0.84), 5)
            rec['val_SEP4_1'] = round(S.value(lambda t: S.sep4_test(X, m, t, 0.0, pairs)[0], lo=0.84), 5)
            rec['val_SEP4c'] = round(S.value(lambda t: S.sep4_test(X, m, t, 0.5, pairs)[0], lo=0.84), 5)
        rec['sec'] = round(time.time() - t0, 1)
        print(json.dumps(rec), flush=True); fo.write(json.dumps(rec) + '\n'); fo.flush()
