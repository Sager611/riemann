"""anat.py (agent t4dep): active double normals of a (coloured) power diagram rule at a configuration (numerical)."""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, starts, omega_parts, maxdist
from cpd import pieces
q = [float(v) for v in sys.argv[1].split(',')]; X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r)
th = np.load(sys.argv[2])
if th.shape[1] == 6: col = [int(v) for v in th[:, 5]]; th = th[:, :5]
else: col = list(range(len(th)))
P = pieces(th, col, cen, r2, A0, b0); U = starts(48, 3); nb = len(r2)
names = ['ball0', 'q1', 'q2', 'q3', 'q4']
print('contacts', np.round(X, 4).tolist(), 'r', round(r, 5))
def act(B, idx, lam, p):
    s = []
    for i in range(nb):
        sl = r2[i] - np.sum((p - cen[i]) ** 2)
        if lam[i] > 1e-7: s.append(f'{names[i]}(l={lam[i]:.3f})')
    for h in range(B.nh):
        if lam[nb + h] > 1e-7: s.append(('zT' if h == 0 else f'vs{idx[h]}') + f'(l={lam[nb + h]:.3f})')
    return ' '.join(s)
for k in range(5):
    M = [m for m in range(len(col)) if col[m] == k]
    for ia in range(len(M)):
        for ib in range(ia, len(M)):
            a, b = M[ia], M[ib]; (BA, ia_), (BB, ib_) = P[a], P[b]
            best, out = maxdist(BA, BB, U)
            if out is None: continue
            mA = nb + BA.nh; seen = []
            for row in out[np.argsort(-out[:, 0])]:
                w = row[0]
                if w < best - 0.01: break
                u = row[1:5]
                if any(np.linalg.norm(u - u2) < 1e-4 for u2 in seen): continue
                seen.append(u); x, y = row[5:9], row[9:13]
                print(f'col {k} pieces {a},{b} w={w:.5f} x={np.round(x, 3).tolist()} [{act(BA, ia_, row[13:13 + mA], x)}]  y={np.round(y, 3).tolist()} [{act(BB, ib_, row[13 + mA:], y)}]')
