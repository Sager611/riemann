"""cfan_struct.py - structure of the best central fans (open3b): for each set, top fans (random 20000 + NM), then report
contact cells, contact depth (cos-margin to the 2nd best cell), and the five directions Q v_i in (W-angle, |W|, Pi-angle, |Pi|),
expressed relative to the contacts (W-angles 90/210/330).  Usage: cfan_struct.py NROT files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(7)
NROT = int(sys.argv[1])
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def skew(p):
    A = np.zeros((4, 4)); A[iu] = p; return A - A.T
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
for f in sys.argv[2:]:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f)
    X = X[:, :4]; D = np.sqrt(c3b.dist2(X)); I, J = np.nonzero(np.triu(D >= 0.8, 1)); dIJ = D[I, J]
    def worst_many(Qs):
        C = np.argmax(np.einsum('pd,nkd->npk', X, np.einsum('kd,ned->nke', V5, Qs)), 2)
        return np.where(C[:, I] == C[:, J], dIJ[None, :], 0).max(1)
    vals = []; Qall = []
    for s in range(0, NROT, 500):
        Qs = haar(500); vals.append(worst_many(Qs)); Qall.append(Qs)
    vals = np.concatenate(vals); Qall = np.concatenate(Qall); order = np.argsort(vals)
    res = []
    for k in order[:6]:
        Q0 = Qall[k]; fun = lambda p: float(worst_many((Q0 @ expm(skew(p)))[None])[0])
        r = minimize(fun, np.zeros(6), method='Nelder-Mead', options={'maxiter': 1500, 'initial_simplex': np.vstack([np.zeros(6), 0.05 * np.eye(6)])})
        res.append((r.fun, Q0 @ expm(skew(r.x))))
    res.sort(key=lambda t: t[0])
    print('==', f.split('/')[-1], 'n', len(X), 'best', round(res[0][0], 4), 'P_good0.95', round(float(np.mean(vals < 0.95)), 3))
    for val, Q in res[:3]:
        Dv = V5 @ Q.T          # rows Q v_i
        G = c3b.P @ Dv.T / c3b.R   # cos(contact, v_i)
        cc = np.argmax(G, 1); srt = np.sort(G, 1)
        # relabel cells: contact cells first
        line = [f'  fan {val:.4f} contact cells {cc.tolist()} depth(cos gap) {np.round(srt[:, -1] - srt[:, -2], 3).tolist()}']
        for i in range(5):
            w = Dv[i, :2]; b = Dv[i, 2:]
            line.append(f'v{i}: W {np.degrees(np.arctan2(w[1], w[0])):6.1f}/{np.linalg.norm(w):.2f} Pi {np.degrees(np.arctan2(b[1], b[0])):6.1f}/{np.linalg.norm(b):.2f}')
        print(' | '.join(line), flush=True)

