"""pdopt.py (agent t4dep): NUMERICAL best 5-cell power diagram (affine max rule) on a four-contact outer body.
Cells k = 0..4: C_k = Omega cap {l_k >= l_j for all j}, l_k(x) = a_k.x + b_k (x in R^4; H = e4-perp, z = x4).
Minimax over the 25 parameters by sequential LP (trust region) with envelope-theorem gradients of double-normal widths.
Usage: pdopt.py q01,q02,q03,q12,q13,q23 INIT ITERS [NSTART]   INIT = t4:C:lam | file.npy"""
import sys, json, time, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, Body, starts, omega_parts
def cells_of(theta, cen, r2, A0, b0):
    """theta: 5x5 array rows (a_k (4), b_k). Returns per cell (A, b, rule-row index map)."""
    out = []
    for k in range(5):
        rows, bs, idx = [A0[0]], [b0[0]], [None]
        for j in range(5):
            if j == k: continue
            rows.append(theta[j, :4] - theta[k, :4]); bs.append(theta[k, 4] - theta[j, 4]); idx.append(j)
        out.append((np.array(rows), np.array(bs), idx))
    return out
def evaluate(theta, cen, r2, A0, b0, U, keep=0.03):
    """returns max, per-cell max, list of (width, cell, grad wrt theta (25,), u)"""
    acts = []; cm = []
    nb = len(r2)
    for k, (A, b, idx) in enumerate(cells_of(theta, cen, r2, A0, b0)):
        best, out, s = Body(cen, r2, A, b).diam(U)
        cm.append(best)
        if out is None: continue
        m = nb + len(b)
        seen = []
        for row in out:
            w = row[0]
            if not np.isfinite(w) or w < best - keep: continue
            u = row[1:5]
            if any(abs(w - w2) < 1e-7 and np.linalg.norm(u - u2) < 1e-5 for w2, u2 in seen): continue
            seen.append((w, u))
            x, y = row[5:9], row[9:13]; lx, ly = row[13:13 + m], row[13 + m:13 + 2 * m]
            g = np.zeros((5, 5))
            for h in range(1, len(b)):      # rule halfspaces (index 0 = frame z <= ZT)
                j = idx[h]; lam_x, lam_y = lx[nb + h], ly[nb + h]
                # slack = l_k(p) - l_j(p): d/da_k = p, d/da_j = -p, d/db_k = 1, d/db_j = -1
                for lamv, p in ((lam_x, x), (lam_y, y)):
                    g[k, :4] += lamv * p; g[j, :4] -= lamv * p; g[k, 4] += lamv; g[j, 4] -= lamv
            acts.append((w, k, g.ravel(), u))
    return max(cm), cm, acts
def slp(theta, cen, r2, A0, b0, iters, nst=24, delta=0.02, log=True):
    U = starts(nst, 7); extra = []
    val, cm, acts = evaluate(theta, cen, r2, A0, b0, U)
    for it in range(iters):
        Ue = np.vstack([U] + [a[3][None] for a in acts]) if acts else U
        W = np.array([a[0] for a in acts]); G = np.array([a[2] for a in acts]); n = G.shape[1]
        # LP: min t  s.t. W + G d <= t, |d| <= delta
        c = np.r_[np.zeros(n), 1.0]; Aub = np.c_[G, -np.ones(len(W))]; bub = -W
        sc = np.repeat(np.maximum(np.linalg.norm(theta[:, :4], axis=1), 0.3), 5)   # per-row scale: boundary motion ~ delta
        res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(-delta * s_, delta * s_) for s_ in sc] + [(None, None)], method='highs')
        if res.status != 0: delta *= 0.5; continue
        d = res.x[:n].reshape(5, 5); th2 = theta + d
        v2, cm2, acts2 = evaluate(th2, cen, r2, A0, b0, Ue)
        if v2 < val - 1e-9:
            theta, val, cm, acts = th2, v2, cm2, acts2; delta = min(delta * 1.5, 0.2)
        else:
            delta *= 0.5
            # refresh the active set with the new local maxima found at the trial point (they matter for the model)
            _, _, acts_new = evaluate(theta, cen, r2, A0, b0, np.vstack([Ue] + [a[3][None] for a in acts2]))
            acts = acts_new
        if log and it % 10 == 0: print(it, round(val, 6), np.round(cm, 5).tolist(), 'delta', round(delta, 5), flush=True)
        if delta < 1e-7: break
    return theta, val, cm
def init_t4(X, C, lam):
    th = np.zeros((5, 5)); th[0] = [0, 0, 0, -lam, lam * C]
    for i in range(4): th[1 + i, :3] = X[i]
    return th
if __name__ == '__main__':
    q = [float(v) for v in sys.argv[1].split(',')]; X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r)
    init = sys.argv[2]; iters = int(sys.argv[3]); nst = int(sys.argv[4]) if len(sys.argv) > 4 else 24
    if init.startswith('t4:'): _, C, lam = init.split(':'); th = init_t4(X, float(C), float(lam))
    else: th = np.load(init)
    print(json.dumps({'q': q, 'r': round(r, 6), 'lam': np.round(lw, 4).tolist()}), flush=True)
    t0 = time.time(); v0, cm0, _ = evaluate(th, cen, r2, A0, b0, starts(nst, 7)); print('init', round(v0, 6), np.round(cm0, 5).tolist(), flush=True)
    th, val, cm = slp(th, cen, r2, A0, b0, iters, nst)
    print('final', round(val, 6), np.round(cm, 5).tolist(), 'time', round(time.time() - t0, 1))
    out = sys.argv[5] if len(sys.argv) > 5 else None
    if out: np.save(out, th)
    print('theta', json.dumps(np.round(th, 6).tolist()))
