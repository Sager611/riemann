"""cpd.py (agent t4dep): NUMERICAL coloured power diagrams on a four-contact outer body.
Sites m = 0..K-1 with affine l_m(x) = a_m.x + b_m and colour c_m in 0..4. Colour class k = union of pieces
P_m = Omega cap {l_m >= l_j for all j with c_j != k} (c_m = k); diam(class) = max over piece pairs of maxdist.
Minimax over all site parameters by sequential LP (trust region), envelope-theorem gradients.
Usage: cpd.py q01,..,q23 INIT.npy SPLIT ITERS OUT.npy [noise seed]   SPLIT = e.g. 0,0,0,0 (extra copies of these colours)"""
import sys, json, time, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, Body, starts, omega_parts, maxdist
def pieces(theta, col, cen, r2, A0, b0):
    out = []
    for m in range(len(col)):
        rows, bs, idx = [A0[0]], [b0[0]], [None]
        for j in range(len(col)):
            if col[j] == col[m]: continue
            rows.append(theta[j, :4] - theta[m, :4]); bs.append(theta[m, 4] - theta[j, 4]); idx.append(j)
        out.append((Body(cen, r2, np.array(rows), np.array(bs)), idx))
    return out
def evaluate(theta, col, cen, r2, A0, b0, U, keep=0.03):
    K = len(col); nb = len(r2); P = pieces(theta, col, cen, r2, A0, b0); cm = [0.0] * 5; acts = []
    for k in range(5):
        M = [m for m in range(K) if col[m] == k]
        for ia in range(len(M)):
            for ib in range(ia, len(M)):
                a, b = M[ia], M[ib]; (BA, ia_), (BB, ib_) = P[a], P[b]
                best, out = maxdist(BA, BB, U, maxit=120)
                if out is None: continue
                cm[k] = max(cm[k], best); mA = nb + BA.nh; seen = []
                for row in out[np.argsort(-np.nan_to_num(out[:, 0], nan=-1))]:
                    if len(seen) >= 30: break
                    w = row[0]
                    if not np.isfinite(w) or w < best - keep: continue
                    u = row[1:5]
                    if any(abs(w - w2) < 1e-7 and np.linalg.norm(u - u2) < 1e-5 for w2, u2 in seen): continue
                    seen.append((w, u)); x, y = row[5:9], row[9:13]; lx, ly = row[13:13 + mA], row[13 + mA:]
                    g = np.zeros((K, 5))
                    for (site, idx, lam, p) in ((a, ia_, lx, x), (b, ib_, ly, y)):
                        for h in range(1, len(idx)):
                            j = idx[h]; lv = lam[nb + h]
                            g[site, :4] += lv * p; g[j, :4] -= lv * p; g[site, 4] += lv; g[j, 4] -= lv
                    acts.append((w, k, g.ravel(), u))
    # sanity: drop acts with nan
    return max(cm), cm, acts
def slp(theta, col, cen, r2, A0, b0, iters, nst=24, delta=0.02, log=True):
    U = starts(nst, 7); K = len(col)
    val, cm, acts = evaluate(theta, col, cen, r2, A0, b0, U)
    for it in range(iters):
        top = sorted(acts, key=lambda a: -a[0])[:48]
        Ue = np.vstack([U] + [a[3][None] for a in top]) if acts else U
        W = np.array([a[0] for a in acts]); G = np.array([a[2] for a in acts]); n = G.shape[1]
        sc = np.repeat(np.maximum(np.linalg.norm(theta[:, :4], axis=1), 0.3), 5)
        res = linprog(np.r_[np.zeros(n), 1.0], A_ub=np.c_[G, -np.ones(len(W))], b_ub=-W,
                      bounds=[(-delta * s_, delta * s_) for s_ in sc] + [(None, None)], method='highs')
        if res.status != 0: delta *= 0.5; continue
        th2 = theta + res.x[:n].reshape(K, 5)
        v2, cm2, acts2 = evaluate(th2, col, cen, r2, A0, b0, Ue)
        if v2 < val - 1e-9: theta, val, cm, acts = th2, v2, cm2, acts2; delta = min(delta * 1.5, 0.2)
        else:
            delta *= 0.5
            top2 = sorted(acts2, key=lambda a: -a[0])[:24]
            _, _, acts = evaluate(theta, col, cen, r2, A0, b0, np.vstack([Ue] + [a[3][None] for a in top2]))
        if log and it % 10 == 0: print(it, round(val, 6), np.round(cm, 5).tolist(), 'delta', round(delta, 6), flush=True)
        if delta < 1e-7: break
    return theta, val, cm
if __name__ == '__main__':
    q = [float(v) for v in sys.argv[1].split(',')]; X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r)
    th0 = np.load(sys.argv[2]); col = list(range(5)) if th0.shape[0] == 5 else None
    if th0.ndim == 2 and th0.shape[1] == 6: col = [int(v) for v in th0[:, 5]]; th0 = th0[:, :5]
    split = [int(v) for v in sys.argv[3].split(',')] if sys.argv[3] != '-' else []
    iters = int(sys.argv[4]); OUT = sys.argv[5]; noise = float(sys.argv[6]) if len(sys.argv) > 6 else 0.02
    rng = np.random.default_rng(int(sys.argv[7]) if len(sys.argv) > 7 else 0)
    th = [row for row in th0]; cc = list(col)
    for k in split:
        m = cc.index(k); new = th0[m] + noise * rng.normal(size=5) * max(np.linalg.norm(th0[m, :4]), 0.3); th.append(new); cc.append(k)
    th = np.array(th)
    print(json.dumps({'q': q, 'r': round(r, 6), 'K': len(cc), 'col': cc}), flush=True)
    t0 = time.time(); v0, cm0, _ = evaluate(th, cc, cen, r2, A0, b0, starts(24, 7)); print('init', round(v0, 6), np.round(cm0, 5).tolist(), flush=True)
    th, val, cm = slp(th, cc, cen, r2, A0, b0, iters)
    print('final', round(val, 6), np.round(cm, 5).tolist(), 'time', round(time.time() - t0, 1), flush=True)
    np.save(OUT, np.c_[th, cc])
