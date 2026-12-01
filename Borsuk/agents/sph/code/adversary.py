"""Adversary against the edge-plane colouring (falsify first).  Start from a random set of diametral angle THETA on S^3
and repeatedly try to kill good directed edges (q,p) (Pi-directions of N(q)-{p} miss a half-open quarter Q) by adding a
point y on C_q (<y,q> = t) inside Omega(X) whose Pi_{pq}-direction lies in Q.  Stops when no good edge can be killed
or N reaches NMAX.  Reports the number of good directed edges over time; 0 good edges would be a candidate (then check chi).
Usage: adversary.py THETA SEED NMAX"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import greedy, nrm
from edgeplane import frame
th, seed, NMAX = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed); t = np.cos(np.radians(th)); TOL = 1e-9
X, _ = greedy(th, 12, seed)
X = list(X)
def good_edges(Xa):
    G = Xa @ Xa.T; n = len(Xa); A = np.abs(G - t) < TOL; np.fill_diagonal(A, False)
    out = []
    for q in range(n):
        Nq = np.flatnonzero(A[q])
        for p in Nq:
            e1, e2 = frame(Xa[p], Xa[q])
            rest = [y for y in Nq if y != p]
            pis = np.stack([Xa[rest] @ e1, Xa[rest] @ e2], 1) if rest else np.zeros((0, 2))
            if len(rest) and np.min(np.linalg.norm(pis, axis=1)) < 1e-9:
                continue          # special neighbour: treat as not good
            ang = np.sort(np.degrees(np.arctan2(pis[:, 1], pis[:, 0])) % 360) if len(rest) else np.array([])
            if len(ang) == 0: out.append((q, int(p), 0.0, 360.0, e1, e2)); continue
            d = np.diff(np.r_[ang, ang[0] + 360]); k = int(np.argmax(d))
            if d[k] > 90 + 1e-7: out.append((q, int(p), float(ang[k]), float(d[k]), e1, e2))
    return out, int(A.sum())
hist = []
killed_fail = set()
while len(X) < NMAX:
    Xa = np.array(X); ge, deg2 = good_edges(Xa)
    hist.append((len(X), len(ge), deg2 // 2))
    cand = [g for g in ge if (g[0], g[1]) not in killed_fail]
    if not cand: break
    q, p, start, gap, e1, e2 = cand[int(rng.integers(len(cand)))]
    # target direction: middle of the free gap
    added = False
    for it in range(3000):
        phi = np.radians(start + gap * rng.uniform(0.15, 0.85))
        # y = t q + sqrt(1-t^2) (cos a * w + sin a * u),  u = unit Pi-direction, w = unit vector in W perp q (toward p)
        w = Xa[p] - (Xa[p] @ Xa[q]) * Xa[q]; w = nrm(w)
        u = np.cos(phi) * e1 + np.sin(phi) * e2
        a = rng.uniform(-np.pi / 2, np.pi / 2)
        y = t * Xa[q] + np.sqrt(1 - t * t) * (np.sin(a) * w + np.cos(a) * u)
        y = nrm(y)
        d = Xa @ y
        if np.all(d >= t - 1e-12) and np.all(d <= 1 - 1e-6):
            X.append(y); added = True; break
    if not added: killed_fail.add((q, p))
Xa = np.array(X); ge, deg2 = good_edges(Xa)
hist.append((len(X), len(ge), deg2 // 2))
print(json.dumps({'theta': th, 'seed': seed, 'N': len(X), 'good_final': len(ge), 'unkillable': len(killed_fail), 'hist': hist[::max(1, len(hist) // 12)] + [hist[-1]]}))
np.save('Borsuk/agents/sph/out/adv_%g_%d.npy' % (th, seed), Xa)
