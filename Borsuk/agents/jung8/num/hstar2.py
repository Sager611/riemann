#!/usr/bin/env python3
r"""jung8: does Theorem H* (completion form of H') cover minimal two-sided deep K8 sets X = V ∪ {p, q} ∪ extra?
Completion family: V' = (V \ {v_k}) ∪ {b'}, b' = b_k(phi) on the arc A_k (circle of points at distance 1 from V \ {v_k}),
apex a = b_k(phi ± theta0).  H* applies iff X ⊂ B(b',1) and every x in X with |x-a| > 1 lies at most sigma0 beyond aff V'
(on the side away from a).  Coordinates: real R^8 via an orthonormal frame.  Usage: hstar.py trials extra seed"""
import sys, json, numpy as np
T, EX, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
SIG = 87 / 800
# frame: V = e_i/sqrt2 in R^8-hyperplane sum=... use mu-coordinates: real point = (Q mu-part, s); build explicit embedding
E = np.eye(8) - 1 / 8; U, S_, Vt = np.linalg.svd(E); B7 = U[:, :7]          # orthonormal basis of sum-zero space (8x7)
def emb(mu, s): return np.r_[(B7.T @ (np.asarray(mu) - 1 / 8)) / np.sqrt(2), s]   # g at origin
Vr = np.array([emb(np.eye(8)[i], 0) for i in range(8)])
ap, am = emb(np.full(8, 1 / 8), 0.75), emb(np.full(8, 1 / 8), -0.75)
assert abs(np.linalg.norm(Vr[0] - Vr[1]) - 1) < 1e-12 and abs(np.linalg.norm(ap - Vr[0]) - 1) < 1e-12
th0 = np.arccos(1 / 8)
def arc(k, phi):
    mu = np.full(8, (1 - np.cos(phi)) / 7); mu[k] = np.cos(phi)
    return emb(mu, 2 / np.sqrt(7) * np.sin(phi))
def inW(x): return np.all(np.linalg.norm(Vr - x, axis=1) <= 1 + 1e-12)
def sampleW():
    while True:
        mu = rng.dirichlet(np.ones(8) * rng.uniform(0.2, 3)) + rng.normal(size=8) * rng.uniform(0, 0.2); mu += (1 - mu.sum()) / 8
        x = emb(mu, rng.uniform(-0.75, 0.75))
        if inW(x): return x
def two_sided_X():
    for _ in range(200000):
        p = sampleW(); q = sampleW()
        if not (p[-1] < -SIG and np.linalg.norm(p - ap) > 1 and q[-1] > SIG and np.linalg.norm(q - am) > 1 and np.linalg.norm(p - q) <= 1): continue
        X = [p, q]
        for _ in range(EX * 200):
            if len(X) >= 2 + EX: break
            z = sampleW()
            if all(np.linalg.norm(z - y) <= 1 for y in X): X.append(z)
        return np.array(X)
    return None
def covered2(X, sig=SIG):
    r"""two-vertex slack: Delta = (V \ {v_k}) ∪ {a, a'}, a = b_k(phi), a' = b_k(phi - th0); points beyond B(a,1) within sig of
    facet(a) = aff(Delta \ {a}); points beyond B(a',1) within sig of facet(a')."""
    for k in range(8):
        Vb = np.delete(Vr, k, axis=0)
        for phi in np.linspace(-np.pi, np.pi, 1441):
            a, a2 = arc(k, phi), arc(k, phi - th0)
            ok = True
            for (apex, other) in ((a, a2), (a2, a)):
                F = np.vstack([Vb, other]); cc = F.mean(0); nn = apex - cc; nn /= np.linalg.norm(nn)
                far = np.linalg.norm(X - apex, axis=1) > 1
                if far.any() and np.min((X[far] - cc) @ nn) < -sig: ok = False; break
            if ok: return (k, round(float(phi), 4))
    return None
def covered(X):
    for k in range(8):
        Vp_base = np.delete(Vr, k, axis=0)
        for phi in np.linspace(-np.pi, np.pi, 1441):
            bp = arc(k, phi)
            if np.max(np.linalg.norm(X - bp, axis=1)) > 1 + 1e-12: continue
            Vp = np.vstack([Vp_base, bp])
            for sgn in (1, -1):
                a = arc(k, phi + sgn * th0)
                # facet hyperplane aff V' and unit normal toward a
                c = Vp.mean(0); n = a - c; n /= np.linalg.norm(n)
                far = np.linalg.norm(X - a, axis=1) > 1
                if not far.any() or np.min((X[far] - c) @ n) >= -SIG: return (k, round(float(phi), 4), sgn)
    return None
res = {'trials': 0, 'covered': 0, 'uncovered': 0}; examples = []
for t in range(T):
    X = two_sided_X()
    if X is None: continue
    res['trials'] += 1
    c = covered(X)
    c2 = covered2(X)
    res['covered2'] = res.get('covered2', 0) + (1 if c2 else 0)
    if c: res['covered'] += 1
    else:
        res['uncovered'] += 1
        if len(examples) < 3: examples.append({'heights': np.round(X[:, -1], 3).tolist()})
print(json.dumps({**res, 'uncovered_examples': examples}))
