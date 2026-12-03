"""symscan.py — S3 x S2-symmetric five-contact configurations (contacts {0,2,4} an S3-orbit, {1,3} an S2-orbit) and their four
equivariant regular frames; KKM blocking thresholds of all four frames on an (a, c) grid at fixed r (agent open5b). NUMERICAL.
H = {x in R^5: sum x = 0}; e = (2,-3,2,-3,2), w_k (k in {0,2,4}) = 3 e_k - (e_0 + e_2 + e_4), s = e_1 - e_3.
Contacts: p_k = a e/|e| + b w_k/|w|, p_{1,3} = c e/|e| +- d s/|s| (a^2 + b^2 = c^2 + d^2 = r, b, d >= 0).
Frames (sa, sb in {+1,-1}): f_k = 2 (sa e + 5 sb w_k), f_1 = 3 (-sa e + 5 s), f_3 = 3 (-sa e - 5 s); (+,+) = 30 U (U_t = e_t - 1/5).
Usage: symscan.py R NA NC NSTART SEED OUT.jsonl"""
import sys, json, time, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import BH, U, facet_dists, bary
from rotblock import tau, sample_omega
e = np.array([2., -3, 2, -3, 2]); s = np.array([0., 1, 0, -1, 0])
w = {k: 3 * np.eye(5)[k] - (np.eye(5)[0] + np.eye(5)[2] + np.eye(5)[4]) for k in (0, 2, 4)}
def contacts5(a, c, r):
    b = np.sqrt(max(r - a * a, 0)); d = np.sqrt(max(r - c * c, 0))
    P = np.zeros((5, 5))
    for k in (0, 2, 4): P[k] = a * e / np.linalg.norm(e) + b * w[k] / np.linalg.norm(w[k])
    P[1] = c * e / np.linalg.norm(e) + d * s / np.linalg.norm(s); P[3] = c * e / np.linalg.norm(e) - d * s / np.linalg.norm(s)
    return P
def frames5():
    out = {}
    for sa in (1, -1):
        for sb in (1, -1):
            F = np.zeros((5, 5))
            for k in (0, 2, 4): F[k] = 2 * (sa * e + 5 * sb * w[k])
            F[1] = 3 * (-sa * e + 5 * s); F[3] = 3 * (-sa * e - 5 * s)
            out['%+d%+d' % (sa, sb)] = F
    return out
FR = {k: (F @ BH) / np.linalg.norm(F @ BH, axis=1, keepdims=True) for k, F in frames5().items()}
if __name__ == '__main__':
    for k, V in FR.items():
        G = V @ V.T; assert np.allclose(np.diag(G), 1) and np.allclose(G[~np.eye(5, dtype=bool)], -0.25), k
    assert np.allclose(FR['+1+1'], U)
    r, na, nc, ns, seed, out = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    rng = np.random.default_rng(seed); f = open(out, 'w'); t0 = time.time()
    amin = np.sqrt(max(r - 1 / 3, 0)) + 1e-4; cmin = np.sqrt(max(r - 0.25, 0)) + 1e-4
    for a in np.linspace(amin, np.sqrt(r) - 1e-4, na):
        for cabs in np.linspace(cmin, np.sqrt(r) - 1e-4, nc):
            c = -cabs
            P = contacts5(a, c, r) @ BH
            D2 = ((P[:, None] - P[None]) ** 2).sum(2)
            if D2.max() > 1 + 1e-12: continue
            lam, _ = bary(P); dd = facet_dists(P).min()
            Z = sample_omega(rng, P, r, 30000)
            rec = {'r': r, 'a': round(float(a), 6), 'c': round(float(c), 6), 'd': round(float(dd), 5), 'lam_min': round(float(lam.min()), 4)}
            for k, V in FR.items():
                rec[k] = round(tau(P, V, r, rng, ns, Z=Z)[0], 6)
            rec['sec'] = round(time.time() - t0, 1)
            f.write(json.dumps(rec) + '\n'); f.flush()
    f.close()

