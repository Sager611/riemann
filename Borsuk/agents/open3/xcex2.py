"""open3/xcex2.py - robust candidate counterexample to Lemma X (agent open3): L levels per contact pair, level l has
T-points (plus-param, theta=thT[l], G=rho[l]) at angles off_k + l*2t/L + 2t*j and A-points (minus-param, theta=thA[l],
G=sig[l]) with edges T_j~A_j~T_{j+1}; sig[l] = c_ll/(rho[l] cos t), t = 180/n.
Usage: xcex2.py n L th_1..th_L(T) th_1..th_L(A) rho_1..rho_L"""
import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/open3'); sys.path.insert(0, 'Borsuk/agents/crux')
from xcex import param
from crux_geo import P
from tri2_exact import tri2_report
def build(n, thT, thA, rho, offs=(0.0, 17.0, 41.0)):
    L = len(thT); t = 180.0 / n; ct = np.cos(np.radians(t))
    X = [p for p in P]; meta = [('c', k) for k in range(3)]
    for k in range(3):
        for l in range(L):
            cll = np.cos(np.radians(60 - thT[l] - thA[l])); sig = cll / (rho[l] * ct)
            off = offs[k] + l * 2 * t / L
            for j in range(n):
                a = off + 2 * t * j
                X.append(param(k, True, thT[l], rho[l], a)); meta.append(('T', k, l, j))
                X.append(param((k + 1) % 3, False, thA[l], sig, a + t + 180)); meta.append(('A', k, l, j))
    return np.array(X), meta
def check(X, verbose=True):
    nrm = np.sum(X ** 2, 1); D2 = np.sum((X[:, None] - X[None]) ** 2, 2)
    E = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(E, False)
    nonedge = D2[~E & ~np.eye(len(X), dtype=bool)]
    out = {'ball': (nrm - 1/3).max(), 'maxd2': (D2 - 1).max(), 'nonedge_gap': 1 - nonedge.max(), 'edges': E.sum() // 2}
    rep = tri2_report(X); out['tri2_margin'] = min(v[1] for v in rep.values())
    return out
if __name__ == '__main__':
    a = sys.argv[1:]; n = int(a[0]); L = int(a[1]); v = list(map(float, a[2:]))
    thT, thA, rho = v[:L], v[L:2 * L], v[2 * L:3 * L]
    X, meta = build(n, thT, thA, rho)
    print(len(X), 'points', check(X))
    np.save('Borsuk/agents/open3/xcex2_last.npy', X)
