"""open3/xcex.py - candidate counterexample to Lemma X (TRI2) at the crux (agent open3).
Three two-level polygon structures, one per contact pair (w, w+): T-points in Y_w near w+ (plus-param, large G),
A-points in Y_{w+} near the arc (minus-param, small G).  Normalised edge rule: cos(60 - thT - thA) + G_T G_A cos(phT - phA) = 0.
Usage: xcex.py n th1 th1p th2 th2p rho1 ratio [seed]"""
import sys, itertools, numpy as np
sys.path.insert(0, 'Borsuk/agents/crux')
from crux_geo import tri2_ok, graph, P, P2
def unit(v): return v / np.linalg.norm(v)
def rot(v, a): c, s = np.cos(a), np.sin(a); return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])
def cross(a, b): return a[0] * b[1] - a[1] * b[0]
def param(k, base_is_plus, th_deg, G, ph_deg):
    w = P2[k]; wp = P2[(k + 1) % 3]; wm = P2[(k - 1) % 3]
    base, other = (wp, wm) if base_is_plus else (wm, wp)
    u0 = unit(other - base); s = -np.sign(cross(u0, w - base))
    u = rot(u0, s * np.radians(th_deg)); d = 2 * np.cos(np.radians(th_deg + 60)) / (1 + G * G)
    Pp = base + d * u; bb = G * d; ph = np.radians(ph_deg)
    return np.r_[Pp, bb * np.cos(ph), bb * np.sin(ph)]
def build(n, th1, th1p, th2, th2p, rho1, ratio, offs=(0.0, 17.0, 41.0)):
    X = [p for p in P]; meta = [('c', k) for k in range(3)]
    t = 180.0 / n; ct = np.cos(np.radians(t))
    levels = [(th1, th1p, rho1), (th2, th2p, rho1 * ratio)]
    for k in range(3):
        for i, (thT, thA, rho) in enumerate(levels):
            cii = np.cos(np.radians(60 - thT - thA)); sig = cii / (rho * ct)
            off = offs[k] + i * t
            for j in range(n):
                a = off + 360.0 * j / n
                X.append(param(k, True, thT, rho, a)); meta.append(('T', k, i, j))
                X.append(param((k + 1) % 3, False, thA, sig, a + t + 180)); meta.append(('A', k, i, j))
    return np.array(X), meta
if __name__ == '__main__':
    a = sys.argv[1:]
    n = int(a[0]); th1, th1p, th2, th2p, rho1, ratio = map(float, a[1:7])
    X, meta = build(n, th1, th1p, th2, th2p, rho1, ratio)
    # checks: |x - w| = 1 for contact neighbours, |x|^2 <= 1/3, all pairwise distances <= 1
    nrm = np.sum(X ** 2, 1); D2 = np.sum((X[:, None] - X[None]) ** 2, 2)
    print('max |x|^2 - 1/3:', (nrm - 1 / 3).max())
    viol = D2 - 1; np.fill_diagonal(viol, -1)
    print('max d^2 - 1 over pairs:', viol.max())
    bad = np.argwhere(viol > 1e-12)
    print('violating pairs:', len(bad) // 2)
    for i, j in bad[:10]:
        if i < j: print('  ', meta[i], meta[j], viol[i, j])
    for k in range(3):
        nb = np.flatnonzero(np.abs(D2[k] - 1) < 1e-12)
        print('contact', k, 'neighbours', len(nb))
    A, _ = graph(X)
    print('edges:', A.sum() // 2, ' points:', len(X))
    print('TRI2 ok:', tri2_ok(X, A))
    np.save('Borsuk/agents/open3/xcex_last.npy', X)
