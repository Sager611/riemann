r"""levels_far.py - can the open3 levels construction (LEMMA_X_FALSE.md) be built from FAR points (|b| >= beta)?  Float version.
Builds contacts + for each contact pair (k, k+1) and level l: n T-points in C_{p_k} (plus coords at p_{k+1}: theta_T[l], g on a circle
of radius rho[l]) and n A-points in C_{p_{k+1}} (minus coords at p_k: theta_A[l], h = polar vertex of g_j, g_{j+1}).  Reports
admissibility (max distance), min |b|, and the fraction of far-only rule-A choices blocked at threshold T (edges |y - z| >= T between
S_p ∩ Q_j and S_q ∩ Q_j' with S_v = far points T-far from contact v), phi step 3 deg.
Usage: levels_far.py T beta n L thT(comma) thA(comma) rho(comma) offs(comma)"""
import sys, itertools, math; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
T, BETA, n, L = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
thT = [float(v) for v in sys.argv[5].split(',')]; thA = [float(v) for v in sys.argv[6].split(',')]
rho = [float(v) for v in sys.argv[7].split(',')]; offs = [float(v) for v in sys.argv[8].split(',')]
P2 = np.array([[0, 1 / math.sqrt(3)], [-0.5, -1 / (2 * math.sqrt(3))], [0.5, -1 / (2 * math.sqrt(3))]])
def param(k, plus, th, g):
    w = P2[k]; wp = P2[(k + 1) % 3]; wm = P2[(k - 1) % 3]
    base, other = (wp, wm) if plus else (wm, wp)
    u0 = other - base; v = w - base; cr = u0[0] * v[1] - u0[1] * v[0]; sgn = -np.sign(cr)
    c, s = math.cos(math.radians(th)), math.sin(math.radians(th)) * sgn
    u = np.array([u0[0] * c - u0[1] * s, u0[0] * s + u0[1] * c])
    d = 2 * math.cos(math.radians(th + 60)) / (1 + g @ g)
    return np.r_[base + d * u, d * g]
X = [np.r_[P2[k], 0, 0] for k in range(3)]
t = 180.0 / n
for k in range(3):
    for l in range(L):
        cll = math.cos(math.radians(60 - thT[l] - thA[l]))
        gs = [rho[l] * np.array([math.cos(math.radians(offs[k] + l * 2 * t / L + 2 * t * j)), math.sin(math.radians(offs[k] + l * 2 * t / L + 2 * t * j))]) for j in range(n)]
        for j in range(n):
            g1, g2 = gs[j], gs[(j + 1) % n]; det = g1[0] * g2[1] - g1[1] * g2[0]
            h = np.array([(-cll * g2[1] + cll * g1[1]) / det, (-g1[0] * cll + g2[0] * cll) / det])
            X.append(param(k, True, thT[l], g1)); X.append(param((k + 1) % 3, False, thA[l], h))
X = np.array(X); N = len(X)
import os
if os.environ.get('OUTF'): np.save(os.environ['OUTF'], X)
D2 = ((X[:, None] - X[None]) ** 2).sum(-1); bn = np.linalg.norm(X[:, 2:], axis=1); ang = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
print(f'n {N}: max distance {np.sqrt(D2.max()):.6f} (admissible {D2.max() <= 1 + 1e-9}), max |x| {np.sqrt((X * X).sum(1).max()):.6f} vs R {1 / math.sqrt(3):.6f}; '
      f'|b| of non-contacts: min {bn[3:].min():.4f}, median {np.median(bn[3:]):.4f}')
far = bn >= BETA; far[:3] = False; adj = D2 >= T * T - 1e-12
S = [far & adj[:, k] for k in range(3)]
PHIS = np.arange(0, 90, 3.0); blk = 0; tot = 0
for phi in PHIS:
    q = (((ang - phi) % 360) // 90).astype(int)
    for p, qq in itertools.permutations(range(3), 2):
        I, J = np.nonzero(adj[np.ix_(S[p], S[qq])])
        got = set(zip(q[S[p]][I].tolist(), q[S[qq]][J].tolist()))
        for j, jp in itertools.permutations(range(4), 2):
            tot += 1; blk += (j, jp) in got
print(f'far points {far.sum()}, |S_v| {[int(s.sum()) for s in S]}; far-only rule A blocked {blk}/{tot} ({blk / tot:.3f}) at T {T}, beta {BETA}')
