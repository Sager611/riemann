"""star_E1_ad.py - E_1 of the exact continuum contact star X_0 = contacts ∪ Σ_0 at r = 1/3 under Haar frames and under CONTACT-ADAPTED
frames (three contacts in three distinct closed cells, each cell < 120° − M from its contact) (open3b, P-ADAPT).  Σ_0-internal antipodal
pairs on a Fibonacci grid of NY points (lower estimate, increases with NY); (p_0, y) pairs exactly via the cell's min of <d, p̂_0>.
Usage: star_E1_ad.py NROT NY M"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
NR, NY, MARG = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); rng = np.random.default_rng(3)
R = 1 / np.sqrt(3); th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; p0 = R * PH[0]
V0 = frame(0.0, 0.0)
SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
def dist_cell(x, V, k):
    G = np.array([-V[m] for m in range(5) if m != k])
    if np.all(G @ x <= 1e-14): return 90.0
    best = 0.0
    for s_ in SUBS:
        Gs = G[list(s_)]; lam = np.linalg.solve(Gs @ Gs.T, Gs @ x)
        if np.all(lam >= -1e-12):
            p = lam @ Gs
            if np.all((x - p) @ G.T <= 1e-10): best = max(best, np.linalg.norm(p))
    return float(np.degrees(np.arccos(min(1.0, best))))
k = np.arange(NY) + 0.5; z = 1 - 2 * k / NY; ph = np.pi * (1 + 5 ** 0.5) * k; rr = np.sqrt(1 - z * z)
U3 = np.c_[rr * np.cos(ph), rr * np.sin(ph), z]
# orthonormal basis of p0-perp: e1 = (1,0,0,0), e3, e4
Y = np.zeros((NY, 4)); Y[:, 0] = U3[:, 0] / 2; Y[:, 2] = U3[:, 1] / 2; Y[:, 3] = U3[:, 2] / 2; Y += -p0 / 2; Yp = -p0 - Y
if not (np.allclose(np.sum(Y * Y, 1), 1 / 3) and np.allclose(np.sum((Y - Yp) ** 2, 1), 1) and np.allclose(np.sum((Y - p0) ** 2, 1), 1)): raise SystemExit('star')
Yh = Y / R; Yph = Yp / R
tot = {'H': [0, 0.0, 0.0, 0.0], 'A': [0, 0.0, 0.0, 0.0]}
for it in range(NR):
    A = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(A); Qm = Qm * np.sign(np.diag(Rm)); V = V0 @ Qm.T
    cyc = PH[:3] @ V.T; cc = np.argmax(cyc, 1)
    ad = len(set(cc.tolist())) == 3 and all(dist_cell(-PH[j], V, cc[j]) >= 60 + MARG for j in range(3))
    S = p0 / R @ V.T; cp = S >= S.max() - 1e-9
    Sy = Yh @ V.T; cy = Sy >= Sy.max(1, keepdims=True) - 1e-9; Syp = Yph @ V.T; cyp = Syp >= Syp.max(1, keepdims=True) - 1e-9
    bad_a = np.any(cp[None, :] & cy, 0); bad_b = np.any(cy & cyp, 0); bad = bad_a | bad_b
    for key in (['H', 'A'] if ad else ['H']):
        t = tot[key]; t[0] += 1; t[1] += bad.sum(); t[2] += bad_a.sum(); t[3] += bad_b.sum()
for key, nm in (('H', 'Haar'), ('A', f'adapted (M = {MARG}°)')):
    t = tot[key]; m = max(t[0], 1)
    print(f'contact star, {nm}: {t[0]} frames; E_1 ≈ {t[1] / m:.4f} (cells with a (p_0, y) pair {t[2] / m:.4f}, with a Σ_0 antipodal pair {t[3] / m:.4f})', flush=True)
