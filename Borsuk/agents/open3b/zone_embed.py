r"""zone_embed.py - zone-refined circular embedding test for residual configurations at r = 1/3.
Each patch point i chooses a zone Z of its cell (radial x angular bins of the W-patch region {s(u) >= 1/4}); an edge between zones
Z, Z' needs b-angle separation >= θ(Z, Z') = min over u in Z, u' in Z' of arccos((|u-u'|^2 + s(u)^2 + s(u')^2 - T^2)/(2 s(u) s(u'))),
s(u)^2 = min(1/3 - |u|^2, min_k 1 - |u - p_k|^2) (|b| = s(u) is optimal for an edge; diameter constraints dropped: a relaxation).
θ(Z, Z') is estimated on a grid (NUMERICAL).  MILP (HiGHS): zones + angles exist?  Infeasible => not realisable.
Usage: zone_embed.py NR NA GRID FILE.json [...]"""
import sys, json, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
NR, NA, H = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); T2 = 0.998001
ang = np.radians([90, 210, 330]); P = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]
g = np.arange(-0.53, 0.53 + 1e-9, H); U = np.array(np.meshgrid(g, g)).reshape(2, -1).T
s2 = np.minimum(1 / 3 - (U ** 2).sum(1), np.min(1 - ((U[:, None] - P[None]) ** 2).sum(-1), 1)); keep = s2 >= 1 / 16
U = U[keep]; S = np.sqrt(s2[keep]); cell = np.argmin(((U[:, None] - P[None]) ** 2).sum(-1), 1)
rad = np.sqrt((U ** 2).sum(1)); rb = np.minimum((rad / 0.521 * NR).astype(int), NR - 1)
phi = np.degrees(np.arctan2(U[:, 1], U[:, 0])); rel = (phi - np.degrees(ang)[cell] + 60) % 360   # 0..120 inside the cell
ab = np.minimum((rel / 120 * NA).astype(int), NA - 1)
zone = cell * NR * NA + rb * NA + ab; NZ = 3 * NR * NA
idx = {z: np.where(zone == z)[0] for z in range(NZ)}
TH = np.full((NZ, NZ), np.nan)
for a in range(NZ):
    for b in range(a, NZ):
        if len(idx[a]) == 0 or len(idx[b]) == 0: continue
        Ua, Ub, Sa, Sb = U[idx[a]], U[idx[b]], S[idx[a]], S[idx[b]]
        d = ((Ua[:, None] - Ub[None]) ** 2).sum(-1); arg = (d + Sa[:, None] ** 2 + Sb[None] ** 2 - T2) / (2 * Sa[:, None] * Sb[None])
        mx = arg.max()
        TH[a, b] = TH[b, a] = 0.0 if mx >= 1 else (np.inf if mx < -1 else np.degrees(np.arccos(mx)))
zones_of = {k: [z for z in range(k * NR * NA, (k + 1) * NR * NA) if len(idx[z])] for k in range(3)}
print('zone thresholds: cross-cell min %.2f, same-cell min %.2f' % (np.nanmin([TH[a, b] for a in zones_of[0] for b in zones_of[1]]), np.nanmin([TH[a, b] for a in zones_of[0] for b in zones_of[0]])), flush=True)
def embeddable(cells, E):
    n = len(cells); m = len(E)
    zl = [zones_of[c] for c in cells]; zoff = []; o = n + 2 * m
    for i in range(n): zoff.append(o); o += len(zl[i])
    nv = o; A = []; lo = []; hi = []
    def row(): return np.zeros(nv)
    for i in range(n):
        r = row(); r[zoff[i]:zoff[i] + len(zl[i])] = 1; A.append(r); lo.append(1); hi.append(1)
    M = 400
    for e, (i, j) in enumerate(E):
        # th_e variable at n + m + e ; y_e at n + e ; w = φ_j - φ_i
        r = row(); r[j] = 1; r[i] = -1; r[n + e] = 360; r[n + m + e] = -1; A.append(r); lo.append(0); hi.append(np.inf)
        r = row(); r[j] = 1; r[i] = -1; r[n + e] = 360; r[n + m + e] = 1; A.append(r); lo.append(-np.inf); hi.append(360)
        for ai, za in enumerate(zl[i]):
            for bj, zb in enumerate(zl[j]):
                th = TH[za, zb]
                if th <= 90: continue
                th = min(th, 181.0)
                # th_e >= th - M (2 - z_ia - z_jb)  <=>  th_e - M z_ia - M z_jb >= th - 2M
                r = row(); r[n + m + e] = 1; r[zoff[i] + ai] -= M; r[zoff[j] + bj] -= M; A.append(r); lo.append(th - 2 * M); hi.append(np.inf)
    lb = np.zeros(nv); ub = np.r_[np.full(n, 360.0), np.ones(m), np.full(m, 180.0), np.ones(nv - n - 2 * m)]; ub[0] = 0
    integ = np.r_[np.zeros(n), np.ones(m), np.zeros(m), np.ones(nv - n - 2 * m)]
    r = milp(c=np.zeros(nv), constraints=LinearConstraint(np.array(A), lo, hi), integrality=integ, bounds=Bounds(lb, ub), options={'time_limit': 300})
    return r.status
tot = emb = 0
for f in sys.argv[4:]:
    for k, c in enumerate(json.load(open(f))):
        if c['t'] is None or c['t'] < -1e-6: continue
        cells = [p[1] for p in c['points']]; E = [tuple(e) for e in c['edges']]
        st = embeddable(cells, E); tot += 1; emb += (st == 0)
        print(f'{f.split("/")[-1]} #{k}: {len(cells)} pts {len(E)} edges: ' + {0: 'EMBEDDABLE', 2: 'NOT embeddable', 1: 'time limit'}.get(st, str(st)), flush=True)
print(f'zones {NR}x{NA}: candidates {tot}, zone-embeddable {emb}')
