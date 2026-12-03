r"""zone_cp.py - zone-refined circular embedding test (CP-SAT) for residual configurations at r = 1/3.
Point i picks a zone z_i of its cell (NR radial x NA angular bins of the W-patch region) and a b-angle φ_i on a grid of step D deg.
Edge (i, j) needs circular grid distance >= ceil((θ(z_i, z_j) - MARGIN)/D) - 1, θ(Z, Z') = grid estimate of the minimal b-angle of a
0.999-far pair with u in Z, u' in Z' (|b| = s(u), diameter constraints dropped).  The -1 makes the grid model a relaxation of real φ.
Infeasible => not realisable (NUMERICAL: θ from a grid, minus MARGIN).  Usage: zone_cp.py NR NA GRID D MARGIN TL FILE.json [...]
(env ONLYFEAS=1: only relaxation-feasible candidates; env SKIP1=1: skip those already non-embeddable with uniform thresholds)"""
import sys, json, os, math
import numpy as np
from ortools.sat.python import cp_model
NR, NA, H, D, MARGIN, TL = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
T2 = 0.998001; K = int(round(360 / D))
ang = np.radians([90, 210, 330]); P = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]
g = np.arange(-0.53, 0.53 + 1e-9, H); U = np.array(np.meshgrid(g, g)).reshape(2, -1).T
s2 = np.minimum(1 / 3 - (U ** 2).sum(1), np.min(1 - ((U[:, None] - P[None]) ** 2).sum(-1), 1)); keep = s2 >= 1 / 16
U = U[keep]; S = np.sqrt(s2[keep]); cell = np.argmin(((U[:, None] - P[None]) ** 2).sum(-1), 1)
rad = np.sqrt((U ** 2).sum(1)); rb = np.minimum((rad / 0.521 * NR).astype(int), NR - 1)
phi = np.degrees(np.arctan2(U[:, 1], U[:, 0])); rel = (phi - np.degrees(ang)[cell] + 60) % 360
ab = np.minimum((rel / 120 * NA).astype(int), NA - 1)
zone = cell * NR * NA + rb * NA + ab; NZ = 3 * NR * NA
idx = {z: np.where(zone == z)[0] for z in range(NZ)}
TH = np.zeros((NZ, NZ))
for a in range(NZ):
    for b in range(a, NZ):
        if len(idx[a]) == 0 or len(idx[b]) == 0: continue
        Ua, Ub, Sa, Sb = U[idx[a]], U[idx[b]], S[idx[a]], S[idx[b]]
        d = ((Ua[:, None] - Ub[None]) ** 2).sum(-1); mx = ((d + Sa[:, None] ** 2 + Sb[None] ** 2 - T2) / (2 * Sa[:, None] * Sb[None])).max()
        th = 0.0 if mx >= 1 else (180.0 if mx < -1 else math.degrees(math.acos(mx)))
        TH[a, b] = TH[b, a] = th
if os.environ.get('THTAB'):            # certified radial table (NA = 1): {"same": NRxNR, "cross": NRxNR} in degrees; zone = cell*NR + rbin
    tab = json.load(open(os.environ['THTAB']))
    for a in range(NZ):
        for b in range(NZ):
            ca, ra_, cb_, rb_ = a // (NR * NA), (a % (NR * NA)) // NA, b // (NR * NA), (b % (NR * NA)) // NA
            TH[a, b] = tab['same'][ra_][rb_] if ca == cb_ else tab['cross'][ra_][rb_]
need = np.maximum(np.ceil((TH - MARGIN) / D) - 1, 0).astype(int)      # required grid distance
zones_of = {k: [z for z in range(k * NR * NA, (k + 1) * NR * NA) if len(idx[z])] for k in range(3)}
print(f'zones {NR}x{NA}, D {D}, margin {MARGIN}: cross-cell min θ {min(TH[a, b] for a in zones_of[0] for b in zones_of[1]):.2f}, same-cell min {min(TH[a, b] for a in zones_of[0] for b in zones_of[0]):.2f}', flush=True)
def solve(cells, E):
    m = cp_model.CpModel(); n = len(cells)
    ph = [m.NewIntVar(0, K - 1, f'p{i}') for i in range(n)]; m.Add(ph[0] == 0)
    zl = [zones_of[c] for c in cells]
    zv = [m.NewIntVar(0, len(zl[i]) - 1, f'z{i}') for i in range(n)]          # local zone index within the cell
    for e, (i, j) in enumerate(E):
        nb = len(zl[j]); table = [int(need[za, zb]) for za in zl[i] for zb in zl[j]]
        ix = m.NewIntVar(0, len(table) - 1, f'ix{e}'); m.Add(ix == nb * zv[i] + zv[j])
        req = m.NewIntVar(0, K, f'r{e}'); m.AddElement(ix, table, req)
        df = m.NewIntVar(-(K - 1), K - 1, f'd{e}'); m.Add(df == ph[j] - ph[i])
        ad = m.NewIntVar(0, K - 1, f'a{e}'); m.AddAbsEquality(ad, df)
        cd = m.NewIntVar(0, K, f'c{e}'); m.AddMinEquality(cd, [ad, K - ad])
        m.Add(cd >= req)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = TL; s.parameters.num_workers = 1
    s.parameters.max_memory_in_mb = int(os.environ.get('MAXMB', '4000'))
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) and os.environ.get('SAVESOL'):
        sol = {'zones': [int(zl[i][s.Value(zv[i])]) for i in range(n)], 'phi': [float(s.Value(ph[i]) * D) for i in range(n)],
               'zone_pts': {str(z): U[idx[z]].tolist() for z in set(int(zl[i][s.Value(zv[i])]) for i in range(n))}}
        SOLS.append(sol)
    return {cp_model.OPTIMAL: 'GRID FEASIBLE', cp_model.FEASIBLE: 'GRID FEASIBLE', cp_model.INFEASIBLE: 'GRID INFEASIBLE'}.get(st, 'UNKNOWN (time limit)')
SOLS = []
cnt = {}
PART = os.environ.get('PART'); pi_, pn_ = (map(int, PART.split('/')) if PART else (0, 1))
for f in sys.argv[7:]:
    for k, c in enumerate(json.load(open(f))):
        if k % pn_ != pi_: continue
        if os.environ.get('ONLYFEAS', '1') == '1' and (c['t'] is None or c['t'] < -1e-6): continue
        cells = [p[1] for p in c['points']]; E = [tuple(e) for e in c['edges']]
        r = solve(cells, E); cnt[r] = cnt.get(r, 0) + 1
        print(f'{c.get("src", f.split("/")[-1] + "#" + str(k))}: {len(cells)} pts {len(E)} edges: {r}', flush=True)
print('summary', cnt)
if os.environ.get('SAVESOL'): json.dump(SOLS, open(os.environ['SAVESOL'], 'w'))
