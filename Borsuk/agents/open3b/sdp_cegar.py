r"""sdp_cegar.py - outer-body search for residual obstructions at r = 1/3 (PATCH.md §11).
1. Abstract configuration: points (phi on a grid, cell); edges = ALL pairs with b-angle distance > 90 deg (U2(0.25), certified; used
   for same-cell pairs too, i.e. without G1); lists {cell, 3, 4} (worst case: both other contact colours deleted).
2. If not list-colourable: greedy EDGE deletion to an edge-critical uncolourable subgraph H (then isolated points dropped).
3. SDP (rank-relaxed outer body, as sdp_cert.py) on H: max slack t.  t < 0: H excluded by the relaxation (then a minimal SDP-infeasible
   point subset is extracted).  t >= 0: H is a CANDIDATE residual obstruction realisable in the relaxation — reported and saved for a
   true (rank 2 + 2) realisation attempt.
Usage: sdp_cegar.py N STEP TRIALS SEED"""
import sys, itertools, json, os
import numpy as np, cvxpy as cp
from pysat.solvers import Cadical153
N, STEP, TRIALS, SEED = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(SEED); T2 = 0.998001; B2 = 1 / 16
import os; U2CUT = os.environ.get('U2CUT', '1') == '1'; WCUT = os.environ.get('WCUT', '0') == '1'
G1CUT = os.environ.get('G1CUT', '0') == '1'; TH0 = float(os.environ.get('TH0', '119.5'))
COS0 = np.cos(np.radians(TH0)); _m, _M = 1 / 16, 1 / 3; C1 = (np.sqrt(_m * _M) - _m) / (_M - _m); C0 = _m - 2 * C1 * _m
ang = np.radians([90, 210, 330]); Pc = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]; CG = Pc @ Pc.T
SAMEG1 = float(os.environ.get('SAMEG1', '0'))     # if > 0: same-cell edges need b-angle distance >= SAMEG1 (G1)
def allowed(pts):
    E = []
    for i, j in itertools.combinations(range(len(pts)), 2):
        d = abs(pts[i][0] - pts[j][0]) % 360; d = min(d, 360 - d)
        if d > 90 and (SAMEG1 <= 0 or pts[i][1] != pts[j][1] or d >= SAMEG1): E.append((i, j))
    return E
KEEP = float(os.environ.get('KEEP', '0'))       # WIT mode: probability that a patch point keeps each other contact colour
LISTS = None
def colourable(cells, E):
    s = Cadical153(); V = lambda i, c: 5 * i + c + 1
    for i, k in enumerate(cells):
        al = LISTS[i] if LISTS is not None else [k, 3, 4]; s.add_clause([V(i, c) for c in al])
        for c in range(5):
            if c not in al: s.add_clause([-V(i, c)])
    for i, j in E:
        for c in range(5): s.add_clause([-V(i, c), -V(j, c)])
    ok = s.solve(); s.delete(); return ok
def sdp(cells, E):
    n = len(cells); m = 3 + n
    GW = cp.Variable((m, m), PSD=True); GB = cp.Variable((n, n), PSD=True); t = cp.Variable()
    cons = [GW[:3, :3] == CG]
    du2 = lambda i, j: GW[3 + i, 3 + i] + GW[3 + j, 3 + j] - 2 * GW[3 + i, 3 + j]
    dup = lambda i, k: GW[3 + i, 3 + i] + GW[k, k] - 2 * GW[3 + i, k]
    db2 = lambda i, j: GB[i, i] + GB[j, j] - 2 * GB[i, j]
    for i in range(n):
        cons += [GW[3 + i, 3 + i] + GB[i, i] <= 1 / 3, GB[i, i] >= B2] + [dup(i, k) + GB[i, i] <= 1 for k in range(3)]
        cons += [dup(i, cells[i]) <= dup(i, k) for k in range(3) if k != cells[i]]
    Es = set(E)
    for i, j in itertools.combinations(range(n), 2):
        dd = du2(i, j) + db2(i, j); cons.append(dd <= 1 - t)
        if WCUT: cons.append(du2(i, j) <= (0.458 if cells[i] == cells[j] else 0.871))   # W-diameter of the patch region (2D fact)
        if (i, j) in Es:
            cons.append(dd >= T2 + t)
            if U2CUT: cons.append(GB[i, j] <= 0)          # U2(0.25), CERTIFIED at r = 1/3: 0.999-far patch points have <b_i, b_j> < 0
            if G1CUT and cells[i] == cells[j]:
                # G1 (same-cell 0.999-far => b-angle >= TH0) with sqrt(ab) >= c0 + c1 (a + b) on [B2, 1/3]^2: <b_i,b_j> <= cos(TH0) (c0 + c1 (GB_ii + GB_jj))
                cons.append(GB[i, j] <= COS0 * (C0 + C1 * (GB[i, i] + GB[j, j])))
    p = cp.Problem(cp.Maximize(t), cons)
    try: p.solve(solver=cp.CLARABEL)
    except Exception: return None
    return t.value
WIT = os.environ.get('WIT', '0') == '1'
if WIT:
    sys.path.insert(0, 'Borsuk/agents/open3b'); from sdp_wit import sdp_wit
found = []
for trial in range(TRIALS):
    pts = list(dict.fromkeys((float(rng.integers(0, int(360 / STEP)) * STEP), int(rng.integers(0, 3))) for _ in range(N)))
    cells = [p[1] for p in pts]; E = allowed(pts)
    if WIT: LISTS = [sorted([k, 3, 4] + [q for q in range(3) if q != k and rng.random() < KEEP]) for k in cells]
    if colourable(cells, E): continue
    # edge-critical subgraph
    H = list(E); rng.shuffle(H)
    for e in list(H):
        trialE = [f for f in H if f != e]
        if not colourable(cells, trialE): H = trialE
    used = sorted(set(i for e in H for i in e)); idx = {v: k for k, v in enumerate(used)}
    hc = [cells[v] for v in used]; hE = [(idx[i], idx[j]) for i, j in H]; hp = [pts[v] for v in used]
    if WIT:
        hl = [LISTS[v] for v in used]; lost = [[q for q in range(3) if q not in l] for l in hl]
        tval = sdp_wit(hc, hE, lost); hp = [list(p) + [hl[k]] for k, p in enumerate(hp)]
    else:
        tval = sdp(hc, hE)
    tag = 'EXCLUDED by the relaxation' if (tval is not None and tval < -1e-6) else 'RELAXATION-FEASIBLE candidate'
    print(f'trial {trial}: uncolourable config with {len(pts)} pts -> edge-critical H: {len(used)} points, {len(hE)} edges; SDP max t = {tval}; {tag}', flush=True)
    found.append({'points': hp, 'edges': hE, 't': None if tval is None else float(tval)})
    json.dump(found, open(f'Borsuk/agents/open3b/out/sdpcegar{"W" if WIT else ""}_s{SEED}.json', 'w'))
print('done; obstructions found', len(found), '; relaxation-feasible', sum(1 for f in found if f['t'] is not None and f['t'] >= -1e-6))
