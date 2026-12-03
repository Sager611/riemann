r"""sdp_cegar.py - outer-body search for residual obstructions at r = 1/3 (PATCH.md §11).
1. Abstract configuration: points (phi on a grid, cell); edges = ALL pairs with b-angle distance > 90 deg (U2(0.25), certified; used
   for same-cell pairs too, i.e. without G1); lists {cell, 3, 4} (worst case: both other contact colours deleted).
2. If not list-colourable: greedy EDGE deletion to an edge-critical uncolourable subgraph H (then isolated points dropped).
3. SDP (rank-relaxed outer body, as sdp_cert.py) on H: max slack t.  t < 0: H excluded by the relaxation (then a minimal SDP-infeasible
   point subset is extracted).  t >= 0: H is a CANDIDATE residual obstruction realisable in the relaxation — reported and saved for a
   true (rank 2 + 2) realisation attempt.
Usage: sdp_cegar.py N STEP TRIALS SEED"""
import sys, itertools, json
import numpy as np, cvxpy as cp
from pysat.solvers import Cadical153
N, STEP, TRIALS, SEED = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(SEED); T2 = 0.998001; B2 = 1 / 16
import os; U2CUT = os.environ.get('U2CUT', '1') == '1'
ang = np.radians([90, 210, 330]); Pc = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]; CG = Pc @ Pc.T
def allowed(pts):
    E = []
    for i, j in itertools.combinations(range(len(pts)), 2):
        d = abs(pts[i][0] - pts[j][0]) % 360; d = min(d, 360 - d)
        if d > 90: E.append((i, j))
    return E
def colourable(cells, E):
    s = Cadical153(); V = lambda i, c: 5 * i + c + 1
    for i, k in enumerate(cells):
        al = [k, 3, 4]; s.add_clause([V(i, c) for c in al])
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
        if (i, j) in Es:
            cons.append(dd >= T2 + t)
            if U2CUT: cons.append(GB[i, j] <= 0)          # U2(0.25), CERTIFIED at r = 1/3: 0.999-far patch points have <b_i, b_j> < 0
    p = cp.Problem(cp.Maximize(t), cons)
    try: p.solve(solver=cp.CLARABEL)
    except Exception: return None
    return t.value
found = []
for trial in range(TRIALS):
    pts = list(dict.fromkeys((float(rng.integers(0, int(360 / STEP)) * STEP), int(rng.integers(0, 3))) for _ in range(N)))
    cells = [p[1] for p in pts]; E = allowed(pts)
    if colourable(cells, E): continue
    # edge-critical subgraph
    H = list(E); rng.shuffle(H)
    for e in list(H):
        trialE = [f for f in H if f != e]
        if not colourable(cells, trialE): H = trialE
    used = sorted(set(i for e in H for i in e)); idx = {v: k for k, v in enumerate(used)}
    hc = [cells[v] for v in used]; hE = [(idx[i], idx[j]) for i, j in H]; hp = [pts[v] for v in used]
    tval = sdp(hc, hE)
    tag = 'EXCLUDED by the relaxation' if (tval is not None and tval < -1e-6) else 'RELAXATION-FEASIBLE candidate'
    print(f'trial {trial}: uncolourable config with {len(pts)} pts -> edge-critical H: {len(used)} points, {len(hE)} edges; SDP max t = {tval}; {tag}', flush=True)
    found.append({'points': hp, 'edges': hE, 't': None if tval is None else float(tval)})
    json.dump(found, open(f'Borsuk/agents/open3b/out/sdpcegar_s{SEED}.json', 'w'))
print('done; obstructions found', len(found), '; relaxation-feasible', sum(1 for f in found if f['t'] is not None and f['t'] >= -1e-6))
