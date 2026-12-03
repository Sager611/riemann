r"""sdp_wit.py - witness-augmented metric SDP for residual list configurations at r = 1/3 (PATCH.md §11).
A patch point x whose list misses a contact colour c' (c' != own cell) must be T-far from some EXTERIOR point z of colour c'
(|b_z| <= 1/4, u_z in the closed W-Voronoi cell of c', z in Ω3; contacts included).  One witness variable per (x, lost colour) is a
valid relaxation (real witnesses may coincide).  Witnesses obey all admissibility constraints (Ω3, diameter <= 1 to every point).
Mode A (default): test the relaxation-feasible candidates of the given JSON files (lists {cell, 3, 4}: both other colours lost).
Usage: sdp_wit.py FILE.json [FILE.json ...]   (env ONLY=index to test one)"""
import sys, itertools, json, os
import numpy as np, cvxpy as cp
T2 = 0.998001; B2 = 1 / 16
ang = np.radians([90, 210, 330]); Pc = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]; CG = Pc @ Pc.T
def sdp_wit(cells, E, lost, u2=True):
    """cells[i] own cell of patch point i; E edges; lost[i] = list of lost contact colours of i.  Returns max slack t."""
    n = len(cells); W = [(i, c) for i in range(n) for c in lost[i]]; nw = len(W); N = n + nw
    GW = cp.Variable((3 + N, 3 + N), PSD=True); GB = cp.Variable((N, N), PSD=True); t = cp.Variable()
    cons = [GW[:3, :3] == CG]
    du2 = lambda i, j: GW[3 + i, 3 + i] + GW[3 + j, 3 + j] - 2 * GW[3 + i, 3 + j]
    dup = lambda i, k: GW[3 + i, 3 + i] + GW[k, k] - 2 * GW[3 + i, k]
    db2 = lambda i, j: GB[i, i] + GB[j, j] - 2 * GB[i, j]
    cellof = cells + [c for (_, c) in W]
    for a in range(N):
        cons += [GW[3 + a, 3 + a] + GB[a, a] <= 1 / 3] + [dup(a, k) + GB[a, a] <= 1 for k in range(3)]
        cons += [dup(a, cellof[a]) <= dup(a, k) for k in range(3) if k != cellof[a]]
        cons.append(GB[a, a] >= B2 if a < n else GB[a, a] <= B2)
    Es = set(E); far = set((i, n + w) for w, (i, c) in enumerate(W))
    for a, b in itertools.combinations(range(N), 2):
        dd = du2(a, b) + db2(a, b); cons.append(dd <= 1 - t)
        if (a, b) in Es or (a, b) in far:
            cons.append(dd >= T2 + t)
            if u2 and (a, b) in Es: cons.append(GB[a, b] <= 0)
    p = cp.Problem(cp.Maximize(t), cons)
    try: p.solve(solver=cp.CLARABEL)
    except Exception: return None
    return None if t.value is None else float(t.value)
if __name__ == '__main__':
    tot = killed = 0; only = os.environ.get('ONLY')
    for f in sys.argv[1:]:
        J = json.load(open(f))
        for k, c in enumerate(J):
            if only is not None and k != int(only): continue
            if c['t'] is None or c['t'] < -1e-6: continue
            cells = [p[1] for p in c['points']]; E = [tuple(e) for e in c['edges']]
            lost = [[q for q in range(3) if q != cells[i]] for i in range(len(cells))]
            tw = sdp_wit(cells, E, lost); tot += 1; killed += (tw is not None and tw < -1e-6)
            print(f'{f.split("/")[-1]} #{k}: {len(cells)} pts, {len(E)} edges: SDP t {c["t"]:.5f} -> with witnesses t = {tw}', flush=True)
    print('relaxation-feasible candidates', tot, '; excluded once witnesses are added', killed)
