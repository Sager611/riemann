r"""circ_cp.py - circular-embedding test with exact integer reasoning (CP-SAT): angles on a grid of step D deg; an edge needs circular
grid distance >= ceil(θ/D) - 1 (θ = THX cross-cell, THS same-cell), which RELAXES the real problem (rounding a real embedding to the
grid moves each difference by < D).  INFEASIBLE => no real circular embedding with separations >= θ.
Usage: circ_cp.py THX THS D TL FILE.json [...]   (relaxation-feasible candidates only)"""
import sys, json, math
from fractions import Fraction as F
from ortools.sat.python import cp_model
THX, THS, D, TL = F(sys.argv[1]), F(sys.argv[2]), F(sys.argv[3]), float(sys.argv[4]); K = int(360 / D)
nx = math.ceil(THX / D) - 1; ns = math.ceil(THS / D) - 1
def solve(cells, E):
    m = cp_model.CpModel(); n = len(cells)
    ph = [m.NewIntVar(0, K - 1, f'p{i}') for i in range(n)]; m.Add(ph[0] == 0)
    for e, (i, j) in enumerate(E):
        req = ns if cells[i] == cells[j] else nx
        y = m.NewBoolVar(f'y{e}')
        # y = 0: req <= ph_j - ph_i <= K - req ; y = 1: req - K <= ph_j - ph_i <= -req
        m.Add(ph[j] - ph[i] >= req).OnlyEnforceIf(y.Not()); m.Add(ph[j] - ph[i] <= K - req).OnlyEnforceIf(y.Not())
        m.Add(ph[j] - ph[i] >= req - K).OnlyEnforceIf(y); m.Add(ph[j] - ph[i] <= -req).OnlyEnforceIf(y)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = TL; s.parameters.num_workers = 1
    st = s.Solve(m)
    return {cp_model.OPTIMAL: 'EMBEDDABLE', cp_model.FEASIBLE: 'EMBEDDABLE', cp_model.INFEASIBLE: 'NOT embeddable'}.get(st, 'unknown')
cnt = {}
for f in sys.argv[5:]:
    for k, c in enumerate(json.load(open(f))):
        if c['t'] is None or c['t'] < -1e-6: continue
        cells = [p[1] for p in c['points']]; E = [tuple(e) for e in c['edges']]
        r = solve(cells, E); cnt[r] = cnt.get(r, 0) + 1
        print(f'{f.split("/")[-1]} #{k}: {len(cells)} pts {len(E)} edges: {r}', flush=True)
print(f'thresholds {sys.argv[1]}/{sys.argv[2]} (grid {sys.argv[3]}): summary {cnt}')
