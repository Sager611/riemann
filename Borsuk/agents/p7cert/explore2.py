import sys, numpy as np, json
sys.path.insert(0, 'Borsuk/agents/p7cert')
from cellgeo import *
rng = np.random.default_rng(int(sys.argv[1])); N = int(sys.argv[2]); NFULL = int(sys.argv[3])
iu = np.triu_indices(5, 1)
def famD_of_r(r):
    # family: r = (2+d)/(5+3d) -> d = (2 - 5r)/(3r - 1)
    d = (2 - 5 * r) / (3 * r - 1); s = np.sqrt(1 - d)
    P, lam, rr = pos_from_edges2(family_edges(s)); M, l4, r2, o = cell_data(P, 0)
    return np.sqrt(vertex_diam2(M, l4, r2)[0])
rows = []; worst_ratio = (0, None); nfull = 0; maxgap = 0
for it in range(N):
    budget = rng.uniform(0, 0.6)
    w = rng.dirichlet(np.full(10, rng.choice([0.2, 0.5, 1.0, 3.0])))
    s = budget * w
    D2 = np.zeros((5, 5)); D2[iu] = 1 - s; D2 = D2 + D2.T
    try:
        P, lam, r = pos_from_edges2(D2)
    except np.linalg.LinAlgError:
        continue
    if np.any(lam <= 0) or r < 0.38: continue
    Ds = []
    for c in range(5):
        M, l4, rr, o = cell_data(P, c)
        Ds.append(np.sqrt(vertex_diam2(M, l4, rr)[0]))
    D = max(Ds); c = int(np.argmax(Ds)); F = famD_of_r(r)
    rows.append((r, D, F))
    if D / F > worst_ratio[0]: worst_ratio = (D / F, {'r': r, 'D': D, 'F': F, 'edges': np.sqrt(D2[iu]).round(4).tolist(), 'lam': lam.round(4).tolist()})
    if nfull < NFULL:
        M, l4, rr, o = cell_data(P, c)
        fd = np.sqrt(full_diam2(M, l4, rr, nstart=8, seed=it)[0]); nfull += 1
        maxgap = max(maxgap, fd - D)
        if fd - D > 1e-6: print('NONVERTEX', r, D, fd, flush=True)
rows = np.array(rows)
print('samples', len(rows), 'r range', rows[:, 0].min(), rows[:, 0].max())
print('max D/F', worst_ratio[0], json.dumps(worst_ratio[1]))
print('max full-vertex gap over', nfull, ':', maxgap)
for lo in [0.38, 0.383, 0.386, 0.39, 0.3914, 0.395]:
    sel = rows[rows[:, 0] >= lo]
    if len(sel): print('r >=', lo, 'n', len(sel), 'max D', sel[:, 1].max(), 'family at lo', famD_of_r(lo))
