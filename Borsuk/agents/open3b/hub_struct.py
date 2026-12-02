"""hub_struct.py - are captures star-like? (open3b)  For each bad (rotation, cell) at T: the captured far pairs; is there ONE vertex in all of them
(a hub)?  Report: share of bad cells covered by one hub; the hubs ranked by how many bad cells they explain (greedy cover); E explained
by the top-k hubs.  Usage: hub_struct.py T NROT files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from collections import Counter
T, NR = float(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(5)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
for f in sys.argv[3:]:
    X = np.load(f)[:, :4]; D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1))
    S = np.einsum('pd,nkd->npk', X, DIRS); inc = S >= S.max(2, keepdims=True) - 1e-9
    cells = []   # list of sets of captured pairs per bad (rot, cell)
    for n in range(NR):
        same = inc[n][I] & inc[n][J]
        for k in range(5):
            idx = np.flatnonzero(same[:, k])
            if len(idx): cells.append((I[idx], J[idx]))
    nb = len(cells); onehub = 0; covers = []
    for a, b in cells:
        cnt = Counter(a.tolist()) + Counter(b.tolist()); v, c = cnt.most_common(1)[0]
        onehub += c == len(a)
        covers.append(set(np.r_[a, b].tolist()) if c < len(a) else {v})
    # greedy: hub vertex explaining the most bad cells (cell explained by v if v lies in every captured pair of that cell)
    expl = Counter()
    hubsets = []
    for a, b in cells:
        common = set(a.tolist()) | set(b.tolist())
        for i, j in zip(a, b): common &= {int(i), int(j)}
        hubsets.append(common); expl.update(common)
    top = expl.most_common(8)
    print(f"{f.split('/')[-1]:32s} n {len(X)} E {nb/NR:.3f}; bad cells with a single hub {onehub/max(nb,1):.2f}; top hubs (vertex: share of bad cells): " + ", ".join(f"{v}{'c' if v < 3 else ''}:{c/max(nb,1):.2f}" for v, c in top), flush=True)
