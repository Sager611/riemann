"""sepmin.py (agent t4dep): minimal SEP-1 (plain lists; SEP-1c lists if env SC_MERGE > 0) counterexample inside a failing float set: core-guided + deletion-based
minimisation over the non-contact points (contacts fixed: p_a -> colour a).  Reports the size, lists, far-graph degrees, which
contacts each witness point is far from, and whether the minimal witness is SEP-1c-colourable (delta = 1/2).
Usage: sepmin.py T SET.npy"""
import sys, os, json
import numpy as np
from pysat.solvers import Cadical153
T = float(sys.argv[1]); X = np.load(sys.argv[2])[:, :4]; n = len(X)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T; np.fill_diagonal(far, False)
MERGE = float(os.environ.get('SC_MERGE', '0'))     # SEP-1c lists when > 0 (clusters = components of contact distance < MERGE)
cl = list(range(5))
for a in range(5):
    for b in range(a):
        if D[a, b] < MERGE: cl[a] = cl[b]; break
changed = True
while changed:
    changed = False
    for a in range(5):
        for b in range(5):
            if D[a, b] < MERGE and cl[a] != cl[b]: m_ = min(cl[a], cl[b]); cl[a] = cl[b] = m_; changed = True
clusters = sorted(set(cl)); colof = {c: i for i, c in enumerate(clusters)}; FREE = list(range(len(clusters), 5))
L = [[colof[cl[u]]] if u < 5 else FREE + [colof[c] for c in clusters if not any(far[u, a] for a in range(5) if cl[a] == c)] for u in range(n)]
v = lambda i, c: 5 * i + c + 1; sel = lambda i: 5 * n + 1 + i
s = Cadical153()
for i in range(n):
    s.add_clause([-sel(i)] + [v(i, c) for c in L[i]])
    for c in range(5):
        if c not in L[i]: s.add_clause([-v(i, c)])
I, J = np.nonzero(np.triu(far, 1))
for a, b in zip(I, J):
    for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
S = list(range(n))
assert not s.solve(assumptions=[sel(i) for i in S]), 'set is SEP-1 colourable'
for it in range(5):
    s.solve(assumptions=[sel(i) for i in S]); core = set(s.get_core()); S = [i for i in S if sel(i) in core or i < 5]
k = 5
while k < len(S):
    trial = S[:k] + S[k + 1:]
    if not s.solve(assumptions=[sel(i) for i in trial]): S = trial
    else: k += 1
W = [i for i in S if i >= 5]
sub = np.array(S); Fw = far[np.ix_(sub, sub)]
info = [{'pt': int(i), 'list': L[i], 'far_contacts': [a for a in range(5) if far[i, a]], 'deg': int(far[i, sub].sum()), '|x|': round(float(np.linalg.norm(X[i])), 4)} for i in W]
types = sorted(set(tuple(w['far_contacts']) for w in info))
common = sorted(set.intersection(*[set(t) for t in types])) if types else []
same_type_edges = sum(1 for i, j in zip(*np.nonzero(np.triu(far[np.ix_(W, W)], 1))) if info[i]['far_contacts'] == info[j]['far_contacts'])
cross_type_edges = int(np.triu(far[np.ix_(W, W)], 1).sum()) - same_type_edges
# unrestricted 5-colourability of the minimal witness (no anchoring, all lists = 5 colours)
s2 = Cadical153()
for i in range(len(S)): s2.add_clause([5 * i + c + 1 for c in range(5)])
for i, j in zip(*np.nonzero(np.triu(far[np.ix_(S, S)], 1))):
    for c in range(5): s2.add_clause([-(5 * int(i) + c + 1), -(5 * int(j) + c + 1)])
col_ok = s2.solve()
cd = D[:5, :5][np.triu_indices(5, 1)]
# SEP-1c on the minimal witness
import importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ['SC_MERGE'] = '0.5'
from sep import analyse
rec = analyse('min', X[sub], T)
print(json.dumps({'T': T, 'n_set': n, 'minimal_witness_points': len(W), 'contact_dists': [round(float(x), 4) for x in cd],
                  'list_size_hist': {k: sum(1 for w in info if len(w['list']) == k) for k in range(1, 6)}, 'witness_far_edges': int(np.triu(Fw[5:, 5:], 1).sum()),
                  'SEP1c_colours_min_witness': rec['SEP1_ok'], 'MERGE': MERGE, 'clusters': [[a for a in range(5) if cl[a] == c] for c in clusters],
                  'types(far contacts)': [list(t) for t in types], 'common_far_contacts': common, 'same_type_far_edges': same_type_edges, 'cross_type_far_edges': cross_type_edges,
                  'witness_5colourable_unrestricted': bool(col_ok)}))
for w in info: print(w)
np.save(sys.argv[2].replace('.npy', '_min.npy'), X[sub])
