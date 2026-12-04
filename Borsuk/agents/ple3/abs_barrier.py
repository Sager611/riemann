r"""abs_barrier.py - EXACT abstract barrier (finite combinatorics, no geometry): labelled points on the b-circle at rational angles;
edges = ALL pairs with angular distance > TS (same label) or > TC (different labels).  Checks by exhaustive search that V2 fails:
there is no set O without same-label edges such that the graph minus O is bipartite.  (So no proof of V2 / HALF / ARC can use only
'same-cell T-far pairs have b-angle > TS' and 'cross-cell T-far pairs have b-angle > TC'.)  Also checks that every vertex has a
same-label edge (all points conflicted).  usage: abs_barrier.py"""
from fractions import Fraction as F
import itertools
def angd(a, b):
    d = (a - b) % 360; return min(d, 360 - d)
def v2_exists(phi, lab, TS, TC):
    n = len(phi); E = [(i, j) for i in range(n) for j in range(i + 1, n)
                       if (lab[i] == lab[j] and angd(phi[i], phi[j]) > TS) or (lab[i] != lab[j] and angd(phi[i], phi[j]) > TC)]
    adj = [[] for _ in range(n)]
    for i, j in E: adj[i].append(j); adj[j].append(i)
    conflicted = all(any(lab[j] == lab[i] for j in adj[i]) for i in range(n))
    for mask in range(1 << n):
        O = [(mask >> i) & 1 for i in range(n)]
        if any(O[i] and O[j] and lab[i] == lab[j] for i, j in E): continue
        # bipartite check of G - O
        col = [-1] * n; ok = True
        for s in range(n):
            if O[s] or col[s] >= 0: continue
            col[s] = 0; st = [s]
            while st and ok:
                v = st.pop()
                for w in adj[v]:
                    if O[w]: continue
                    if col[w] < 0: col[w] = 1 - col[v]; st.append(w)
                    elif col[w] == col[v]: ok = False; break
            if not ok: break
        if ok: return True, len(E), conflicted
    return False, len(E), conflicted
# (1) dense: 18 points every 20 degrees (offset 1/3), labels cycling 0,1,2; TS = 120, TC = 77
phi = [F(20 * k) + F(1, 3) for k in range(18)]; lab = [k % 3 for k in range(18)]
ok, ne, cf = v2_exists(phi, lab, 120, 77)
print(f'dense N=18 (20-deg spacing, labels cycling), TS=120, TC=77: edges {ne}, all conflicted {cf}, V2 colouring exists: {ok}')
# (2) pentagonal clusters at 72-degree spacing (from abs_poly.py, TC = 70): clusters (labels) and angles
cl = [((0, 1, 2), (F(0), F(-2), F(-1))), ((0, 2), (F(72), F(70))), ((0, 1, 2), (F(144), F(145), F(143))), ((0, 2), (F(216), F(218))), ((0, 2), (F(287), F(288)))]
phi2 = []; lab2 = []
for labs, angs in cl:
    for l, a in zip(labs, angs): phi2.append(a % 360); lab2.append(l)
ok2, ne2, cf2 = v2_exists(phi2, lab2, 120, 70)
print(f'pentagonal N={len(phi2)} (clusters at 72-deg spacing), TS=120, TC=70: edges {ne2}, all conflicted {cf2}, V2 colouring exists: {ok2}')
