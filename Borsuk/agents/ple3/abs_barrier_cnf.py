r"""abs_barrier_cnf.py - write the CNF 'a V2 colouring exists' for the dense abstract configuration N points, spacing 360/N (offset 1/3),
labels cycling, edges = all pairs with angular distance > TS (same label) / > TC (cross); exact rational angles.  Variables: o_i (i in O),
s_i (side of i in G - O).  Clauses: same-label edge: (-o_i or -o_j); every edge: (o_i or o_j or s_i or s_j), (o_i or o_j or -s_i or -s_j).
usage: abs_barrier_cnf.py N TS TC OUT.cnf"""
import sys
from fractions import Fraction as F
N, TS, TC, OUT = int(sys.argv[1]), F(sys.argv[2]), F(sys.argv[3]), sys.argv[4]
def angd(a, b):
    d = (a - b) % 360; return min(d, 360 - d)
phi = [F(360, N) * k + F(1, 3) for k in range(N)]; lab = [k % 3 for k in range(N)]
cl = []
for i in range(N):
    for j in range(i + 1, N):
        d = angd(phi[i], phi[j]); same = lab[i] == lab[j]
        if (same and d > TS) or ((not same) and d > TC):
            o_i, o_j, s_i, s_j = i + 1, j + 1, N + i + 1, N + j + 1
            if same: cl.append([-o_i, -o_j])
            cl.append([o_i, o_j, s_i, s_j]); cl.append([o_i, o_j, -s_i, -s_j])
with open(OUT, 'w') as f:
    f.write(f'p cnf {2 * N} {len(cl)}\n')
    for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
print(f'N {N} TS {TS} TC {TC}: {len(cl)} clauses -> {OUT}')
