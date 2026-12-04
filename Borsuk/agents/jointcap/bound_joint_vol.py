"""bound_joint_vol.py (NUMERICAL): the joint (balanced + VF) layer-cake LP of bound_joint.py with one extra GLOBAL constraint
coupling the levels: the layer volume  int ds int (1/g) dmu_s(g) = vol{|phi| <= s_max, grad != 0} <= 2 pi^2.
Single LP over all (level, gradient) cells.  Usage: python bound_joint_vol.py r"""
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
sys.argv = [sys.argv[0], sys.argv[1]]
src = open("bound_joint.py").read().split("ss = np.linspace")[0]
exec(src)
fb = lambda s, l: 15 * float(pb(s, l))
fv = lambda s, l: 20 * float(pv(s, l))
ss = np.linspace(-0.045, 0.045, 46)
ds = ss[1] - ss[0]
gg2 = np.linspace(0.02, 0.40, 77)
nS, nG = len(ss), len(gg2)
c = np.zeros(nS * nG)
A = lil_matrix((nS * nG + 1, nS * nG))
b = np.zeros(nS * nG + 1)
for i, s in enumerate(ss):
    for j, g in enumerate(gg2):
        k = i * nG + j
        c[k] = -(fb(s, np.sqrt(g * g + s * s)) + fv(s, np.sqrt(g * g + s * s))) / g * ds / (2 * np.pi ** 2)
        A[nS * nG, k] = ds / g                       # volume
        for jj in range(j + 1):                      # tail constraint rows (i, jj): sum_{j >= jj} m_ij <= T
            A[i * nG + jj, k] = 1.0
    for jj, g in enumerate(gg2):
        b[i * nG + jj] = 2 * np.pi ** 2 / F(np.arctan(g / (0.5 + abs(s))))
b[nS * nG] = 2 * np.pi ** 2
res_nv = linprog(c, A_ub=A[:nS * nG].tocsr(), b_ub=b[:nS * nG], bounds=[(0, None)] * (nS * nG), method="highs")
res_v = linprog(c, A_ub=A.tocsr(), b_ub=b, bounds=[(0, None)] * (nS * nG), method="highs")
print(f"r={rr}: joint LP without volume = {-res_nv.fun:.4f}, with layer volume <= 2pi^2: {-res_v.fun:.4f}")

