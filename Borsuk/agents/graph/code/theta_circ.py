import numpy as np, json, sys
from scipy.optimize import linprog
def theta_circ(N, S):
    """Lovasz theta of Cay(Z_N, +-S) via circulant LP: max N*sum_s b(s) s.t. b(0)=1/N, b(s)=0 (s in S), b even, bhat >= 0."""
    SS = set(S) | {(N - s) % N for s in S}
    reps = sorted({min(s, N - s) for s in range(1, N)})          # free orbit reps (s ~ -s)
    free = [r for r in reps if r not in SS]
    # variables: b(r) for r in free (b(0) fixed 1/N); bhat(k) = 1/N + sum_r mult_r b(r) cos(2pi k r/N) >= 0
    mult = [1 if 2 * r == N else 2 for r in free]
    c = -np.array([N * m for m in mult], float)                    # maximise N*(b0 + sum mult b)
    A = []; bb = []
    for k in range(N):
        A.append([-m * np.cos(2 * np.pi * k * r / N) for m, r in zip(mult, free)]); bb.append(1.0 / N)
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(bb), bounds=[(None, None)] * len(free), method='highs')
    return 1 + (-res.fun), res
N = 13; S = [2, 3, 4, 6]
tG, _ = theta_circ(N, S)
comp = [s for s in range(1, N // 2 + 1) if s not in S]
tGc, _ = theta_circ(N, comp)
print('theta(Gamma19) =', tG, ' theta(complement) =', tGc, ' product =', tG * tGc)
for N, S in [(22,(1,2,3,4,6,10)),(22,(1,2,3,4,6,10,11)),(22,(1,2,3,4,7,11)),(22,(1,2,3,4,10,11)),(22,(1,2,3,5,10,11)),(23,(1,2,3,4,6,10)),(23,(1,2,3,4,8,11)),(23,(1,2,3,5,6,8)),(25,(1,2,3,4,6,10,12))]:
    comp = [s for s in range(1, N // 2 + 1) if s not in S]
    print(N, S, 'theta(comp) =', round(theta_circ(N, comp)[0], 4), '(R^6 needs <= 7)')
