"""open3/levels.py - feasibility of the L-level construction: difference constraints on x_l = log rho_l (agent open3)."""
import sys, itertools, numpy as np
def system(n, thT, thA):
    L = len(thT); t = 180.0 / n; ct = np.cos(np.radians(t))
    c = lambda a, b: np.cos(np.radians(60 - a - b))
    W = {}
    for l in range(L):
        for m in range(L):
            if l == m: continue
            # deviation from antipodal between T-level l and A-level m (A at off_m + t + 2tk, T at off_l + 2tj)
            d = ((l - m) * 2 * t / L - t) % (2 * t); dev = min(d, 2 * t - d)
            W[(l, m)] = np.log(c(thT[l], thA[m]) * ct / (c(thT[m], thA[m]) * np.cos(np.radians(dev))))
            # cross-structure T x T (dev 0 worst case): rho_l * Lambda(th_m)/rho_m <= cos(60 - th_l)
            Lam = 2 * np.cos(np.radians(60 + thT[m]))
            W[(l, m)] = min(W[(l, m)], np.log(np.cos(np.radians(60 - thT[l])) / Lam))
    # self T x T across structures (l = m): Lambda(th_l) <= cos(60 - th_l)
    selfok = min(np.log(np.cos(np.radians(60 - thT[l])) / (2 * np.cos(np.radians(60 + thT[l])))) for l in range(L))
    return W, selfok
def best_slack(W, L):
    # max s s.t. x_l - x_m + s <= W[l,m]: s* = min over simple cycles of mean weight
    best = np.inf; cyc = None
    for k in range(2, L + 1):
        for perm in itertools.permutations(range(L), k):
            if perm[0] != min(perm): continue
            w = sum(W[(perm[i], perm[(i + 1) % k])] for i in range(k)) / k
            if w < best: best, cyc = w, perm
    return best, cyc
def solve_x(W, L, s):
    # Bellman-Ford: x_l <= x_m + W[l,m] - s ; start x = 0
    x = np.zeros(L)
    for _ in range(L + 2):
        for (l, m), w in W.items(): x[l] = min(x[l], x[m] + w - s)
    return x
if __name__ == '__main__':
    n = int(sys.argv[1]); L = int(sys.argv[2]); v = list(map(float, sys.argv[3:3 + 2 * L]))
    thT, thA = v[:L], v[L:]
    W, selfok = system(n, thT, thA)
    s, cyc = best_slack(W, L)
    x = solve_x(W, L, s / 2)
    print('slack*', round(s, 5), 'cycle', cyc, 'selfok', round(selfok, 4), 'rho ratios', np.round(np.exp(x - x[0]), 5))
