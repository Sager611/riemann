"""inspect_sol.py — independent float re-check of a joint.py solution (no reuse of Prob)."""
import sys, json, numpy as np
D = json.load(open(sys.argv[1])); P = np.array(D['P']); X = np.array(D['X']); b = np.array(D['b']); r = D['r']; U = np.array(D['U'])
print('r', r, 'T', D['T'])
print('|p|^2', (P**2).sum(1))
cd = [((P[a]-P[c])**2).sum() for a in range(5) for c in range(a+1,5)]; print('contact d2', np.round(cd, 6))
G = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(G, np.r_[np.zeros(4),1]); print('lam', np.round(lam, 4))
M = P.T @ U; print('M asym', np.abs(M-M.T).max(), 'eig', np.round(np.linalg.eigvalsh((M+M.T)/2), 4))
print('UU^T check', np.round(U @ U.T, 6)[0])
print('|x|^2 - r max', ((X**2).sum(1) - r).max())
print('max d2 to contacts', ((X[:,None,:]-P[None])**2).sum(2).max())
D2 = ((X[:,None,:]-X[None])**2).sum(2)
print('pair d2', [round(D2[k,k+5], 9) for k in range(5)])
cross = max(D2[i,j] for i in range(10) for j in range(i+1,10) if j != i+5); print('max cross d2', cross)
S = X @ U.T + b
for i in range(10):
    s = i % 5; gap = S[i, s] - np.delete(S[i], s).max(); print('pt', i, 'cell', s, 'argmax', int(np.argmax(S[i])), 'gap %.2e' % gap, '|x|^2 %.5f' % (X[i]**2).sum())
# facet heights, d
from itertools import combinations
hs = []
for m in range(5):
    Q = np.delete(P, m, 0); A = Q[1:] - Q[0]; nrm = np.linalg.svd(A)[2][-1]; hs.append(abs(nrm @ Q[0]))
print('facet dist from 0', np.round(hs, 4), 'd =', min(hs))
print('apex c = ', np.round(-np.linalg.lstsq(U, b - b.mean(), rcond=None)[0], 5))

