import sys, subprocess, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
R = np.load(sys.argv[1])['R']; r = R[:, 0]; S = R[:, 1:11]; L = R[:, 11:16]; ET = R[:, 16:21]
SS = np.zeros_like(S); LS = np.zeros_like(L)
for i in range(len(S)):
    o = np.argsort(L[i]); inv = {o[q]: q for q in range(5)}
    for k, (a, b) in enumerate(PR): SS[i, kk(inv[a], inv[b])] = S[i, k]
    LS[i] = L[i][o]
print('n', len(R), 'r', r.min().round(5), r.max().round(5), 'sum s', S.sum(1).min().round(4), S.sum(1).max().round(4))
print('sorted s max', np.round(SS.max(0), 3).tolist()); print('lam sorted min', np.round(LS.min(0), 4).tolist(), 'max', np.round(LS.max(0), 4).tolist())
print('max pair = (0,1):', np.mean(np.argmax(SS, 1) == 0), ' s01 range', SS[:, 0].min().round(3), SS[:, 0].max().round(3))
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 8\n')
def Wr(s):
    D = np.zeros(5)
    for k, (a, b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
    w = 0.25 * D; avg = (D[0] + D[1]) / 2
    for a in (0, 1): w[a] = 0.25 * avg + 0.03 * s[0]
    return w
idx = np.random.default_rng(0).choice(len(SS), min(250, len(SS)), replace=False); out = []
for i in idx:
    s = SS[i]; p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in Wr(s)) + '\n'); p.stdin.flush()
    out.append(float(p.stdout.readline().split()[0]))
out = np.array(out); print('pairavg rule: max %.4f q90 %.4f' % (out.max(), np.quantile(out, .9)))
for j in np.argsort(-out)[:4]: i = idx[j]; print(round(out[j], 4), 'r %.5f' % r[i], 'lam', np.round(LS[i], 3).tolist(), 's', np.round(SS[i], 3).tolist())

