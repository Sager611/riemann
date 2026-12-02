import sys, numpy as np, subprocess
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR, H0
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
R = np.vstack([np.load(f)['R'] for f in sys.argv[1:]])
r = R[:, 0]; S = R[:, 1:11]; L = R[:, 11:16]; ET = R[:, 16:21]
# sorted labelling
SS = np.zeros_like(S); LS = np.zeros_like(L)
for i in range(len(S)):
    o = np.argsort(L[i]); inv = {o[q]: q for q in range(5)}
    for k, (a, b) in enumerate(PR): SS[i, kk(inv[a], inv[b])] = S[i, k]
    LS[i] = L[i][o]
inR = np.array([ET[i].min() > H0(r[i]) for i in range(len(r))])
print('n', len(R), 'in R-prime (eta ok)', inR.sum(), 'r range', r.min().round(5), r.max().round(5), 'sum s', S.sum(1).min().round(4), S.sum(1).max().round(4))
print('sorted s max per coord (RR):', np.round(SS.max(0), 3).tolist())
print('sorted s max per coord (RR & not R):', np.round(SS[~inR].max(0), 3).tolist() if (~inR).any() else None)
print('lam sorted min/max:', np.round(LS.min(0), 3).tolist(), np.round(LS.max(0), 3).tolist())
print('max pair is light pair (0,1):', np.mean(np.argmax(SS, 1) == 0))
# goodness under powd 1/4 + 0.02 light (sorted: light = 0,1)
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 10\n')
def Dvec(s):
    D = np.zeros(5)
    for k, (a, b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
    return D
idx = np.random.default_rng(0).choice(len(SS), min(300, len(SS)), replace=False)
out = []
for i in idx:
    s = SS[i]; W = 0.25 * Dvec(s); W[0] += 0.02; W[1] += 0.02
    p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in W) + '\n'); p.stdin.flush()
    out.append(float(p.stdout.readline().split()[0]))
out = np.array(out)
print('powd1/4+0.02light on RR samples: max %.4f q90 %.4f; on non-R ones: max %.4f' % (out.max(), np.quantile(out, .9), out[~inR[idx]].max() if (~inR[idx]).any() else -1))
for j in np.argsort(-out)[:6]:
    i = idx[j]; print(round(out[j], 4), 'inR', inR[i], 'r', round(r[i], 5), 'eta', np.round(ET[i], 3).tolist(), 's', np.round(SS[i], 3).tolist())
np.savez('Borsuk/agents/dr5/out/rr_sorted.npz', S=SS, L=LS, r=r, inR=inR, ET=ET)

