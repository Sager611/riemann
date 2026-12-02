"""Primal test of affine rules on R' samples (sorted labelling) and on mixtures (agent dr5; numerical).
Rule family: heavy a: W_a = BH*D_a;  light a in {0,1}: W_a = BL*(D_0 + D_1)/2 + GL*D_a + KAP*s_01 + K0.  Usage: rule_test.py BH BL GL KAP K0 NMIX SEED"""
import sys, subprocess, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
BH, BL, GL, KAP, K0 = map(float, sys.argv[1:6]); NMIX, SEED = int(sys.argv[6]), int(sys.argv[7])
S1 = np.load('Borsuk/agents/dr5/out/sorted_samples.npy'); S2 = np.load('Borsuk/agents/dr5/out/rr_sorted.npz')['S']
S = np.vstack([S1, S2]); rng = np.random.default_rng(SEED)
def W(s):
    D = np.zeros(5)
    for k, (p, q) in enumerate(PR): D[p] += s[k]; D[q] += s[k]
    w = BH * D; avg = (D[0] + D[1]) / 2
    for a in (0, 1): w[a] = BL * avg + GL * D[a] + KAP * s[0] + K0
    return w
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 8\n')
def ev(s):
    p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in W(s)) + '\n'); p.stdin.flush()
    o = p.stdout.readline().split(); return float(o[0]) if o[0] != 'nan' else np.nan
idx = rng.choice(len(S), 300, replace=False)
v1 = np.array([ev(S[i]) for i in idx])
mix = []
for t in range(NMIX):
    i, j = rng.choice(len(S), 2, replace=False); l = rng.uniform(); mix.append(ev(l * S[i] + (1 - l) * S[j]))
mix = np.array(mix)
print('rule BH %.3f BL %.3f GL %.3f KAP %.3f K0 %.3f | samples max %.4f q99 %.4f | mixtures max %.4f' % (BH, BL, GL, KAP, K0, np.nanmax(v1), np.nanquantile(v1, .99), np.nanmax(mix) if len(mix) else -1))

