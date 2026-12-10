import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import json, numpy as np, copy, subprocess, sys
from fractions import Fraction as F
O = 'Borsuk/agents/open5/kkm/d5/'
for c in ['m2', 'p1', 'p2', 'm3b', 'm3c']:
    D = json.load(open(O + 'd5_%s.json' % c)); P = np.array(D['P']); V = np.array(D['V'])
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True); Vh = V / np.linalg.norm(V, axis=1, keepdims=True)
    M = Vh.T @ Ph                       # maximise tr(Q^T ...) : Q aligns Vh -> Ph  (rows): min |Vh Q - Ph|
    A, s, Bt = np.linalg.svd(M); Q = A @ Bt
    print(c, 'Procrustes rotation - I: %.2e' % np.abs(Q - np.eye(4)).max(), ' det %.3f' % np.linalg.det(Q), ' sing. values', np.round(s, 4))
# mutation tests
src = O + 'cert_al_p2.json'; D = json.load(open(src)); muts = {}
m = copy.deepcopy(D); m['T2'] = str(F(m['T2']) + F(1, 10**9)); muts['T2 up'] = m
m = copy.deepcopy(D); b = [F(t) for t in m['b']]; b[3] += F(1, 50); m['b'] = [str(t) for t in b]; muts['offset +0.02'] = m
m = copy.deepcopy(D); m['C'] = [str(F(m['C'][0]) + F(1, 1000)), m['C'][1], m['C'][2]]; muts['C changed'] = m
m = copy.deepcopy(D); f = [[F(t) for t in p] for p in m['frame5']]; f[0][0] += F(1, 1000); f[0][1] -= F(1, 1000); m['frame5'] = [[str(t) for t in p] for p in f]; muts['frame perturbed'] = m
m = copy.deepcopy(D); x = [[F(t) for t in p] for p in m['x']]; x[1][0] += F(1, 10**6); m['x'] = [[str(t) for t in p] for p in x]; muts['point off H'] = m
for k, m in muts.items():
    p = (_paths_os.path.join(_paths_tmp(), 'open5_mut_hyp.json')); json.dump(m, open(p, 'w'))
    o = subprocess.run([sys.executable, 'Borsuk/agents/open5/kkm_verify_hyp.py', p], capture_output=True, text=True).stdout.strip().splitlines()[0]
    print(k, '|', o[:80])
