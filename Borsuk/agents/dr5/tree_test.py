"""Tree pilot on an empirical slice polytope (NOT rigorous cover) (agent dr5).  Usage: tree_test.py T0 T1 SLACK BH,BL,GL,KAP,K0 CELL CIRC MAXLEAVES MINH_LOG2"""
import sys, time, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicetree import *
from dr5lib import D0P7
a = sys.argv; T0, T1, SL = map(float, a[1:4]); BH, BL, GL, KAP, K0 = map(float, a[4].split(',')); CELL = int(a[5]); CIRC = a[6] == '1'
MAXL = int(a[7]); MINH = 2.0 ** -int(a[8])
S1 = np.load('Borsuk/agents/dr5/out/sorted_samples.npy'); S2 = np.load('Borsuk/agents/dr5/out/rr_sorted.npz')['S']; S = np.vstack([S1, S2])
DIRS = list(np.load('Borsuk/agents/dr5/out/dirs2.npy'))
SLC = S[(S[:, 0] >= T0 - 0.01) & (S[:, 0] <= T1 + 0.01)]
A = []; b = []
for d in DIRS: A.append(np.r_[d, 0.0]); b.append((SLC @ d).max() + SL)
A.append(np.r_[-np.ones(10), 0.0]); b.append(-D0P7)
e = np.zeros(11); e[0] = 1; A.append(e); b.append(T1); A.append(-e); b.append(-T0)
Q = QPoly(np.array(A), np.array(b), [(0, 1)] * 10 + [(3/8, 0.3795)]); Q.tighten()
W0 = np.zeros(5); W0[0] = W0[1] = K0; Wm = np.zeros((5, 11)); Dm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Dm[p, k] = 1; Dm[q, k] = 1
for h in (2, 3, 4): Wm[h] = BH * Dm[h]
for l in (0, 1): Wm[l] = BL * (Dm[0] + Dm[1]) / 2 + GL * Dm[l]; Wm[l, 0] += KAP
yref = np.r_[SLC[(SLC[:, 0] >= T0) & (SLC[:, 0] <= T1)].mean(0), 0.3752]
tr = Tree(Q, CELL, W0, Wm, CIRC, yref, minh=MINH, maxleaves=MAXL)
info = tr.run(); info.update({'slice': [T0, T1], 'slack': SL}); print(json.dumps(info))

