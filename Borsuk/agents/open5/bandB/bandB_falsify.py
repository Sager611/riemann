"""bandB_falsify.py — independent numerical falsification test of the band-B claim (agent open5). Samples five-contact configurations in
the band-B deep region (r_B <= r <= 3/8, lam_min >= 2/27, all eta_m >= 1/16, sum s > D'' ~ 0.7401; sorted labelling), applies dr5's slice rule
(rules_B.json: heavy W_a = BH D_a, light W_a = BL (D_0 + D_1)/2 + GL D_a + KAP s_01 + K0) and computes the largest power-cell diameter in
the body ⋂_j B(p_j, 1) (pcell.c, alternating supports = lower bound). The certified claim says every value is < 1.
Usage: bandB_falsify.py NSAMP SIGMA SEED"""
import numpy as np, sys, os, json, itertools, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pc import pieces_maxdist
from geom5 import simplex_dirs, rand_rot
from fractions import Fraction as Fr
N = int(sys.argv[1]); SIG = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
rB = float(Fr(3256431, 8695552)); DPP = 813717991675 / 2 ** 40
rules = json.load(open('Borsuk/agents/dr5/rules_B.json'))
SL = [tuple(map(float, k.split())) for k in rules]; RL = list(rules.values())
PR = list(itertools.combinations(range(5), 2)); U = simplex_dirs()
def eta(P, lam, m):
    o = [a for a in range(5) if a != m]; B = P[o[1:]] - P[o[0]]
    n = np.linalg.svd(B)[2][-1]; return lam[m] * abs((P[m] - P[o[0]]) @ n)
vals = []; acc = 0; t0 = time.time(); worst = (0, None)
while acc < N:
    r = rng.uniform(rB, 0.375); D = U @ rand_rot(rng).T + SIG * rng.normal(size=(5, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); P = np.sqrt(r) * D
    if max(np.linalg.norm(P[a] - P[b]) for a, b in PR) > 1: continue
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
    if lam.min() < 2 / 27: continue
    if min(eta(P, lam, m) for m in range(5)) < 1 / 16: continue
    s = {(a, b): 1 - np.sum((P[a] - P[b]) ** 2) for a, b in PR}
    if sum(s.values()) <= DPP: continue
    order = np.argsort(lam); P = P[order]; lam = lam[order]
    s = {(a, b): 1 - np.sum((P[a] - P[b]) ** 2) for a, b in PR}
    Dg = np.zeros(5)
    for (a, b), v in s.items(): Dg[a] += v; Dg[b] += v
    j = next(i for i, (t0_, t1_) in enumerate(SL) if t0_ <= s[(0, 1)] <= t1_)
    BH, BL, GL, KAP, K0 = RL[j]
    W = BH * Dg; avg = (Dg[0] + Dg[1]) / 2
    for a in (0, 1): W[a] = BL * avg + GL * Dg[a] + KAP * s[(0, 1)] + K0
    n2 = (P ** 2).sum(1); Hs = []
    for i in range(5):
        J = [k for k in range(5) if k != i]; Hs.append((2 * (P[J] - P[i]), n2[J] - n2[i] - W[J] + W[i]))
    balls = (P.copy(), np.ones(5))
    hints = [(0.8 * P[i], 0.3) for i in range(5)]
    d, XY, feas, X0 = pieces_maxdist(balls, Hs, hints, [(i, i) for i in range(5)], 10, 25, int(rng.integers(1 << 30)))
    v = float(d.max()); vals.append(v); acc += 1
    if v > worst[0]: worst = (v, {'r': r, 'lam': np.round(lam, 4).tolist(), 's01': s[(0, 1)], 'slice': j, 'cells': np.round(d, 4).tolist()})
print(json.dumps({'samples': acc, 'sigma': SIG, 'max_cell_diam': round(max(vals), 5), 'q99': round(float(np.quantile(vals, 0.99)), 5),
                  'n_ge_1': int(sum(v >= 1 for v in vals)), 'worst': worst[1], 'sec': round(time.time() - t0, 1)}), flush=True)
