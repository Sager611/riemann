"""MCMC exploration of the five-contact rest just below 3/8 (agent dr5; numerical).
Region B: 77/208 < r <= 3/8, lam_min > lam*(r) (Lemma R'), eta_m > Hm(r) (Lemma P (a)/(b)), sum s > D0P7 (Lemma Delta).
Usage: mcmc_B.py SEED NSTEP OUT.npz RLO"""
import sys, glob, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import *
seed, NSTEP, OUT, RLO = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4])
RHI = float(sys.argv[5]) if len(sys.argv) > 5 else 3/8
rng = np.random.default_rng(seed); C77 = 77 / 208
def lamstar(r):
    c = C77; A = c; B = 2 * r - 2 * c; Cc = c - r; disc = B * B - 4 * A * Cc
    roots = [(-B - np.sqrt(disc)) / (2 * A), (-B + np.sqrt(disc)) / (2 * A)]
    L = min([x for x in roots if 0 < x < 1], default=0.0)
    return min(2 / 27, L)
def Hm(r):
    a = min(41 / 1024, np.sqrt(max(r - 50463 / 136316, 0))); b = min(1 / 16, np.sqrt(max(r - 50351 / 135868, 0)))
    c = min(3 / 64, np.sqrt(max(r - 25251 / 68236, 0))); d = min(9 / 128, np.sqrt(max(r - 25105 / 67652, 0)))
    return max(a, b, c, d)
def ok(P, r):
    if not (max(RLO, C77) < r <= RHI): return False, None
    D = np.sum((P[:, None] - P[None])**2, 2)
    if D.max() > 1 + 1e-9: return False, None
    try: lam = lam_of(P)
    except np.linalg.LinAlgError: return False, None
    if lam.min() <= lamstar(r): return False, None
    s = svec(P)
    if s.sum() <= D0P7: return False, None
    et = eta(P, lam)
    if et.min() <= Hm(r): return False, None
    return True, (s, lam, et)
starts = []
d = np.load('Borsuk/agents/dr5/out/mc1.npz')
for f in sorted(glob.glob('Borsuk/agents/p7cert/aws/t5*/*.json')):
    J = json.load(open(f)); z = np.array(J['z']); P = z[:20].reshape(5, 4); r = float(np.mean(np.sum(P**2, 1)))
    P = np.sqrt(r) * P / np.linalg.norm(P, axis=1)[:, None]
    for target in (0.3745, 0.374, 0.373, 0.3735, 0.3728, 0.3722, 0.3715, 0.371):
        al = np.sqrt(target / r); Q = al * P
        good, _ = ok(Q, target)
        if good: starts.append((Q, target))
print('starts', len(starts), flush=True)
if not starts: sys.exit()
P, r = starts[rng.integers(len(starts))]
recs = []; acc = 0; sig = 0.005
for it in range(NSTEP):
    Pn = P + sig * rng.normal(size=(5, 4)); rn = r + 0.3 * sig * 0.01 * rng.normal()
    Pn = np.sqrt(rn) * Pn / np.linalg.norm(Pn, axis=1)[:, None]
    good, dat = ok(Pn, rn)
    if good:
        P, r = Pn, rn; acc += 1
        if acc % 5 == 0: recs.append(np.r_[r, dat[0], dat[1], dat[2]])
    if it % 2000 == 1999:
        rate = acc / (it + 1)
        if rate > 0.4: sig *= 1.3
        elif rate < 0.15: sig *= 0.7
        if rng.uniform() < 0.05: P, r = starts[rng.integers(len(starts))]
np.savez(OUT, R=np.array(recs)); print('acc', acc, 'recs', len(recs), 'sig', sig)



