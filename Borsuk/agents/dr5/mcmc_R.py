"""MCMC exploration of R' = DR*(band) with sum s > D0P7 (agent dr5; numerical).  Usage: mcmc_R.py SEED NSTEP OUT.npz"""
import sys, glob, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import *
seed, NSTEP, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
MODE = sys.argv[4] if len(sys.argv) > 4 else 'R'   # 'R' = R' (all DR* conditions); 'RR' = R'': drop eta (keep pair bound lam*delta > 1/16) and cover
rng = np.random.default_rng(seed)
def ok(P, r):
    if not (3/8 < r < 0.3795): return False, None
    D = np.sum((P[:, None] - P[None])**2, 2)
    if D.max() > 1 + 1e-9: return False, None
    try: lam = lam_of(P)
    except np.linalg.LinAlgError: return False, None
    if lam.min() <= 183/2000: return False, None
    s = svec(P)
    if s.sum() <= D0P7: return False, None
    et = eta(P, lam)
    if MODE == 'R':
        if et.min() <= H0(r): return False, None
        if covered(P, lam): return False, None
    else:
        q = 1 - s
        for k, (a, b) in enumerate(PR):
            if min(lam[a], lam[b]) * np.sqrt(max(q[k], 0)) <= 1/16: return False, None
    return True, (s, lam, et)
starts = []
for f in sorted(glob.glob('Borsuk/agents/p7cert/aws/t5*/*.json')):
    J = json.load(open(f)); z = np.array(J['z']); P = z[:20].reshape(5, 4); r = float(np.mean(np.sum(P**2, 1)))
    P = np.sqrt(r) * P / np.linalg.norm(P, axis=1)[:, None]
    good, _ = ok(P, r)
    if good: starts.append((P, r))
print('starts', len(starts), flush=True)
P, r = starts[rng.integers(len(starts))]
recs = []; acc = 0; sig = 0.01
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
        if rng.uniform() < 0.05:
            P, r = starts[rng.integers(len(starts))]
R = np.array(recs)
np.savez(OUT, R=R)
print('steps', NSTEP, 'acc', acc, 'recs', len(R), 'sig', sig)


