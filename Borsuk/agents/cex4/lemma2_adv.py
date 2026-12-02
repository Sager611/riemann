#!/usr/bin/env python3
"""Falsify the non-spherical extension of sph's Lemma 2 (edge-plane projection).
Edge pq, B5 = open ball B((p+q)/2, 1/2) (generalises sph's cap), W = span(p, q) (origin = centre 0 of the ball B(0, sqrt r)
containing everything), pi = projection to W^perp.  Claim to test: x ~ y, x, y not in B5 => <pi_x, pi_y> <= 0.
Adversary: maximise <pi_x, pi_y> over p, q, x, y in B(0, sqrt r), all pairwise <= 1, |p-q| = |x-y| = 1, |x-m|,|y-m| >= 1/2;
optionally (PIN=1) add 5 contacts c_1..c_5 on the sphere |c|^2 = r with 0 in conv (weights >= LMIN) so the circumcentre is 0.
Usage: lemma2_adv.py r NSTART SEED PIN"""
import sys, json, numpy as np
from scipy.optimize import minimize
r, NS, seed, PIN = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
PQSPH = int(sys.argv[5]) if len(sys.argv) > 5 else 0   # 1: p, q on the circumsphere (contacts)
rng = np.random.default_rng(seed); R = np.sqrt(r)
NP = 4 + (5 if PIN else 0)
def unpack(z):
    P = z[:NP * 4].reshape(NP, 4); lam = z[NP * 4:] if PIN else None; return P, lam
def proj(P):
    p, q, x, y = P[:4]; B = np.linalg.qr(np.c_[p, q])[0]; Pi = np.eye(4) - B @ B.T
    return Pi @ x, Pi @ y
def obj(z):
    P, _ = unpack(z); px, py = proj(P); return -(px @ py)
iu = np.triu_indices(NP, 1)
def ineq(z):
    P, lam = unpack(z); D = ((P[:, None] - P[None]) ** 2).sum(-1)[iu]
    m = (P[0] + P[1]) / 2
    out = [1 - D, r - (P * P).sum(1), [((P[2] - m) ** 2).sum() - 0.25, ((P[3] - m) ** 2).sum() - 0.25]]
    if PIN: out.append(lam - 0.02)
    return np.concatenate([np.atleast_1d(o) for o in out])
def eq(z):
    P, lam = unpack(z); out = [[((P[0] - P[1]) ** 2).sum() - 1, ((P[2] - P[3]) ** 2).sum() - 1]]
    if PIN:
        C = P[4:]; out += [(C * C).sum(1) - r, lam @ C, [lam.sum() - 1]]
    if PQSPH == 1: out.append([(P[0] * P[0]).sum() - r, (P[1] * P[1]).sum() - r])
    if PQSPH == 2: out.append([(P[1] * P[1]).sum() - r])   # only q on the sphere
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])
best = (-9, None)
for s in range(NS):
    P0 = rng.normal(size=(NP, 4)); P0 *= (R * rng.uniform(0.7, 1, NP) / np.linalg.norm(P0, axis=1))[:, None]
    z0 = np.r_[P0.ravel(), np.full(5, 0.2)] if PIN else P0.ravel()
    res = minimize(obj, z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': ineq}, {'type': 'eq', 'fun': eq}], options={'maxiter': 2000, 'ftol': 1e-13})
    z = res.x; v = max(np.abs(eq(z)).max(), max(0, -ineq(z).min()))
    if v < 1e-8 and -res.fun > best[0]: best = (-res.fun, z)
P, lam = unpack(best[1]); px, py = proj(P)
print(json.dumps({'r': r, 'pin': PIN, 'pq_on_sphere': PQSPH, 'max_ip': round(float(best[0]), 6), 'norms2': [round(float(v @ v), 4) for v in P[:4]], 'pi_norms': [round(float(np.linalg.norm(px)), 4), round(float(np.linalg.norm(py)), 4)],
                  'dists_xp_xq_yp_yq': [round(float(np.linalg.norm(P[a] - P[b])), 4) for a, b in ((2, 0), (2, 1), (3, 0), (3, 1))]}))
np.save('Borsuk/agents/cex4/out/l2adv_%s_%d.npy' % (r, PIN), P)
