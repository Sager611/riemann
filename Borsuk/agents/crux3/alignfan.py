#!/usr/bin/env python3
"""alignfan.py (agent crux3): the CONTACT-ALIGNED central fan as a FIXED rule. Rotation Q0 = Procrustes fit of 4 simplex directions to
the 4 contact directions (best of 120 assignments); optional extra rotation search (NM) minimising the band violation.  On a dense
sample of the outer body (rays to the boundary, support points, interior shell) report: max distance of a same-cell pair (relaxed
cover value) and, for each T, the max distance among same-cell pairs with distance <= 1 and the number of same-cell pairs in [T, 1]
(band rule test: a fixed rule with margin 1 - T exists on the sample iff the count is 0).  Usage: alignfan.py INST NRAY NINT SEED T1,T2"""
import sys, json, numpy as np
from itertools import permutations
inst = json.load(open(sys.argv[1])); NRAY, NINT, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); Ts = [float(t) for t in sys.argv[5].split(',')]
rng = np.random.default_rng(seed); r = inst['r']; R = np.sqrt(r); P = np.array(inst['centers'] if 'centers' in inst else inst['P'], float)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
Ph = P / np.linalg.norm(P, axis=1, keepdims=True); best = (1e9, None)
for omit in range(5):
    idx = [k for k in range(5) if k != omit]
    for perm in permutations(idx):
        A = V5[list(perm)]; U_, _, Vt_ = np.linalg.svd(Ph.T @ A); Q0 = U_ @ Vt_
        for sgn in (1, -1):
            Q = Q0 if sgn == 1 else Q0 @ np.diag([1, 1, 1, -1]) if False else Q0
        c = np.sum((A @ Q0.T - Ph) ** 2)
        if c < best[0]: best = (c, Q0)
Q0 = best[1]
def smax(d):
    s = np.full(len(d), R)
    for q in P:
        dq = d @ q; s = np.minimum(s, dq + np.sqrt(np.maximum(dq * dq + 1 - q @ q, 0)))
    for nv, c in cuts:
        dn = d @ nv; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return s
d = rng.normal(size=(NRAY, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); sm = smax(d); S = [d * sm[:, None] * (1 - 1e-12)]
d2_ = rng.normal(size=(NINT, 4)); d2_ /= np.linalg.norm(d2_, axis=1, keepdims=True); sm2 = smax(d2_)
S.append(d2_ * (sm2 * rng.uniform(0.85, 1.0, NINT) ** 0.25)[:, None]); S = np.vstack(S)
cl = np.argmax(S @ (V5 @ Q0.T).T, 1); out = {'inst': sys.argv[1], 'procrustes_residual': round(float(best[0]), 4), 'n': len(S),
      'contact_cells': np.argmax(P @ (V5 @ Q0.T).T, 1).tolist()}
relax = 0.0; band = {T: [0, 0.0] for T in Ts}
for k in range(5):
    I = np.flatnonzero(cl == k); Y = S[I]
    for s in range(0, len(Y), 2000):
        D2 = ((Y[s:s + 2000, None] - Y[None]) ** 2).sum(-1); relax = max(relax, float(np.sqrt(D2.max())))
        for T in Ts:
            m = (D2 >= T * T) & (D2 <= 1.0); band[T][0] += int(m.sum()) // 1; band[T][1] = max(band[T][1], float(np.sqrt(D2[m].max())) if m.any() else 0.0)
out['relaxed_max_same_cell'] = round(relax, 4); out['band'] = {str(T): {'pairs_in_band': v[0], 'max': round(v[1], 5)} for T, v in band.items()}
print(json.dumps(out), flush=True)
