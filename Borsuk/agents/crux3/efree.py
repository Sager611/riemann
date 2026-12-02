#!/usr/bin/env python3
"""efree.py (agent crux3): X-free union bound for the central fan: E_free = E_Q #{cells k : diam(C_k(Q) ∩ Ω) >= T}, Ω the outer body of a
configuration.  Since C_k ∩ Ω is convex, diam >= 1 iff it contains an exact unit pair, so E_free(1) >= sup_X E1(X) over admissible X
with that configuration: E_free(1) < 1 would prove UB(1) at that configuration (here only estimated from boundary samples, a LOWER
estimate of each diameter).  Usage: efree.py INST NB NROT SEED T1,T2"""
import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); NB, NROT, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); Ts = [float(t) for t in sys.argv[5].split(',')]
rng = np.random.default_rng(seed); r = inst['r']; R = np.sqrt(r); P = np.array(inst['centers'] if 'centers' in inst else inst['P'], float)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
def smax(d):
    s = np.full(len(d), R)
    for q in P:
        dq = d @ q; s = np.minimum(s, dq + np.sqrt(np.maximum(dq * dq + 1 - q @ q, 0)))
    for nv, c in cuts:
        dn = d @ nv; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return s
d = rng.normal(size=(NB, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); S = d * smax(d)[:, None]
S = np.vstack([S, P])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
cnt = {T: np.zeros(NROT) for T in Ts}; dmax = []
for n in range(NROT):
    cl = np.argmax(S @ (V5 @ H[n].T).T, 1); dm = []
    for k in range(5):
        Y = S[cl == k]
        if len(Y) < 2: dm.append(0.0); continue
        dm.append(float(np.sqrt(((Y[:, None] - Y[None]) ** 2).sum(-1).max())))
    dm = np.array(dm); dmax.append(dm.min())
    for T in Ts: cnt[T][n] = (dm >= T).sum()
out = {'inst': sys.argv[1].split('/')[-1], 'r': r, 'NB': NB, 'NROT': NROT}
for T in Ts: out['E_free_%s' % T] = round(float(cnt[T].mean()), 3); out['P_allcells_below_%s' % T] = round(float((cnt[T] == 0).mean()), 3)
out['best_rotation_max_cell_diam'] = round(float(min(max_ for max_ in [0])), 3) if False else None
print(json.dumps(out), flush=True)
