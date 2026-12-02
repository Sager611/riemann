"""starscan.py — which five-contact configurations at fixed r allow the largest contact-star E_1? (agent low5; NUMERICAL)
Metropolis walk over configurations (pairwise <= 1, o interior; optional DRq), every THIN steps a quick starub5-type greedy (NROT
rotations, STEPS points) estimates E_1; saves the best configurations. Usage: starscan.py START.json r NEVAL seed OUTPREFIX [DRQ=0|1]"""
import sys, json, time, subprocess, numpy as np
sys.path.insert(0, '.')
import frontier; frontier.REGION = 'DRq'
from geom5 import bary0
START, r, NEVAL, seed, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
DRQ = int(sys.argv[6]) if len(sys.argv) > 6 else 0; rng = np.random.default_rng(seed); R = np.sqrt(r); t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(1000))
def cellsets(Y, tol=1e-12):
    S = np.einsum('pd,nkd->npk', Y, DIRS); return S >= S.max(2, keepdims=True) - tol
def star_E1(P, steps=80, marg=1e-6):
    IC = cellsets(P); bad = np.zeros((len(DIRS), 5), bool); X = []
    for _ in range(steps):
        best = (0, None, None)
        for a in range(5):
            pa = P[a]; w = -pa / np.linalg.norm(pa)
            cth = rng.uniform(1 / (2 * R), 1, size=(500, 1)); U = rng.normal(size=(500, 4)); U -= (U @ w)[:, None] * w
            U /= np.linalg.norm(U, axis=1, keepdims=True); U = cth * w + np.sqrt(1 - cth ** 2) * U; Z = pa + U
            ok = (Z * Z).sum(1) <= r - marg
            for b in range(5):
                if b != a: ok &= ((Z - P[b]) ** 2).sum(1) <= 1 - marg
            if X: ok &= (((Z[:, None] - np.array(X)[None]) ** 2).sum(2) <= 1 - marg).all(1)
            Z = Z[ok]
            if len(Z) == 0: continue
            gain = ((cellsets(Z) & IC[:, a:a + 1, :]) & ~bad[:, None, :]).sum((0, 2)); k = int(np.argmax(gain))
            if gain[k] > best[0]: best = (int(gain[k]), a, Z[k])
        if best[1] is None: break
        a, z = best[1], best[2]; X.append(z); bad |= cellsets(z[None])[:, 0, :] & IC[:, a, :]
    return float(bad.sum(1).mean())
def ok_conf(P):
    Q = ((P[:, None] - P[None]) ** 2).sum(2)
    if Q.max() > 1 or bary0(P).min() <= 0: return False
    return frontier.in_DRp(P, r) if DRQ else True
P = frontier.project(np.array(json.load(open(START))['P']), R); assert ok_conf(P)
res = []; v = star_E1(P); res.append((v, P.copy())); cur = (v, P.copy()); sig = 0.02
k = 0; tries = 0
while k < NEVAL and tries < 200 * NEVAL:
    tries += 1
    Pn = frontier.project(cur[1] + sig * rng.normal(size=P.shape), R)
    if not ok_conf(Pn): sig = max(sig * 0.9, 1e-3); continue
    sig = min(sig * 1.1, 0.03); k += 1
    vn = star_E1(Pn); res.append((vn, Pn.copy()))
    if vn > cur[0] or rng.uniform() < 0.2: cur = (vn, Pn.copy())
    print(json.dumps({'k': k, 'E1_quick': round(vn, 4), 'lam': np.round(bary0(Pn), 3).tolist(), 'sec': round(time.time() - t0)}), flush=True)
res.sort(key=lambda t: -t[0])
for i, (v, Pw) in enumerate(res[:3]):
    json.dump({'r': r, 'P': Pw.tolist(), 'note': f'starscan best {i}: quick E1 {v:.4f}'}, open(f'{OUT}_{i}.json', 'w'))
print(json.dumps({'final': True, 'r': r, 'DRQ': DRQ, 'best': [round(v, 4) for v, _ in res[:5]], 'lam_best': np.round(bary0(res[0][1]), 4).tolist(), 'sec': round(time.time() - t0)}))
