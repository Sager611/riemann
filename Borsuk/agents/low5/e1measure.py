"""e1measure.py — E_1 of an exact star set (exactstar5.py JSON): expected number of closed cells of a Haar-random central simplex fan
(apex o) containing an EXACT unit pair (listed in 'unit_pairs'); closed cells via ties within 1e-12 (agent low5; NUMERICAL Monte Carlo
with standard error). Usage: e1measure.py SET.json NROT seed"""
import sys, json, numpy as np
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); NROT = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
X = np.array([[float(Fr(t)) for t in p] for p in D['contacts'] + D['points']]); U = np.array(D['unit_pairs'], int)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
tot = []; good = 0
for s in range(0, NROT, 500):
    m = min(500, NROT - s); M = rng.normal(size=(m, 4, 4)); Qs, Rs = np.linalg.qr(M); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    DS = np.einsum('kd,ned->nke', V5, Qs); S = np.einsum('pd,nkd->npk', X, DS); inc = S >= S.max(2, keepdims=True) - 1e-12
    bad = (inc[:, U[:, 0], :] & inc[:, U[:, 1], :]).any(1)          # (m, 5)
    tot += bad.sum(1).tolist(); good += int((bad.sum(1) == 0).sum())
tot = np.array(tot)
print(json.dumps({'set': sys.argv[1], 'n': len(X), 'unit_pairs': len(U), 'E1': round(float(tot.mean()), 4), 'SE': round(float(tot.std() / np.sqrt(len(tot))), 4), 'P_good': round(good / NROT, 4)}))
