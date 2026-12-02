#!/usr/bin/env python3
"""anat38.py (agent ub38): anatomy of E_1 on exact adversaries.
Loads crux3 (points incl. contacts first, 'contacts', 'unit_pairs') or low5 ('contacts','points','unit_pairs') JSON.
For NH Haar rotations: cell of each point (argmax <x, Q v_k>), bad (rotation, cell) = cell contains an exact unit pair.
Reports E_1 and its split: bad cells containing >= 1 contact vs none; captured pairs through a contact (star) vs not.
Usage: anat38.py NH FILE..."""
import sys, json, numpy as np
from fractions import Fraction as Fr

def load(fn):
    D = json.load(open(fn))
    if 'R2' in D:
        P = np.array([[float(Fr(c)) for c in p] for p in D['points']]); r = float(Fr(D['R2']))
        nc = len(D['contacts']); U = [tuple(u) for u in D['unit_pairs']]
    else:
        C = [[float(Fr(c)) for c in p] for p in D['contacts']]
        if 'SCALE' in D:
            Y = [[v / D['SCALE'] for v in row] for row in D['points']]
        else:
            Y = [[float(Fr(c)) for c in p] for p in D['points']]
        P = np.array(C + Y); r = float(Fr(D['R'])); nc = len(C); U = [tuple(u) for u in D.get('unit_pairs', [])]
    return P, r, nc, U

def haar(n, rng):
    M = rng.normal(size=(n, 4, 4)); Q, R = np.linalg.qr(M)
    return Q * np.sign(np.diagonal(R, axis1=1, axis2=2))[:, None, :]

s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
assert np.allclose(V5 @ V5.T, 1.25 * np.eye(5) - 0.25)

def cells(P, Qs):
    # axes Q v_k : (n,5,4); cell of point = argmax <x, Q v_k>
    A = np.einsum('kd,ned->nke', V5, Qs)
    return np.argmax(np.einsum('pd,nkd->npk', P, A), 2)  # (n, npts)

if __name__ == '__main__':
    NH = int(sys.argv[1]); rng = np.random.default_rng(2026)
    for fn in sys.argv[2:]:
        P, r, nc, U = load(fn)
        D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
        assert np.all(np.isfinite(D)) and D.max() < 1 + 1e-9, D.max()
        assert all(abs(D[i, j] - 1) < 1e-9 for i, j in U)
        I = np.array([u[0] for u in U]); J = np.array([u[1] for u in U]); star = (I < nc) | (J < nc)
        tot = dict(E=0.0, Ec=0.0, Enc=0.0, Estar=0.0, Enonstar=0.0, Eonlynon=0.0, good=0)
        nb = 0
        for s in range(0, NH, 2000):
            Qs = haar(min(2000, NH - s), rng); CL = cells(P, Qs)
            same = CL[:, I] == CL[:, J]  # (n, npairs)
            for k in range(5):
                capk = same & (CL[:, I] == k)
                bad = capk.any(1)
                hasc = (CL[:, :nc] == k).any(1)
                bstar = (capk & star[None]).any(1); bnon = (capk & ~star[None]).any(1)
                tot['E'] += bad.sum(); tot['Ec'] += (bad & hasc).sum(); tot['Enc'] += (bad & ~hasc).sum()
                tot['Estar'] += bstar.sum(); tot['Enonstar'] += bnon.sum(); tot['Eonlynon'] += (bnon & ~bstar).sum()
            badany = np.zeros(len(Qs), bool)
            for k in range(5): badany |= (same & (CL[:, I] == k)).any(1)
            tot['good'] += (~badany).sum()
        out = {k: round(float(v) / NH, 4) for k, v in tot.items()}
        out.update(file=fn.split('/')[-1], r=round(r, 5), n=len(P), nc=nc, pairs=len(U), star_pairs=int(star.sum()))
        print(json.dumps(out), flush=True)

