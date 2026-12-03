"""blockers.py (agent t4dep, Open5 scope): load every exact five-contact blocker of R086/R091/R092 into one format.
Sources: low5/exact/*.json (R086: scaled-integer and exact-unit-pair sets), open5/kkm/certx_pow_*.json (PowK), open5/kkm/d5/cert_*.json
(Theorem AL/EQ on D5 configurations), open5b/certs/al_*.json (AL-R5), open5b/certs/eq/*_cert_*.json (EQ+), open5b/certs/atlas/*.json
(ATLAS2). Each blocker -> dict(name, src, R (Fraction), C (5 exact contacts), Y (exact non-contact points), dim (4 or 5; 5 = coordinates
in H = {sum x = 0} of Q^5), Xf (float n x 4, contacts first), rf).  load_all(root) returns the list; python3 blockers.py prints a summary."""
import json, glob, os, sys
from fractions import Fraction as Fr
import numpy as np
ROOT = os.environ.get('BLK_ROOT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))   # Borsuk/agents (or a copy: ../.scratch/blk/agents)


def _basisH():
    M = np.vstack([np.ones(5), np.eye(5)[:4]]).T; Qm, _ = np.linalg.qr(M); return Qm[:, 1:5]


BH = _basisH()


def _fl(V, dim):
    A = np.array([[float(t) for t in v] for v in V], float)
    return A @ BH if dim == 5 else A


def _mk(name, src, R, C, Y):
    dim = len(C[0]); Xf = _fl(C + Y, dim) if Y else _fl(C, dim)
    return dict(name=name, src=src, R=R, C=C, Y=Y, dim=dim, Xf=Xf, rf=float(R))


def load_all(root=ROOT):
    A = os.path.join(root, 'agents') if os.path.isdir(os.path.join(root, 'agents')) else root
    out = []
    for f in sorted(glob.glob(os.path.join(A, 'low5/exact/*.json'))):
        D = json.load(open(f)); R = Fr(D['R']); C = [[Fr(t) for t in p] for p in D['contacts']]
        if 'SCALE' in D: Y = [[Fr(int(v), D['SCALE']) for v in row] for row in D['points']]
        else: Y = [[Fr(t) for t in p] for p in D['points']]
        out.append(_mk('low5/' + os.path.basename(f)[:-5], 'R086', R, C, Y))
    for f in sorted(glob.glob(os.path.join(A, 'open5/kkm/certx_pow_*.json'))):
        D = json.load(open(f)); C = [[Fr(t) for t in p] for p in D['contacts']]
        Y = [[Fr(t) for t in p] for p in D['x']] + [[Fr(t) for t in p] for p in D['y']]
        out.append(_mk('powk/' + os.path.basename(f)[6:-5], 'R091 PowK', Fr(D['R']), C, Y))
    for f in sorted(glob.glob(os.path.join(A, 'open5/kkm/d5/cert_*.json'))):
        D = json.load(open(f)); C = [[Fr(t) for t in p] for p in D['contacts5']]
        Y = [[Fr(t) for t in p] for p in D['x']] + [[Fr(t) for t in p] for p in D['y']]
        out.append(_mk('d5/' + os.path.basename(f)[5:-5], 'R091 AL/EQ', Fr(D['R']), C, Y))
    for f in sorted(glob.glob(os.path.join(A, 'open5b/certs/al_*.json'))):
        D = json.load(open(f)); C = [[Fr(t) for t in p] for p in D['contacts5']]
        Y = [[Fr(t) for t in p] for p in D['x']] + [[Fr(t) for t in p] for p in D['y']]
        out.append(_mk('alR5/' + os.path.basename(f)[3:-5], 'R092 AL-R5', Fr(D['R']), C, Y))
    for f in sorted(glob.glob(os.path.join(A, 'open5b/certs/eq/*_cert_*.json'))):
        D = json.load(open(f)); C = [[Fr(t) for t in p] for p in D['contacts5']]
        Y = [[Fr(t) for t in p] for p in D['x']] + [[Fr(t) for t in p] for p in D['y']]
        out.append(_mk('eqp/' + os.path.basename(f)[:-5].replace('_cert', ''), 'R092 EQ+', Fr(D['R']), C, Y))
    for f in sorted(glob.glob(os.path.join(A, 'open5b/certs/atlas/*.json'))):
        D = json.load(open(f)); C = [[Fr(t) for t in p] for p in D['contacts5']]; Y = []
        for B in D['blockers']: Y += [[Fr(t) for t in p] for p in B['x']] + [[Fr(t) for t in p] for p in B['y']]
        out.append(_mk('atlas2/' + os.path.basename(f)[6:-5], 'R092 ATLAS2', Fr(D['R']), C, Y))
    return out


def d2(u, v): return sum((a - b) ** 2 for a, b in zip(u, v))


if __name__ == '__main__':
    L = load_all()
    for B in L:
        X = B['Xf']; G = X @ X.T; n2 = np.diag(G); D = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * G, 0))
        print('%-28s %-11s r %.6f n %5d diam %.9f max|x|^2-r %.2e' % (B['name'], B['src'], B['rf'], len(X), D.max(), (n2 - B['rf']).max()))
    print(len(L), 'blockers')
