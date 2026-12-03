import sys, json, os, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/low5'); import frontier
Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T); BH = Qm[:, 1:5]
for f in sys.argv[1:]:
    D = json.load(open(f)); P = np.array([[float(Fr(t)) for t in p] for p in D['contacts5']]) @ BH; r = float(Fr(D['R']))
    Q = ((P[:, None] - P[None]) ** 2).sum(2); S = 1 - Q; lam = frontier.bary0(P); hits = []
    for m in range(5):
        T = [a for a in range(5) if a != m]; sT = sum(S[a, b] for i, a in enumerate(T) for b in T[i + 1:])
        X = P[T]; E = (X[1:] - X[0]).T; n = np.linalg.svd(E, full_matrices=True)[0][:, 3]; dist = abs(n @ X[0])
        for (Dd, Hm, Hp) in ((529 / 8192, 9 / 128, 3 / 32), (1199 / 16384, 1 / 16, 17 / 256), (675 / 8192, 3 / 64, 9 / 128), (1311 / 16384, 41 / 1024, 1 / 16)):
            if sT <= Dd and dist <= Hp and (dist <= Hm or dist > lam[m] / (2 * (1 - lam[m]))): hits.append((m, round(sT, 4), round(dist, 4)))
    print(os.path.basename(f), round(r, 6), 'direct-cover pattern hits:', hits[:3], 'min sT', round(min(sum(S[a, b] for i, a in enumerate([x for x in range(5) if x != m]) for b in [x for x in range(5) if x != m][i + 1:]) for m in range(5)), 4))

