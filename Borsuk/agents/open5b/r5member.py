"""r5member.py — R5 membership of certificate configurations (agent open5b). Uses low5's frontier.in_DRp (T4h'/Lemma R', Lemma P (a)-(d),
direct cover; float) and the SNAP strips (r - d^2 >= 0.369 and d < 0.0054, or r - d^2 >= 0.37 and d < 0.0139). FLOAT check (labels only).
Usage: r5member.py CERT.json [...]"""
import sys, json, os, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../low5'))
import frontier
Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T); BH = Qm[:, 1:5]
for f in sys.argv[1:]:
    D = json.load(open(f)); P5 = np.array([[float(Fr(t)) for t in p] for p in D['contacts5']]); P = P5 @ BH; r = float(Fr(D['R']))
    d = frontier.dist_boundary(P); lam = frontier.bary0(P); eta = frontier.eta(P)
    snap = (r - d * d >= 0.369 and d < 0.0054) or (r - d * d >= 0.37 and d < 0.0139)
    if r <= 77 / 208: t4 = False
    else: t4 = not frontier.in_DRp(P, r)
    inR5 = (0.301 < r < 3256431 / 8695552) and not snap and not t4
    print('%-40s r = %.6f d = %.4f lam_min = %.4f eta_min = %.4f SNAPstrip %s T4h-cover %s -> %s' % (os.path.basename(f), r, d, lam.min(), eta.min(), snap, t4, 'IN R5' if inR5 else 'not in R5'))

