import numpy as np, sys, json
sys.path.insert(0, '.')
from lpd import load, lens_points, Vp, PET
from geom5 import regular_config
confs = [('fr031', '../low5/cert/powall_fr031.json'), ('nr0333', '../low5/cert/powall_nearreg0333.json'), ('bulk0333', '../low5/cert/powall_bulk0333.json'),
         ('adv0355', '../low5/cert/powall_adv0355.json'), ('fr0345', '../low5/cert/powall_fr0345.json')]
for name, f in confs + [('reg0.31', None), ('reg0.3333', None), ('reg0.345', None), ('reg0.36', None)]:
    if f: P, r = load(f)
    else: r = float(name[3:]); P = regular_config(r)
    L = lens_points(P, r)
    D = np.sqrt(((L[:, None] - L[None]) ** 2).sum(2))
    pet = [D[i, j] for i, j in PET]
    share = [D[i, j] for i in range(10) for j in range(i + 1, 10) if (i, j) not in PET]
    DL = np.sqrt(((L[:, None] - P[None]) ** 2).sum(2))
    near = [min(DL[i, c] for c in range(5) if c not in Vp[i]) for i in range(10)]
    far = [max(DL[i, c] for c in range(5) if c not in Vp[i]) for i in range(10)]
    print(name, 'r=%.4f' % r, 'Petersen lens dists [%.4f, %.4f]' % (min(pet), max(pet)), 'shared-index [%.4f, %.4f]' % (min(share), max(share)),
          'lens-to-own-contacts [%.4f,%.4f]' % (min(DL[i, c] for i in range(10) for c in Vp[i]), max(DL[i, c] for i in range(10) for c in Vp[i])),
          'lens-to-other-contacts [%.3f, %.3f]' % (min(near), max(far)), '|L|^2 [%.4f, %.4f]' % ((L**2).sum(1).min(), (L**2).sum(1).max()))
