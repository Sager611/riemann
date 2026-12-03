"""d5frames.py — the four D5-equivariant regular frames at a D5-symmetric configuration (agent open5): eps1*P1 + eps2*P2 applied to U,
P_k = orthogonal projection of H onto the isotypic 2-plane E_k (S acts by rotation 2*pi*k/5), eps in {+1,-1}^2. Writes one CONF copy per frame
with the float frame (R^4 coords) in 'V' and the label in 'frame_label'.  Usage: d5frames.py CONF.json OUTPREFIX"""
import sys, json, numpy as np
D = json.load(open(sys.argv[1])); B = np.array(D['basis'])
t = np.arange(5)
E1 = np.vstack([np.cos(2 * np.pi * t / 5), np.sin(2 * np.pi * t / 5)]).T; E2 = np.vstack([np.cos(4 * np.pi * t / 5), np.sin(4 * np.pi * t / 5)]).T
P1 = E1 @ np.linalg.pinv(E1); P2 = E2 @ np.linalg.pinv(E2)
U = np.eye(5) - 0.2
for e1 in (1, -1):
    for e2 in (1, -1):
        Q = e1 * P1 + e2 * P2; F = (Q @ U.T).T
        G = F @ F.T
        assert np.allclose(G, U @ U.T, atol=1e-12)
        J = dict(D); J['V'] = (F @ B).tolist(); J['frame_label'] = '%+d%+d' % (e1, e2)
        # exact rational frame up to scale: e1 = e2 -> e1 * U (scale 1); e1 = -e2 -> e1 * F with F_t = e_{t+1} + e_{t-1} - e_{t+2} - e_{t-2} = sqrt5 (P1 - P2) U_t
        if e1 == e2:
            ex = [[str(e1 * ((1 if i == tt else 0) - 0.2)) for i in range(5)] for tt in range(5)]; J['frame_scale'] = 1.0
            from fractions import Fraction as Fr
            ex = [[str(e1 * (Fr(int(i == tt)) - Fr(1, 5))) for i in range(5)] for tt in range(5)]
        else:
            ex = [[str(e1 * (int(i == (tt + 1) % 5) + int(i == (tt - 1) % 5) - int(i == (tt + 2) % 5) - int(i == (tt - 2) % 5))) for i in range(5)] for tt in range(5)]
            J['frame_scale'] = float(np.sqrt(5))
        J['frame5'] = ex
        out = '%s_%s.json' % (sys.argv[2], J['frame_label'].replace('+', 'p').replace('-', 'm')); json.dump(J, open(out, 'w')); print(out)
