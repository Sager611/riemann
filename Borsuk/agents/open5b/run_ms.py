"""run_ms.py — multi-start joint search: random configuration + blocker; stage 1 max T at r = r0; stage 2 (if T = 1) max r at T = 1;
constraint d >= dmin. NUMERICAL. Usage: run_ms.py DMIN NSTART SEED R0 OUTPREFIX [GAMMA] [JITTER]"""
import sys, json, time, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import *
dm, ns, seed, r0, outp = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
gam = float(sys.argv[6]) if len(sys.argv) > 6 else 2e-4; jit = float(sys.argv[7]) if len(sys.argv) > 7 else 0.25
rng = np.random.default_rng(seed); best = (0, None)
t0 = time.time()
for st in range(ns):
    P = random_conf(rng, r0, jit)
    if np.linalg.eigvalsh(P.T @ U).min() <= 0: continue
    b0 = np.r_[0, rng.normal(scale=0.03, size=4)]
    X0 = random_X(rng, P, r0, b0)
    if X0 is None: continue
    z0 = start_from(P, X0, b0, r0, 0.5)
    p1 = Prob('maxT', r0, gamma=gam, dmin=dm)
    z1, i1 = p1.solve(z0, 600)
    rec = {'st': st, 'T1': round(i1['T'], 6), 'ok1': i1['ineqmin'] > -1e-7 and i1['eqviol'] < 1e-9}
    if i1['T'] > float(__import__('os').environ.get('MS_T1', '0.99')) and i1['T'] <= 1 + 1e-6 and i1['Mmin_eig'] > 0:
        p2 = Prob('maxr', 1.0, gamma=gam, dmin=dm)
        z1[IT] = 1.0
        z2, i2 = p2.solve(z1, 1500)
        ok2 = i2['ineqmin'] > -1e-7 and i2['eqviol'] < 1e-9 and i2['Mmin_eig'] > 0
        rec.update({'r2': round(i2['r'], 6), 'ok2': ok2, 'd': round(i2['d'], 5), 'lam_min': round(i2['lam_min'], 4), 'Meig': round(i2['Mmin_eig'], 4)})
        if ok2 and i2['r'] > best[0]:
            best = (i2['r'], z2); dump(z2, i2, outp + '_best.json')
    rec['sec'] = round(time.time() - t0, 1)
    print(json.dumps(rec), flush=True)
print('BEST', best[0])

