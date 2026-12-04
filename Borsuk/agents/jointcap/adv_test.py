import sys, time
import numpy as np
sys.argv = ['adv_poly.py', '0.3121', '0', '1']
import adv_poly as AP
for cn in [0.15, 0.2, 0.2236]:
    x = np.zeros(5 + AP.NB)
    x[0] = cn
    print('Sigma |c| =', cn, AP.score(x))
t = time.time()
x = np.concatenate([[0.1, 0, 0, 0, 0.5], np.random.default_rng(0).normal(size=AP.NB)])
print('random', AP.score(x), 'time', round(time.time() - t, 3))

