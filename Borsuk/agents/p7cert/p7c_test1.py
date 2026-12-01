import sys, time, numpy as np, math
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import *
r0 = 0.3914; dmax = (2 - 5 * r0) / (3 * r0 - 1)
s = np.zeros(10); s[4] = dmax
for hw in [0.0, 0.005, 0.02]:
    t0 = time.time()
    slo = np.maximum(s - hw, 0); shi = s + hw
    ok, n, worst, leaves = certify_box(slo, shi, r0, verbose=True)
    print('half-width', hw, 'ok', ok, 'patches', n, 'worst', worst, 'time %.1f' % (time.time() - t0), flush=True)
