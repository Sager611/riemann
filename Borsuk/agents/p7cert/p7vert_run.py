"""Run p7vert (convexity reduction) for r0.  DMAX = dyadic upper bound of (2 - 5 r0)/(3 r0 - 1), checked exactly.
Usage: p7vert_run.py R0 [MINSIG] [MAXPATCH] [KREF]"""
import sys, math, os, subprocess, time
from fractions import Fraction as F
r0s = sys.argv[1]; r = F(r0s)
d = (2 - 5 * r) / (3 * r - 1)
x = math.ceil(d * 2 ** 40) / 2 ** 40
assert F(x) >= d and 3 * r > 1 and r > F(3, 8)
minsig = float(sys.argv[2]) if len(sys.argv) > 2 else 1 / 1024
maxp = int(sys.argv[3]) if len(sys.argv) > 3 else 3000000
kref = int(sys.argv[4]) if len(sys.argv) > 4 else 2
binp = os.environ.get('P7VERT_BIN', 'Borsuk/agents/p7cert/bin_mac/p7vert')
inp = '%r %r %r %d %d %d\n' % (float(r), x, minsig, maxp, 1, kref)   # C uses nextafter(r0, -inf) for sqrt(1 - r0)
t0 = time.time()
res = subprocess.run([binp], input=inp, capture_output=True, text=True)
print(res.stdout.strip()); print('rc', res.returncode, 'time %.1f s' % (time.time() - t0), 'dmax exact', float(d), 'dmax used', x)
