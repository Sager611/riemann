"""Soundness smoke tests of p7cert: boxes around family configurations (9 unit edges, short inner edge s on pair (1,2)).
D(s) > 1 for s < s* = 0.655433 (r < r* = 0.3830014): the certifier must FAIL there, and succeed above."""
import os, subprocess, sys, math
sys.path.insert(0, 'Borsuk/agents/p7cert')
BIN = os.environ.get('P7CERT_BIN', 'Borsuk/agents/p7cert/bin_mac/p7cert')
cases = [(0.62, 1e-6), (0.64, 1e-6), (0.65, 1e-7), (0.6554, 1e-8), (0.6556, 1e-8), (0.66, 1e-6), (0.70, 1e-4)]
for sshort, hw in cases:
    d = 1 - sshort * sshort; r = (2 + d) / (5 + 3 * d)
    s = [0.0] * 10; s[4] = d
    lo = [max(v - hw, 0.0) for v in s]; hi = [v + hw for v in s]
    r0 = r - 1e-9   # Lipschitz constant sqrt(1 - r0) valid for the configurations in the box
    inp = '%r %r %d %d 1\n' % (r0, 1.0 / 4096, 3000000, 0) + ' '.join(repr(v) for v in lo + hi) + '\n'
    out = subprocess.run([BIN], input=inp, capture_output=True, text=True).stdout.strip()
    print('s %.4f r %.7f  ->' % (sshort, r), out[:90], flush=True)
