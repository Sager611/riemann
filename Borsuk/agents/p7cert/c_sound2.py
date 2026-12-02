"""Soundness smoke test 2: large boxes that contain configurations with cell diameter > 1 must FAIL.
Also checks the claim inside each box numerically (max over sampled configurations of the vertex-pair cell diameter)."""
import os, subprocess, sys, math, itertools
import numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import cell_data_s
BIN = os.environ.get('P7CERT_BIN', 'Borsuk/agents/p7cert/bin_mac/p7cert')
SUBS = np.array(list(itertools.product((0, 1), repeat=4)), float)
def Dv(s):
    E, M, eps, lam, r = cell_data_s(s)
    Qs = np.einsum('si,ij,sj->s', SUBS, M, SUBS); c = 1 - SUBS @ lam
    tau = (1 - r) / (c + np.sqrt(np.maximum(c * c + (1 - r) * Qs, 0))); A = tau[:, None] * SUBS
    Dif = A[:, None, :] - A[None, :, :]
    return math.sqrt(np.max(np.einsum('abi,ij,abj->ab', Dif, M, Dif))), r, lam
rng = np.random.default_rng(3)
for edge, hw in [(0.66, 0.01), (0.66, 0.03), (0.70, 0.03), (0.75, 0.05), (0.80, 0.08)]:
    d = 1 - edge * edge; s = np.zeros(10); s[4] = d
    lo = np.maximum(s - hw, 0); hi = s + hw
    # numerical: worst D among admissible samples in the box (lam > 0)
    worst = 0; rmin = 1
    for _ in range(4000):
        x = lo + (hi - lo) * rng.random(10)
        try: D, r, lam = Dv(x)
        except Exception: continue
        if np.all(lam > 0): worst = max(worst, D); rmin = min(rmin, r)
    inp = '%r %r %d %d 1\n' % (0.375, 1.0 / 1024, 2000000, 0) + ' '.join(repr(float(v)) for v in list(lo) + list(hi)) + '\n'
    out = subprocess.run([BIN], input=inp, capture_output=True, text=True).stdout.strip()
    print('edge %.2f hw %.2f: sampled max D %.4f (min r %.4f) -> certifier' % (edge, hw, worst, rmin), out[:60], flush=True)
