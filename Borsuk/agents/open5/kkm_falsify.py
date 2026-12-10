
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import json, copy, subprocess, sys
from fractions import Fraction as F
src = 'Borsuk/agents/open5/kkm/certx_pow_fr031.json'
D = json.load(open(src))
muts = {}
m = copy.deepcopy(D); m['T2'] = str(F(m['T2']) + F(1, 10**9)); muts['T2 up'] = m
m = copy.deepcopy(D); b = [F(t) for t in m['b']]; b[2] += F(1, 10); m['b'] = [str(t) for t in b]; muts['offset b2 +0.1'] = m
m = copy.deepcopy(D); y = [[F(t) for t in p] for p in m['y']]; y[0][0] *= F(103, 100); m['y'] = [[str(t) for t in p] for p in y]; muts['y0 scaled'] = m
m = copy.deepcopy(D); R = F(m['R']); m['R'] = str(R + F(1, 10**12)); muts['R moved'] = m
for k, m in muts.items():
    p = (_paths_os.path.join(_paths_tmp(), 'open5_mut.json')); json.dump(m, open(p, 'w'))
    a = subprocess.run([sys.executable, 'Borsuk/agents/open5/kkm_verify.py', p], capture_output=True, text=True).stdout.strip().splitlines()[0]
    b = subprocess.run([sys.executable, 'Borsuk/agents/open5/kkm_verify2.py', p], capture_output=True, text=True).stdout.strip().splitlines()[0]
    print(k, '|', a[:70], '|', b[:70])
