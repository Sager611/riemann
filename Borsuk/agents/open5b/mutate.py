"""mutate.py — falsification of the verifiers: every mutation of a valid certificate must be rejected by kkm_verify_gen.py and
kkm_verify_gen2.py. Usage: mutate.py CERT.json"""
import sys, json, subprocess, os, copy, tempfile
from fractions import Fraction as Fr
base = json.load(open(sys.argv[1])); here = os.path.dirname(os.path.abspath(__file__))
def F(v): return Fr(v)
def S(v): return str(v)
muts = {}
m = copy.deepcopy(base); m['T2'] = S(1 + Fr(1, 10 ** 9)); muts['T2+1e-9'] = m
m = copy.deepcopy(base); m['b'][0] = S(F(m['b'][0]) + Fr(1, 10)); muts['b0+0.1'] = m
m = copy.deepcopy(base); m['b'][2] = S(F(m['b'][2]) - Fr(1, 50)); muts['b2-0.02'] = m
m = copy.deepcopy(base); m['R'] = S(F(m['R']) + Fr(1, 10 ** 12)); muts['R+1e-12'] = m
m = copy.deepcopy(base); m['contacts5'] = [[p[(i + 1) % 5] for i in range(5)] for p in m['contacts5']]; muts['contacts cyclic-permuted coords'] = m
m = copy.deepcopy(base); p = [F(t) for t in m['contacts5'][0]]; p[0] += Fr(1, 10 ** 6); p[1] -= Fr(1, 10 ** 6); m['contacts5'][0] = [S(t) for t in p]; muts['contact0 moved 1e-6 in H'] = m
m = copy.deepcopy(base); m['contacts5'] = [[S(-F(t)) for t in p] for p in m['contacts5']]; muts['contacts negated (M negative definite)'] = m
m = copy.deepcopy(base); x = [F(t) for t in m['x'][0]]; x = [t * Fr(6, 5) for t in x]; m['x'][0] = [S(t) for t in x]; muts['x0 scaled 1.2'] = m
m = copy.deepcopy(base); x = [F(t) for t in m['x'][1]]; x[0] += Fr(1, 10 ** 9); m['x'][1] = [S(t) for t in x]; muts['x1 off H by 1e-9'] = m
m = copy.deepcopy(base); m['x'][0], m['x'][1] = m['x'][1], m['x'][0]; muts['x0<->x1 swapped'] = m
m = copy.deepcopy(base); y = [F(t) for t in m['y'][3]]; x = [F(t) for t in m['x'][3]]; y = [a + (b - a) * Fr(999999, 1000000) for a, b in zip(x, y)]; m['y'][3] = [S(t) for t in y]; muts['pair 3 shortened 1e-6'] = m
m = copy.deepcopy(base); m['x'][0] = [S((F(a) + F(b)) / 2) for a, b in zip(m['x'][0], m['y'][0])]; m['T2'] = '1/4'; muts['x0 := midpoint, T2 = 1/4 (reviewer)'] = m
m = copy.deepcopy(base); m['x'][0] = m['x'][0] + ['0']; muts['x0 with a 6th coordinate (reviewer)'] = m
m = copy.deepcopy(base); m['T2'] = 'RAWNUM'; muts['T2 as JSON number 0.99999999999999999 (reviewer 2)'] = m
ok = True
with tempfile.TemporaryDirectory() as td:
    for name, m in muts.items():
        fn = os.path.join(td, 'm.json'); open(fn, 'w').write(json.dumps(m).replace('"RAWNUM"', '0.99999999999999999'))
        r1 = subprocess.run([sys.executable, '-O', os.path.join(here, 'kkm_verify_gen.py'), fn], capture_output=True, text=True)
        r2 = subprocess.run([sys.executable, '-O', os.path.join(here, 'kkm_verify_gen2.py'), fn], capture_output=True, text=True)
        rej = r1.returncode != 0 and r2.returncode != 0
        ok &= rej
        print('%-40s v1: %-45s v2: %s' % (name, r1.stdout.splitlines()[0][:45], r2.stdout.splitlines()[0][:60]))
print('ALL MUTATIONS REJECTED' if ok else 'SOME MUTATION ACCEPTED')

