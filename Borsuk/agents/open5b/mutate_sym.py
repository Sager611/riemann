"""mutate_sym.py — every mutation of a valid EQ+ certificate must be rejected by verify_sym.py and verify_sym2.py. Usage: mutate_sym.py CERT.json"""
import sys, json, subprocess, os, copy, tempfile
from fractions import Fraction as Fr
base = json.load(open(sys.argv[1])); here = os.path.dirname(os.path.abspath(__file__))
S = str; F = Fr
muts = {}
m = copy.deepcopy(base); m['T2'] = S(1 + Fr(1, 10 ** 9)); muts['T2+1e-9'] = m
m = copy.deepcopy(base); m['b'][1] = S(F(m['b'][1]) + Fr(1, 10)); muts['b1+0.1'] = m
m = copy.deepcopy(base); m['R'] = S(F(m['R']) + Fr(1, 10 ** 12)); muts['R+1e-12'] = m
m = copy.deepcopy(base); p = [F(t) for t in m['contacts5'][0]]; p[1] += Fr(1, 10 ** 6); p[3] -= Fr(1, 10 ** 6); m['contacts5'][0] = [S(t) for t in p]; muts['contact0 moved (breaks symmetry)'] = m
m = copy.deepcopy(base); m['contacts5'][1] = m['contacts5'][3]; muts['contact 1 := contact 3 (duplicate)'] = m
m = copy.deepcopy(base); m['contacts5'] = [[S(-F(t)) for t in p] for p in m['contacts5']]; muts['contacts negated'] = m
# NOTE: relabelling contacts 1 <-> 3 leaves the contact SET unchanged; both verifiers accept it (content-preserving), by design.
m = copy.deepcopy(base); m['frame5'] = [[S(-F(t)) for t in f] for f in m['frame5']]; muts['frame negated (label kept)'] = m
m = copy.deepcopy(base); m['frame5'] = [[f[(i + 1) % 5] for i in range(5)] for f in m['frame5']]; muts['frame coordinates cycled (not invariant)'] = m
m = copy.deepcopy(base); f0 = [F(t) for t in m['frame5'][0]]; m['frame5'][0] = [S(2 * t) for t in f0]; muts['frame vector 0 doubled'] = m
m = copy.deepcopy(base); x = [F(t) for t in m['x'][2]]; m['x'][2] = [S(t * Fr(6, 5)) for t in x]; muts['x2 scaled 1.2'] = m
m = copy.deepcopy(base); m['y'][4], m['x'][4] = m['x'][4], m['y'][4]; m['x'][0], m['x'][1] = m['x'][1], m['x'][0]; muts['x0<->x1'] = m
m = copy.deepcopy(base); m['x'][0] = [S((F(a) + F(b)) / 2) for a, b in zip(m['x'][0], m['y'][0])]; m['T2'] = '1/4'; muts['x0 := midpoint, T2 = 1/4 (reviewer)'] = m
m = copy.deepcopy(base); m['x'][0] = m['x'][0] + ['0']; muts['x0 with a 6th coordinate'] = m
m = copy.deepcopy(base); m['T2'] = 'RAWNUM'; muts['T2 as JSON number 0.99999999999999999 (reviewer 2)'] = m
ok = True
with tempfile.TemporaryDirectory() as td:
    for name, m in muts.items():
        fn = os.path.join(td, 'm.json'); open(fn, 'w').write(json.dumps(m).replace('"RAWNUM"', '0.99999999999999999'))
        r1 = subprocess.run([sys.executable, '-O', os.path.join(here, 'verify_sym.py'), fn], capture_output=True, text=True)
        r2 = subprocess.run([sys.executable, '-O', os.path.join(here, 'verify_sym2.py'), fn], capture_output=True, text=True)
        rej = r1.returncode != 0 and r2.returncode != 0; ok &= rej
        print('%-42s v1: %-50s v2: %s' % (name, r1.stdout.splitlines()[0][:50], r2.stdout.splitlines()[0][:50]))
# group test (reviewer): four copies of ONE witness with frames scaled by k = 1..4 (offsets scaled too) must not count as four frames
with tempfile.TemporaryDirectory() as td:
    fns = []
    for k in (1, 2, 3, 4):
        m = copy.deepcopy(base); m['frame5'] = [[S(k * F(t)) for t in f] for f in m['frame5']]; m['b'] = [S(k * F(t)) for t in m['b']]
        fn = os.path.join(td, 'g%d.json' % k); json.dump(m, open(fn, 'w')); fns.append(fn)
    r1 = subprocess.run([sys.executable, '-O', os.path.join(here, 'verify_sym.py')] + fns, capture_output=True, text=True)
    r2 = subprocess.run([sys.executable, '-O', os.path.join(here, 'verify_sym2.py')] + fns, capture_output=True, text=True)
    rej = r1.returncode != 0 and r2.returncode != 0; ok &= rej
    print('%-42s v1 exit %d (%s)   v2 exit %d (%s)' % ('4 scaled copies of one witness (group)', r1.returncode, r1.stdout.strip().splitlines()[-2][:40], r2.returncode, r2.stdout.strip().splitlines()[-2][:60]))
print('ALL MUTATIONS REJECTED' if ok else 'SOME MUTATION ACCEPTED')

