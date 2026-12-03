"""mutate_atlas.py — every mutation of a valid atlas certificate must be rejected by verify_atlas.py and verify_atlas2.py."""
import sys, json, subprocess, os, copy, tempfile
from fractions import Fraction as Fr
base = json.load(open(sys.argv[1])); here = os.path.dirname(os.path.abspath(__file__)); S = str; F = Fr
muts = {}
m = copy.deepcopy(base); m['T2'] = 'RAWNUM'; muts['T2 as JSON number 0.99999999999999999'] = m
m = copy.deepcopy(base); m['T2'] = '1/4'; m['blockers'][0]['x'][0] = [S((F(a) + F(b)) / 2) for a, b in zip(m['blockers'][0]['x'][0], m['blockers'][0]['y'][0])]; muts['midpoint, T2 = 1/4'] = m
m = copy.deepcopy(base); m['blockers'][1]['b'][2] = S(F(m['blockers'][1]['b'][2]) - Fr(1, 20)); muts['power offset b2 - 0.05'] = m
m = copy.deepcopy(base); m['blockers'][0]['b'][3] = S(F(m['blockers'][0]['b'][3]) + Fr(1, 20)); muts['U offset b3 + 0.05'] = m
m = copy.deepcopy(base); m['blockers'][1]['x'][0] = m['blockers'][0]['x'][0]; muts['power x0 := U x0'] = m
m = copy.deepcopy(base); m['R'] = S(F(m['R']) + Fr(1, 10 ** 12)); muts['R + 1e-12'] = m
m = copy.deepcopy(base); m['contacts5'] = [[p[(i + 1) % 5] for i in range(5)] for p in m['contacts5']]; muts['contacts coordinate-cycled'] = m
m = copy.deepcopy(base); m['blockers'] = m['blockers'][::-1]; muts['blockers swapped'] = m
m = copy.deepcopy(base); m['blockers'][1]['y'][4] = [S(F(t) * Fr(999999, 1000000)) for t in m['blockers'][1]['y'][4]]; muts['power y4 scaled (sum kept 0)'] = m
m = copy.deepcopy(base); m['blockers'][0]['x'][1] = m['blockers'][0]['x'][1] + ['0']; muts['6th coordinate'] = m
m = copy.deepcopy(base); m['blockers'] = m['blockers'][:1]; muts['one blocker only'] = m
m = copy.deepcopy(base); m['blockers'][1]['frame'] = 'U'; muts['power blocker relabelled U (reviewer 3)'] = m
ok = True
with tempfile.TemporaryDirectory() as td:
    for name, m in muts.items():
        fn = os.path.join(td, 'm.json'); open(fn, 'w').write(json.dumps(m).replace('"RAWNUM"', '0.99999999999999999'))
        r1 = subprocess.run([sys.executable, '-O', os.path.join(here, 'verify_atlas.py'), fn], capture_output=True, text=True)
        r2 = subprocess.run([sys.executable, '-O', os.path.join(here, 'verify_atlas2.py'), fn], capture_output=True, text=True)
        rej = r1.returncode != 0 and r2.returncode != 0; ok &= rej
        o1 = (r1.stdout.splitlines() or [r1.stderr.strip().splitlines()[-1] if r1.stderr.strip() else '?'])[0][:45]
        o2 = (r2.stdout.splitlines() or [r2.stderr.strip().splitlines()[-1] if r2.stderr.strip() else '?'])[0][:45]
        print('%-38s v1: %-46s v2: %s' % (name, o1, o2))
print('ALL MUTATIONS REJECTED' if ok else 'SOME MUTATION ACCEPTED')

