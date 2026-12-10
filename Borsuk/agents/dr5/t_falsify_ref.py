"""Falsification of ref_check.py (agent dr5): corrupted copies of the sample certificates must FAIL.  Usage: t_falsify_ref.py"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import subprocess, sys, random
random.seed(1)
D = 'Borsuk/agents/dr5'
def run(path):
    r = subprocess.run([sys.executable, D + '/ref_check.py', D + '/DR5Q.txt', path], capture_output=True, text=True)
    return r.returncode == 0
def corrupt(src, dst, how):
    lines = open(src).read().split('\n')
    if how == 'tree_mult':          # scale one piece multiplier list entry by 1/2
        idx = [i for i, l in enumerate(lines) if l.startswith('U ') and len(l.split()) > 4]
        i = random.choice(idx); t = l = lines[i].split(); t[3] = str(int(t[3]) // 2); lines[i] = ' '.join(t)
    elif how == 'tree_M':           # perturb a corner multiplier (theta) slightly
        idx = [i for i, l in enumerate(lines) if l.startswith('M ')]; i = random.choice(idx); t = lines[i].split(); t[5] = str(int(t[5]) + 2**20); lines[i] = ' '.join(t)
    elif how == 'tree_R':           # shrink the piece range
        idx = [i for i, l in enumerate(lines) if l.startswith('R ')]; i = random.choice(idx); t = lines[i].split(); t[2] = str(int(t[2]) - 2**12); lines[i] = ' '.join(t)
    elif how == 'cover_beta':       # drop one facet certificate's largest multiplier
        idx = [i for i, l in enumerate(lines) if l.startswith('F ')]; i = random.choice(idx); t = lines[i].split(); n = int(t[2]); t[4] = str(int(t[4]) // 2); lines[i] = ' '.join(t)
    elif how == 'cover_cut':        # change a PSD cut vector
        idx = [i for i, l in enumerate(lines) if l.startswith('C P ')]; i = random.choice(idx); t = lines[i].split(); t[2] = str(int(t[2]) + 2**18); lines[i] = ' '.join(t)
    open(dst, 'w').write('\n'.join(lines))
print('originals pass:', run(D + '/cert_sample/DR5TREE_14_c0.txt'), run(D + '/cert_sample/DR5COVER_14.txt'))
for how in ('tree_mult', 'tree_M', 'tree_R', 'cover_beta', 'cover_cut'):
    src = D + ('/cert_sample/DR5TREE_14_c0.txt' if how.startswith('tree') else '/cert_sample/DR5COVER_14.txt')
    res = []
    for k in range(3):
        dst = (_paths_os.path.join(_paths_tmp(), 'dr5t/falsify_%s_%d.txt')) % (how, k); corrupt(src, dst, how); res.append(run(dst))
    print(how, 'corrupted copies passing (should be 0 of 3; a harmless change may pass):', sum(res))
