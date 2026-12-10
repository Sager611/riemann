"""Targeted falsification of ref_check.py (agent dr5): changes that make a claim false must be rejected.  Usage: t_falsify_ref2.py"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import subprocess, sys
D = 'Borsuk/agents/dr5'
def run(q, path):
    r = subprocess.run([sys.executable, D + '/ref_check.py', q, path], capture_output=True, text=True)
    return r.returncode == 0, (r.stderr.strip().splitlines() or [''])[-1][:150]
Q = open(D + '/DR5Q.txt').read().split('\n')
def q_mod(fn, name):
    L = list(Q); i = next(k for k, l in enumerate(L) if l == 'SLICE 14 39 50 23 25'); fn(L, i); p = (_paths_os.path.join(_paths_tmp(), 'dr5t/')) + name; open(p, 'w').write('\n'.join(L)); return p
def beta0(L, i):
    t = L[i + 1].split(); t[1] = str(int(t[1]) - 167772); L[i + 1] = ' '.join(t)          # facet 0 bound - 0.01
def rule(L, i):
    t = L[i + 3].split(); t[4] = str(int(t[4]) + 400); L[i + 3] = ' '.join(t)            # KAP + 400/4096
def rhohi(L, i):
    t = L[i + 2].split(); t[-1] = str(int(t[-1]) - 2**20); L[i + 2] = ' '.join(t)        # rho - 2^-10
T = D + '/cert_sample/DR5TREE_14_c0.txt'; C = D + '/cert_sample/DR5COVER_14.txt'
print('baseline', run(D + '/DR5Q.txt', T)[0], run(D + '/DR5Q.txt', C)[0])
print('facet-0 bound lowered by 0.01, cover:', run(q_mod(beta0, 'Qb.txt'), C))
print('rule KAP changed, tree:', run(q_mod(rule, 'Qr.txt'), T))
print('rho lowered by 2^-10, cover:', run(q_mod(rhohi, 'Qh.txt'), C))
# negative multiplier in the tree file
L = open(T).read().split('\n'); i = next(k for k, l in enumerate(L) if l.startswith('U ') and len(l.split()) > 4); t = L[i].split(); t[3] = '-' + t[3]; L[i] = ' '.join(t)
open((_paths_os.path.join(_paths_tmp(), 'dr5t/Tneg.txt')), 'w').write('\n'.join(L)); print('negative multiplier, tree:', run(D + '/DR5Q.txt', (_paths_os.path.join(_paths_tmp(), 'dr5t/Tneg.txt'))))
# y-box upper bound of s_01 lowered below the polytope
L = open(T).read().split('\n'); i = next(k for k, l in enumerate(L) if l.startswith('YBOX')); t = L[i].split(); t[2] = str(int(t[2]) - 2**22); L[i] = ' '.join(t)
open((_paths_os.path.join(_paths_tmp(), 'dr5t/Tybox.txt')), 'w').write('\n'.join(L)); print('YBOX s_01 upper lowered, tree:', run(D + '/DR5Q.txt', (_paths_os.path.join(_paths_tmp(), 'dr5t/Tybox.txt'))))
