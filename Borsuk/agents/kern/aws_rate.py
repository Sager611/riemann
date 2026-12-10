#!/usr/bin/env python3
"""Per-leaf kernel time on remote from the partial t4build record (agent kern)."""
import os as _paths_os
import os, re, subprocess, sys, statistics
K = 'Borsuk/agents/kern'
tmp = (_paths_os.environ.get('RIEMANN_PATH_28C47D6B4F', 'input-28c47d6b4f'))
os.makedirs(tmp, exist_ok=True)
L7 = 'Borsuk/agents/lean7/lk/mods'
subprocess.run(['uv', 'run', '--no-project', 'python', K + '/gen_t4.py', 't4', 'T4', L7 + '/L7T4.lean', 'certData', tmp, '32', '640'], check=True, capture_output=True)
for i in range(1, 11):
    P = 'P%02d' % i
    subprocess.run(['uv', 'run', '--no-project', 'python', K + '/gen_t4.py', 't4h', P, L7 + '/L7T4hC_%s.lean' % P, 'certData_' + P, tmp, '32', '640'], check=True, capture_output=True)
rows = []
for line in open(K + '/aws/t4_BUILD_partial.txt'):
    m = re.match(r'module (\S+) rc=(\d+) seconds=(\d+)', line)
    if not m: continue
    mod, rc, sec = m.group(1), int(m.group(2)), int(m.group(3))
    if not mod.startswith('KC_'): continue
    txt = open(os.path.join(tmp, mod + '.lean')).read()
    nl = txt.count('(.leaf ')
    nth = txt.count('by decide +kernel')
    rows.append((mod, rc, sec, nl, nth))
fam = {}
for mod, rc, sec, nl, nth in rows:
    f = 'T4' if mod.startswith('KC_T4') else 'T4h'
    fam.setdefault(f, []).append((sec, nl, nth, rc))
for f, v in fam.items():
    secs = sum(x[0] for x in v); leaves = sum(x[1] for x in v); ths = sum(x[2] for x in v)
    per = [x[0] / x[1] for x in v]
    print('%s: modules %d (all rc=0: %s), leaves %d, theorems %d, module seconds %d, s/leaf mean %.3f median %.3f min %.3f max %.3f'
          % (f, len(v), all(x[3] == 0 for x in v), leaves, ths, secs, secs / leaves, statistics.median(per), min(per), max(per)))
print('chunk modules done:', len(rows))
