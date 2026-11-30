#!/usr/bin/env python3
"""Barrier test for D13 (closed 5-colourings of S^3 avoiding one angle): K-colourability of the angle-theta graph
(all pairs at exactly theta, no diameter restriction) of a cached H4 orbit, by kissat with a fixed-colour clique.
UNSAT (with a DRAT proof checked by drat-trim) = no K-colouring of S^3 avoids theta.
Usage: s3_angle_unsat.py ORBIT ANGLE_DEG K TL [DRAT]"""
import sys, os, subprocess, numpy as np
name, ang, K, TL = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; drat = len(sys.argv) > 5
X = np.load('Borsuk/.scratch/orb_%s.npy' % name); X = X / np.linalg.norm(X, axis=1)[:, None]; n = len(X)
G = X @ X.T; c = np.cos(np.radians(ang)); vals = np.unique(np.round(G[np.triu_indices(n, 1)], 9)); c = vals[np.argmin(np.abs(vals - c))]
E = np.triu(np.abs(G - c) < 1e-7, 1); U, V = np.nonzero(E)
adj = [set() for _ in range(n)]
for a, b in zip(U.tolist(), V.tolist()): adj[a].add(b); adj[b].add(a)
v0 = 0; cl = [v0]; cand = set(adj[v0])
while cand:
    w = max(cand, key=lambda v: len(adj[v] & cand)); cl.append(w); cand &= adj[w]
fn = 'Borsuk/.scratch/s3ang_%s_%d_%d.cnf' % (name, round(ang * 100), K)
with open(fn, 'w') as f:
    f.write('p cnf %d %d' % (n * K, n + len(U) * K + min(len(cl), K)) + chr(10))
    for v in range(n): f.write(' '.join(str(v * K + q + 1) for q in range(K)) + ' 0' + chr(10))
    for a, b in zip(U.tolist(), V.tolist()):
        for q in range(K): f.write('-%d -%d 0' % (a * K + q + 1, b * K + q + 1) + chr(10))
    for i, v in enumerate(cl[:K]): f.write('%d 0' % (v * K + i + 1) + chr(10))
cmd = ['bash', '.scratch/memcap.sh', '280', TL, 'Borsuk/.scratch/tools/kissat/build/kissat', '-q', fn] + ([fn + '.drat', '--no-binary'] if drat else [])
rc = subprocess.run(cmd, capture_output=True).returncode
print(name, n, 'angle %.4f' % np.degrees(np.arccos(c)), 'edges', len(U), 'clique', len(cl), 'K', K, {10: 'SAT', 20: 'UNSAT'}.get(rc, 'TIME rc=%d' % rc), flush=True)
if rc != 20: os.remove(fn); drat and os.path.exists(fn + '.drat') and os.remove(fn + '.drat')
