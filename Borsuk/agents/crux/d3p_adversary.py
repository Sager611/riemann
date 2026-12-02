#!/usr/bin/env python3
"""d3p_adversary.py - CEGAR adversary against Claim D3' (agent crux): repeatedly fill the largest direction gap of a linked
set L_v(w) with a new linked pair (y in N_v at a direction inside the gap, z in N_w with |y - z| = 1), keeping X admissible.
Stops when all six linked sets have gaps <= 90 (D3' fails; then tests TRI2) or after ROUNDS.  Usage: d3p_adversary.py ROUNDS SEED"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crux_geo as G
ROUNDS, seed = int(sys.argv[1]), int(sys.argv[2]); G.seed(seed); rng = G.rng
X = G.P.copy(); stuck = 0
for rd in range(ROUNDS):
    A, D2 = G.graph(X); gaps = G.linked_gaps(X, A)
    worst = max(v[0] for v in gaps.values())
    if worst <= 90:
        print('D3PRIME FAILS at round', rd, 'n', len(X), 'TRI2', G.tri2_ok(X, A), flush=True); np.save('Borsuk/agents/crux/out/d3p_cex_%d.npy' % seed, X); break
    added = False
    for (v, w), (g, start) in sorted(gaps.items(), key=lambda kv: -kv[1][0]):
        if g <= 90: break
        for _ in range(30):
            th = start + g * G.rng.uniform(0.25, 0.75)
            y = G.nbr_in_arc(v, (th - 2, th + 2))
            if y is None or not all(np.sum((y - x) ** 2) <= 1 + 1e-12 for x in X): continue
            z = G.nbr_adjacent(w, y)
            if z is None or not all(np.sum((z - x) ** 2) <= 1 + 1e-12 for x in X): continue
            X = np.vstack([X, y, z]); added = True; break
        if added: break
    if not added: stuck += 1
    if rd % 20 == 0: print('round', rd, 'n', len(X), 'gaps', {k: round(v[0]) for k, v in gaps.items()}, 'stuck', stuck, flush=True)
else:
    A, D2 = G.graph(X); print('END n', len(X), 'gaps', {k: round(v[0]) for k, v in G.linked_gaps(X, A).items()}, 'TRI2', G.tri2_ok(X, A))
np.save('Borsuk/agents/crux/out/d3p_last_%d.npy' % seed, X)
