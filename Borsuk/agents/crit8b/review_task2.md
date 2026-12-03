You are a fresh, skeptical reviewer of exact screening certificates for a candidate graph. Work in /Users/adriansager/playground/riemann; you may run the commands below (each takes seconds, < 300 MB). Verdict: COMPLETE (every listed claim is correctly certified) or GAPS (list each precisely). Be concise; under 2 minutes; do not explore beyond the named files.

GRAPH H (file Borsuk/agents/crit8b/out/g13k3_m02.jsonl, one JSON line with 'nv' and 'edges'): G13 = Cay(Z13, ±{1,5}); G13[K3] = K3-blow-up (vertex v*3+a, a=0,1,2; adjacent iff same block or blocks adjacent in G13); H = G13[K3] minus vertices 2 and 8 (one vertex of blocks 0 and 2), relabelled: 37 vertices, 245 edges.

CLAIMS and certificates:
(1) alpha(H) = 4, omega(H) = 6, chi(H) = 10 (lower bound: 37 > 9·4 so no 9 independent sets cover; upper: explicit 10-colouring), and H is 10-critical (for each of the 245 edges e an explicit proper 9-colouring of H − e). Certificate out/comb_cert_m02.json, verifier:
----- comb_verify.py -----
#!/usr/bin/env python3
"""Independent verifier for comb_cert.py output (no SAT, no networkx): checks the 10-colouring, every 9-colouring of H - e
(proper on all edges except e, 9 colours), alpha(H) = A by exhaustive search (independent sets of size A exist, none of
size A + 1), omega, and the counting bound N > 9 * alpha  =>  chi >= 10.  Usage: comb_verify.py CERT.json GRAPH.jsonl"""
import sys, json, itertools
c = json.load(open(sys.argv[1])); g = json.loads(open(sys.argv[2]).readline())
N = g['nv']; E = [tuple(sorted(e)) for e in g['edges']]; Es = set(E)
adj = [set() for _ in range(N)]
for a, b in E: adj[a].add(b); adj[b].add(a)
col = c['colouring10']; assert len(col) == N and set(col) <= set(range(10))
assert all(col[a] != col[b] for a, b in E)
assert len(c['colourings9_minus_edge']) == len(E)
for e in E:
    cc = c['colourings9_minus_edge']['%d,%d' % e]
    assert len(cc) == N and set(cc) <= set(range(9))
    assert all(cc[a] != cc[b] for a, b in E if (a, b) != e)
    assert cc[e[0]] == cc[e[1]]          # forced: otherwise H itself would be 9-coloured
# alpha by simple exhaustive recursion over candidate sets (independent implementation)
def max_indep():
    best = 0
    def rec(cands, size):
        nonlocal best
        if size > best: best = size
        if size + len(cands) <= best: return
        for i, v in enumerate(cands):
            rest = [u for u in cands[i + 1:] if u not in adj[v]]
            rec(rest, size + 1)
    rec(list(range(N)), 0); return best
def max_clique():
    best = 0
    def rec(cands, size):
        nonlocal best
        if size > best: best = size
        if size + len(cands) <= best: return
        for i, v in enumerate(cands):
            rec([u for u in cands[i + 1:] if u in adj[v]], size + 1)
    rec(list(range(N)), 0); return best
A = max_indep(); W = max_clique()
assert A == c['alpha'] and W == c['omega']
print(json.dumps({'VERDICT': 'VERIFIED', 'N': N, 'E': len(E), 'alpha': A, 'omega': W, 'chi_lower': -(-N // A), 'chi_upper': 10,
                  'edge_critical': True, 'note': 'chi >= ceil(N/alpha) = 10, 10-colouring explicit, every H - e 9-coloured'}))

-----
Run: cd Borsuk/agents/crit8b && uv run --no-project python code/comb_verify.py out/comb_cert_m02.json out/g13k3_m02.jsonl
(2) Rank-8 vector colouring with threshold −1/8 (Lemma RV necessary condition for diameter subgraphs of R^8): integer vectors w_u ∈ Z^8 with cos(w_u,w_v) <= −1/8 on every edge. Certificate out/rv8_cert_m02.json, verifier:
----- rv_verify.py -----
#!/usr/bin/env python3
"""Independent exact verifier for an RV_d certificate: integer vectors w_u (one per vertex, no zero vector, dimension d);
for every edge uv: <w_u,w_v> < 0 and d^2 <w_u,w_v>^2 >= |w_u|^2 |w_v|^2  (=> cos(w_u,w_v) <= -1/d).
Checks dimension, vertex count, edge list against the graph file.  Usage: rv_verify.py CERT.json GRAPH.jsonl"""
import sys, json
from fractions import Fraction
c = json.load(open(sys.argv[1])); g = json.loads(open(sys.argv[2]).readline())
d = c['d']; W = c['vectors']; N = g['nv']; E = [tuple(sorted(e)) for e in g['edges']]
if len(W) != N: raise SystemExit('vertex count mismatch')
if sorted(tuple(sorted(e)) for e in c['edges']) != sorted(E): raise SystemExit('edge list mismatch')
for w in W:
    if len(w) != d or not all(isinstance(x, int) for x in w): raise SystemExit('bad vector')
    if all(x == 0 for x in w): raise SystemExit('zero vector')
dot = lambda x, y: sum(a * b for a, b in zip(x, y))
worst = Fraction(-1)
for a, b in E:
    ip = dot(W[a], W[b]); na = dot(W[a], W[a]); nb = dot(W[b], W[b])
    if not (ip < 0 and d * d * ip * ip >= na * nb): raise SystemExit('FAIL at edge %s' % ((a, b),))
    q = Fraction(ip * ip, na * nb)          # cos^2
    if -q > worst: worst = -q                # track max of -cos^2 (closest to -1/d^2)
print(json.dumps({'VERDICT': 'RV_%d holds (exact)' % d, 'N': N, 'edges': len(E), 'max_edge_cos_sq_neg': str(worst), 'bound': '-1/%d' % (d * d)}))

-----
Run: cd Borsuk/agents/crit8b && uv run --no-project python code/rv_verify.py out/rv8_cert_m02.json out/g13k3_m02.jsonl
(3) theta(complement of H) <= 8 (Lemma V+ requires <= 9): weak duality for theta(G) = max{<J,B>: B ⪰ 0, tr B = 1, B_ij = 0 for ij ∈ E(G)}: if t·I − J + Y ⪰ 0 with Y symmetric supported on E(G), then theta(G) <= t. Here G = complement of H, so Y is supported on the NON-edges of H. File out/theta_cert_m02.json stores Y (rationals, keys 'i,j' = non-edges of H) and the code code/theta_cert.py checked 8·I − J + Y ⪰ 0 by exact Fraction LDL^T ('psd_exact': true). Please check the duality direction/support and spot-check that the stored Y keys are non-edges of H (quick python one-liner is fine).
(4) Claimed consequences: every signed Hoffman ratio 1 + lambda_max(B)/|lambda_min(B)| (B symmetric, zero diagonal, supported on E(H)) is <= theta(H-bar), via: take unit vectors u with <u_i,u_j> = −1/(t−1) on edges (t = theta(H-bar), strict vector colouring), x a unit top eigenvector of B, M = diag(x) Gram(u) diag(x) ⪰ 0 with tr M = 1; then −lambda_max/(t−1) = <B,M> >= lambda_min. Check this argument.
Report COMPLETE or GAPS.