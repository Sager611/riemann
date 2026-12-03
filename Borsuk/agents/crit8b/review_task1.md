You are a fresh, skeptical mathematical reviewer. Work in /Users/adriansager/playground/riemann (read-only except you may run the commands below). Give a verdict COMPLETE (no gaps) or GAPS (list each gap precisely). Be concise. Time budget: under 2 minutes; do not explore the repo beyond the files named.

CONTEXT. Borsuk problem in R^8: a counterexample needs a finite X ⊂ R^8, diam 1, whose diameter graph has chi >= 10. Candidate graph H = G13[K3] minus one vertex in blocks 0 and 2, where G13 = Cay(Z13, ±{1,5}) (triangle-free, alpha 4) and G[K3] replaces each vertex by a K3 ("block") and each edge by K_{3,3}. H has 37 vertices: blocks B_v of size 3 (v ≠ 0,2) and 2 (v = 0, 2). A "realisation" of H in R^8 is a map x: V(H) -> R^8 with |x_u - x_w| = 1 on edges and <= 1 for all pairs (coincident points allowed for non-adjacent vertices).

CLAIM 1 (Theorem P13). Let (Y_v), v in Z13, be linear subspaces of R^D with Y_v ⊥ Y_w whenever w - v ∈ {±1, ±5} (mod 13). Then sum_v dim Y_v <= (169/42)·dim(sum_v Y_v) <= (169/42)·D. Hence for D <= 41: sum_v dim Y_v <= 4D.
PROOF. r(S) := dim(sum_{v∈S} Y_v) for S ⊆ Z13 is a polymatroid: r(∅)=0, monotone, submodular (dim(A+B)+dim(A∩B)=dim A+dim B with A∩B ⊇ sum_S Y gives the elemental inequality r(S+i)+r(S+j) >= r(S+i+j)+r(S)). Orthogonality gives additivity r(S∪S') = r(S)+r(S') whenever every pair (s,s') ∈ S×S' is an edge of G13 (the two sums are orthogonal, hence intersect in 0). Used instances: stars ({v}, T) with T ⊆ N(v), and squares ({v, v+6}, {v+1, v+5}) (v~v+1~v+6~v+5~v are edges: differences 1,5,1,5). The maps g(x) = a x + b (a ∈ {1,5,8,12} = <5> ⊂ Z13*, b ∈ Z13) are automorphisms of G13. Average: r'(S) := (1/52) sum_g r(gS). r' is again a polymatroid satisfying the same additivity instances (g maps instances to instances), r'(V) = r(V), and sum_v r'({v}) = sum_v r({v}); r' is constant on orbits of subsets, so it is described by one value x_O per orbit O (198 orbits). An exact rational certificate (file Borsuk/agents/crit8b/out/p13_cert.json) gives nonnegative multipliers mu_k on 162 elemental Shannon instances (each mapped to orbit variables) and multipliers nu_j on 4 additivity instances with the exact linear identity
  (169/42)·x_V − 13·x_single = sum_k mu_k s_k(x) + sum_j nu_j e_j(x)
(s_k >= 0, e_j = 0 for r'). Evaluating at x = r' gives 13·r'({v}) = sum_v dim Y_v <= (169/42) r(V). For D <= 41, floor(169 D/42) = 4D.
The independent verifier (re-derives orbits, each row from its instance, checks signs and the identity exactly):
----- p13_verify.py -----
#!/usr/bin/env python3
"""Independent exact verifier for the P13 certificate (out/p13_cert.json).
Claim: if (Y_v)_{v in Z13} are subspaces of R^D (or any field with a symmetric form, as long as dimensions of sums form a
polymatroid and orthogonal subspaces with one side anisotropic are independent) with Y_v ⊥ Y_w whenever w - v in {±1, ±5},
then sum_v dim Y_v <= LAMBDA * dim(sum_v Y_v) <= LAMBDA * D.
Checks, all in exact rational arithmetic and recomputed from scratch (own orbit computation under x -> a x + b, a in {1,5,8,12}):
 (1) every mu-row is the orbit image of a genuine elemental Shannon instance (submodular (S,i,j), i,j not in S, or monotone
     r(V) - r(V - i)), with the stored coefficient vector, and mu >= 0;
 (2) every nu-row is the orbit image of a genuine additivity instance: star (v, T) with T ⊆ N(v), or square v with
     {v, v+6} x {v+1, v+5} ⊆ E;
 (3) sum mu*s + sum nu*e + sum pi*x == LAMBDA * x[V] - 13 * x[single]  exactly, with pi >= 0;
 (4) LAMBDA = 169/42, hence for D <= 41: sum dims <= floor(169 D / 42) = 4D.
Usage: p13_verify.py CERT.json"""
import sys, json, itertools
from fractions import Fraction
c = json.load(open(sys.argv[1]))
n = 13; NV = 1 << n; FULL = NV - 1; E = {1, 5, 8, 12}
grp = [[(a * x + b) % n for x in range(n)] for a in (1, 5, 8, 12) for b in range(n)]
# group sanity: each map is an automorphism
for p in grp:
    for x in range(n):
        for s in E: assert (p[(x + s) % n] - p[x]) % n in E
def img(m, p):
    o = 0
    for x in range(n):
        if m >> x & 1: o |= 1 << p[x]
    return o
canon = [min(img(m, p) for p in grp) for m in range(NV)]
reps = sorted(set(canon)); assert reps == c['orbit_reps'], 'orbit list mismatch'
oid = {r_: k for k, r_ in enumerate(reps)}
def orow(coefs):
    d = {}
    for m, v in coefs:
        if m == 0: continue
        k = oid[canon[m]]; d[k] = d.get(k, 0) + v
    return sorted([k, v] for k, v in d.items() if v != 0)
nv_ = len(reps); acc = [Fraction(0)] * nv_
for inst, rowc, mu in c['mu']:
    mu = Fraction(mu); assert mu >= 0
    if inst[0] == 'sub':
        _, Sm, i, j = inst; assert not Sm >> i & 1 and not Sm >> j & 1 and i != j
        r_ = orow([(Sm | 1 << i, 1), (Sm | 1 << j, 1), (Sm | 1 << i | 1 << j, -1), (Sm, -1)])
    else:
        _, i = inst; r_ = orow([(FULL, 1), (FULL ^ 1 << i, -1)])
    assert r_ == rowc, 'mu row mismatch %s' % (inst,)
    for k, v in r_: acc[k] += mu * v
for inst, rowc, nu in c['nu']:
    nu = Fraction(nu)
    if inst[0] == 'star':
        _, v, T = inst; assert all((t - v) % n in E for t in T) and len(set(T)) == len(T) and v not in T
        Tm = sum(1 << t for t in T); r_ = orow([(Tm | 1 << v, 1), (Tm, -1), (1 << v, -1)])
    else:
        _, v = inst; a, b, cc, d = v, (v + 1) % n, (v + 6) % n, (v + 5) % n
        for x, y in ((a, b), (b, cc), (cc, d), (d, a)): assert (y - x) % n in E
        AC = 1 << a | 1 << cc; BD = 1 << b | 1 << d; r_ = orow([(AC | BD, 1), (AC, -1), (BD, -1)])
    assert r_ == rowc, 'nu row mismatch %s' % (inst,)
    for k, vv in r_: acc[k] += nu * vv
for k, pi in c['pi']:
    pi = Fraction(pi); assert pi >= 0; acc[k] += pi
lam = Fraction(c['LAMBDA']); assert lam == Fraction(169, 42)
target = [Fraction(0)] * nv_; target[oid[canon[FULL]]] += lam; target[oid[canon[1]]] += -13
assert oid[canon[1]] == c['single_orbit'] and oid[canon[FULL]] == c['full_orbit']
assert acc == target, 'identity fails'
bounds = {D: (169 * D) // 42 for D in (3, 8, 9, 10, 12, 41, 42)}
print(json.dumps({'VERDICT': 'P13 CERTIFIED', 'LAMBDA': str(lam), 'mu_rows': len(c['mu']), 'nu_rows': len(c['nu']), 'pi': len(c['pi']),
                  'floor_bounds': bounds, 'max_subset_size_used': max(bin(reps[k]).count('1') for k in range(nv_) if any(k == kk for _, rr, _m in c['mu'] for kk, _v in rr))}))

-----
Run it: cd /Users/adriansager/playground/riemann && uv run --no-project python Borsuk/agents/crit8b/code/p13_verify.py Borsuk/agents/crit8b/out/p13_cert.json   (expected output: VERDICT P13 CERTIFIED).

CLAIM 2 (Theorem S13, hand proof of the special case all dim Y_v = 3, D = 9: impossible). C4 lemma: if Y_a ⊥ Y_b ⊥ Y_c ⊥ Y_d ⊥ Y_a in R^D then dim(Y_a∩Y_c) + dim(Y_b∩Y_d) >= dim Y_a+dim Y_b+dim Y_c+dim Y_d − D. Proof: T := (Y_a ⊕ Y_b)^⊥; Y_c ⊥ Y_b gives Y_c ⊂ Y_a ⊕ T, Y_d ⊥ Y_a gives Y_d ⊂ Y_b ⊕ T; for y = a'+t ∈ Y_c, y' = b'+t' ∈ Y_d, <y,y'> = <t,t'>, so π_T(Y_c) ⊥ π_T(Y_d) and dim π_T(Y_c) + dim π_T(Y_d) <= dim T = D − d_a − d_b, with dim π_T(Y_c) = d_c − dim(Y_c ∩ Y_a), dim π_T(Y_d) = d_d − dim(Y_d ∩ Y_b). Apply to the 13 squares (v, v+1, v+6, v+5): i(v+1, v+5) + i(v, v+6) >= 3 where i(a,b) = dim(Y_a ∩ Y_b); summing, sum_a i(a,a+4) + sum_a i(a,a+6) >= 39. Inside Y_a the subspaces Y_a∩Y_{a+4} and Y_a∩Y_{a−4} are orthogonal (a+4 and a−4 differ by 8 ≡ −5: adjacent), so i(a,a+4)+i(a−4,a) <= 3; summing over a: 2·sum_a i(a,a+4) <= 39, so sum <= 19; same for differences ±6 (a+6, a−6 differ by 12 ≡ −1). Total <= 38 < 39. ∎

CLAIM 3 (Corollary: no spherical realisation). If x realises H in R^8 and all x_u lie on a sphere S(o, rho) with rho <= 1/√2 (e.g. the circumsphere: Jung gives circumradius <= 2/3), then z_u := (√2(x_u − o), √(1 − 2rho²)) ∈ R^9 are unit vectors with <z_u, z_w> = 1 − |x_u − x_w|², so they are orthonormal on each block and across adjacent blocks (all those pairs are edges of H at distance 1); Y_v := span{z_u : u ∈ B_v} has dim |B_v| and Y_v ⊥ Y_w for adjacent v,w in G13. Sum of dims = 37 > 36 = 4·9, contradicting Claim 1 with D = 9. Coincidences between non-adjacent vertices do not matter.

Check: logical soundness of each step (polymatroid facts, additivity validity, symmetrization argument, that the verifier really checks what the proof needs, integrality step, lift computation). Report COMPLETE or GAPS.