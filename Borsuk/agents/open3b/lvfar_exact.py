r"""lvfar_exact.py - EXACT certificate (open3b, PATCH.md §6): the rescaled Lemma X construction blocks Theorem R with margin among FAR
points.  Coordinates in Q(sqrt3) (exact_cex.py's Q3 arithmetic, copied).  Construction = open3/exact_cex.py with small theta levels and
scale rho ~ 2 (rationalised).  Exact checks: every point in B(0, 1/sqrt3); every pair at distance <= 1; T-far graph (|x - y|^2 >= T2);
far points |b|^2 >= B2; shadows S_v = far points T-far from contact v; for every ordered contact pair (P, Q) and every j' - j in {1,2,3}
the blocked rotation arcs of the S_P–S_Q edges cover the circle (exact half-open arc coverage).
Usage: lvfar_exact.py n den T2num/T2den B2num/B2den   (other parameters inside)."""
import sys, math, time
from fractions import Fraction as F
exec(open('Borsuk/agents/open3b/exact_q3_open3.py').read().split('def build(')[0])        # Q3, helpers, P2, param, halfangle, ...
exec('def half(' + open('Borsuk/agents/open3b/exact_q3_open3.py').read().split('def half(')[1].split('def tri2_fails(')[0])   # half, ang_lt, rot90
exec('def covers(' + open('Borsuk/agents/open3b/exact_q3_open3.py').read().split('def covers(')[1].split("if __name__")[0])
n = int(sys.argv[1]); den = int(sys.argv[2]); T2 = Q3(F(sys.argv[3])); B2 = Q3(F(sys.argv[4]))
L = 3
thT = [11.025, 13.08, 15.426]; thA = [1.784, 7.992, 15.83]
rho = [1.95 * v for v in (1.0, 1.03338, 1.06096)]; offs = [0.0, 17.0, 41.0]
if len(sys.argv) > 5:                                     # optional overrides: thT thA rho offs (comma lists)
    thT, thA, rho, offs = [[float(v) for v in a.split(',')] for a in sys.argv[5:9]]
import os
LD = int(os.environ.get('LIMDEN', '2000')); rho = [v * float(os.environ.get('RHOMUL', '1')) for v in rho]
mT = [F(math.tan(math.radians(t) / 2)).limit_denominator(LD) for t in thT]
mA = [F(math.tan(math.radians(t) / 2)).limit_denominator(LD) for t in thA]
t = 180.0 / n
X = [P2[k] + [Q3(0), Q3(0)] for k in range(3)]; meta = [('c', k) for k in range(3)]
for k in range(3):
    for l in range(L):
        csT = halfangle(mT[l]); csA = halfangle(mA[l]); cT, sT = csT; cA, sA = csA
        C = cT * cA - sT * sA; S = sT * cA + cT * sA; cll = cos60minus(C, S)
        gs = []
        for j in range(n):
            a = math.radians(offs[k] + l * 2 * t / L + 2 * t * j)
            gs.append([Q3(F(round(rho[l] * math.cos(a) * den), den)), Q3(F(round(rho[l] * math.sin(a) * den), den))])
        for j in range(n):
            g1, g2 = gs[j], gs[(j + 1) % n]; det = cross2(g1, g2)
            h = [(-cll * g2[1] + cll * g1[1]) / det, (-g1[0] * cll + g2[0] * cll) / det]
            X.append(param(k, True, csT, g1)); meta.append(('T', k, l, j))
            X.append(param((k + 1) % 3, False, csA, h)); meta.append(('A', k, l, j))
N = len(X); t0 = time.time()
print(f'points {N}; mT {[str(m) for m in mT]}, mA {[str(m) for m in mA]}', flush=True)
one = Q3(1); R2 = Q3(F(1, 3))
for i in range(N):
    if (dot(X[i], X[i]) - R2).sign() > 0: print('OUTSIDE BALL', i); sys.exit(1)
adj = [set() for _ in range(N)]
for i in range(N):
    for j in range(i + 1, N):
        dd = vsub(X[i], X[j]); d2 = dot(dd, dd)
        if (d2 - one).sign() > 0: print('DISTANCE > 1', i, j, float(d2)); sys.exit(1)
        if (d2 - T2).sign() >= 0: adj[i].add(j); adj[j].add(i)
print(f'admissible (exact): all {N * (N - 1) // 2} pairs <= 1, all points in the ball; T-far edges {sum(len(a) for a in adj) // 2}; {time.time() - t0:.0f}s', flush=True)
b = [x[2:] for x in X]
far = [i >= 3 and (dot(b[i], b[i]) - B2).sign() >= 0 for i in range(N)]
S = [[i for i in range(3, N) if far[i] and k in adj[i]] for k in range(3)]
print(f'far points {sum(far)}; shadow sizes {[len(s) for s in S]}', flush=True)
ok_all = True
for Pc in range(3):
    for Qc in range(3):
        if Pc == Qc: continue
        SQ = set(S[Qc]); edges = [(y, z) for y in S[Pc] for z in adj[y] if z in SQ]
        for jq in (1, 2, 3):
            arcs = []
            for (y, z) in edges:
                s1, e1 = rot90(b[y], -1), b[y]; s2, e2 = rot90(b[z], -(jq + 1)), rot90(b[z], -jq)
                if dot(s1, s2).sign() > 0:
                    arcs.append((s2, e1) if cross2(s1, s2).sign() >= 0 else (s1, e2))
            # fast exact coverage: order arcs by float start, test each start against candidates by float, verify exactly
            fa = lambda v: math.atan2(float(v[1]), float(v[0])) % (2 * math.pi)
            items = sorted(((fa(s), (fa(e) - fa(s)) % (2 * math.pi), A) for A in arcs for s, e in [A]), key=lambda u: u[0])
            def contains(A, v):
                s, e = A
                return cross2(s, v).sign() > 0 and cross2(v, e).sign() >= 0
            cov = len(items) > 0
            for st, ln, A in items:
                # candidates: arcs B with float start before st and float end after st (by margin), best first
                cands = sorted(((((st - sb) % (2 * math.pi)), B) for sb, lb, B in items if 0 < (st - sb) % (2 * math.pi) < lb), key=lambda u: -u[0])
                if not any(contains(B, A[0]) for _, B in cands[:8]) and not any(contains(B, A[0]) for _, _, B in items):
                    cov = False; break
            print(f'  (P, Q) = ({Pc}, {Qc}), j\'-j = {jq}: edges {len(edges)}, arcs {len(arcs)}, covered {cov}', flush=True)
            ok_all = ok_all and cov
print(f'CERTIFIED (exact): far-only Theorem R blocked for every rotation: {ok_all}; {time.time() - t0:.0f}s', flush=True)
with open(f'Borsuk/agents/open3b/out/lvfar_exact_n{n}.txt', 'w') as f:
    f.write('# exact points a+b*sqrt3 per coordinate: x1 x2 x3 x4 as a1 b1 a2 b2 a3 b3 a4 b4; first 3 = contacts\n')
    for x, m in zip(X, meta): f.write(' '.join(f'{c.a} {c.b}' for c in x) + '  # ' + str(m) + '\n')
