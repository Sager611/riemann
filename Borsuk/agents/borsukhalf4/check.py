"""Tests and controls for REDUCTION.md and CLOSED.md. Run: python -O check.py  (needs numpy). Floating point; these are controls, not proofs.
The certificate itself is certify.c / verify2.rs with table.txt."""
import json, math, os, sys
from itertools import permutations
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOL = 1e-9; P3 = np.array([[math.cos(2*math.pi*k/3), math.sin(2*math.pi*k/3), 0, 0] for k in range(3)])
def need(c, msg):
    if not c: print('FAILED', msg); sys.exit(1)
def coords(X):
    d = 1-(X*X).sum(1); return (1+d)[:, None]/3+(2/3)*X@P3.T, d, np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360, np.hypot(X[:, 2], X[:, 3])
def sph(a, ua, t): r = math.radians(t); return [ua[0], ua[1], a*math.cos(r), a*math.sin(r)]
sets = {k: np.array(v) for k, v in json.load(open(os.path.join(HERE, 'testsets.json'))).items()}
h = math.sqrt(3)/2; phi, psi = math.degrees(math.acos(-1/3)), math.degrees(math.acos(-5/6))
sets['nine midpoints'] = np.array([sph(h, -P3[l]/2, 120*n) for l in range(3) for n in range(3)])
sets['datum, six sites'] = np.array([sph(h, P3[2]/2, 0), sph(h, -P3[0]/2, psi), sph(h, -P3[2]/2, -phi), sph(h, -P3[0]/2, 120-phi), sph(h, -P3[2]/2, phi), sph(h, -P3[0]/2, phi-120)])

# ---------- 1. the finite rule on every set, for all six (i, k)
def free_phase(arcs):
    """a phase outside all closed arcs [lo, hi] (degrees), or None"""
    if not arcs: return 0.
    ends = sorted({x % 360 for a in arcs for x in a}); best = (0, None)
    for u, v in zip(ends, ends[1:]+[ends[0]+360]):
        mid = (u+v)/2
        if v-u > best[0] and not any((mid-lo) % 360 <= hi-lo+1e-9 for lo, hi in arcs): best = (v-u, mid)
    return best[1]
def rule(X, i, k, shift=True):
    """colours for one good phase, or None if every phase has a path (shift) / a pair T_i-T_k in A1 x A2 (no shift)"""
    j = 3-i-k; a, d, th, B = coords(X); n = len(X); D2 = ((X[:, None]-X[None])**2).sum(2); U = np.abs(D2-3) < TOL; Ti, Tk = a[:, i] < TOL, a[:, k] < TOL; arcs = []
    for x in np.nonzero(Ti)[0]:
        for y in np.nonzero(Tk & U[x])[0]:
            g = (th[y]-th[x]) % 360
            if not 90 < g <= 180+1e-7: continue
            eta = th[x]+g-180
            if not shift: arcs.append((eta, th[x])); continue
            for w in np.nonzero(U[x])[0]:
                f = (th[x]-th[w]) % 360
                if 90 < f <= 180+1e-7 and eta <= th[x]-f+90+1e-9: arcs.append((eta, th[x]-f+90))
    s = free_phase(arcs)
    if s is None: return None
    r = (th-s) % 360; col = np.full(n, -1); A = np.where(r < 90, 1, np.where(r < 180, 2, np.where(r < 270, 3, 4)))
    col[A == 3], col[A == 4] = 3, 4; col[(A == 1) & ~Ti] = i; col[(A == 2) & ~Tk] = k; col[(A == 2) & Tk] = j
    for x in np.nonzero((A == 1) & Ti)[0]: col[x] = 4 if shift and U[x][(A == 2) & Tk].any() else j
    return s, col, D2
low = 0; npaths = 0
for name, X in sets.items():
    a, d, th, B = coords(X); D2 = ((X[:, None]-X[None])**2).sum(2); need(D2.max() <= 3+TOL and d.min() >= -TOL and a.min() >= -TOL, 'admissible: '+name)
    Y = np.concatenate([X, P3])
    for i, k in permutations(range(3), 2):
        o = rule(X, i, k); need(o is not None, f'path at every phase: {name} {i}{k}'); s, col, _ = o; c = np.concatenate([col, [0, 1, 2]])
        E = ((Y[:, None]-Y[None])**2).sum(2); m = E[c[:, None] == c[None]].max(); need(m < 3-TOL, f'colours: {name} {i}{k} {m}'); low = max(low, m)
print(len(sets), 'sets, six index pairs each: five parts without a unit pair; largest distance in a part', '%.6f' % math.sqrt(low/3), 'x sqrt 3')
bad = [n for n in sets if n.startswith('loop') and rule(sets[n], 0, 1, shift=False) is None]; need(bad == ['loop48a', 'loop48b'], 'mutation: rule without the shift must fail')
print('mutation (no shift to colour 4): fails at every phase on', bad)

# ---------- 1b. Lemmas 4, 7, 8 on the actual path systems of all sets
def paths(X, i, k):
    j = 3-i-k; a, d, th, B = coords(X); U = np.abs(((X[:, None]-X[None])**2).sum(2)-3) < TOL; out = []
    for x in np.nonzero(a[:, i] < TOL)[0]:
        Z = 3*a[x, j]-d[x]; m, R, P = d[x]/Z, (3*a[x, k]-d[x])/Z, B[x]/Z
        for y in np.nonzero((a[:, k] < TOL) & U[x])[0]:
            for w in np.nonzero(U[x])[0]:
                g, f = (th[y]-th[x]) % 360, (th[x]-th[w]) % 360
                if 90 < g <= 180+1e-7 and 90 < f <= 180+1e-7 and g-180 <= 90-f: out.append((x, th[x], g-180, 90-f, P, m, R))     # eta, omega relative to theta
    return out
ev = lambda t: np.array([math.cos(math.radians(t)), math.sin(math.radians(t))]); Msd = lambda r: 2*r/(3*r-1); tc = dict(T1=0, T2=0, T3=0, F=0, A=0, clause=0, B=0); G6 = 1e-6
for name, X in sets.items():
    for i, k in permutations(range(3), 2):
        PS = paths(X, i, k)
        if not PS: continue
        b = min(PS, key=lambda q: q[6]); eb = b[2]; mub = 1+b[5]; one = np.array([1., 0.]); S = []
        for q in PS:                                # lifted so that the phases lie behind b
            t0 = (q[1]-b[1]) % 360
            for sh in (0, -360):
                t = t0+sh
                for s in (t+q[2], t+q[3], t+(q[2]+q[3])/2):
                    if -175 < s < 0: S.append((s, t, t+q[2], q[4]/b[4]*ev(t), (1+q[5])/mub, q[0]))
        for s, t, _, P, M, xt in S:
            if s >= eb or t > 1e-9: continue
            f = ev(s+90); nu = (P-one)@f; r2 = P@P; need(P[0] <= max(1, M)+G6, 'T1 '+name); tc['T1'] += 1
            if M >= 1: need(nu >= -G6, 'T2 '+name); tc['T2'] += 1
            else: need(M >= Msd(r2)-G6 and P@f >= Msd(r2)*one@f-G6, 'T3 '+name); tc['T3'] += 1
            for sc, u, etc, Q, Mc, xc in S:
                if sc <= s or xc == xt: continue
                if sc >= eb or u > 1e-9:
                    need(P@ev(sc) <= 1.5*one@ev(sc)+G6, 'F '+name); tc['F'] += 1
                    continue
                K = max(1, M/Mc)
                if u >= t:
                    need(P@ev(sc) <= K*Q@ev(sc)+G6, 'A '+name); tc['A'] += 1
                    if M >= 1 and P@ev(sc) > Q@ev(sc)+G6:
                        N = r2/(3-2*M)-1; D = Q@Q/(3-2*Mc)-1; al = 0 if N <= 0 else 1 if D <= N else N/D; need(nu >= al*(Q-one)@f-G6, 'clause '+name); tc['clause'] += 1
                elif etc > s: need(P@ev(s) <= K*Q@ev(s)+G6, 'B '+name); tc['B'] += 1
need(min(v for q, v in tc.items() if q != 'clause') > 0, 'relations tested'); print('relations of Lemmas 7 and 8 on the path systems of these sets, number of cases:', tc, '(the clause of (A) is tested in part 2)')

# ---------- 2. Lemmas 2, 3, 6, 7, 8 on random functionals and points
rng = np.random.default_rng(1); e = lambda t: np.array([math.cos(t), math.sin(t)]); Rf = lambda r2, m: (3*r2+2*m-m*m)/(1-2*m)
for _ in range(2000):                              # polar form against distances
    pts = []
    for zero, o in ((0, 1), (1, 0)):
        r, m, t = rng.uniform(.1, 2), rng.uniform(0, .49), rng.uniform(0, 6.3); R = Rf(r*r, m); Z = 3/(1-m+R); a = np.zeros(3); a[2], a[o] = Z*(1+m)/3, Z*(R+m)/3
        x = np.concatenate([(2/3)*(((3*a-1-m*Z)/2)@P3[:, :2]), r*Z*e(t)]); aa, dd, _, bb = coords(x[None]); need(abs(aa[0, zero]) < 1e-9 and abs(dd[0]-m*Z) < 1e-9, 'coordinates on T'); pts.append((x, r*e(t), m, Z))
    (x, P, m, Z), (y, Q, k, W) = pts; need(abs((3-((x-y)**2).sum())-Z*W*(2*P@Q+(1+m+k-2*m*k)/3)) < 1e-8, 'polar form')
Ms = lambda r: 2*r/(3*r-1); cnt = {'T2': 0, 'T3': 0, 'A': 0}
while min(cnt.values()) < 4000:
    p, q = rng.exponential(1, 2)*rng.integers(0, 2, 2); q *= rng.choice([.01, .1, 1, 10]); eps = rng.uniform(0, p+q); om = rng.uniform(-2.4, 0); G = lambda r2, m: (p+q*Rf(r2, m)+eps*m)/2
    if p+q == 0: continue
    def pt(tight):                                 # a point of T_i in the half plane (P, G) with bearing in (om, om + 180)
        m = rng.uniform(0, .499); t = om+rng.uniform(.02, math.pi/2 if tight else math.pi-.02); f = lambda r: r*math.sin(t-om)-G(r*r, m)
        rs = [r for r in np.geomspace(1e-3, 1e3, 60)]; v = [f(r) for r in rs]; z = [n for n in range(59) if v[n]*v[n+1] < 0]
        if tight:
            if not z: return None
            n = z[rng.integers(len(z))]; lo, hi = rs[n], rs[n+1]
            for _ in range(60): mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid)*f(lo) > 0 else (lo, mid)
            return lo, m, t
        n = rng.integers(60); return (rs[n], m, t) if v[n] <= 0 else None
    T, b, c = pt(True), pt(False), pt(False)
    if None in (T, b) or b[2] < T[2] or Rf(b[0]**2, b[1]) > Rf(T[0]**2, T[1]): continue
    s = om-rng.uniform(0, max(0, min(om-T[2]+math.pi, math.pi+om-b[2]-.01))); s = max(s, T[2]-math.pi/2+1e-6)
    if s > om: continue
    X = lambda z: z[0]/b[0]*e(z[2]); f = e(s+math.pi/2); nu = (X(T)-X(b))@f; M = (1+T[1])/(1+b[1]); mub = 1+b[1]; r2 = (T[0]/b[0])**2; sb = X(b)@f
    if M >= 1: need(nu >= -1e-7, 'T2'); cnt['T2'] += 1
    else: need(r2 > 1-1e-9 and M >= Ms(r2)-1e-9 and X(T)@f >= Ms(r2)*sb-1e-7, 'T3'); cnt['T3'] += 1
    if c is None or c[2] < T[2] or Rf(c[0]**2, c[1]) < Rf(b[0]**2, b[1]) or M < 1 or c[1] >= T[1] or s < c[2]-math.pi: continue
    N = r2/(3-2*M)-1 if M < 1.5 else math.inf; Mc = (1+c[1])/mub; D = (c[0]/b[0])**2/(3-2*Mc)-1; al = 0 if N <= 0 else 1 if D <= N else N/D
    need(nu >= al*(X(c)-X(b))@f-1e-7, 'clause (A)'); cnt['A'] += 1
print('Lemmas 2, 3, 6, 7 and the last clause of Lemma 8: no violation in', cnt, 'random cases')

# ---------- 3. states and steps of CLOSED.md, case 2
def arcs(p1, p2): return [(p1, p2), (p2, p1+180), (p1+180, p2+180), (p2+180, p1+360)], [(p2-90, p1+90), (p1+90, p2+90), (p2+90, p1+270), (p1+270, p2+270)]
inn = lambda t, a: (t-a[0]) % 360 <= a[1]-a[0]
for _ in range(20000):
    p1 = rng.uniform(0, 360); p2 = p1+rng.uniform(0, 180); Yc, Xc = arcs(p1, p2); ty, tx = rng.uniform(0, 360, 2); cy = [n for n in range(4) if inn(ty, Yc[n])]; cx = [n for n in range(4) if inn(tx, Xc[n])]
    need(cy and cx, 'arcs cover'); g = abs((ty-tx+180) % 360-180); need(not (set(cy) & set(cx)) or g <= 90+1e-9, 'one colour, angle <= 90')
    D = rng.uniform(0, min(20, p1+180-p2)); Yn, Xn = arcs(p1, p2+D)          # step up: new colour of z = old colour of z'
    for tz, tw, new, old in ((ty, tx, Yn, Xc), (tx, ty, Xn, Yc)):
        if g > 90 and any(inn(tz, new[n]) and inn(tw, old[n]) for n in range(4)): need(90 < (tz-tw) % 360 <= 90+D+1e-9, 'conflicts of a step up are up-links')
print('states and step conflicts: no violation in 20000 random cases')

# ---------- 4. no coexistence (combinatorial core of Lemma 2): exhaustive search with difference constraints
def feasible(N, N2, first, sign):
    """logs a_0..a_N, c_0..c_N2; first index with a >= 0 is 'first'; c < 0 for m <= 4, c >= 0 for m >= N2 - 3; every pair n + sign*m = q (mod 4) has type I or II (gain 1)"""
    V = N+N2+3; Z = V-1; A = lambda n: n; C = lambda m: N+1+m; base = [(Z, A(n), -1e-3) for n in range(first)]+[(A(first), Z, 0)]+[(Z, C(m), -1e-3) for m in range(5)]+[(C(m), Z, 0) for m in range(N2-3, N2+1)]   # (u, v, w): v - u <= w
    pairs = [(n, m) for n in range(N+1) for m in range(N2+1) if (n+sign*m) % 4 == 1]
    def ok(E):
        d = np.zeros(V); u, v, w = (np.array(t) for t in zip(*E))
        for _ in range(V+1):
            q = d.copy(); np.minimum.at(q, v, d[u]+w)
            if np.allclose(q, d, atol=1e-12): return True
            d = q
        return False
    def dfs(E, rest):
        if not ok(E): return False
        live = []
        for n, m in rest:
            I = E+[(A(t), C(m), -1.) for t in (n-1, n+1) if 0 <= t <= N]; II = E+[(C(t), A(n), -1.) for t in (m-1, m+1) if 0 <= t <= N2]; a, b = ok(I), ok(II)
            if not a and not b: return False
            if a != b: return dfs(I if a else II, [p for p in rest if p != (n, m)])
            live.append((n, m, I, II))
        if not live: return True
        n, m, I, II = live[0]; r = [p for p in rest if p != (n, m)]; return dfs(I, r) or dfs(II, r)
    return dfs(base, pairs)
need(not any(feasible(N, N2, first, 1) for N, N2, first in ((6, 9, 6), (7, 10, 6), (8, 11, 7), (6, 12, 5))), 'coexistence')
need(feasible(6, 9, 6, -1), 'control: two chains turning the same way can coexist')
print('no coexistence of an up-chain and a down-chain: exhaustive for four lengths; control with equal directions is feasible')
print('ALL CHECKS PASSED')
