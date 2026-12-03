"""exact_check.py (agent t4dep): independent EXACT re-check of a t4pd certificate (rational arithmetic; reads only the t4pd input
file and the certificate file written with T4PD_CERT).  Checks: vertex data (E > 0 by leading minors, F = eps' adj(E) eps / det E),
optional cone check (vertex 0 = origin, F/4 < r1 elsewhere), pieces from the sites (exact differences), complete dyadic patch trees on
every required face, and for every leaf, both candidates, every vertex and every corner: multipliers >= 0, Theta > 0 and
G+ + G- < <d0, dc>_E / n_v with n_v >= N_v(d0) (Cauchy-Schwarz lower bound of N(dc)), <d0, dc>_E >= 0.
Usage: exact_check.py INPUT.in CERT.txt [r1]      (prints EXACT CHECK OK / FAIL)"""
import sys, math
from fractions import Fraction as Fr
try:
    import gmpy2; Q = gmpy2.mpq
except ImportError:
    Q = Fr
def hx(t): return Q(Fr(float.fromhex(t)) if t.startswith(('0x', '-0x')) else Fr(t))
PR = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def check(cond, msg='check failed'):
    if not cond:
        print('EXACT CHECK FAIL:', msg); sys.exit(2)
toks = open(sys.argv[1]).read().split(); pos = 0
def nxt():
    global pos; pos += 1; return toks[pos - 1]
ZT = hx(nxt()); minsig = nxt(); maxpatch = nxt(); verb = nxt(); NV = int(nxt())
SV = [[hx(nxt()) for _ in range(6)] for _ in range(NV)]
mode = nxt(); K = int(nxt()); check(mode in ('sites', 'sitesv'), 'mode')
C = []; COL = []; BB = [[None] * K for _ in range(NV)]
for k in range(K):
    C.append([hx(nxt()) for _ in range(3)])
    if mode == 'sites':
        bb = (hx(nxt()), hx(nxt()))
        for v in range(NV): BB[v][k] = bb
    COL.append(int(nxt()))
if mode == 'sitesv':
    for v in range(NV):
        for k in range(K): BB[v][k] = (hx(nxt()), hx(nxt()))
npair = int(nxt()); pairs = []
if npair < 0: pairs = [(a, b) for a in range(K) for b in range(a, K) if COL[a] == COL[b]]
else: pairs = [(int(nxt()), int(nxt())) for _ in range(npair)]
# vertices
E = []; EPS = []; F = []
for v in range(NV):
    q = [[Q(0)] * 4 for _ in range(4)]
    for p, (a, b) in enumerate(PR):
        check(0 <= SV[v][p] < 1, 'defect range'); q[a][b] = q[b][a] = 1 - SV[v][p]
    Ev = [[q[0][j + 1] if j == k else (q[0][j + 1] + q[0][k + 1] - q[j + 1][k + 1]) / 2 for k in range(3)] for j in range(3)]
    m1 = Ev[0][0]; m2 = Ev[0][0] * Ev[1][1] - Ev[0][1] ** 2
    A = [[Ev[1][1] * Ev[2][2] - Ev[1][2] * Ev[2][1], Ev[0][2] * Ev[2][1] - Ev[0][1] * Ev[2][2], Ev[0][1] * Ev[1][2] - Ev[0][2] * Ev[1][1]], [None] * 3, [None] * 3]
    A[1] = [A[0][1], Ev[0][0] * Ev[2][2] - Ev[0][2] * Ev[2][0], Ev[0][2] * Ev[1][0] - Ev[0][0] * Ev[1][2]]
    A[2] = [A[0][2], A[1][2], Ev[0][0] * Ev[1][1] - Ev[0][1] * Ev[1][0]]
    det = Ev[0][0] * A[0][0] + Ev[0][1] * A[1][0] + Ev[0][2] * A[2][0]
    check(m1 > 0 and m2 > 0 and det > 0, 'E not positive definite at vertex %d' % v)
    eps = [Ev[j][j] for j in range(3)]
    Fv = sum(eps[j] * A[j][k] * eps[k] for j in range(3) for k in range(3)) / det
    E.append(Ev); EPS.append(eps); F.append(Fv)
if len(sys.argv) > 3:
    r1 = Q(Fr(sys.argv[3])); check(all(x == 0 for x in SV[0]), 'vertex 0 is not the origin')
    for v in range(1, NV): check(F[v] / 4 < r1, 'cone check fails at vertex %d' % v)
    print('cone check ok: r1 =', sys.argv[3])
# pieces (per vertex m, kappa): frame first
PC = []
for k in range(K):
    hs = [([Q(0)] * 3, [Q(-1)] * NV, [ZT] * NV)]
    for j in range(K):
        if COL[j] == COL[k]: continue
        hs.append(([C[k][i] - C[j][i] for i in range(3)], [BB[v][k][0] - BB[v][j][0] for v in range(NV)], [BB[v][k][1] - BB[v][j][1] for v in range(NV)]))
    PC.append(hs)
# T3 = L^{-T} (regular Gram), recomputed in double exactly as t4pd.c does (any invertible T is valid; checked upper triangular)
Ereg = [[1, .5, .5], [.5, 1, .5], [.5, .5, 1]]; Lc = [[0.0] * 3 for _ in range(3)]
for j in range(3):
    s = Ereg[j][j]
    for k in range(j): s -= Lc[j][k] * Lc[j][k]
    Lc[j][j] = math.sqrt(s)
    for i in range(j + 1, 3):
        tt = Ereg[i][j]
        for k in range(j): tt -= Lc[i][k] * Lc[j][k]
        Lc[i][j] = tt / Lc[j][j]
Li = [[0.0] * 3 for _ in range(3)]
for i in range(3):
    Li[i][i] = 1 / Lc[i][i]
    for j in range(i):
        s = 0.0
        for k in range(j, i): s += Lc[i][k] * Li[k][j]
        Li[i][j] = -s / Lc[i][i]
T3 = [[Q(Fr(Li[j][i])) for j in range(3)] for i in range(3)]
check(T3[1][0] == 0 and T3[2][0] == 0 and T3[2][1] == 0 and all(T3[i][i] != 0 for i in range(3)))
# certificate
leaves = {}
lines = open(sys.argv[2]).read().split('\n'); i = 0
def parse_cand(line):
    t = line.split(); check(t[0] == 'C' and t[1] == 'th')
    th = [hx(x) for x in t[2:7]]; check(t[7] == 'd0', 'format'); d0 = [hx(x) for x in t[8:11]]; dz0 = hx(t[11]); check(t[12] == 'nh', 'format'); nh = int(t[13])
    rest = t[14:]; mu0, M = [], []; check(len(rest) == 6 * nh, 'candidate length')
    for h in range(nh):
        check(rest[6 * h] == '|', 'format'); vals = [hx(x) for x in rest[6 * h + 1:6 * h + 6]]; mu0.append(vals[0]); M.append(vals[1:5])
    return th, d0, dz0, mu0, M
while i < len(lines):
    ln = lines[i].split()
    if not ln: i += 1; continue
    check(ln[0] == 'L')
    pa, pb, ax = int(ln[1]), int(ln[2]), int(ln[3]); v0 = [hx(x) for x in ln[4:8]]; sig = hx(ln[8])
    cp = parse_cand(lines[i + 1]); cm = parse_cand(lines[i + 2]); i += 3
    check(v0[ax] in (1, -1), 'face coordinate'); sg = 1 if v0[ax] == 1 else -1
    leaves.setdefault((pa, pb, ax, sg), []).append((v0, sig, cp, cm))
def G(p, v, cand, d, dz):
    th, d0, dz0, mu0, M = cand; hs = PC[p]; check(len(mu0) == len(hs))
    dl = [d[0] - d0[0], d[1] - d0[1], d[2] - d0[2], dz - dz0]
    mu = []
    for h in range(len(hs)):
        m = mu0[h] + sum(M[h][t] * dl[t] for t in range(4))
        if m < 0: return None
        mu.append(m)
    if any(x < 0 for x in th): return None
    Th = sum(th)
    if not Th > 0: return None
    D = [d[j] + sum(mu[h] * hs[h][0][j] for h in range(len(hs))) for j in range(3)]
    zeta = dz + sum(mu[h] * hs[h][1][v] for h in range(len(hs)))
    w = [D[j] - 2 * th[j + 2] for j in range(3)]
    Ev, eps = E[v], EPS[v]
    wEw = sum(w[j] * Ev[j][k] * w[k] for j in range(3) for k in range(3)); we = sum(w[j] * eps[j] for j in range(3)); De = sum(D[j] * eps[j] for j in range(3))
    num = wEw - 2 * th[0] * we + th[0] * th[0] * F[v] + zeta * zeta
    cst = th[1] + sum(th[j + 2] * (1 - eps[j]) for j in range(3)) + sum(mu[h] * hs[h][2][v] for h in range(len(hs)))
    return num / (4 * Th) + De / 2 + cst
def qsqrt_up(x):
    """rational n >= sqrt(x) (x >= 0 rational)"""
    f = math.sqrt(float(x)) * (1 + 1e-12) + 1e-300; n = Q(Fr(f))
    while n * n < x: n = n * Q(Fr(1000001, 1000000))
    return n
nleaf = 0; worst = None
for (pa, pb) in pairs:
    faces = [(ax, sg) for ax in range(4) for sg in ((1,) if pa == pb else (-1, 1))]
    for (ax, sg) in faces:
        L = leaves.get((pa, pb, ax, sg), [])
        # tree completeness: every one of the 8 root patches is tiled by dyadic sub-cubes
        fr = [t for t in range(4) if t != ax]
        S = {(tuple(v0[t] for t in fr), sig) for (v0, sig, _, _) in L}
        def covered(c, s):
            if (c, s) in S: return True
            if s <= Q(Fr(1, 2 ** 20)): return False
            h = s / 2
            return all(covered(tuple(c[b] + (h if (k >> b) & 1 else -h) for b in range(3)), h) for k in range(8))
        roots = [(tuple(Q(Fr(1, 2)) if (a >> b) & 1 else Q(Fr(-1, 2)) for b in range(3)), Q(Fr(1, 2))) for a in range(8)]
        check(all(covered(c, s) for c, s in roots), 'face (%d,%d) pair (%d,%d) not covered' % (ax, sg, pa, pb))
        for (v0, sig, cp, cm) in L:
            nleaf += 1
            d0v = [sum(T3[j][k] * v0[k] for k in range(3)) for j in range(3)]; dz0 = v0[3]
            corners = []
            for c in range(8):
                vc = list(v0)
                for b in range(3): vc[fr[b]] += sig if (c >> b) & 1 else -sig
                corners.append(([sum(T3[j][k] * vc[k] for k in range(3)) for j in range(3)], vc[3]))
            for v in range(NV):
                Ev = E[v]; n2 = sum(d0v[j] * Ev[j][k] * d0v[k] for j in range(3) for k in range(3)) + dz0 * dz0; nv = qsqrt_up(n2)
                for (dc, dzc) in corners:
                    gp = G(pa, v, cp, dc, dzc); gm = G(pb, v, cm, [-x for x in dc], -dzc)
                    check(gp is not None and gm is not None, 'invalid multipliers at leaf %s' % [float(x) for x in v0])
                    ip = sum(d0v[j] * Ev[j][k] * dc[k] for j in range(3) for k in range(3)) + dz0 * dzc
                    check(ip >= 0)
                    val = gp + gm - ip / nv
                    check(val < 0, 'bound fails at leaf %s vertex %d: %g' % ([float(x) for x in v0], v, float(val)))
                    if worst is None or val > worst: worst = val
print('EXACT CHECK OK: pairs', len(pairs), 'leaves', nleaf, 'worst', float(worst))
