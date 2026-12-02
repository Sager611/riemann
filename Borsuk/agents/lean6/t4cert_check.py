"""Exact re-check of a T4 certificate written by t4cert.c (agent lean6). Semantics = the Lean checker (T4_LEAN_PLAN.md):
exact rationals (gmpy2.mpq), vertex bound r_v (3/8 at the regular vertex, (3+D)/(4(2+D)) at the short-edge vertices),
tangent c_v = delta0/n_v with n_v = sqrtUp(N_v(delta0)^2), corner checks (convexity in the patch).
Usage: uv run --no-project --with gmpy2 python Borsuk/agents/lean6/t4cert_check.py CERT [P]"""
import sys
import gmpy2
from gmpy2 import mpq, mpz

Q = mpq
P = int(sys.argv[2]) if len(sys.argv) > 2 else 64
PR = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def fx(h: str) -> mpq:
    return Q(*float.fromhex(h).as_integer_ratio())


def sqrt_up(N: mpq) -> mpq:
    """Rational n with n > sqrt(N), N >= 0: (isqrt(ceil(N 4^P)) + 1) / 2^P."""
    m = (N * Q(4) ** P)
    mc = mpz(gmpy2.ceil(m)) if m.denominator != 1 else mpz(m.numerator)
    return Q(gmpy2.isqrt(mc) + 1, mpz(2) ** P)


def main() -> None:
    toks = open(sys.argv[1]).read().split()
    pos = 0

    def nxt() -> str:
        nonlocal pos
        t = toks[pos]
        pos += 1
        return t
    assert nxt() == 'T4CERT' and nxt() == 'GK'
    GK = int(nxt()); assert nxt() == 'R0'; R0 = fx(nxt()); assert nxt() == 'DMAX'; D = fx(nxt())
    assert nxt() == 'C'; C = fx(nxt()); assert nxt() == 'ZT'; ZT = fx(nxt()); assert nxt() == 'T3'
    T3 = [[fx(nxt()) for _ in range(3)] for _ in range(3)]
    assert D == Q(1653, 16384) and C == Q(-7, 32) and ZT == Q(1, 2), (D, C, ZT)
    # Lemma S4 condition: 3 - 8 r0 <= D (4 r0 - 1) at r0 = 369/1000 (exact)
    r0 = Q(369, 1000)
    assert 3 - 8 * r0 <= D * (4 * r0 - 1)
    scale = Q(1, 2 ** GK)
    Ev, rv = [], []
    for v in range(7):
        q = [[Q(0) if a == b else Q(1) for b in range(4)] for a in range(4)]
        if v > 0:
            a, b = PR[v - 1]
            q[a][b] = q[b][a] = 1 - D
        E = [[q[0][j + 1] if j == k else (q[0][j + 1] + q[0][k + 1] - q[j + 1][k + 1]) / 2 for k in range(3)] for j in range(3)]
        Ev.append(E)
        rv.append(Q(3, 8) if v == 0 else (3 + D) / (4 * (2 + D)))
        # sanity (not used by the check): F_v = eps' E^-1 eps equals 4 r_v at the vertices
        import fractions
        Ef = [[fractions.Fraction(int(x.numerator), int(x.denominator)) for x in row] for row in E]
        det = (Ef[0][0] * (Ef[1][1] * Ef[2][2] - Ef[1][2] * Ef[2][1]) - Ef[0][1] * (Ef[1][0] * Ef[2][2] - Ef[1][2] * Ef[2][0])
               + Ef[0][2] * (Ef[1][0] * Ef[2][1] - Ef[1][1] * Ef[2][0]))
        adj = [[(Ef[(k + 1) % 3][(j + 1) % 3] * Ef[(k + 2) % 3][(j + 2) % 3] - Ef[(k + 1) % 3][(j + 2) % 3] * Ef[(k + 2) % 3][(j + 1) % 3]) for k in range(3)] for j in range(3)]
        eps = [Ef[j][j] for j in range(3)]
        F = sum(eps[j] * adj[j][k] * eps[k] for j in range(3) for k in range(3)) / det
        rvf = fractions.Fraction(int(rv[-1].numerator), int(rv[-1].denominator))
        assert F == 4 * rvf, (v, F, 4 * rvf)

    def qf3(E, x, y):
        return sum(x[j] * E[j][l] * y[l] for j in range(3) for l in range(3))

    def T(u):
        return [sum(T3[j][k] * u[k] for k in range(3)) for j in range(3)], u[3]

    def rule(c, d, dz):
        th = c['th']
        nu = [(c['k'][j] - d[j]) if c['f'][j] else c['k'][j] for j in range(3)]
        mt = (c['kt'] + dz) if c['ft'] else c['kt']
        mb = (c['kb'] - dz) if c['fb'] else c['kb']
        return th, nu, mt, mb

    def valid(th, nu, mt, mb, d, dz):
        if min(th) < 0 or min(nu) < 0 or mt < 0 or mb < 0:
            return False
        Th = sum(th)
        if Th > 0:
            return True
        w = [d[j] + nu[j] - 2 * th[j + 2] for j in range(3)]
        return all(x == 0 for x in w) and dz - mt + mb == 0

    def Gb(v, d, dz, th, nu, mt, mb, zt, zb):
        E, r = Ev[v], rv[v]
        w = [d[j] + nu[j] - 2 * th[j + 2] for j in range(3)]
        Th = sum(th); Tp = th[1] + th[2] + th[3] + th[4]; z = dz - mt + mb
        quad = (qf3(E, w, w) + 2 * Tp * sum(w[j] * E[j][j] for j in range(3)) + 4 * Tp * Tp * r + z * z)
        lead = quad / (4 * Th) if Th != 0 else Q(0)
        return lead + th[0] * r + Tp * (1 - r) + mt * zt - mb * zb

    def cand():
        th = [Q(int(nxt())) * scale for _ in range(5)]
        f, k = [], []
        for _ in range(3):
            f.append(int(nxt())); k.append(Q(int(nxt())) * scale)
        ft = int(nxt()); kt = Q(int(nxt())) * scale; fb = int(nxt()); kb = Q(int(nxt())) * scale
        return {'th': th, 'f': f, 'k': k, 'ft': ft, 'kt': kt, 'fb': fb, 'kb': kb}

    stats = {'leaves': 0, 'nodes': 0, 'worst': None}

    def leaf(cell, ax, u0, sig):
        cp, cm = cand(), cand()
        zt, zb = (ZT, C) if cell == 0 else (C, Q(0))
        if cell == 1:
            for c in (cp, cm):
                assert not any(c['f']) and all(x == 0 for x in c['k']) and not c['fb'] and c['kb'] == 0, 'CAP rule'
        fr = [i for i in range(4) if i != ax]
        d0, dz0 = T(u0)
        nv = [sqrt_up(qf3(Ev[v], d0, d0) + dz0 * dz0) for v in range(7)]
        worst = None
        for cidx in range(8):
            u = list(u0)
            for b in range(3):
                u[fr[b]] += sig if (cidx >> b) & 1 else -sig
            d, dz = T(u)
            md, mdz = [-x for x in d], -dz
            Xp, Xm = rule(cp, d, dz), rule(cm, md, mdz)
            assert valid(*Xp, d, dz) and valid(*Xm, md, mdz), ('invalid', cell, ax, u0, sig)
            for v in range(7):
                val = Gb(v, d, dz, *Xp, zt, zb) + Gb(v, md, mdz, *Xm, zt, zb) - (qf3(Ev[v], d0, d) + dz0 * dz) / nv[v]
                assert val < 0, ('bound', cell, ax, u0, sig, v, float(val))
                if worst is None or val > worst:
                    worst = val
        stats['leaves'] += 1
        if stats['worst'] is None or worst > stats['worst']:
            stats['worst'] = worst

    def tree(cell, ax, u0, sig):
        t = nxt()
        if t == 'L':
            leaf(cell, ax, u0, sig)
        elif t == 'N':
            stats['nodes'] += 1
            fr = [i for i in range(4) if i != ax]
            for c in range(8):
                u = list(u0)
                for b in range(3):
                    u[fr[b]] += sig / 2 if (c >> b) & 1 else -sig / 2
                tree(cell, ax, u, sig / 2)
        else:
            raise AssertionError('token ' + t)

    faces = []
    for cell in range(2):
        for ax in range(4):
            for sg in (-1, 1):
                assert nxt() == 'FACE' and int(nxt()) == cell and int(nxt()) == ax and int(nxt()) == sg
                u0 = [Q(0)] * 4
                u0[ax] = Q(sg)
                l0 = stats['leaves']
                tree(cell, ax, u0, Q(1))
                faces.append((cell, ax, sg, stats['leaves'] - l0))
                print('face', cell, ax, sg, 'leaves', stats['leaves'] - l0, flush=True)
    assert nxt() == 'END' and nxt() == 'OK' and pos == len(toks)
    print('EXACT CHECK OK: leaves', stats['leaves'], 'nodes', stats['nodes'], 'worst', float(stats['worst']))


if __name__ == '__main__':
    main()
