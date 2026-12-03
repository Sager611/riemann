"""lean_cert.py (agent t4dep): convert a t4pd cone input + certificate (T4PD_CERT, Lean-semantics build of t4pd.c) into the
token format read by the Lean checker T4PChk (T4P1).  Usage: lean_cert.py CONE.in CONE.cert OUT.txt
Format (whitespace-separated integers):
  T4P1
  lam_1..lam_6            outer cone vertices v_i = lam_i * 1_{U_i}, U_i = {chain_0..chain_{i-1}}   (units 2^-60)
  rv_0..rv_6              radius bounds r_v >= F_v/4                                              (units 2^-60)
  t00 t01 t02 t11 t12 t22 direction map T (upper triangular)                                     (units 2^-60)
  5 x (c0 c1 c2 beta b)   sites                                                                     (units 2^-60)
  20 trees (piece k = 0..4 outer, face axis f = 0..3 inner, face u_f = +1), preorder:
    N ax                  split of the box along free axis ax (0..2), left = lower half
    L <34> <34>           leaf: candidate for +delta, candidate for -delta (units 2^-40):
                          th_0..th_4, mu0_0..mu0_4, M[h][t] (h = 0..4, t = 0..3), dref_0..dref_3
                          (mu_h(delta) = mu0_h + sum_t M[h][t] (delta_t - dref_t); h = 0 frame z <= 1/2, h = j+1 bisector
                           against site k.succAbove j)
The chain is NOT stored: the Lean theorem for cone c states it (the checker builds the vertices from it); it is printed here."""
import sys
from fractions import Fraction as Fr


def hx(t):
    return Fr(float.fromhex(t)) if t.startswith(('0x', '-0x')) else Fr(t)


def iu(x, bits):
    y = x * 2 ** bits
    assert y.denominator == 1, ('not on the 2^-%d grid' % bits, x)
    return str(y.numerator)


def main():
    toks = open(sys.argv[1]).read().split()
    pos = [0]

    def nxt():
        pos[0] += 1
        return toks[pos[0] - 1]
    ZT = hx(nxt()); nxt(); nxt(); nxt()
    assert ZT == Fr(1, 2)
    NV = int(nxt()); assert NV == 7
    SV = [[hx(nxt()) for _ in range(6)] for _ in range(NV)]
    mode = nxt(); K = int(nxt()); assert mode == 'sites' and K == 5
    sites = []
    for k in range(K):
        c = [hx(nxt()) for _ in range(3)]; be = hx(nxt()); b = hx(nxt()); col = int(nxt())
        assert col == k
        sites.append(c + [be, b])
    assert int(nxt()) == -1
    # chain and lambdas
    assert all(x == 0 for x in SV[0])
    prev = set(); chain = []; lam = []
    for i in range(1, 7):
        sup = {e for e in range(6) if SV[i][e] != 0}
        vals = {SV[i][e] for e in sup}
        assert len(vals) == 1 and len(sup) == i and prev < sup
        (e,) = sup - prev; chain.append(e); lam.append(vals.pop()); prev = sup
    lines = open(sys.argv[2]).read().split('\n')
    i = 0; RV = {}; TL = None
    while lines[i].startswith(('V ', 'T ')):
        t = lines[i].split()
        if t[0] == 'V':
            RV[int(t[1])] = hx(t[2])
        else:
            TL = [hx(x) for x in t[1:7]]
        i += 1
    leaves = {}
    while i < len(lines):
        if not lines[i].strip():
            i += 1; continue
        t = lines[i].split(); assert t[0] == 'L'
        pa, pb, ax = int(t[1]), int(t[2]), int(t[3]); v0 = [hx(x) for x in t[4:8]]; sig = hx(t[8])
        assert pa == pb and v0[ax] == 1
        cands = []
        for s in (1, 2):
            u = lines[i + s].split(); assert u[0] == 'C' and u[1] == 'th' and u[7] == 'd0' and u[12] == 'nh'
            th = [hx(x) for x in u[2:7]]; dref = [hx(x) for x in u[8:12]]; nh = int(u[13]); assert nh == 5
            rest = u[14:]; mu0 = []; M = []
            for h in range(5):
                assert rest[6 * h] == '|'
                mu0.append(hx(rest[6 * h + 1])); M.append([hx(x) for x in rest[6 * h + 2:6 * h + 6]])
            cands.append(th + mu0 + [x for row in M for x in row] + dref)
        fr = [a for a in range(4) if a != ax]
        leaves.setdefault((pa, ax), []).append(([v0[a] for a in fr], sig, cands))
        i += 3
    out = ['T4P1', ' '.join(iu(x, 60) for x in lam), ' '.join(iu(RV[v], 60) for v in range(7)),
           ' '.join(iu(x, 60) for x in TL), ' '.join(iu(x, 60) for s in sites for x in s)]
    nleaf = 0
    for k in range(5):
        for f in range(4):
            L = leaves[(k, f)]; p = [0]; toks_out = []

            def emit(c, sg):
                if p[0] < len(L) and L[p[0]][0] == c and L[p[0]][1] == sg:
                    toks_out.append('L ' + ' '.join(iu(x, 40) for x in L[p[0]][2][0]) + ' ' +
                                    ' '.join(iu(x, 40) for x in L[p[0]][2][1]))
                    p[0] += 1
                    return
                assert p[0] < len(L) and L[p[0]][1] < sg, ('tree mismatch', k, f, c, sg)
                h = sg / 2

                def ch(a):
                    return [c[b] + (h if (a >> b) & 1 else -h) for b in range(3)]
                toks_out.append('N 2 N 1 N 0'); emit(ch(0), h); emit(ch(1), h)
                toks_out.append('N 0'); emit(ch(2), h); emit(ch(3), h)
                toks_out.append('N 1 N 0'); emit(ch(4), h); emit(ch(5), h)
                toks_out.append('N 0'); emit(ch(6), h); emit(ch(7), h)
            emit([Fr(0)] * 3, Fr(1))
            assert p[0] == len(L), ('extra leaves', k, f)
            nleaf += len(L)
            out.append('\n'.join(toks_out))
    open(sys.argv[3], 'w').write('\n'.join(out) + '\n')
    print('chain', chain, 'leaves', nleaf)


if __name__ == '__main__':
    main()
