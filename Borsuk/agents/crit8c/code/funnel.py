#!/usr/bin/env python3
"""Nomination funnel (agent crit8c): Cayley graphs Cay(Gamma, S) on NON-cyclic groups, exact combinatorial filters.
u ~ v iff u^-1 v in S.  Filters (vertex-transitive, so checks at the identity suffice):
  deg >= 9; alpha == A (no independent (A+1)-set, some independent A-set); omega <= OMAX; twin-free (no closed/open twins).
Usage: funnel.py GROUP A OMAX OUT.jsonl     GROUP in z2z2z7, dic7, d14, f39, d19
Output: one json line per surviving S (element indices), plus group tables in OUT.group.json."""
import sys, json, itertools, time

def cyc_prod(mods):
    els = list(itertools.product(*[range(m) for m in mods]))
    idx = {e: i for i, e in enumerate(els)}
    mul = [[idx[tuple((a + b) % m for a, b, m in zip(x, y, mods))] for y in els] for x in els]
    return els, mul

def dihedral(n):  # order 2n: (k, f) = r^k s^f ; s r s = r^-1
    els = [(k, f) for f in range(2) for k in range(n)]
    idx = {e: i for i, e in enumerate(els)}
    def m(x, y):
        k1, f1 = x; k2, f2 = y
        return ((k1 + (-k2 if f1 else k2)) % n, (f1 + f2) % 2)
    return els, [[idx[m(x, y)] for y in els] for x in els]

def dicyclic(n):  # order 4n: a^k x^f, a^{2n}=1, x^2=a^n, x a x^-1 = a^-1
    els = [(k, f) for f in range(2) for k in range(2 * n)]
    idx = {e: i for i, e in enumerate(els)}
    def m(x, y):
        k1, f1 = x; k2, f2 = y
        if f1 == 0: return ((k1 + k2) % (2 * n), f2)
        # x a^k2 = a^-k2 x
        k = (k1 - k2) % (2 * n)
        if f2 == 0: return (k, 1)
        return ((k + n) % (2 * n), 0)   # a^k x x = a^{k+n}
    return els, [[idx[m(x, y)] for y in els] for x in els]

def frob(p, q, r):  # Z_p x| Z_q, b a b^-1 = a^r, r of order q mod p; element a^i b^j
    els = [(i, j) for j in range(q) for i in range(p)]
    idx = {e: i for i, e in enumerate(els)}
    def m(x, y):
        i1, j1 = x; i2, j2 = y
        return ((i1 + pow(r, j1, p) * i2) % p, (j1 + j2) % q)
    return els, [[idx[m(x, y)] for y in els] for x in els]

def group(name):
    if name == 'z2z2z7': return cyc_prod((2, 2, 7))
    if name == 'dic7': return dicyclic(7)
    if name == 'd14': return dihedral(14)
    if name == 'f39': return frob(13, 3, 3)
    if name == 'd19': return dihedral(19)
    if name == 'z2z2z10': return cyc_prod((2, 2, 10))
    if name == 'f55': return frob(11, 5, 3)
    if name == 'f57': return frob(19, 3, 7)
    if name == 'd23': return dihedral(23)
    if name == 'd20': return dihedral(20)
    if name == 'dic10': return dicyclic(10)
    raise SystemExit('unknown group ' + name)

def main():
    gname, A, OMAX, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    els, mul = group(gname); n = len(els)
    e = next(i for i in range(n) if all(mul[i][j] == j for j in range(n)))
    inv = [next(j for j in range(n) if mul[i][j] == e) for i in range(n)]
    # associativity sanity
    for a in range(0, n, 3):
        for b in range(0, n, 5):
            for c in range(0, n, 7):
                assert mul[mul[a][b]][c] == mul[a][mul[b][c]]
    CONJ = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else []   # conjugating elements (S invariant)
    def orbit(g):
        orb = {g}; frontier = [g]
        while frontier:
            x = frontier.pop()
            for c in CONJ:
                y = mul[mul[c][x]][inv[c]]
                for z in (y, inv[x]):
                    if z not in orb: orb.add(z); frontier.append(z)
            if inv[x] not in orb: orb.add(inv[x]); frontier.append(inv[x])
        return orb
    atoms = []; seen = set()
    for g in range(n):
        if g == e or g in seen: continue
        o = orbit(g); atoms.append(sorted(o)); seen |= o
    full = (1 << n) - 1
    t0 = time.time(); cnt = 0; keep = 0
    fo = open(out, 'w')
    for mask in range(1, 1 << len(atoms)):
        S = [g for k, at in enumerate(atoms) if mask >> k & 1 for g in at]
        if len(S) < 9: continue
        cnt += 1
        Sb = 0
        for g in S: Sb |= 1 << g
        # neighbourhood bitsets N(u) = u S
        N = [0] * n
        for u in range(n):
            b = 0
            for s in S: b |= 1 << mul[u][s]
            N[u] = b
        nonN = [full & ~N[u] & ~(1 << u) for u in range(n)]
        # alpha <= A : no independent (A+1)-set containing e
        def indep_ext(cand, k):  # exists independent k-set inside cand (bitset)?
            if k == 0: return True
            while cand:
                v = (cand & -cand).bit_length() - 1
                cand &= cand - 1
                if indep_ext(cand & nonN[v], k - 1): return True
            return False
        if indep_ext(nonN[e], A): continue          # independent (A+1)-set with e
        if not indep_ext(nonN[e], A - 1): continue   # need alpha >= A
        # omega <= OMAX : no clique of size OMAX+1 containing e
        def clique_ext(cand, k):
            if k == 0: return True
            if bin(cand).count('1') < k: return False
            while cand:
                v = (cand & -cand).bit_length() - 1
                cand &= cand - 1
                if clique_ext(cand & N[v], k - 1): return True
            return False
        if clique_ext(N[e], OMAX): continue
        # twins with e
        tw = False
        for g in range(n):
            if g == e: continue
            if N[g] == N[e] or (N[g] | (1 << g)) == (N[e] | (1 << e)): tw = True; break
        if tw: continue
        keep += 1
        fo.write(json.dumps({'group': gname, 'S': sorted(S), 'deg': len(S)}) + '\n')
    fo.close()
    json.dump({'els': els, 'mul': mul, 'e': e, 'inv': inv}, open(out + '.group.json', 'w'))
    print(json.dumps({'group': gname, 'n': n, 'atoms': len(atoms), 'tested': cnt, 'kept': keep, 'sec': round(time.time() - t0, 1)}))

if __name__ == '__main__':
    main()
