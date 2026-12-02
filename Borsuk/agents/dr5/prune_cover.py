"""prune_cover: drop the PSD/eta cuts that no certificate references and renumber the cut rows (agent dr5).  Same file format
(DR5COVER 1); the pruned file must pass ref_check.py again.  The state (bounds) is replayed only to find the block ends.
Usage: prune_cover.py DR5Q.txt IN.txt OUT.txt"""
import sys, math
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/dr5')
from ref_check import Toks, read_q, PR
Q = read_q(sys.argv[1]); T = Toks(sys.argv[2]); out = open(sys.argv[3], 'w')
def W(s): out.write(s + '\n')
T.w('DR5COVER'); T.w('1'); T.w('SLICE'); j = T.n(); hdr = []
def rat(name): T.w(name); a, b = T.n(), T.n(); hdr.append('%s %d %d' % (name, a, b)); return Fr(a, b)
LMIN = rat('LMIN'); LMAX = rat('LMAX'); RLO = rat('RLO'); RHI = rat('RHI'); H2 = rat('H2'); SMAX = rat('SMAX')
T.w('GRID'); GR = T.n(); T.w('MS'); MS = T.n()
W('DR5COVER 1'); W('SLICE %d' % j); W(' '.join(hdr) + ' GRID %d MS %d' % (GR, MS))
S = Q['SL'][j]; T0, T1 = S['T0'], S['T1']; NCUT0 = 85
stats = {'cuts_in': 0, 'cuts_out': 0}
def read_list(tag):
    T.w(tag); n = T.n(); return [(T.n(), T.n()) for _ in range(n)]
def fmt(tag, lst, remap=None):
    if remap: lst = [(remap.get(i, i), u) for i, u in lst]
    return '%s %d %s' % (tag, len(lst), ' '.join('%d %d' % t for t in lst))
def lam_box(ks):
    lo = [max(Fr(k, GR), LMIN) for k in ks]; hi = [min(Fr(k + 1, GR), LMAX) for k in ks]
    if any(lo[a] > hi[a] for a in range(4)): return None
    lo4 = max(1 - sum(hi), lo[3], LMIN); hi4 = min(1 - sum(lo), LMAX)
    if lo4 > hi4: return None
    return lo + [lo4], hi + [hi4]
def block(blo, bhi):
    lb = [Fr(0)] * 10 + [RLO] + list(blo); ub = [SMAX] * 10 + [RHI] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
    for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
    if any(lb[k] > ub[k] for k in range(16)): T.w('T'); return ['T']
    tok = T.w()
    if tok == 'S':
        lines = ['S']
        for mask in range(16):
            lo = list(blo); hi = list(bhi)
            for a in range(4):
                mid = (blo[a] + bhi[a]) / 2
                if mask >> a & 1: lo[a] = mid
                else: hi[a] = mid
            skip = any(lo[a] > hi[a + 1] for a in range(3))
            if not skip:
                lo4 = max(1 - sum(hi[:4]), lo[3], LMIN, blo[4]); hi4 = min(1 - sum(lo[:4]), LMAX, bhi[4]); skip = lo4 > hi4
            if skip: T.w('X'); lines.append('X'); continue
            lo[4], hi[4] = lo4, hi4; lines += block(lo, hi)
        return lines
    items = []; ncut = 0; first = tok
    while True:
        tok = first if first is not None else T.w(); first = None
        if tok == 'C':
            kind = T.w(); data = [T.w() for _ in range(5)]; items.append(('C', ncut, 'C %s %s' % (kind, ' '.join(data)))); ncut += 1
        elif tok == 'V':
            k = T.n(); g = T.n(); val = T.n(); U = read_list('U'); E = read_list('E'); items.append(('V', (k, g, val), U, E))
            v = Fr(val, 2**30)
            if g == 1: ub[k] = min(ub[k], v)
            else: lb[k] = max(lb[k], v)
            if lb[k] > ub[k]: break
        elif tok in ('F', 'Q'):
            U = read_list('U'); E = read_list('E'); items.append((tok, None, U, E))
            if tok == 'Q': break
        elif tok == 'Z':
            U = read_list('U'); E = read_list('E'); N = read_list('N'); items.append(('Z', None, U, E, N)); break
        else: raise AssertionError(('bad token', tok))
    used = sorted({i - NCUT0 for it in items if it[0] != 'C' for i, u in it[2] if i >= NCUT0})
    remap = {NCUT0 + c: NCUT0 + n for n, c in enumerate(used)}; keep = set(used)
    stats['cuts_in'] += ncut; stats['cuts_out'] += len(used); lines = []
    for it in items:
        if it[0] == 'C':
            if it[1] in keep: lines.append(it[2])
        elif it[0] == 'V': k, g, val = it[1]; lines.append('V %d %d %d %s %s' % (k, g, val, fmt('U', it[2], remap), fmt('E', it[3])))
        elif it[0] in ('F', 'Q'): lines.append('%s %s %s' % (it[0], fmt('U', it[2], remap), fmt('E', it[3])))
        else: lines.append('Z %s %s %s' % (fmt('U', it[2], remap), fmt('E', it[3]), fmt('N', it[4])))
    return lines
g0 = math.floor(LMIN * GR); g1 = math.ceil(LMAX * GR)
for k0 in range(g0, g1 + 1):
    for k1 in range(k0, g1 + 1):
        for k2 in range(k1, g1 + 1):
            for k3 in range(k2, g1 + 1):
                bx = lam_box((k0, k1, k2, k3))
                if bx is None: continue
                T.w('B'); ks = [T.n() for _ in range(4)]; assert ks == [k0, k1, k2, k3]
                W('B %d %d %d %d' % tuple(ks))
                for l in block(*bx): W(l)
T.w('END'); assert T.at_end(); W('END'); out.close()
print('PRUNED', sys.argv[2], '->', sys.argv[3], stats)
