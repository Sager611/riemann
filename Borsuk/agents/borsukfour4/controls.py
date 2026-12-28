# Mutation tests: both checkers must accept the data of one box and reject every damaged copy; the coverage and design checks must fail when weakened.
# usage: python controls.py [index of the box in boxes.txt]
import os, struct, subprocess, sys, tempfile
import boxlib
from collect import BIN, CACHE, WORK, pinned, verified
from pack import archive
from pathlib import Path
boxlib.BIN = str(BIN)
tag = pinned()
TMP = tempfile.gettempdir() + '/'; HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
L = [l.split() for l in open('boxes.txt') if l[0] != '#']; k = int(sys.argv[1]) if len(sys.argv) > 1 else 0; bad = 0
seeds = open('seeds.bin', 'rb').read(); nb = 4 * 4 * boxlib.NT; b, n = L[k][:8], int(L[k][8])
raw = Path(TMP+'b4_ctl.bin')
if (CACHE/f'{k}.b4z').exists():
    archive(raw,CACHE/f'{k}.b4z',inverse=True)
    results=[subprocess.run([BIN / c,raw,t],text=True,capture_output=True,check=True)
             for c,t in (('check1',boxlib.T),('check2',boxlib.LIM))]
    r={'T':float(results[0].stdout.split(' T ')[1].split()[0]),'ok':True}
else:
    r = boxlib.run(b, n, struct.unpack('<%df' % (4 * boxlib.NT), seeds[k*nb:(k+1)*nb]), 'ctl', keep=True)
print('box', k, b, 'n', n, 'T', r['T'], 'both accept' if r['ok'] else 'NOT ACCEPTED'); bad += not r['ok']
D = bytearray(open(TMP + 'b4_ctl.bin', 'rb').read()); NB, NC, NT = struct.unpack('<3i', D[4:16]); N = NB + NC; o_ty = 216; o_h = o_ty + NB; o_cut = o_h + N; o_tet = o_cut + 16 * NC; o_y = o_tet + 20 * NT; o_e = o_y + 16 * 16 * N; U = 1 << 24
y = lambda l, a: list(struct.unpack_from('<4i', D, o_y + 16 * (l * N + a))); tet = lambda t: list(struct.unpack_from('<5i', D, o_tet + 20 * t))
def test(name, f, T=boxlib.T, lim=boxlib.LIM, perturb=False, expect='REJECTED'):
    global bad
    M = bytearray(D); M = f(M) or M; open(TMP + 'b4_mut.bin', 'wb').write(M)
    a = [subprocess.run([boxlib.BIN + '/' + c, TMP + 'b4_mut.bin', x], capture_output=True, text=True, env=dict(os.environ, B4_BAD_CONTACT='1') if perturb else None) for c, x in (('check1', T), ('check2', lim))]
    s = [p.stdout.strip().split('\n')[0][:60] for p in a]; good = all(p.returncode and q.startswith(expect) for p, q in zip(a, s)); bad += not good; print('ok  ' if good else 'BAD ', name, '|', s[0], '|', s[1])
def setp(M, l, a, v): struct.pack_into('<4i', M, o_y + 16 * (l * N + a), *v)
def text(M, i, s): M[24 + 24*i:48 + 24*i] = s.encode().ljust(24, b'\0')
colour = {}
for t in range(NT):
    q = tet(t)
    for a in q[:4]: colour.setdefault(a, set()).add(q[4])
edge = next(a for a in range(NB) if len(colour[a]) >= 3 and y(3, a)[3] > U // 4)   # a corner where three colours meet, away from the mirror
free = next(a for a in range(NB) if D[o_h + a] == 0 and y(0, a)[3] > U // 4)
rim = next(a for a in range(NB) if D[o_h + a] == 1)
sq = r['T'] ** 2 * 3
def bad_unused(M):
    # A new sorted, distinct two-type cut index absent from every tetrahedron.
    used={struct.unpack_from('<4i', M, o_cut+16*i) for i in range(NC)}
    near=[t for i in range(NT) if 0 in (t:=tet(i)[:4])]
    forbidden={a for t in near for a in t}
    j=next(i for i in range(1,NB) if M[o_ty+i]!=M[o_ty] and i not in forbidden
           and (0,i,-1,-1) not in used)
    out=M[:o_cut]+bytes([1])+M[o_cut:o_tet]+struct.pack('<4i',0,j,-1,-1)+M[o_tet:o_y]
    struct.pack_into('<i',out,8,NC+1)
    for layer in range(16):
        out.extend(M[o_y+layer*N*16:o_y+(layer+1)*N*16])
        out.extend(struct.pack('<4i',U,U,U,0))
    out.extend(M[o_e:])
    return out
test('unused cut beyond norm bound',bad_unused,expect='REJECTED: point norm')
test('used point beyond norm bound',lambda M:setp(M,2,edge,[U,U,U,0]),expect='REJECTED: point norm')
test('near-2^31 normal', lambda M: struct.pack_into('<4i', M, o_e, *([2**31 - 1] * 4)))
test('minimum i32 point', lambda M: setp(M, 0, 0, [-(2**31)] * 4))
test('contact outside enclosure', lambda M: None, perturb=True)
test('smaller limit', lambda M: None, '%.6f' % (r['T'] - 1e-4), '%.6f' % (sq - 6e-4))
test('point pushed out by 2 percent', lambda M: setp(M, 3, edge, [int(1.02 * z) for z in y(3, edge)]))
test('point pulled in by 1 percent', lambda M: setp(M, 5, free, [int(0.99 * z) for z in y(5, free)]))
test('point below the mirror', lambda M: setp(M, 0, free, y(0, free)[:3] + [-1000]))
test('mirror point lifted', lambda M: setp(M, 0, rim, y(0, rim)[:3] + [1000]))
def recolour(M):
    t = next(t for t in range(NT) if tet(t)[4] == 0 and all(colour[a] == {0} for a in tet(t)[:4])); struct.pack_into('<i', M, o_tet + 20 * t + 16, 3)
test('inner tetrahedron recoloured', recolour)
def drop(M):
    t = NT // 2; q = M[:o_tet + 20 * t] + M[o_tet + 20 * t + 20:]; struct.pack_into('<i', q, 12, NT - 1); return q
test('tetrahedron removed', drop)
def flip(M):
    q = tet(NT // 3); struct.pack_into('<2i', M, o_tet + 20 * (NT // 3), q[1], q[0])
test('one orientation reversed', flip)
def dup(M):
    q = tet(NT // 3); struct.pack_into('<5i', M, o_tet + 20 * (NT // 3 + 1), *q)
test('tetrahedron listed twice', dup)
def types(M): M[o_ty + free] = (M[o_ty + free] + 1) % 4
test('type of a corner changed', types)
test('normal longer than 1', lambda M: struct.pack_into('<4i', M, o_e, *[int(1.001 * z) for z in struct.unpack_from('<4i', D, o_e)]))
test('normal turned', lambda M: struct.pack_into('<4i', M, o_e, *[z + d for z, d in zip(struct.unpack_from('<4i', D, o_e), (U // 40, -U // 40, U // 40, -U // 40))]))
w = [float(z) for z in b]
test('box moved in r', lambda M: text(M, 1, '%.6f' % (w[1] + 0.001)))
test('box moved in beta', lambda M: text(M, 3, '%.4f' % (w[3] + 0.5)))
test('box moved in phi2', lambda M: text(M, 5, '%.4f' % (w[5] + 0.5)))
test('box moved in phi3', lambda M: text(M, 6, '%.4f' % (w[6] - 0.5)))
test('file cut off', lambda M: M[:-16])
def squash(M):  # all points of one corner of the box on one ray: conditions on directions must fail
    for a in range(0, N): setp(M, 0, a, [U, 0, 0, 0])
test('collapsed corner of the box', squash)
receipt=WORK/"ok"/tag/f"{k}.ok"
if receipt.is_file():
    record=receipt.read_text()
    verified(k,record,tag,raw)
    for name,token in (("bad exit","exit 0"),("changed binary digest","check1 "),("changed raw digest","sha256 "),("changed packed digest","packed ")):
        try: verified(k,record.replace(token,token+"1",1),tag,raw)
        except ValueError: print("ok  ",name)
        else: raise RuntimeError(name)
os.remove(TMP + 'b4_ctl.bin'); os.remove(TMP + 'b4_mut.bin')
# coverage and design
RB, RA = open('RANGE').read().split(); f = TMP + 'b4_boxes.txt'
def cov(name, lines, r1, mode, want):
    global bad
    open(f, 'w').write('\n'.join(' '.join(l[:8]) for l in lines) + '\n'); p = subprocess.run([sys.executable, 'cover_check.py', f, '0.30922', r1, mode], capture_output=True, text=True); good = (p.returncode == 0) == want; bad += not good; print('ok  ' if good else 'BAD ', name, '|', p.stdout.strip().split('\n')[-1][:110])
cov('coverage, four contacts', L, RB, '4', True); cov('coverage, five contacts', L, RA, '5', True)
big = max(range(len(L)), key=lambda i: (float(L[i][7]) - float(L[i][6])) * (float(L[i][5]) - float(L[i][4])) if float(L[i][0]) < 0.31 and float(L[i][2]) < 12 else 0)
cov('largest box removed', L[:big] + L[big+1:], RB, '4', False); cov('upper end + 0.0005, four contacts', L, '%.6f' % (float(RB) + 0.0005), '4', False); cov('upper end + 0.0005, five contacts', L, '%.6f' % (float(RA) + 0.0005), '5', False)
os.remove(f)
s = open('design_check.py').read(); open(TMP + 'b4_d.py', 'w').write(s.replace('F(26, 100)', 'F(25, 100)')); p = subprocess.run([sys.executable, TMP + 'b4_d.py'], capture_output=True, text=True); good = p.returncode != 0; bad += not good; print('ok  ' if good else 'BAD ', 'Lemma 2 (c) with 0.25 instead of 0.26 |', p.stdout.strip()[:80]); os.remove(TMP + 'b4_d.py')
print('ALL CONTROLS OK' if not bad else '%d CONTROLS WRONG' % bad); sys.exit(bad > 0)
