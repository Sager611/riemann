# One parameter box from its seed: six numbers per polynomial term -> triangulation -> data at the 16 corners -> both checkers.
import hashlib, math, os, struct, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); BIN = os.environ.get('B4_BIN', os.path.join(HERE, 'work')); T = '0.9997'; LIM = '2.99820027'; NT = 155  # terms: degree 6 and 5 monomials in x1, x2, x3, h and 5 cap terms per contact
MON = [(a, b, c, d - a - b - c) for d in (6, 5) for a in range(d, -1, -1) for b in range(d - a, -1, -1) for c in range(d - a - b, -1, -1)]
ODD = [m[3] & 1 for m in MON] + [0, 0, 0, 0, 1] * 3

def build() -> None:
    f = ['clang++', '-O3', '-march=native', '-ffast-math', '-std=c++17', '-w']; os.makedirs(BIN, exist_ok=True)
    for src, out, opt in (('gen/mesh.cpp', 'gmesh', f), ('gen/box.cpp', 'gbox', f), ('check1.cpp', 'check1', ['clang++', '-O3', '-std=c++17', '-ffp-contract=off', '-Wall', '-Wextra', '-Wuninitialized', '-Werror'])): subprocess.run(opt + ['-o', os.path.join(BIN, out), os.path.join(HERE, src)], check=True)
    subprocess.run(['rustc', '-O', '-C', 'overflow-checks=yes', '-o', os.path.join(BIN, 'check2'), os.path.join(HERE, 'check2.rs')], check=True)

def centre(b):
    r = (b[0] + b[1]) / 2; be, p, q = [math.radians((b[2*j] + b[2*j+1]) / 2) for j in (1, 2, 3)]
    return 3 * r, [z for f in (0, p, q) for z in (math.cos(be) * math.cos(f), math.cos(be) * math.sin(f), -math.sin(be))] + [0, 0, 1]

def run(b: list[str], n: int, seed: tuple[float, ...], tag: str, keep: bool=False, generate_only: bool=False) -> str | dict[str, str | float | bool]:  # b: eight decimal strings, seed: 4 * 155 floats (colours 0, 1, 2, 3)
    x = [float(z) for z in b]; rho, v = centre(x); t = os.path.join(tempfile.gettempdir(), 'b4_%s' % tag); E = [list(seed[NT*k:NT*(k+1)]) for k in range(4)]; E.append([-z if o else z for z, o in zip(E[3], ODD)])
    for suffix in ('.bin', '.cx'):
        if os.path.exists(t + suffix): os.remove(t + suffix)
    with open(t + '.c', 'w') as f: f.write('%.9f 6 %d\n' % (rho, NT)); f.write('\n'.join('%.9g' % z for e in E for z in e) + '\n')
    r = dict(T=9.0); m = subprocess.run([BIN + '/gmesh', '%.12g' % rho, str(n), t + '.c', t + '.cx'] + ['%.12f' % z for z in v], capture_output=True, text=True, check=True).stdout
    if 'T=' in m:
        r['centre'] = float(m.split('T=')[1].split()[0]); o = subprocess.run([BIN + '/gbox'] + list(b) + [T, t + '.cx', t + '.bin'], capture_output=True, text=True, check=True).stdout
        if 'box T=' in o: r['T'] = float(o.split('box T=')[1].split()[0])
        if r['T'] <= float(T) and os.path.exists(t + '.bin'):
            if generate_only: return t + '.bin'
            r['c1'] = subprocess.run([BIN + '/check1', t + '.bin', T], capture_output=True, text=True, check=True).stdout.strip(); r['c2'] = subprocess.run([BIN + '/check2', t + '.bin', LIM], capture_output=True, text=True, check=True).stdout.strip()
            r['sha'] = hashlib.sha256(open(t + '.bin', 'rb').read()).hexdigest()
    for s in ('.c', '.cx') + (() if keep else ('.bin',)):
        if os.path.exists(t + s): os.remove(t + s)
    r['ok'] = r.get('c1', '').startswith('ACCEPTED') and r.get('c2', '').startswith('ACCEPTED'); return r
