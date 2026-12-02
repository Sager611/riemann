"""Assemble and summarise the D'' certificates (agent dr5): concatenate cover parts per slice (DR5COVER_<j>.txt), list tree OK lines,
write CERT_SUMMARY.md.  Usage: cert_final.py [--check-covers]  (runs ref_check.py on the assembled covers when asked)"""
import glob, os, re, sys, subprocess
D = 'Borsuk/agents/dr5'; C = D + '/aws/cert'
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
rows = []; allok = True; tot_leaves = 0; tot_bytes = 0; worst = None; cov_ok = {}
for j, sl in enumerate(SL):
    parts = sorted(glob.glob('%s/DR5COVER_%d.part*.txt' % (C, j)))
    done = all(os.path.exists(p + '.done') for p in parts) and len(parts) == 5
    if done:
        out = '%s/DR5COVER_%d.txt' % (C, j); raw = out + '.raw'
        if '--check-covers' in sys.argv and not os.path.exists(out + '.ok'):
            with open(raw, 'w') as f:
                for p in parts: f.write(open(p).read())
            r = subprocess.run([sys.executable, D + '/prune_cover.py', D + '/DR5Q.txt', raw, out], capture_output=True, text=True)
            assert r.returncode == 0, r.stderr[-500:]
            os.remove(raw)
        if '--check-covers' in sys.argv and not os.path.exists(out + '.ok'):
            r = subprocess.run([sys.executable, D + '/ref_check.py', D + '/DR5Q.txt', out], capture_output=True, text=True)
            ok = r.returncode == 0 and 'DR5COVER OK' in r.stdout; cov_ok[j] = r.stdout.strip() if ok else 'FAIL ' + (r.stderr.strip().splitlines() or [''])[-1]
            open(out + '.ok' if ok else out + '.bad', 'w').write(r.stdout + r.stderr)
        elif os.path.exists(out + '.ok'): cov_ok[j] = open(out + '.ok').read().strip()
    cells = []
    for c in range(5):
        okf = '%s/DR5TREE_%d_c%d.ok' % (C, j, c)
        if os.path.exists(okf) and 'DR5TREE OK' in open(okf).read():
            m = re.search(r'leaves (\d+) U (\d+) Z (\d+) .*worst ([-0-9.e]+)', open(okf).read()); cells.append(m.group(1)); tot_leaves += int(m.group(1))
            w = float(m.group(4)); worst = w if worst is None or w > worst else worst
            tot_bytes += os.path.getsize('%s/DR5TREE_%d_c%d.txt' % (C, j, c))
        else: cells.append('-'); allok = False
    cv = cov_ok.get(j, '')
    m = re.search(r"'inside': (\d+), 'empty': (\d+), 'split': (\d+)", cv)
    if not m: allok = False
    rows.append('| %d | [%s, %s] | %s | %s |' % (j, sl.split()[0], sl.split()[1], ' / '.join(cells), ('%s inside, %s empty, %s split' % m.groups()) if m else 'pending'))
txt = '\n'.join(['# CERT_SUMMARY — band A, variant D″ (agent dr5; cert_final.py)', '',
                  'Certificate text files (LEAN_IFACE.md §3–§5) in aws/cert/, each verified by ref_check.py (exact, reads only the files) against DR5Q.txt.', '',
                  '| j | slice s_01 | tree leaves, cells 0–4 (DR5TREE OK) | cover (DR5COVER OK) |', '|---|---|---|---|'] + rows +
                 ['', 'Trees: %d leaves, %.0f MB, worst exact piece bound %s.  **%s**' % (tot_leaves, tot_bytes / 1e6, '%.3g' % worst if worst is not None else '-', 'ALL VERIFIED' if allok else 'INCOMPLETE')]) + '\n'
open(D + '/CERT_SUMMARY.md', 'w').write(txt); print(txt[-700:])
