"""cert_final_B.py — assemble and check the band-B certificates (agent open5; adapted from dr5's cert_final.py).
For each slice j: concatenate the cover parts aws/bandB/certB/DR5COVER_<j>.part*.txt (all 7 must be .done), prune (dr5's prune_cover.py),
check with dr5's ref_check.py against DR5Q_B.txt (exact, reads only the text files) -> DR5COVER_<j>.txt.ok; collect the tree OK lines
(DR5TREE_<j>_c<i>.ok written by the queue after ref_check). Writes Borsuk/agents/open5/CERT_SUMMARY_B.md.
Usage (repo root): cert_final_B.py [--check-covers] [SLICES]"""
import glob, os, re, sys, subprocess
DR = 'Borsuk/agents/dr5'; C = 'Borsuk/agents/open5/aws/bandB/certB'; Q = DR + '/DR5Q_B.txt'; NPART = 7
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66',
      '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
only = [int(t) for t in sys.argv[2].split(',')] if len(sys.argv) > 2 and sys.argv[2][0].isdigit() else range(len(SL))
rows = []; allok = True; tot_leaves = 0; tot_bytes = 0; worst = None
for j, sl in enumerate(SL):
    parts = sorted(glob.glob('%s/DR5COVER_%d.part*.txt' % (C, j)))
    done = len(parts) == NPART and all(os.path.exists(p + '.done') for p in parts)
    out = '%s/DR5COVER_%d.txt' % (C, j); cv = ''
    if done and '--check-covers' in sys.argv and j in only and not os.path.exists(out + '.ok'):
        raw = out + '.raw'
        with open(raw, 'w') as f:
            for p in parts: f.write(open(p).read())
        r = subprocess.run([sys.executable, DR + '/prune_cover.py', Q, raw, out], capture_output=True, text=True)
        if r.returncode != 0: open(out + '.bad', 'w').write(r.stdout + r.stderr); print('prune failed', j)
        else:
            os.remove(raw)
            r = subprocess.run([sys.executable, DR + '/ref_check.py', Q, out], capture_output=True, text=True)
            ok = r.returncode == 0 and 'DR5COVER OK' in r.stdout
            open(out + ('.ok' if ok else '.bad'), 'w').write(r.stdout + r.stderr); print('slice', j, 'cover', 'OK' if ok else 'FAIL', flush=True)
    if os.path.exists(out + '.ok'): cv = open(out + '.ok').read().strip()
    cells = []
    for c in range(5):
        okf = '%s/DR5TREE_%d_c%d.ok' % (C, j, c)
        if os.path.exists(okf) and 'DR5TREE OK' in open(okf).read():
            m = re.search(r'leaves (\d+) U (\d+) Z (\d+) .*worst ([-0-9.e]+)', open(okf).read()); cells.append(m.group(1)); tot_leaves += int(m.group(1))
            w = float(m.group(4)); worst = w if worst is None or w > worst else worst
            tot_bytes += os.path.getsize('%s/DR5TREE_%d_c%d.txt' % (C, j, c))
        else: cells.append('-'); allok = False
    m = re.search(r"'inside': (\d+), 'empty': (\d+), 'split': (\d+)", cv)
    if not m: allok = False
    rows.append('| %d | [%s, %s] | %s | %s |' % (j, sl.split()[0], sl.split()[1], ' / '.join(cells),
                ('%s inside, %s empty, %s split' % m.groups()) if m else ('parts %d/%d done' % (sum(os.path.exists(p + '.done') for p in parts), NPART))))
txt = '\n'.join(['# CERT_SUMMARY_B — band B, r_B = 3256431/8695552 ≤ r ≤ 3/8 (agent open5; cert_final_B.py)', '',
                  "dr5's band-B pipeline (COVERAGE_B.md; dr5 code and inputs read-only) re-run by open5 on remote; certificate text files (dr5 LEAN_IFACE.md §3–§5)",
                  'in Borsuk/agents/open5/aws/bandB/certB/ (gitignored, regenerate with bandB/mk_qB5.py + runB.sh), each verified by dr5 ref_check.py',
                  '(exact, reads only the files) against DR5Q_B.txt.', '',
                  '| j | slice s_01 | tree leaves, cells 0–4 (DR5TREE OK) | cover (DR5COVER OK) |', '|---|---|---|---|'] + rows +
                 ['', 'Trees: %d leaves, %.0f MB, worst exact piece bound %s.  **%s**' % (tot_leaves, tot_bytes / 1e6, '%.3g' % worst if worst is not None else '-', 'ALL VERIFIED' if allok else 'INCOMPLETE')]) + '\n'
open('Borsuk/agents/open5/CERT_SUMMARY_B.md', 'w').write(txt); print(txt[-900:])
