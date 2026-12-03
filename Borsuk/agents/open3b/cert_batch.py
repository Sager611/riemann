
import sys, json, subprocess
f = sys.argv[1]
J = json.load(open(f)); ok = 0; tot = 0; worst = None
for k, c in enumerate(J):
    if c['t'] is None or c['t'] >= -1e-6: continue
    tot += 1
    cells = ','.join(str(p[1]) for p in c['points']); E = ','.join(f'{i}-{j}' for i, j in c['edges'])
    out = subprocess.run([sys.executable, 'Borsuk/agents/open3b/sdp_cert.py', '1/16', '998001/1000000', cells, E], capture_output=True, text=True).stdout
    line = [l for l in out.splitlines() if l.startswith('VERIFIED')]
    if line and 'EXCLUDED' in line[0]:
        ok += 1; b = float(line[0].split('t <=')[1].split()[0]); worst = b if worst is None else max(worst, b)
    else: print('NOT certified:', k, line[0] if line else out[-200:], flush=True)
print(f'{f}: SDP-excluded candidates {tot}, exactly certified {ok}, weakest certified bound t <= {worst}', flush=True)
