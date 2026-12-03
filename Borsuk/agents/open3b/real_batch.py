
import sys, json, subprocess
f = sys.argv[1]; NST = sys.argv[2]
J = json.load(open(f))
feas = [k for k, c in enumerate(J) if c['t'] is not None and c['t'] >= -1e-6]
print(f, 'relaxation-feasible candidates', len(feas), flush=True)
for k in feas:
    out = subprocess.run([sys.executable, 'Borsuk/agents/open3b/real_from_sdp.py', f, str(k), NST, str(k)], capture_output=True, text=True).stdout
    line = [l for l in out.splitlines() if l.startswith('BEST')]
    print(k, len(J[k]['points']), 'pts', len(J[k]['edges']), 'edges:', line[0] if line else out[-300:], flush=True)
