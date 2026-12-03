#!/usr/bin/env python3
# admission.py (agent crux3): runs fanrepair2.py on every exact adversary file of the project (groups below) and prints the minimum
# plain-fan and RU success fractions per group.  Usage (from the repo root): admission.py T NROT
import sys, json, subprocess, glob, os
# run fanrepair2 on every exact adversary file in the project; summarise min P_fan / P_RU per group
groups = {
 'crux3 ub_exact': sorted(glob.glob('Borsuk/agents/crux3/ub_exact/*.json')),
 'crux3 hybrid_rest': sorted(glob.glob('Borsuk/agents/crux3/ub_exact/hybrid_rest/*.json')),
 'crux3 cert um_*': sorted(glob.glob('Borsuk/agents/crux3/cert/um_*.json')),
 'low5 exact': sorted(glob.glob('Borsuk/agents/low5/exact/*.json')),
 'open3b exact': sorted(glob.glob('Borsuk/agents/open3b/exact/*.json')),
 'ub38 sets': sorted(glob.glob('Borsuk/agents/ub38/sets/*.json')),
}
T = sys.argv[1]; NROT = sys.argv[2]
res = {}
for g, files in groups.items():
    rows = []
    for f in files:
        try:
            out = subprocess.run(['python', 'Borsuk/agents/crux3/fanrepair2.py', T, NROT, '61', f], capture_output=True, text=True, timeout=1800).stdout
            for line in out.splitlines():
                if line.startswith('{'): rows.append(json.loads(line))
        except Exception as e:
            rows.append({'set': f, 'error': str(e)[:80]})
    ok = [r for r in rows if 'P_good_fan' in r]
    if ok:
        mf = min(ok, key=lambda r: r['P_good_fan']); mr = min(ok, key=lambda r: r['P_success_runnerup'])
        res[g] = {'files': len(files), 'evaluated': len(ok), 'min_P_fan': [mf['P_good_fan'], mf['set']], 'min_P_RU': [mr['P_success_runnerup'], mr['set']], 'nonbip_total': sum(r['nonbipartite_cells'] for r in ok)}
    else: res[g] = {'files': len(files), 'rows': rows[:2]}
    print(g, json.dumps(res[g]), flush=True)
