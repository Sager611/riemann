"""adm_summary.py (agent t4dep): table of the admission results (aws/o5adm/*.jsonl)."""
import json, glob, sys, os
L = []
for f in sorted(glob.glob(os.path.join(sys.argv[1] if len(sys.argv) > 1 else 'Borsuk/agents/t4dep/aws/o5adm', '*.jsonl'))):
    L += [json.loads(l) for l in open(f) if l.strip()]
L.sort(key=lambda d: d['name'])
print('%-24s %-11s %8s %5s %8s %8s %8s  %s' % ('blocker', 'source', 'r', 'n', 'COL', 'FAN', 'PD', 'col_exact (float of exact)'))
for d in L:
    print('%-24s %-11s %8.5f %5d %8.5f %8.5f %8.5f  %.9f' % (d['name'], d['src'], d['r'], d['n'], d['col'], d['fan'], d['pd'], d['col_exact_float']))
bad = [d['name'] for d in L if d['fan'] >= 0.999]
print(len(L), 'blockers;', 'FAN >= 0.999 on', bad, '; max FAN', max(d['fan'] for d in L), '; max COL', max(d['col'] for d in L),
      '; max FAN-COL gap', max(d['fan'] - d['col'] for d in L))
