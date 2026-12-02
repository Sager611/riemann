#!/usr/bin/env python3
"""simplex8 audit: collect icert v2 and fixed-p7cert replay results; print a summary (used to fill audit_p7.md)."""
import json, glob, os
B = 'Borsuk/agents/simplex8/'
def icert(files):
    L = [json.loads(l) for f in files for l in open(f) if l.strip()]
    return dict(n=len(L), ok=sum(l['icert_ok'] for l in L), patches=sum(l['patches'] for l in L), worst=max([l['worst'] for l in L] or [float('nan')]))
def outs(files):
    L = [json.loads(l) for f in files for l in open(f) if l.startswith('{')]
    return dict(procs=len(L), leaves=sum(l.get('leaves', l.get('boxes', 0)) for l in L), ok=sum(l.get('independently_certified', l.get('certified', 0)) for l in L),
                splits=sum(l.get('splits', 0) for l in L), mism=sum(l.get('mismatches_vs_record', 0) for l in L))
def replay(files):
    L = [json.loads(l) for f in files for l in open(f) if l.strip()]
    ok = sum(l['replay'].split()[2] == '1' for l in L); dec = sum(l['replay'].split()[2] != l['recorded'].split()[2] for l in L)
    w = max([float(l['replay'].split()[4]) for l in L if l['replay'].split()[2] == '1'] or [float('nan')])
    pt = sum(int(l['replay'].split()[3]) for l in L)
    return dict(n=len(L), ok=ok, decision_mismatch=dec, worst=w, patches=pt)
res = {}
res['icert_0.3914'] = icert(glob.glob(B + 'p7audit/icert_0.3914_[ab].jsonl')); res['icert_0.3914_out'] = outs(glob.glob(B + 'p7audit/icert_0.3914_[ab].out'))
for R in ('0.388', '0.386', '0.385'):
    res['icert_' + R] = icert(glob.glob(B + 'aws/icert2/icert_%s_*.jsonl' % R)); res['icert_%s_out' % R] = outs(glob.glob(B + 'aws/icert2/icert_%s_*.out' % R))
res['fix_0.3914'] = replay(glob.glob(B + 'p7audit/replay_fixed_0.3914_*.jsonl'))
for R in ('0.388', '0.386', '0.385'):
    res['fix_' + R] = replay(glob.glob(B + 'aws/p7fix/replay_%s_*.jsonl' % R))
for k, v in res.items(): print(k, json.dumps(v))
