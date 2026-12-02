#!/usr/bin/env python3
"""growlift2.py (agent crux3): lift-first grow-and-lift.  Start from an obstruction SEED (admissible, far graph at t_start not
5-colourable): lift it (lift.py), then reseed dcegar at t_lift + step; on UNSAT continue from the new set; on STALL retry once with
step/3; stop after a measured non-gain.  Usage: growlift2.py BODY.json SEED.npy t_start OUTPREFIX [ROUNDS]"""
import sys, json, subprocess, shutil, os
BODY, SEED, t, OUT = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]; ROUNDS = int(sys.argv[5]) if len(sys.argv) > 5 else 8
PY = sys.executable; cur = SEED; seed = 300
def last_json(txt, key):
    for l in reversed(txt.splitlines()):
        try:
            d = json.loads(l)
            if key in d: return d
        except Exception: pass
    return {}
for rnd in range(ROUNDS):
    pre = '%s_L%d' % (OUT, rnd)
    q = subprocess.run([PY, 'Borsuk/agents/crux3/lift.py', cur, BODY, str(t), pre, '2500'], capture_output=True, text=True)
    e = last_json(q.stdout, 'best_t')
    if e.get('best_t') and os.path.exists(pre + '_lift.npy') and e['best_t'] >= t: cur, t = pre + '_lift.npy', e['best_t']
    print(json.dumps({'round': rnd, 'lifted_t': t, 'points': e.get('points'), 'file': cur}), flush=True)
    shutil.copy(cur, OUT + '_best.npy')
    gained = False
    for step in (0.008, 0.003):
        tt = round(t + step, 6); seed += 1; pre2 = '%s_G%d_t%s' % (OUT, rnd, tt)
        p = subprocess.run([PY, 'Borsuk/agents/cex4/dcegar.py', cur, str(tt), '4000', str(seed), pre2, '40000', BODY], capture_output=True, text=True)
        d = last_json(p.stdout, 'result'); print(json.dumps({'round': rnd, 't_try': tt, 'dcegar': d.get('result'), 'N': d.get('N')}), flush=True)
        if d.get('result') == 'UNSAT': cur, t, gained = pre2 + '_Y.npy', tt, True; break
    if not gained: break
print(json.dumps({'best_t': t, 'best_file': OUT + '_best.npy'}), flush=True)
