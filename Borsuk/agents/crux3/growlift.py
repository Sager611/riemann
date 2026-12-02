#!/usr/bin/env python3
"""growlift.py (agent crux3): grow-and-lift driver.  Repeat: dcegar.py seeded with the current obstruction at t_cur + step; if UNSAT,
lift.py the new set (maximise the minimum far-edge length, diam <= 1) and continue from the lifted set; if STALL, retry once with
step/3; stop after two consecutive non-gains (measured).  Usage: growlift.py BODY.json SEED.npy t_start OUTPREFIX [ROUNDS]"""
import sys, json, subprocess, shutil
BODY, SEED, t, OUT = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]; ROUNDS = int(sys.argv[5]) if len(sys.argv) > 5 else 8
PY = sys.executable; cur = SEED; seed = 200; log = []
def last_json(txt, key):
    for l in reversed(txt.splitlines()):
        try:
            d = json.loads(l)
            if key in d: return d
        except Exception: pass
    return {}
for rnd in range(ROUNDS):
    gained = False
    for step in (0.008, 0.003):
        tt = round(t + step, 6); seed += 1; pre = '%s_r%d_t%s' % (OUT, rnd, tt)
        p = subprocess.run([PY, 'Borsuk/agents/cex4/dcegar.py', cur, str(tt), '4000', str(seed), pre, '40000', BODY], capture_output=True, text=True)
        d = last_json(p.stdout, 'result'); log.append({'round': rnd, 't_try': tt, 'dcegar': d.get('result'), 'N': d.get('N')})
        print(json.dumps(log[-1]), flush=True)
        if d.get('result') != 'UNSAT': continue
        q = subprocess.run([PY, 'Borsuk/agents/crux3/lift.py', pre + '_Y.npy', BODY, str(tt), pre, '2500'], capture_output=True, text=True)
        e = last_json(q.stdout, 'best_t'); bt = e.get('best_t', tt)
        log.append({'round': rnd, 'lifted_t': bt, 'points': e.get('points')}); print(json.dumps(log[-1]), flush=True)
        cur = pre + '_lift.npy'; t = bt; gained = True; break
    if not gained: break
shutil.copy(cur, OUT + '_best.npy'); print(json.dumps({'best_t': t, 'best_file': OUT + '_best.npy'}), flush=True)
