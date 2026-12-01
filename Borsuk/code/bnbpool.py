#!/usr/bin/env python3
"""Parallel runner for bnb_colour.py jobs (threads launching subprocesses).  PAR = number of workers (env, default 1).
BORSUK_PY = python binary with numpy/python-sat (else 'uv run').  job = dict(fn, s, K, F, TL, tag); returns result dicts."""
import os, json, subprocess
from concurrent.futures import ThreadPoolExecutor
def py():
    p = os.environ.get('BORSUK_PY')
    return [p] if p else ['uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python']
def run_bnb(jobs, out='Borsuk/.scratch/bnb.jsonl', cap='250', workers=None):
    workers = workers or int(os.environ.get('PAR', '1')); cap = os.environ.get('BNB_CAP', cap)
    def one(j):
        p = subprocess.run(['bash', '.scratch/memcap.sh', cap, str(int(float(j['TL'])) + 600)] + py() + ['Borsuk/code/bnb_colour.py', j['fn'], repr(float(j['s'])), str(j['K']), j['F'], str(j['TL']), out, j['tag']], capture_output=True, text=True)
        r = next((json.loads(l) for l in p.stdout.split(chr(10)) if l.startswith('{')), {'result': 'ERR', 'err': p.stderr[-300:]})
        if j.get('rm', True):
            try: os.remove(j['fn'])
            except OSError: pass
        return r
    if workers <= 1: return [one(j) for j in jobs]
    with ThreadPoolExecutor(max_workers=workers) as ex: return list(ex.map(one, jobs))
