#!/usr/bin/env python3
"""Parallel runner for bnb_colour.py jobs (threads launching subprocesses).  PAR = number of workers (env, default 1).
BORSUK_PY = python binary with numpy/python-sat (else 'uv run').  job = dict(fn, s, K, F, TL, tag[, meta]).
on_result(job, result) is called as each job finishes (serialised by a lock), so long batches record progress."""
import os as _paths_os
import os, json, subprocess, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
_lock = threading.Lock()
def py():
    p = os.environ.get('BORSUK_PY')
    return [p] if p else ['uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python']
def run_bnb(jobs, out=(_paths_os.environ.get('RIEMANN_PATH_85270B73F7', 'input-85270b73f7.jsonl')), cap='250', workers=None, on_result=None):
    workers = workers or int(os.environ.get('PAR', '1')); cap = os.environ.get('BNB_CAP', cap)
    def one(j):
        p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), cap, str(int(float(j['TL'])) + 600)] + py() + ['Borsuk/code/bnb_colour.py', j['fn'], repr(float(j['s'])), str(j['K']), j['F'], str(j['TL']), out, j['tag']], capture_output=True, text=True)
        r = next((json.loads(l) for l in p.stdout.split(chr(10)) if l.startswith('{')), {'result': 'ERR', 'err': p.stderr[-300:]})
        if j.get('rm', True):
            try: os.remove(j['fn'])
            except OSError: pass
        if on_result:
            with _lock: on_result(j, r)
        return r
    if workers <= 1: return [one(j) for j in jobs]
    res = [None] * len(jobs)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(one, j): i for i, j in enumerate(jobs)}
        for f in as_completed(futs): res[futs[f]] = f.result()
    return res
