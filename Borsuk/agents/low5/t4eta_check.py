"""t4eta_check.py — audit of the explicit-margin T4 runs (agent low5). For each tag: exact inputs from the jobs files, the run log
must contain the target line with the same XF, 16 face lines (CYL/CAP x axes 0..3 x signs -1/+1) all 'ok', and the final 'ALL OK';
D >= d4(r0) = (3 - 8 r0)/(4 r0 - 1) is checked EXACTLY (D, C, XF = the binary64 values scanf/atof produce; r0 = the decimal string).
Prints a table: tag, r0, C, XF, margin 1 - XF, verdict. Usage: t4eta_check.py jobs_t4eta.txt jobs_t4eta2.txt ..."""
import sys, re
from fractions import Fraction as Fr
rows = []
for jf in sys.argv[1:]:
    for ln in open(jf):
        f = ln.split()
        if len(f) not in (5, 6): continue
        tag, xf, r0, D, C = f[:5]; ms = f[5] if len(f) == 6 else '0.00390625'
        try: log = open(f'aws/t4eta_{tag}.out').read()
        except FileNotFoundError: rows.append((tag, r0, C, xf, None, 'missing')); continue
        XF = Fr(float(xf)); Dd = Fr(float(D)); R0 = Fr(r0); d4 = (3 - 8 * R0) / (4 * R0 - 1)
        ok = True; why = []
        m = re.search(r'XF = ([0-9.eE+-]+)', log)
        if not m or Fr(float(m.group(1))) != XF: ok = False; why.append('target line')
        faces = re.findall(r'cell (CYL|CAP) face ax (\d) sg ([+-]1): (ok|FAIL)', log)
        need = {(c, a, s) for c in ('CYL', 'CAP') for a in '0123' for s in ('-1', '+1')}
        got_ok = {(c, a, s) for c, a, s, v in faces if v == 'ok'}
        if got_ok != need: ok = False; why.append(f'faces ok {len(got_ok)}/16')
        if not log.rstrip().splitlines()[-1].startswith('ALL OK'): ok = False; why.append('no ALL OK')
        if not Dd >= d4: ok = False; why.append('D < d4(r0)')
        rows.append((tag, r0, C, xf, float(1 - XF), 'CERTIFIED' if ok else 'not certified (' + ', '.join(why) + ')'))
print('| tag | r0 | C | XF | margin 1 − XF | verdict |'); print('|---|---|---|---|---|---|')
for t in rows: print('| ' + ' | '.join(str(x) if not isinstance(x, float) else f'{x:.6f}' for x in t) + ' |')
