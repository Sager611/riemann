#!/usr/bin/env python3
"""Split lean6's T4Cell_0369.lean (= lean7 module L7T4) for the kernel-checked build (agent kern).
L7T4a: everything before the certificate string (definitions, soundness, T3c), closed with 'end T4Chk'.
L7T4:  imports L7T4a and KT4Cert; cert_ok is the kernel-checked theorem on the decoded data Kern.T4.tsT4;
       Tsurj, cover_0369, T4Cell_0369 verbatim.
Usage: mk_t4split.py OUTDIR [SRC]   (SRC defaults to Borsuk/agents/lean6/T4Cell_0369.lean; lean7's lk/mods/L7T4.lean is identical)"""
import pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[3]
out = pathlib.Path(sys.argv[1])
srcp = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / 'Borsuk/agents/lean6/T4Cell_0369.lean'
src = srcp.read_text().split('\n')
i_data = next(i for i, l in enumerate(src) if l.startswith('def certData : String := "'))
i_ok = next(i for i, l in enumerate(src) if l.startswith('theorem cert_ok : certOK T3c (1653 / 16384) (-7 / 32) (certTrees certData) = true := by native_decide'))
assert i_ok == i_data + 2
assert src[i_data - 1].startswith('/-- Certificate:')
a = src[:i_data - 1] + ['end T4Chk', '']
(out / 'L7T4a.lean').write_text('\n'.join(a))
b = ['import L7T4a', 'import KT4Cert', '',
     '/-! # L7T4 (agent kern): Theorem T4 with the certificate checked by the kernel (KT4Cert), no native_decide.',
     'Text from line "theorem Tsurj" on is lean6\'s T4Cell_0369.lean verbatim. -/', '',
     'open scoped InnerProductSpace', '',
     'namespace T4Chk', 'open T4Red T4Red.L6', '',
     'theorem cert_ok : certOK T3c (1653 / 16384) (-7 / 32) Kern.T4.tsT4 = true := Kern.T4.certOK_T4', ''] + src[i_ok + 1:]
(out / 'L7T4.lean').write_text('\n'.join(b))
print('L7T4a lines', len(a), 'L7T4 lines', len(b))
