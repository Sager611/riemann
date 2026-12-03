#!/usr/bin/env python3
"""Split lean4's P7Pow_3795.lean (= lean7 module L7Pow) for the kernel-checked build (agent kern).
L7Powa: everything before the certificate (definitions, soundness), closed with 'end P7Chk'.
L7Pow:  imports L7Powa and KP7Cert; certP_ok is the kernel-checked theorem on the decoded data Kern.P7.tsP7;
        coverP_3795 and P7Pow_final verbatim except the data argument (certTreesP certDataP) -> Kern.P7.tsP7.
Usage: mk_p7split.py OUTDIR [SRC]"""
import pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[3]
out = pathlib.Path(sys.argv[1])
srcp = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / 'Borsuk/agents/lean4/p7lean/P7Pow_3795.lean'
src = srcp.read_text().split('\n')
i_data = next(i for i, l in enumerate(src) if l.startswith('def certDataP : String := "'))
i_ok = next(i for i, l in enumerate(src) if l.startswith('theorem certP_ok : certOKP (1 / 4) (205 / 277) (1 / 2 ^ 24) (certTreesP certDataP) = true := by'))
assert i_ok == i_data + 2 and src[i_ok + 1].strip() == 'native_decide'
assert src[i_data - 1].startswith('/-- Certificate')
assert src[i_data - 4] == 'namespace P7Chk' and src[i_data - 3] == 'open P7Red'
a = src[:i_data - 4] + ['']
(out / 'L7Powa.lean').write_text('\n'.join(a))
rest = '\n'.join(src[i_ok + 2:])
assert rest.count('(certTreesP certDataP)') == 1
rest = rest.replace('(certTreesP certDataP)', 'Kern.P7.tsP7')
b = ['import L7Powa', 'import KP7Cert', '',
     '/-! # L7Pow (agent kern): P7Pow with the certificate checked by the kernel (KP7Cert), no native_decide.',
     'Text after certP_ok is lean4\'s P7Pow_3795.lean verbatim except the data argument. -/', '',
     'open scoped InnerProductSpace', '',
     'namespace P7Chk', 'open P7Red', '',
     'theorem certP_ok : certOKP (1 / 4) (205 / 277) (1 / 2 ^ 24) Kern.P7.tsP7 = true := Kern.P7.certOKP_P7', '', rest]
(out / 'L7Pow.lean').write_text('\n'.join(b))
print('L7Powa lines', len(a), 'L7Pow lines', len(b))
