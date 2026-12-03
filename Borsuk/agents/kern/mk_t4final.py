#!/usr/bin/env python3
"""Final modules for the kernel-checked T4 / T4h' certificates (agent kern).
Writes into OUT: KT4Cert.lean (T4: tsT4, certOK_T4), KT4hCert_<P>.lean and the new L7T4hC_<P>.lean (lean7's module with
the certificate string and its native_decide replaced by the kernel-checked theorem).
Usage: mk_t4final.py OUT [LEAN7_LK_MODS]"""
import os, re, sys, pathlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_t4 import t4h_params
ROOT = pathlib.Path(__file__).resolve().parents[3]
LK = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / 'Borsuk/agents/lean7/lk/mods'
out = pathlib.Path(sys.argv[1])
PIECES = ['P%02d' % i for i in range(1, 11)]

t4 = '''import KT4Bridge
import KA_T4

/-! # KT4Cert (agent kern): Theorem T4's certificate, checked by the kernel (no native_decide). -/

namespace Kern.T4
open Kern

/-- The decoded certificate trees (rationals) of the kernel-checked KQ trees. -/
noncomputable def tsT4 : Bool → Fin 8 → T4Chk.CTree := fun cyl f => (tsK_T4 cyl f).toQ

theorem certOK_T4 : T4Chk.certOK T4Chk.T3c (1653 / 16384) (-7 / 32) tsT4 = true := by
  have hT : P_T4.T.toQ = T4Chk.T3c := by
    simp only [TMat.toQ, P_T4.T, T4Chk.T3c, KQ.toRat_mk1, KQ.toRat_nat, TMat.mk.injEq]
    norm_num
  have hD : P_T4.D.toRat = 1653 / 16384 := by simp only [P_T4.D, KQ.toRat_mk1]; norm_num
  have hC : P_T4.C.toRat = -7 / 32 := by simp only [P_T4.C, KQ.toRat_mk1]; norm_num
  have h := certOK_of_K P_T4.T P_T4.D P_T4.C tsK_T4 tsK_T4_ok
  rw [hT, hD, hC] at h
  exact h

end Kern.T4

#print axioms Kern.T4.certOK_T4
'''
(out / 'KT4Cert.lean').write_text(t4)

for P in PIECES:
    src = LK / ('L7T4hC_%s.lean' % P)
    (T, D, C, h0, h1), (sD, sh0, sh1, sC) = t4h_params(str(src), P)
    def lit(x):
        return x
    cert = '''import KT4hBridge
import KA_%(P)s

/-! # KT4hCert_%(P)s (agent kern): T4h' certificate %(P)s checked by the kernel (no native_decide). -/

namespace Kern.T4
open Kern

noncomputable def ts_%(P)s : Bool → Fin 8 → T4Chk.CTree := fun cyl f => (tsK_%(P)s cyl f).toQ

theorem certOKh_%(P)s : T4HC.certOKh T4HC.T3h %(sD)s %(sh0)s %(sh1)s %(sC)s ts_%(P)s = true := by
  have hT : P_%(P)s.T.toQ = T4HC.T3h := by
    simp only [TMat.toQ, P_%(P)s.T, T4HC.T3h, KQ.toRat_mk1, KQ.toRat_nat, KQ.toRat_negNat, TMat.mk.injEq]
    norm_num
  have hD : P_%(P)s.D.toRat = %(sD)s := by
    simp only [P_%(P)s.D, KQ.toRat_mk1, KQ.toRat_nat, KQ.toRat_negNat]; norm_num
  have h0 : P_%(P)s.h0.toRat = %(sh0)s := by
    simp only [P_%(P)s.h0, KQ.toRat_mk1, KQ.toRat_nat, KQ.toRat_negNat]; norm_num
  have h1 : P_%(P)s.h1.toRat = %(sh1)s := by
    simp only [P_%(P)s.h1, KQ.toRat_mk1, KQ.toRat_nat, KQ.toRat_negNat]; norm_num
  have hC : P_%(P)s.C.toRat = %(sC)s := by
    simp only [P_%(P)s.C, KQ.toRat_mk1, KQ.toRat_nat, KQ.toRat_negNat]; norm_num
  have h := certOKh_of_K P_%(P)s.T P_%(P)s.D P_%(P)s.h0 P_%(P)s.h1 P_%(P)s.C tsK_%(P)s tsK_%(P)s_ok
  rw [hT, hD, h0, h1, hC] at h
  exact h

end Kern.T4

#print axioms Kern.T4.certOKh_%(P)s
''' % dict(P=P, sD=sD, sh0=sh0, sh1=sh1, sC=sC)
    (out / ('KT4hCert_%s.lean' % P)).write_text(cert)
    txt = src.read_text().split('\n')
    i_data = next(i for i, l in enumerate(txt) if l.startswith('def certData_%s : String := "' % P))
    i_ok = next(i for i, l in enumerate(txt) if l.startswith('theorem cert_ok_%s :' % P))
    assert txt[i_ok + 1].strip() == 'native_decide', txt[i_ok + 1]
    new_ok = 'theorem cert_ok_%s : certOKh T3h %s %s %s %s Kern.T4.ts_%s = true := Kern.T4.certOKh_%s' % (P, sD, sh0, sh1, sC, P, P)
    assert txt[0] == 'import L7T4hChk'
    new = ['import L7T4hChk', 'import KT4hCert_%s' % P] + txt[1:i_data] + [new_ok] + txt[i_ok + 2:]
    (out / ('L7T4hC_%s.lean' % P)).write_text('\n'.join(new))
print('wrote KT4Cert, KT4hCert_P01..P10, L7T4hC_P01..P10')
