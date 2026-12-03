#!/usr/bin/env python3
"""Final module for the kernel-checked P7Pow certificate (agent kern): KP7Cert.lean (tsP7, certOKP_P7).
Usage: mk_p7final.py OUT"""
import pathlib, sys
out = pathlib.Path(sys.argv[1])
txt = '''import KP7Bridge
import KA_P7

/-! # KP7Cert (agent kern): lean4's P7Pow certificate checked by the kernel (no native_decide). -/

namespace Kern.P7
open Kern

/-- The decoded certificate trees (rationals) of the kernel-checked KQ trees. -/
noncomputable def tsP7 : Fin 8 → P7Chk.CTreeP := fun f => (tsK_P7 f).toQ

theorem certOKP_P7 : P7Chk.certOKP (1 / 4) (205 / 277) (1 / 2 ^ 24) tsP7 = true := by
  have hb : P_P7.beta.toRat = 1 / 4 := by simp only [P_P7.beta, KQ.toRat_mk1]; norm_num
  have hD : P_P7.D.toRat = 205 / 277 := by simp only [P_P7.D, mkq_toRat]; norm_num
  have he : P_P7.eta.toRat = 1 / 2 ^ 24 := by simp only [P_P7.eta, KQ.toRat_mk1]; norm_num
  have h := certOKP_of_K P_P7.beta P_P7.D P_P7.eta tsK_P7 tsK_P7_ok
  rw [hb, hD, he] at h
  exact h

end Kern.P7

#print axioms Kern.P7.certOKP_P7
'''
(out / 'KP7Cert.lean').write_text(txt)
print('wrote KP7Cert')
