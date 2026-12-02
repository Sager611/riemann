"""Build P7CheckPow_<tag>.lean = interface v2 header + checker (v1 + power cells) + soundness + data + final theorems.
Usage: build_check_pow.py CERT TAG BNUM BDEN DNUM DDEN     (CERT = '-': no data, proofs only, file P7CheckPow_test.lean)"""
import sys
import pathlib
d = pathlib.Path(__file__).parent
cert_file, tag, bn, bd, dn, dd = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
body = ''.join((d / f).read_text() for f in ['header_pow.txt', 'check_defs.txt', 'check_pow.txt', 'sound1.txt', 'sound2.txt', 'sound_pow.txt'])
if cert_file == '-':
    final = '\n#print axioms P7Chk.certOKP_sound\n'
else:
    lines = (d / cert_file).read_text().splitlines()
    assert lines[0].startswith('P7POWCERT')
    data = ' '.join(lines[1:])
    final = '''
/-! ## Certificate data and the interface theorem (power cells, beta = %(bn)d/%(bd)d, D = %(dn)d/%(dd)d) -/

namespace P7Chk
open P7Red

/-- Certificate (gen_pow.py + sym_expand.py; tokens: "N ax" | "L" + 18 numerators over 2^24, facets 0..7). -/
def certDataP : String := "%(data)s"

theorem certP_ok : certOKP (%(bn)d / %(bd)d) (%(dn)d / %(dd)d) (1 / 2 ^ 24) (certTreesP certDataP) = true := by
  native_decide

/-- **Interface v2 deliverable** (INTERFACE.md): every direction T u, u on the surface of the cube, is good for
the 11 vertex Gram matrices with D = %(dn)d/%(dd)d and the power-cell offsets with beta = %(bn)d/%(bd)d. -/
theorem coverP_%(tag)s : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
    DirGoodP (%(bn)d / %(bd)d) (%(dn)d / %(dd)d) (Tmat.mulVec u) := by
  have h := certOKP_sound (β := %(bn)d / %(bd)d) (D := %(dn)d / %(dd)d) (η := 1 / 2 ^ 24) (by norm_num)
    (certTreesP certDataP) certP_ok
  have e1 : (((%(bn)d / %(bd)d : ℚ)) : ℝ) = %(bn)d / %(bd)d := by norm_num
  have e2 : (((%(dn)d / %(dd)d : ℚ)) : ℝ) = %(dn)d / %(dd)d := by norm_num
  rw [e1, e2] at h
  exact h

end P7Chk

#print axioms P7Chk.coverP_%(tag)s
#print axioms P7Chk.Tmat_surj
''' % {'tag': tag, 'data': data, 'bn': bn, 'bd': bd, 'dn': dn, 'dd': dd}
name = 'P7CheckPow_%s.lean' % ('test' if cert_file == '-' else tag)
(d / name).write_text(body + final)
print('wrote', name, len(body + final), 'chars')
