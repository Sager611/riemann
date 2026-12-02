"""Assemble P7Pow_<tag>.lean (Interface v2, agent lean4): one file =
  v2 header (header_pow.txt: frozen v1 header + power-cell definitions, namespace P7Red)
  + lean5's P7Red body (Borsuk/agents/lean5/P7Red.lean, between the BEGIN/END lean5 BODY markers, verbatim)
  + power-cell reduction (pow_red.txt: P7Red.P7Pow_of_dirGoodP, P7Red.dirGoodP_of_cover)
  + checker and soundness (check_defs, check_pow, sound1, sound2, sound_pow; namespace P7Chk)
  + certificate data, certP_ok (native_decide), P7Chk.coverP_<tag>
  + theorem P7Pow_final : P7Red.P7Pow (r0) (beta).
Usage: assemble_pow.py CERT TAG R0NUM R0DEN BNUM BDEN DNUM DDEN      (CERT = '-': empty data, certP_ok by sorry; glue test)"""
import sys
import pathlib
d = pathlib.Path(__file__).parent
root = d.parents[3]
cert, tag = sys.argv[1], sys.argv[2]
rn, rd, bn, bd, dn, dd = (int(x) for x in sys.argv[3:9])
assert 3 * rn > rd and 8 * rn > 3 * rd and dn < dd
assert (2 * rd - 5 * rn) * dd <= dn * (3 * rn - rd), 'need 2 - 5 r0 <= D (3 r0 - 1)'
hdr = (d / 'header_pow.txt').read_text()
hdr = hdr.replace('import Mathlib.Analysis.InnerProductSpace.PiL2\n',
                  'import Mathlib.Analysis.InnerProductSpace.PiL2\nimport Mathlib.Tactic.LinearCombination\n')
k = hdr.rindex('end P7Red')
l5 = (root / 'Borsuk/agents/lean5/P7Red.lean').read_text()
b0, b1 = l5.index('-- BEGIN lean5 BODY'), l5.index('-- END lean5 BODY') + len('-- END lean5 BODY')
parts = [hdr[:k], l5[b0:b1], '\n\nend P7Red\n', (d / 'pow_red.txt').read_text()]
parts += [(d / f).read_text() for f in ['check_defs.txt', 'check_pow.txt', 'sound1.txt', 'sound2.txt', 'sound_pow.txt']]
if cert == '-':
    data, okproof = '', 'sorry'
else:
    lines = (d / cert).read_text().splitlines()
    assert lines[0].startswith('P7POWCERT')
    data, okproof = ' '.join(lines[1:]), 'native_decide'
sub = {'tag': tag, 'data': data, 'ok': okproof, 'rn': rn, 'rd': rd, 'bn': bn, 'bd': bd, 'dn': dn, 'dd': dd}
final = '''
/-! ## Certificate data and the interface theorem (power cells, beta = %(bn)d/%(bd)d, D = %(dn)d/%(dd)d) -/

namespace P7Chk
open P7Red

/-- Certificate (gen_pow.py + sym_expand.py; tokens: "N ax" | "L" + 18 numerators over 2^24, facets 0..7). -/
def certDataP : String := "%(data)s"

theorem certP_ok : certOKP (%(bn)d / %(bd)d) (%(dn)d / %(dd)d) (1 / 2 ^ 24) (certTreesP certDataP) = true := by
  %(ok)s

/-- **Interface v2 deliverable**: every direction T u, u on the surface of the cube, is good for the 11 vertex
Gram matrices with D = %(dn)d/%(dd)d and the power-cell offsets with beta = %(bn)d/%(bd)d. -/
theorem coverP_%(tag)s : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
    DirGoodP (%(bn)d / %(bd)d) (%(dn)d / %(dd)d) (Tmat.mulVec u) := by
  have h := certOKP_sound (β := %(bn)d / %(bd)d) (D := %(dn)d / %(dd)d) (η := 1 / 2 ^ 24) (by norm_num)
    (certTreesP certDataP) certP_ok
  have e1 : (((%(bn)d / %(bd)d : ℚ)) : ℝ) = %(bn)d / %(bd)d := by norm_num
  have e2 : (((%(dn)d / %(dd)d : ℚ)) : ℝ) = %(dn)d / %(dd)d := by norm_num
  rw [e1, e2] at h
  exact h

end P7Chk

/-- **P7Pow (%(rn)d/%(rd)d, %(bn)d/%(bd)d)**: for every admissible 5-contact configuration with r ≥ %(rn)d/%(rd)d, the five
power cells with weights (%(bn)d/%(bd)d)·D_a (D_a = Σ_b (1 - |p_a - p_b|²)) have diameter < 1. -/
theorem P7Pow_final : P7Red.P7Pow (%(rn)d / %(rd)d) (%(bn)d / %(bd)d) :=
  P7Red.P7Pow_of_dirGoodP (%(rn)d / %(rd)d) (%(bn)d / %(bd)d) (%(dn)d / %(dd)d) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (P7Red.dirGoodP_of_cover _ _ P7Chk.Tmat P7Chk.Tmat_surj P7Chk.coverP_%(tag)s)

#print axioms P7Chk.coverP_%(tag)s
#print axioms P7Chk.Tmat_surj
#print axioms P7Red.P7Pow_of_dirGoodP
#print axioms P7Red.dirGoodP_of_cover
#print axioms P7Pow_final
''' % sub
name = 'P7Pow_%s.lean' % ('test' if cert == '-' else tag)
out = ''.join(parts) + final
(d / name).write_text(out)
print('wrote', name, len(out.splitlines()), 'lines', len(out), 'chars')
