"""Generate obl/part4.txt: Lean proof that P7Cell (3807/10000) is false, from p7cert's exact falsifier
(Borsuk/agents/p7cert/falsifier_points.json: 5 contacts on |p|^2 = 3807/10000 around o = 0 with positive weights,
all edges <= 1, and x, y in the contact cell of p_0 with |x - y| = 1 exactly).
Usage: python3 falsifier_lean.py [standalone]  (standalone: also write P7FalsifierTest.lean with the needed defs)."""
import json
import pathlib
import sys
from fractions import Fraction as F

d = pathlib.Path(__file__).parent
data = json.loads((d.parent / 'p7cert' / 'falsifier_points.json').read_text())


def lit(s):
    q = F(s)
    if q.denominator == 1:
        return f'({q.numerator} : ℝ)'
    return f'({q.numerator} / {q.denominator} : ℝ)'


def vec(v):
    return '!₂[' + ', '.join(lit(t) for t in v) + ']'


P = data['contacts']
assert F(data['r']) == F(3807, 10000)
body = []
body.append('/-! ## 7. Barrier: contact cells fail at r = 3807/10000 (exact falsifier of agent p7cert) -/\n')
body.append('namespace Settle4\n')
body.append('namespace Falsifier\n')
body.append('/-- Five contacts on the sphere |p|² = 3807/10000 around 0 (exact rationals). -/')
body.append('noncomputable def P : Fin 5 → E := ![' + ',\n  '.join(vec(p) for p in P) + ']\n')
body.append('/-- Positive barycentric weights of 0. -/')
body.append('noncomputable def W : Fin 5 → ℝ := ![' + ',\n  '.join(lit(t) for t in data['lam']) + ']\n')
body.append('/-- Two points of the contact cell of P 0 at distance exactly 1. -/')
body.append('noncomputable def X : E := ' + vec(data['x']) + '\n')
body.append('noncomputable def Y : E := ' + vec(data['y']) + '\n')
body.append('''theorem sqdist (u v : E) : dist u v ^ 2 = ∑ i, (u i - v i) ^ 2 := by
  rw [EuclideanSpace.dist_eq, Real.sq_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _)]
  simp only [Real.dist_eq, sq_abs]

theorem dist_le_iff_sq (a b c e : E) : dist a b ≤ dist c e ↔ dist a b ^ 2 ≤ dist c e ^ 2 :=
  (sq_le_sq₀ dist_nonneg dist_nonneg).symm

theorem dist_le_one_iff_sq (a b : E) : dist a b ≤ 1 ↔ dist a b ^ 2 ≤ 1 := by
  have h := sq_le_sq₀ (dist_nonneg (x := a) (y := b)) zero_le_one
  rw [one_pow] at h
  exact h.symm

theorem hr : ∀ a, dist (P a) 0 ^ 2 = 3807/10000 := by
  intro a
  rw [sqdist]
  fin_cases a <;> simp [P, Fin.sum_univ_four] <;> norm_num

theorem hd : ∀ a b, dist (P a) (P b) ≤ 1 := by
  intro a b
  rw [dist_le_one_iff_sq, sqdist]
  fin_cases a <;> fin_cases b <;> simp [P, Fin.sum_univ_four] <;> norm_num

theorem hw : ∀ a, 0 < W a := by
  intro a
  fin_cases a <;> norm_num [W]

theorem hw1 : ∑ a, W a = 1 := by
  norm_num [W, Fin.sum_univ_five]

theorem hwc : ∑ a, W a • P a = 0 := by
  ext i
  fin_cases i <;> simp [W, P, Fin.sum_univ_five] <;> norm_num

theorem hX : X ∈ contactCell P 0 := by
  intro j
  rw [dist_le_iff_sq, dist_le_one_iff_sq, sqdist, sqdist]
  fin_cases j <;> simp [X, P, Fin.sum_univ_four] <;> norm_num

theorem hY : Y ∈ contactCell P 0 := by
  intro j
  rw [dist_le_iff_sq, dist_le_one_iff_sq, sqdist, sqdist]
  fin_cases j <;> simp [Y, P, Fin.sum_univ_four] <;> norm_num

theorem hXY : dist X Y = 1 := by
  have h : dist X Y ^ 2 = 1 := by
    rw [sqdist]
    simp [X, Y, Fin.sum_univ_four]
    norm_num
  have h2 := sq_eq_sq₀ (dist_nonneg (x := X) (y := Y)) zero_le_one
  rw [one_pow] at h2
  exact h2.mp h

end Falsifier

/-- **Barrier (Lean-checked).** The contact-cell statement O5 is false at r₀ = 3807/10000: p7cert's exact
configuration has two points of one contact cell at distance exactly 1. With `P7Cell.mono`, O5 fails for every
r₀ ≤ 3807/10000, so the band [3/10, 3807/10000] needs a rule other than contact cells. -/
theorem not_P7Cell_3807 : ¬ P7Cell (3807/10000) := by
  intro h
  have h1 := h Falsifier.P Falsifier.W 0 (3807/10000) Falsifier.hr Falsifier.hd Falsifier.hw Falsifier.hw1
    Falsifier.hwc le_rfl 0
  have h2 := Metric.dist_le_diam_of_mem (contactCell_bounded Falsifier.P 0) Falsifier.hX Falsifier.hY
  rw [Falsifier.hXY] at h2
  linarith

end Settle4

#print axioms Settle4.not_P7Cell_3807
''')
text = '\n'.join(body)
(d / 'obl' / 'part4.txt').write_text('\n' + text)
print('wrote obl/part4.txt', len(text.splitlines()), 'lines')
if len(sys.argv) > 1 and sys.argv[1] == 'standalone':
    p1 = (d / 'obl' / 'part1.txt').read_text()
    # keep imports + definitions up to the contactCell_bounded lemma
    cut = p1.index('/-! ## 1. Scaling and closure (O1) -/')
    head = p1[:cut] + 'end Settle4\n\n'
    (d / 'P7FalsifierTest.lean').write_text(head + text)
    print('wrote P7FalsifierTest.lean')
