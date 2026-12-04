import LNPhiChk

/-! # Lemma Φ for n = 5, 6, 7: the certificate runs (agent lean58)

Three native_decide evaluations (compiler-trusted): the branch and bound of LNPhiChk succeeds on [0,1]⁴ with η = 1/1000
for n = 5, 6, 7 (≈ 1.7k / 3.9k / 9.5k boxes, depth ≤ 24, as simplex8's cert_phi.py). -/

namespace Borsuk58
namespace ThmA

theorem bb5 : bb 5 (1 / 1000) 30 root = true := by native_decide
theorem bb6 : bb 6 (1 / 1000) 30 root = true := by native_decide
theorem bb7 : bb 7 (1 / 1000) 30 root = true := by native_decide

/-- **Lemma Φ(5).** -/
theorem phi5 : ∀ t δ W t' δ' W', Dom 5 t δ W → Dom 5 t' δ' W' → Phi 5 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  phi_bound bb5
/-- **Lemma Φ(6).** -/
theorem phi6 : ∀ t δ W t' δ' W', Dom 6 t δ W → Dom 6 t' δ' W' → Phi 6 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  phi_bound bb6
/-- **Lemma Φ(7).** -/
theorem phi7 : ∀ t δ W t' δ' W', Dom 7 t δ W → Dom 7 t' δ' W' → Phi 7 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  phi_bound bb7

end ThmA
end Borsuk58

#print axioms Borsuk58.ThmA.phi5
#print axioms Borsuk58.ThmA.phi6
#print axioms Borsuk58.ThmA.phi7
