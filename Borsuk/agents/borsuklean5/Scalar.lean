import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.GCongr

/-! Exact scalar remainders without infinite series. Put a=√(1+x).
After rationalisation both tails have nonnegative coefficients in 1/(a+1). -/
noncomputable section
namespace Five

def A6 (x : ℝ) := 1+x/2-x^2/8+x^3/16-5*x^4/128+7*x^5/256-21*x^6/1024
def B5 (x : ℝ) := 1-x/2+3*x^2/8-5*x^3/16+35*x^4/128-63*x^5/256
def C4 (x : ℝ) := 1-x+x^2-x^3+x^4

def Pa (z : ℝ) := (21*z^2+42*z^3+56*z^4+56*z^5+40*z^6+16*z^7)/1024
def Pb (z : ℝ) := (63*z+63*z^2+56*z^3+42*z^4+24*z^5+8*z^6)/256

lemma idA {x a : ℝ} (ha : 0 < a) (he : a^2 = 1+x) :
    a - A6 x = x^7 * Pa (1/(a+1)) := by
  rw [show x = a^2-1 by linarith]
  unfold A6 Pa
  have hp := (show 0 < a+1 by linarith)
  field_simp
  ring

lemma idB {x a : ℝ} (ha : 0 < a) (he : a^2 = 1+x) :
    1/a - B5 x = x^6 * Pb (1/(a+1)) / a := by
  rw [show x = a^2-1 by linarith]
  unfold B5 Pb
  have hp := (show 0 < a+1 by linarith)
  field_simp
  ring

lemma idC {x : ℝ} (h : 0 < 1+x) : 1/(1+x) - C4 x = -x^5/(1+x) := by
  unfold C4
  field_simp
  ring

theorem scalar {n x : ℝ} (hn : n < 1) (hx : |x| ≤ n) :
    |Real.sqrt (1+x) - A6 x| ≤ A6 (-n) - Real.sqrt (1-n) ∧
    |1/Real.sqrt (1+x) - B5 x| ≤ 1/Real.sqrt (1-n) - B5 (-n) ∧
    |1/(1+x) - C4 x| ≤ n^5/(1-n) := by
  have h0 := (abs_nonneg x).trans hx
  have h₁ : 0 < 1-n := sub_pos.mpr hn
  have h₂ : 1-n ≤ 1+x := by linarith [(abs_le.mp hx).1]
  have h₃ := h₁.trans_le h₂
  have h₄ := Real.sqrt_pos.mpr h₁
  have h₅ := Real.sqrt_pos.mpr h₃
  have h₆ := Real.sqrt_le_sqrt h₂
  let a := Real.sqrt (1+x)
  let b := Real.sqrt (1-n)
  have he : a^2 = 1+x := Real.sq_sqrt h₃.le
  have hf : b^2 = 1+(-n) := by rw [← sub_eq_add_neg]; exact Real.sq_sqrt h₁.le
  have hu : 0 < 1/(a+1) := by unfold a; positivity
  have hv : 0 < 1/(b+1) := by unfold b; positivity
  have hw : 1/(a+1) ≤ 1/(b+1) :=
    one_div_le_one_div_of_le (by unfold b; positivity) (add_le_add_left h₆ _)
  have hpa : Pa (1/(a+1)) ≤ Pa (1/(b+1)) := by
    unfold Pa
    gcongr
  have hpb : Pb (1/(a+1)) ≤ Pb (1/(b+1)) := by
    unfold Pb
    gcongr
  have pa : 0 ≤ Pa (1/(a+1)) := by unfold Pa;positivity
  have pb : 0 ≤ Pb (1/(a+1)) := by unfold Pb;positivity
  refine ⟨?_,?_,?_⟩
  · rw [idA h₅ he,abs_mul,abs_pow,abs_of_nonneg pa]
    have eq : A6 (-n) - b = n^7 * Pa (1/(b+1)) := by
      rw [← neg_sub,idA h₄ hf];ring
    rw [eq]
    exact mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) hx _) hpa pa (by positivity)
  · rw [idB h₅ he,idB h₄ hf,abs_div,abs_mul,abs_pow,abs_of_nonneg pb,
      abs_of_pos h₅,(show (-n)^6 = n^6 by ring)]
    exact div_le_div₀ (mul_nonneg (by positivity) (pb.trans hpb))
      (mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) hx _) hpb pb (by positivity)) h₄ h₆
  rw [idC h₃,abs_div,abs_neg,abs_pow,abs_of_pos h₃]
  exact div_le_div₀ (by positivity) (pow_le_pow_left₀ (abs_nonneg _) hx _) h₁ h₂

end Five
