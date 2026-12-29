import Angles
import DistanceTest

namespace Small

noncomputable def arc (i : ℕ) : ℝ := (i:ℝ)/100000

def bracket (i : ℕ) (c s : ℤ) := let a := lastTrig (start i) 34
  checkTrig (start i) 34 &&
    decide (c*P ≤ (a.c-a.err)*T ∧ (a.c+a.err)*T ≤ (c+1)*P ∧
      s*P ≤ (a.s-a.err)*T ∧ (a.s+a.err)*T ≤ (s+1)*P)

lemma bracket_spec {i : ℕ} (hi : i ≤ 150000) {c s : ℤ} (h : bracket i c s = true) :
    (c:ℝ) ≤ Real.cos (arc i)*T ∧ Real.cos (arc i)*T ≤ c+1 ∧
    (s:ℝ) ≤ Real.sin (arc i)*T ∧ Real.sin (arc i)*T ≤ s+1 := by
  obtain ⟨h₁,h₂⟩ := Bool.and_eq_true_iff.mp h
  have he := trig (initial_trig i hi) 34 h₁
  rw [show (2:ℝ)^34 * (i/(100000*2^34)) = arc i by unfold arc;ring] at he
  let a := lastTrig (start i) 34
  obtain ⟨hl,hu⟩ := he
  have hb : (c:ℝ)*P ≤ ((a.c:ℝ)-a.err)*T ∧ ((a.c:ℝ)+a.err)*T ≤ (c+1)*P ∧
      (s:ℝ)*P ≤ ((a.s:ℝ)-a.err)*T ∧ ((a.s:ℝ)+a.err)*T ≤ (s+1)*P := by
    exact_mod_cast of_decide_eq_true h₂
  have ht := t0
  have hp : (0:ℝ) < P := by norm_num [P]
  have hc : |(a.c:ℝ)-Real.cos (arc i)*P| ≤ a.err := hl
  have hs : |(a.s:ℝ)-Real.sin (arc i)*P| ≤ a.err := hu
  rw [abs_le] at hc hs
  refine ⟨?_,?_,?_,?_⟩ <;> apply le_of_mul_le_mul_right _ hp <;>
    linarith only [hb,mul_le_mul_of_nonneg_right hc.1 ht.le,mul_le_mul_of_nonneg_right hc.2 ht.le,
      mul_le_mul_of_nonneg_right hs.1 ht.le,mul_le_mul_of_nonneg_right hs.2 ht.le]

noncomputable def shortArc := arc 13962
noncomputable def outerArc := arc 17500
noncomputable def middle := arc 11200
noncomputable def buffer := arc 2762

theorem values : bracket 13962 cos0 sin0 = true ∧ bracket 11200 cos2 sin2 = true ∧
    bracket 2762 cos1 sin1 = true ∧ bracket 17500 984726538904 174108137593 = true ∧
    bracket 150000 70737201667 997494986604 = true := by native_decide

noncomputable section

def K (x : ℝ) := (2*Real.cos x + Real.sqrt 5*Real.sin x)/3
def Sn (x : ℝ) := (Real.sqrt 5*Real.cos x - 2*Real.sin x)/3

lemma sqrt5 : 2236067977499 ≤ Real.sqrt 5*T ∧ Real.sqrt 5*T ≤ 2236067977500 := by
  constructor
  · apply le_of_sq_le_sq _ (by have := t0;positivity)
    rw [mul_pow,Real.sq_sqrt (by norm_num),t];norm_num
  apply le_of_sq_le_sq _ (by norm_num)
  rw [mul_pow,Real.sq_sqrt (by norm_num),t];norm_num

lemma lower_cos {x : ℝ} {a b c d : ℤ} (ha : 0 ≤ a) (hh : 0 ≤ c)
    (h : (a:ℝ) ≤ Real.cos x*T ∧ Real.cos x*T ≤ b ∧ (c:ℝ) ≤ Real.sin x*T ∧ Real.sin x*T ≤ d) :
    2*(a:ℝ)*10^12+2236067977499*c ≤ 3*K x*T*10^12 ∧
    3*Sn x*T*10^12 ≤ 2236067977500*(b:ℝ)-2*c*(10:ℝ)^12 ∧
    2236067977499*(a:ℝ)-2*d*(10:ℝ)^12 ≤ 3*Sn x*T*10^12 := by
  have hx := (show (0:ℝ) ≤ a by exact_mod_cast ha).trans h.1
  have h₀ := mul_le_mul sqrt5.1 h.2.2.1 (by exact_mod_cast hh) (by have := t0;positivity)
  have h₁ := mul_le_mul sqrt5.2 h.2.1 hx (by norm_num)
  have h₂ := mul_le_mul sqrt5.1 h.1 (by exact_mod_cast ha) (by have := t0;positivity)
  unfold K Sn
  rw [t] at *
  refine ⟨?_,?_,?_⟩ <;> linarith only [h,h₀,h₁,h₂]

lemma short_compatible : Compatible false (K shortArc) (Sn shortArc) := by
  have h := bracket_spec (by decide : 13962 ≤ 150000) values.1
  norm_num [cos0,sin0] at h
  have he := lower_cos (a:=990268951101) (b:=990268951102)
    (c:=139166822499) (d:=139166822500) (by decide) (by decide) (by norm_num;exact h)
  norm_num at he
  unfold Compatible shortArc
  simp [minK,maxL];constructor <;> linarith only [he]

lemma outer_compatible : Compatible true (K outerArc) |Sn outerArc| := by
  have h := bracket_spec (by decide : 17500 ≤ 150000) values.2.2.2.1
  have he := lower_cos (a:=984726538904) (b:=984726538905)
    (c:=174108137593) (d:=174108137594) (by decide) (by decide) (by norm_num at h ⊢;exact h)
  unfold Compatible outerArc
  norm_num at he
  simp [minK,maxL]
  constructor
  · linarith only [he]
  rw [← abs_of_pos t0,← abs_mul,abs_le]
  constructor <;> linarith only [he]

end
end Small
