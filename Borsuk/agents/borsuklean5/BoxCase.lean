import DiagonalLoss

/-! Any non-anchor cell. Parameter and height ranges are kept separate. -/
noncomputable section
namespace Five
open Moment

structure Band (c : Cell) (b : J → J → Coeff) (R h : ℝ) : Prop where
  code : cert c b = true
  check : both c = true
  pay : work c b = true
  pos : c.lo ≠ 0
  l : r (L c) ≤ R
  u : R ≤ r (limit c)
  a : r (lower c) ≤ h
  z : h ≤ r (upperR c)

namespace Band

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} (v : Band c b R h)
include v

lemma hor : horizontal c b = true := (Bool.and_eq_true_iff.mp v.code).1
lemma vert : vertical c = true := by
  have hh := (Bool.and_eq_true_iff.mp v.code).2
  rw [ite_eq_right v.pos] at hh
  exact (Bool.and_eq_true_iff.mp hh).1

lemma params : c.forms.length = 5 ∧ 0 < c.lo ∧ c.lo ≤ c.hi ∧ c.hi ≤ 156000 ∧
    3659/10000 ≤ L c ∧ L c ≤ limit c ∧ limit c ≤ 3884/10000 := by
  have hh := (Bool.and_eq_true_iff.mp v.code).2
  rw [ite_eq_right v.pos] at hh
  exact of_decide_eq_true (Bool.and_eq_true_iff.mp hh).2

lemma low : 3659/10000 ≤ r (L c) := by
  simpa [r] using (Rat.cast_le (K := ℝ)).mpr v.params.2.2.2.2.1

lemma high : r (limit c) ≤ 3884/10000 := by
  simpa [r] using (Rat.cast_le (K := ℝ)).mpr v.params.2.2.2.2.2.2

lemma lp : 0 < r (lower c) := by
  unfold r lower
  have hp := v.params.2.1
  positivity

lemma up : r (upperR c) ≤ 156/1000 := by
  unfold r upperR
  have hh : (c.hi:ℚ) ≤ 156000 := by exact_mod_cast v.params.2.2.2.1
  push_cast
  have hu : (c.hi:ℝ) ≤ 156000 := by exact_mod_cast hh
  linarith

lemma hp : 0 < h := v.lp.trans_le v.a
lemma zp : 0 < r (upperR c) := v.hp.trans_le v.z
lemma gp : 0 < 1-2*R := by linarith [v.u,v.high]

omit v in
lemma G_eq : r (G c) = 1-2*r (L c) := by unfold r G;push_cast;rfl

lemma min_eq : r (minS c) = r (L c) - r (upperR c)^2 := by
  rw [minS,ite_eq_right v.pos];unfold r upperR;push_cast;rfl

lemma hs : r (minS c) ≤ R-h^2 := by
  rw [v.min_eq]
  exact sub_le_sub v.l (pow_le_pow_left₀ v.hp.le v.z 2)

lemma greater : 1/4 < r (minS c) := by
  rw [v.min_eq]
  linarith only [v.low,pow_le_pow_left₀ v.zp.le v.up 2]

lemma small : r (freq c) < 1 := by
  obtain ⟨_,h,h',_⟩ := horizontal_data v.hor
  unfold r;exact_mod_cast h.trans_lt h'

variable {p : J → W} {u e : W} {m : J → ℝ} {μ H : ℝ}
    (l : Light p u m μ R) (f : Foot p u e h H)

lemma height (l : Light p u m μ R) (f : Foot p u e h H) :
    4*h ≤ H ∧ H^2 ≤ R := by
  have he := mul_le_mul_of_nonneg_right l.cap (add_nonneg f.2.2.2.1 v.hp.le)
  have hc := real_inner_le_norm e u
  rw [f.2.2.1,f.1,one_mul] at hc
  exact ⟨by linarith only [he,f.relation l],
    (pow_le_pow_left₀ f.2.2.2.1 hc 2).trans l.last.le⟩

lemma ratio (l : Light p u m μ R) (f : Foot p u e h H) :
    (1-2*R)/μ - 1 ≤ r (G c)*(1+r (Moment.up (limit c))/r (lower c)) - 1 := by
  have hg := v.gp
  have hh := (v.height l f).2
  have h₁ := (bounds (horizontal_data v.hor).2.2.2.2.2.2.2.2).2.2
  have h₂ : H ≤ r (Moment.up (limit c)) := (Real.le_sqrt_of_sq_le (hh.trans v.u)).trans h₁
  rw [G_eq (c := c),div_eq_mul_inv (1-2*R),show μ⁻¹ = 1+H/h by
    rw [← div_self v.hp.ne',← add_div,inv_eq_one_div,div_eq_div_iff l.pos.ne' v.hp.ne']
    linarith only [f.relation l]]
  apply sub_le_sub _ le_rfl
  exact mul_le_mul (by linarith [v.l]) (add_le_add_right
    (div_le_div₀ (f.2.2.2.1.trans h₂) h₂ v.lp v.a) _)
      (by have := v.hp; have := f.2.2.2.1;positivity) (by linarith [v.l])

lemma model (l : Light p u m μ R) (f : Foot p u e h H) :
    Context (projected p e h) e (R-h^2) c b := by
  have hu := total_projected l f (v.low.trans v.l) v.hs v.greater
  have hd : Deficit (deficit (projected p e h)) := by rw [shift_deficit];exact deficit_ok l.pair
  refine ⟨f.ring4 l,hd,?_,hu,v.hs,v.hor,(by simpa using v.pay)⟩
  intro i
  rw [freq,ite_eq_right v.pos]
  unfold r
  rw [Rat.cast_min]
  apply le_min ((hd.row_le _).trans hu)
  rw [shift_deficit]
  have h₁ := (le_add_of_nonneg_right (l.fifth_nonneg i)).trans ((l.rows i).trans (v.ratio l f))
  simpa [r,row] using h₁

end Band
end Five
