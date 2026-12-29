import BoxCase

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

lemma mu_le {a h b g : ℝ} (ha : 0 < a) (hg : a ≤ g) (hp : 0 ≤ h) (hh : h ≤ b)
    (hu : 2*b^2 ≤ a^2) :
    a/2+h^2/(a+2*h^2) ≤ g/2+b^2/(g+2*b^2) := by
  have gh := ha.trans_le hg
  have hb := pow_le_pow_left₀ hp hh 2
  have eq : h^2/(a+2*h^2) ≤ b^2/(a+2*b^2) := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    linarith only [mul_le_mul_of_nonneg_left hb ha.le]
  apply (add_le_add_right eq (a/2)).trans
  have h₀ : 0 < a + 2*b^2 := by positivity
  have h₁ : 0 < g + 2*b^2 := by positivity
  have he : 2*b^2 ≤ (a+2*b^2)*(g+2*b^2) := by
    rw [pow_two a] at hu
    exact hu.trans (mul_le_mul (by nlinarith) (by nlinarith) ha.le h₀.le)
  field_simp
  linarith only [mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hg)]

namespace Band

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} (v : Band c b R h)
    {p : J → W} {u e : W} {m : J → ℝ} {μ H : ℝ}

include v

lemma gl : 0 < r (G c) := by rw [G_eq];linarith [v.l,v.gp]
lemma gle : 1-2*R ≤ r (G c) := by rw [G_eq];linarith [v.l]

lemma lift_cap (l : Light p u m μ R) (f : Foot p u e h H) :
    μ ≤ r (mu c) := by
  have aux : 2*r (upperR c)^2 ≤ (1-2*R)^2 := by
    have hc : 2232/10000 ≤ 1-2*R := by linarith [v.u,v.high]
    linarith only [pow_le_pow_left₀ (by norm_num) hc 2,pow_le_pow_left₀ v.zp.le v.up 2]
  have hh := mu_le v.gp v.gle v.hp.le v.z aux
  unfold mu r
  push_cast
  exact le_min l.cap ((f.diagonal l v.gp).trans hh)

lemma mpositive : 0 < r (mu c) := by
  have hp := v.gl
  unfold r at *
  unfold mu;push_cast
  exact lt_min (by norm_num) (by positivity)

lemma rise_ge : 4*r (lower c) ≤ r (rise c) := by
  have h₁ : r (mu c) ≤ 1/5 := by unfold r mu;push_cast;exact min_le_left _ _
  have h₂ : 5 ≤ 1/r (mu c) := (le_div_iff₀ v.mpositive).mpr (by linarith)
  have he : r (rise c) = r (lower c)*(1/r (mu c)-1) := by unfold rise r; push_cast;rfl
  rw [he]
  linarith only [mul_le_mul_of_nonneg_right h₂ v.lp.le]

lemma rise_pos : 0 < r (rise c) := by linarith [v.rise_ge,v.lp]

lemma rise_le (l : Light p u m μ R) (f : Foot p u e h H) : r (rise c) ≤ H := by
  have hv := one_div_le_one_div_of_le l.pos (v.lift_cap l f)
  have he : r (rise c) = r (lower c)*(1/r (mu c)-1) := by unfold rise r; push_cast;rfl
  rw [he]
  have eq : h*(1/μ-1) = H := by
    have hp := l.pos
    field_simp
    linarith only [f.relation l]
  exact (mul_le_mul v.a (sub_le_sub hv le_rfl) (by
    have : r (mu c) ≤ 1/5 := by unfold r mu;push_cast;exact min_le_left _ _
    rw [sub_nonneg,le_div_iff₀ v.mpositive];linarith) v.hp.le).trans eq.le

lemma sq_y {Y : W} (l : Light p u m μ R) (f : Foot p u e h H)
    (he : ‖Y‖^2 + H^2 = R) : ‖Y‖ ≤ r (yr c) := by
  have hq := (bounds (Bool.and_eq_true_iff.mp
    (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp v.vert).1).1).1).2.2
  apply le_trans _ hq
  apply Real.le_sqrt_of_sq_le
  have hh := pow_le_pow_left₀ v.rise_pos.le (v.rise_le l f) 2
  have hu := v.u
  unfold r y2 at *
  push_cast;linarith

lemma gamma (l : Light p u m μ R) (f : Foot p u e h H) :
    (1-2*R)/μ - 1 ≤ r (G c)/r (mu c)-1 +
      r (G c)/r (lower c)*(H-r (rise c)) := by
  have hp := l.pos
  have hl := v.lp
  have hm := v.mpositive
  have hr : r (rise c) = r (lower c)*(1/r (mu c)-1) := by unfold rise r;push_cast;rfl
  apply le_trans (sub_le_sub (div_le_div_of_nonneg_right v.gle hp.le) le_rfl)
  rw [hr]
  have he : 1/μ = 1+H/h := by
    have hh := v.hp
    field_simp
    linarith only [f.relation l]
  rw [div_eq_mul_one_div (r (G c)) μ,he]
  have hh := mul_le_mul_of_nonneg_left
    (div_le_div_of_nonneg_left f.2.2.2.1 v.lp v.a) v.gl.le
  have hp' := v.hp
  field_simp
  have h₀ := mul_nonneg (mul_nonneg v.gl.le f.2.2.2.1) (sub_nonneg.mpr v.a)
  linarith only [mul_nonneg h₀ hm.le]

end Band
end Five
