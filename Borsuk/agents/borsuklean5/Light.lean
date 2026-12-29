import Four

/-! Lightest contact. The fifth weight and each row are related
directly by equilibrium. The fifth point need not be a simplex vertex. -/
noncomputable section
namespace Five
open Moment Metric
open scoped RealInnerProductSpace

structure Light (q : J → W) (u : W) (m : J → ℝ) (μ R : ℝ) : Prop where
  pos : 0 < μ
  low : ∀ i, μ ≤ m i
  sumw : (∑ i, m i) + μ = 1
  bal : (∑ i, m i • q i) + μ • u = 0
  sq : ∀ i, ‖q i‖^2 = R
  last : ‖u‖^2 = R
  pair : ∀ i j, ‖q i-q j‖ ≤ 1
  far : ∀ i, ‖q i-u‖ ≤ 1

variable {q : J → W} {u : W} {m : J → ℝ} {μ R : ℝ}

def fifth (q : J → W) (u : W) (i : J) := 1-‖q i-u‖^2
def row (q : J → W) (i : J) := ∑ j, deficit q i j

namespace Light

variable (h : Light q u m μ R)
include h
lemma cap : μ ≤ 1/5 := by
  have he := h.sumw
  rw [Fin.sum_univ_four] at he
  linarith only [he,h.low 0,h.low 1,h.low 2,h.low 3]

lemma fifth_nonneg (i : J) : 0 ≤ fifth q u i := by
  unfold fifth
  nlinarith [norm_nonneg (q i-u),h.far i]

lemma fifth_eq (i : J) : fifth q u i = 1-2*R+2*⟪q i,u⟫ := by
  unfold fifth
  rw [norm_sub_sq_real,h.sq,h.last]
  ring

lemma gram_eq (i j : J) :
    deficit q i j = (1-2*R+2*⟪q i,q j⟫) - if i=j then 1 else 0 := by
  by_cases he : i=j
  · subst j
    rw [real_inner_self_eq_norm_sq,h.sq];simp [deficit]
  simp [deficit,he,norm_sub_sq_real,h.sq];ring

lemma fifth_balance : ∑ j, m j * fifth q u j = 1-2*R-μ := by
  have hg := congrArg (fun x => ⟪x,u⟫) h.bal
  simp only [inner_add_left,sum_inner,real_inner_smul_left,real_inner_self_eq_norm_sq,
    h.last,inner_zero_left] at hg
  have he := h.sumw
  simp only [h.fifth_eq,Fin.sum_univ_four] at hg he ⊢
  linarith only [hg,he,congrArg (fun z : ℝ => z*R) he]

lemma balance (i : J) :
    m i + (∑ j, m j*deficit q i j) + μ*fifth q u i = 1-2*R := by
  have hg := congrArg (fun x => ⟪q i,x⟫) h.bal
  simp only [inner_add_right,inner_sum,real_inner_smul_right,inner_zero_right] at hg
  have he := h.sumw
  simp only [h.gram_eq,h.fifth_eq,mul_sub,Finset.sum_sub_distrib,mul_ite,mul_one,mul_zero,
    Finset.sum_ite_eq,Finset.mem_univ,↓reduceIte]
  simp only [Fin.sum_univ_four] at hg he ⊢
  linarith only [hg,he,congrArg (fun z : ℝ => z*R) he]

lemma rows (i : J) : row q i + fifth q u i ≤ (1-2*R)/μ - 1 := by
  have hh := deficit_ok h.pair
  have hp := Finset.sum_le_sum (s := Finset.univ)
    fun j _ => mul_le_mul_of_nonneg_right (h.low j) (hh.pos i j)
  rw [← Finset.mul_sum] at hp
  rw [le_sub_iff_add_le,le_div_iff₀ h.pos]
  unfold row
  linarith only [hp,h.balance i,h.low i]

lemma row_fifth : ∑ i, fifth q u i ≤ (1-2*R)/μ - 1 := by
  rw [le_sub_iff_add_le,le_div_iff₀ h.pos]
  have hp := Finset.sum_le_sum (s := Finset.univ)
    fun i _ => mul_le_mul_of_nonneg_right (h.low i) (h.fifth_nonneg i)
  rw [← Finset.mul_sum,h.fifth_balance] at hp
  linarith only [hp]

lemma variance :
    (dev m ((1-μ)/4) + cost m (deficit q))/2 =
    (1-2*μ)*(3/8-R) + 3*μ^2/8 := by
  have aux (i : J) : m i^2 + (∑ j, m i*m j*deficit q i j) + μ*(m i * fifth q u i)
      = m i*(1-2*R) := by
    have hh := congrArg (fun z : ℝ => m i*z) (h.balance i)
    simp only [mul_assoc,← Finset.mul_sum] at *
    linarith
  have hh := Finset.sum_congr (s₁ := Finset.univ) rfl fun i _ => aux i
  rw [Finset.sum_add_distrib,Finset.sum_add_distrib,← Finset.mul_sum,
    h.fifth_balance,← Finset.sum_mul] at hh
  have he := h.sumw
  rw [dev_eq]
  unfold sqsum cost
  linarith only [he,hh,congrArg (fun z : ℝ => z*R) he,congrArg (fun z : ℝ => z*μ) he]

lemma coarse (hl : 3659/10000 ≤ R) : totalD (deficit q) < 1 := by
  have hD := deficit_ok h.pair
  apply hD.coarse (m := m) (a := (1-μ)/4) (fun i => h.pos.le.trans (h.low i))
    (by linarith [h.sumw])
  have hp := h.pos
  have hc := h.cap
  linarith only [hp,hc,h.variance,mul_nonneg hp.le (sub_nonneg.mpr hc),
    mul_nonneg (show 0 ≤ 1-2*μ by linarith) (sub_nonneg.mpr hl)]

end Light
end Five
