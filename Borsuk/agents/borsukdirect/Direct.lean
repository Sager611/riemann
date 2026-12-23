import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

open scoped BigOperators RealInnerProductSpace
open Finset

namespace Direct

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- A diametric triangle in the unit ball is centred at its centre. -/
theorem triangle_sum_zero {x y z : E} (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) (hz : ‖z‖ ≤ 1)
    (hxy : ‖x-y‖^2 = 3) (hxz : ‖x-z‖^2 = 3) (hyz : ‖y-z‖^2 = 3) : x+y+z = 0 := by
  have h : ‖x+y+z‖^2 + ‖x-y‖^2 + ‖x-z‖^2 + ‖y-z‖^2 =
      3 * (‖x‖^2 + ‖y‖^2 + ‖z‖^2) := by
    rw [norm_add_sq_real (x+y) z, norm_add_sq_real x y, inner_add_left,
      norm_sub_sq_real x y, norm_sub_sq_real x z, norm_sub_sq_real y z]
    ring
  have hu (p : E) (hp : ‖p‖ ≤ 1) : ‖p‖^2 ≤ 1 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hp) (by positivity : 0 ≤ 1+‖p‖)]
  rw [hxy, hxz, hyz] at h
  have hsq : ‖x+y+z‖^2 = 0 :=
    le_antisymm (by linarith [hu x hx, hu y hy, hu z hz]) (sq_nonneg _)
  exact norm_eq_zero.mp ((pow_eq_zero_iff (by decide : (2 : ℕ) ≠ 0)).mp hsq)

/-- In particular, a diameter edge cannot lie in two different triangles. -/
theorem unique_triangle {x y z w : E}
    (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) (hz : ‖z‖ ≤ 1) (hw : ‖w‖ ≤ 1)
    (hxy : ‖x-y‖^2 = 3) (hxz : ‖x-z‖^2 = 3) (hyz : ‖y-z‖^2 = 3)
    (hxw : ‖x-w‖^2 = 3) (hyw : ‖y-w‖^2 = 3) : z = w :=
  add_left_cancel ((triangle_sum_zero hx hy hz hxy hxz hyz).trans
    (triangle_sum_zero hx hy hw hxy hxw hyw).symm)

theorem same_half {r s h k : ℝ}
    (hh : 0 ≤ h) (hk : 0 ≤ k) (hr0 : r^2 ≤ 11/18) (hs0 : s^2 ≤ 11/18)
    (hr1 : r^2+h^2 ≤ 1) (hs1 : s^2+k^2 ≤ 1) :
    (r+s)^2 + (h-k)^2 ≤ 17/6 := by
  rcases le_total h k with hhk | hkh
  · nlinarith [mul_nonneg hh (by linarith : 0 ≤ 2*k-h), sq_nonneg (r-s)]
  · nlinarith [mul_nonneg hk (by linarith : 0 ≤ 2*h-k), sq_nonneg (r-s)]

theorem cap_moved_anchor {s u q : ℝ} (hs : 3/4 ≤ s)
    (h : s^2+u^2 ≤ 1) (hq2 : q^2 ≤ 15/16) :
    2 - s/2 + 2*(u*q) ≤ 35/12 := by
  have hu2 : u^2 ≤ 7/16 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hs) (by linarith : 0 ≤ s+3/4)]
  have huq2 : (u*q)^2 ≤ 105/256 := by
    calc
      (u*q)^2 = u^2*q^2 := by ring
      _ ≤ (7/16:ℝ)*(15/16) := mul_le_mul hu2 hq2 (sq_nonneg _) (by norm_num)
      _ = 105/256 := by norm_num
  have huq : u*q ≤ 31/48 := by
    by_contra! hn
    have hm := mul_pos (sub_pos.mpr hn) (by linarith : 0 < u*q+31/48)
    nlinarith
  linarith

theorem larger_row {L t m₀ m₁ m₂ : ℝ} (hL : L ≤ 3/4) (ht : t = (1-L)/2)
    (h₀ : m₀ ≤ t) (hs : m₀+m₁+m₂ = 0) :
    2 + L - 2*max m₁ m₂ ≤ 23/8 := by
  have h₁ := le_max_left m₁ m₂
  have h₂ := le_max_right m₁ m₂
  linarith

theorem hex_support {p q c : ℝ} (hp : p ≤ 1/4) (hq : q ≤ 1/2-p)
    (hc : 0 ≤ c) (hc' : c ≤ 5/6) :
    2 + 2*(p+c*q) ≤ 35/12 := by
  nlinarith [mul_nonneg hc (sub_nonneg.mpr hq),
    mul_nonneg (by linarith : 0 ≤ 1-c) (sub_nonneg.mpr hp)]

theorem hex_radius {p q t : ℝ} (hp : 0 ≤ p) (hp' : p ≤ 2*t/3)
    (hq : 0 ≤ q) (hq' : q ≤ 4*t/3-p) :
    3*p^2+q^2 ≤ (4*t/3)^2 := by
  nlinarith [mul_nonneg hp (sub_nonneg.mpr hp'),
    mul_nonneg (sub_nonneg.mpr hq') (by linarith : 0 ≤ 4*t/3-p+q)]

theorem paired_horizontal {s c r : ℝ} (hs : 0 ≤ s) (hc : 0 ≤ c) (hc' : c^2 = 1/3)
    (hs' : s ≤ c) (hr : 0 ≤ r) (hr' : r ≤ 1/2-s*c) :
    1/4+s^2+r^2 ≤ 11/18 := by
  have hp : s^2 ≤ s*c := by nlinarith [mul_nonneg hs (sub_nonneg.mpr hs')]
  have hpc : s*c ≤ 1/3 := by nlinarith [mul_nonneg hc (sub_nonneg.mpr hs')]
  have hpsc : (1/2-s*c)^2 = 1/4-s*c+s^2/3 := by
    calc
      (1/2-s*c)^2 = 1/4-s*c+s^2*c^2 := by ring
      _ = 1/4-s*c+s^2/3 := by rw [hc']; ring
  have hrr : r^2 ≤ (1/2-s*c)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hr') (by linarith : 0 ≤ 1/2-s*c+r)]
  linarith

/-- Triangle inequality for barycentric displacements with a positive short-pair mass. -/
theorem weighted_gap {ι G : Type*} [NormedAddCommGroup G] [NormedSpace ℝ G]
    (s : Finset ι) (w : ι → ℝ) (v : ι → G) (P : ι → Prop) [DecidablePred P]
    {D gap m : ℝ} (hg : 0 ≤ gap)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (hm : m ≤ ∑ i ∈ s.filter P, w i)
    (hD : ∀ i ∈ s, ‖v i‖ ≤ D)
    (hG : ∀ i ∈ s, P i → ‖v i‖ ≤ D-gap) :
    ‖∑ i ∈ s, w i • v i‖ ≤ D-gap*m := by
  calc
    _ ≤ ∑ i ∈ s, ‖w i • v i‖ := norm_sum_le _ _
    _ = ∑ i ∈ s, w i * ‖v i‖ := by
      apply sum_congr rfl
      intro i hi
      rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (hw i hi)]
    _ ≤ ∑ i ∈ s, (w i * D - if P i then w i * gap else 0) := by
      apply sum_le_sum
      intro i hi
      by_cases h : P i
      · simp only [h, ite_true, ← mul_sub]
        exact mul_le_mul_of_nonneg_left (hG i hi h) (hw i hi)
      · simp only [h, ite_false, sub_zero]
        exact mul_le_mul_of_nonneg_left (hD i hi) (hw i hi)
    _ = D - (∑ i ∈ s.filter P, w i) * gap := by
      rw [sum_sub_distrib, ← sum_mul, hs, one_mul, ← sum_filter, sum_mul]
    _ ≤ D-gap*m := by
      rw [mul_comm gap m]
      linarith [mul_le_mul_of_nonneg_right hm hg]

/-- The product of two same-label barycentric masses survives in the distance bound. -/
theorem barycentric_gap {ι κ G : Type*} [NormedAddCommGroup G] [NormedSpace ℝ G]
    (s : Finset ι) (t : Finset κ) (u : ι → ℝ) (v : κ → ℝ)
    (a : ι → G) (b : κ → G) (P : ι → Prop) (Q : κ → Prop)
    [DecidablePred P] [DecidablePred Q] {D gap : ℝ} (hg : 0 ≤ gap)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ j ∈ t, 0 ≤ v j)
    (hs : ∑ i ∈ s, u i = 1) (ht : ∑ j ∈ t, v j = 1)
    (hP : 1/6 ≤ ∑ i ∈ s.filter P, u i) (hQ : 1/6 ≤ ∑ j ∈ t.filter Q, v j)
    (hD : ∀ i ∈ s, ∀ j ∈ t, ‖a i-b j‖ ≤ D)
    (hG : ∀ i ∈ s, ∀ j ∈ t, P i → Q j → ‖a i-b j‖ ≤ D-gap) :
    ‖(∑ i ∈ s, u i • a i) - (∑ j ∈ t, v j • b j)‖ ≤ D-gap/36 := by
  have hi (i : ι) : ∑ j ∈ t, (u i*v j) • (a i-b j) =
      u i • (a i - ∑ j ∈ t, v j • b j) := by
    simp_rw [mul_smul, ← smul_sum, smul_sub, sum_sub_distrib, ← sum_smul, ht, one_smul, smul_sub]
  have hd : ∑ p ∈ s.product t, (u p.1*v p.2) • (a p.1-b p.2) =
      (∑ i ∈ s, u i • a i) - (∑ j ∈ t, v j • b j) := by
    calc
      _ = ∑ i ∈ s, ∑ j ∈ t, (u i*v j) • (a i-b j) :=
        Finset.sum_product s t (fun p => (u p.1*v p.2) • (a p.1-b p.2))
      _ = _ := by simp_rw [hi, smul_sub, sum_sub_distrib, ← sum_smul, hs, one_smul]
  have prod_mass (s' : Finset ι) (t' : Finset κ) :
      ∑ p ∈ s'.product t', u p.1*v p.2 = (∑ i ∈ s', u i)*(∑ j ∈ t', v j) := by
    calc
      _ = ∑ i ∈ s', ∑ j ∈ t', u i*v j := Finset.sum_product s' t' (fun p => u p.1*v p.2)
      _ = _ := by simp_rw [← mul_sum, ← sum_mul]
  have hfilter : (s.product t).filter (fun p => P p.1 ∧ Q p.2) =
      (s.filter P).product (t.filter Q) := by
    ext p
    constructor
    · intro h
      obtain ⟨hp, hpP, hpQ⟩ := mem_filter.mp h
      obtain ⟨hps, hpt⟩ := mem_product.mp hp
      exact mem_product.mpr ⟨mem_filter.mpr ⟨hps, hpP⟩, mem_filter.mpr ⟨hpt, hpQ⟩⟩
    · intro h
      obtain ⟨hp, hq⟩ := mem_product.mp h
      obtain ⟨hps, hpP⟩ := mem_filter.mp hp
      obtain ⟨hpt, hpQ⟩ := mem_filter.mp hq
      exact mem_filter.mpr ⟨mem_product.mpr ⟨hps, hpt⟩, hpP, hpQ⟩
  have hmass : 1/36 ≤ ∑ p ∈ (s.product t).filter (fun p => P p.1 ∧ Q p.2), u p.1*v p.2 := by
    rw [hfilter, prod_mass]
    have h := mul_le_mul hP hQ (by norm_num : 0 ≤ (1/6 : ℝ)) (by linarith : 0 ≤ ∑ i ∈ s.filter P, u i)
    norm_num at h
    exact h
  have hw (p : ι × κ) (hp : p ∈ s.product t) : 0 ≤ u p.1*v p.2 :=
    mul_nonneg (hu _ (mem_product.mp hp).1) (hv _ (mem_product.mp hp).2)
  have hnorm (p : ι × κ) (hp : p ∈ s.product t) : ‖a p.1-b p.2‖ ≤ D :=
    hD _ (mem_product.mp hp).1 _ (mem_product.mp hp).2
  have hnorm' (p : ι × κ) (hp : p ∈ s.product t) (hb : P p.1 ∧ Q p.2) :
      ‖a p.1-b p.2‖ ≤ D-gap :=
    hG _ (mem_product.mp hp).1 _ (mem_product.mp hp).2 hb.1 hb.2
  have hh := weighted_gap (s.product t) (fun p => u p.1*v p.2) (fun p => a p.1-b p.2)
    (fun p => P p.1 ∧ Q p.2) hg hw (by rw [prod_mass, hs, ht, one_mul]) hmass hnorm hnorm'
  rw [← hd]
  rw [show gap/36 = gap*(1/36) by ring]
  exact hh

#print axioms unique_triangle
#print axioms same_half
#print axioms cap_moved_anchor
#print axioms larger_row
#print axioms hex_support
#print axioms hex_radius
#print axioms paired_horizontal
#print axioms barycentric_gap
end Direct
