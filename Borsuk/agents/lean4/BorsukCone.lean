import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination

/-! # Central-cone lemma (Borsuk, n = 4, low circumradius)

Let u₀, …, u₄ ∈ ℝ⁴ be unit vectors with ⟪u_i, u_j⟫ = -1/4 (i ≠ j): a regular simplex inscribed in the unit sphere.
Cone C_i(c) = {x : ⟪x - c, u_j⟫ ≤ ⟪x - c, u_i⟫ ∀ j}. For x, y ∈ C_i(c): |x - y|² ≤ 5/3 (|x - c|² + |y - c|²); so
C_i(c) ∩ B(c, ρ) has diameter ≤ ρ √(10/3) (equality at edge midpoints), and every K ⊆ B(c, ρ) with ρ² < 3/10 splits
into 5 parts of diameter < 1.

Coordinates: f_k = -u_{k+1} (Gram 1 on the diagonal, -1/4 off it) is a basis; x = Σ a_k f_k; x ∈ C_0(0) ⟺ a ≥ 0
(⟪x, u₀ - u_{k+1}⟫ = 5/4 a_k); |x|² = 5/4 Σ a_k² - (Σ a_k)²/4. Certificate (cone_cert.py):
5/3(|x|² + |y|²) - |x - y|² = 5/6 Σ_k (a_k + b_k - (A + B)/4)² + (A - B)²/24 + 5/6 Σ_k a_k b_k. -/

open scoped InnerProductSpace

namespace BorsukCone

/-- The ambient space ℝ⁴. -/
abbrev E := EuclideanSpace ℝ (Fin 4)

section Cone

variable (u : Fin 5 → E) (hu : ∀ i j, ⟪u i, u j⟫_ℝ = if i = j then 1 else -1/4)
include hu

theorem gram (j k : Fin 4) : ⟪-u j.succ, -u k.succ⟫_ℝ = if j = k then 1 else -1/4 := by
  rw [inner_neg_left, inner_neg_right, neg_neg, hu]
  simp [Fin.succ_inj]

/-- ⟪Σ a_k f_k, f_j⟫ = 5/4 a_j - (Σ a_k)/4. -/
theorem inner_comb (a : Fin 4 → ℝ) (j : Fin 4) :
    ⟪∑ k, a k • (-u k.succ), -u j.succ⟫_ℝ = 5/4 * a j - (∑ k, a k) / 4 := by
  rw [sum_inner]
  simp only [real_inner_smul_left, gram u hu]
  simp only [Fin.sum_univ_four]
  fin_cases j <;> simp <;> ring

/-- ⟪Σ a_k f_k, u₀⟫ = (Σ a_k)/4. -/
theorem inner_comb0 (a : Fin 4 → ℝ) : ⟪∑ k, a k • (-u k.succ), u 0⟫_ℝ = (∑ k, a k) / 4 := by
  rw [sum_inner]
  simp only [real_inner_smul_left, inner_neg_left, hu, Fin.succ_ne_zero, ite_false]
  simp only [Fin.sum_univ_four]
  ring

/-- ‖Σ a_k f_k‖² = 5/4 Σ a_k² - (Σ a_k)²/4. -/
theorem norm_comb (a : Fin 4 → ℝ) :
    ‖∑ k, a k • (-u k.succ)‖ ^ 2 = 5/4 * (∑ k, a k ^ 2) - (∑ k, a k) ^ 2 / 4 := by
  rw [← real_inner_self_eq_norm_sq, sum_inner]
  simp only [real_inner_smul_left]
  have h : ∀ k : Fin 4, ⟪-u k.succ, ∑ i, a i • (-u i.succ)⟫_ℝ = 5/4 * a k - (∑ i, a i) / 4 := fun k => by
    rw [real_inner_comm]; exact inner_comb u hu a k
  simp only [h]
  simp only [Fin.sum_univ_four]
  ring

theorem linIndep : LinearIndependent ℝ (fun k : Fin 4 => -u k.succ) := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have h : ∀ j : Fin 4, 5/4 * g j - (∑ k, g k) / 4 = 0 := fun j => by
    rw [← inner_comb u hu g j, hg, inner_zero_left]
  have h0 := h 0
  have h1 := h 1
  have h2 := h 2
  have h3 := h 3
  simp only [Fin.sum_univ_four] at h0 h1 h2 h3
  fin_cases i <;> simp <;> linarith

theorem coords (x : E) : ∃ a : Fin 4 → ℝ, ∑ k, a k • (-u k.succ) = x := by
  have hspan := (linIndep u hu).span_eq_top_of_card_eq_finrank (by simp)
  have hx : x ∈ Submodule.span ℝ (Set.range (fun k : Fin 4 => -u k.succ)) := by
    rw [hspan]; exact Submodule.mem_top
  exact (Submodule.mem_span_range_iff_exists_fun ℝ).mp hx

/-- Cone coordinates are nonnegative. -/
theorem coord_nonneg (a : Fin 4 → ℝ) (x : E) (hx : ∑ k, a k • (-u k.succ) = x)
    (hcell : ∀ j, ⟪x, u j⟫_ℝ ≤ ⟪x, u 0⟫_ℝ) (k : Fin 4) : 0 ≤ a k := by
  have h1 := hcell k.succ
  have h2 : ⟪x, u k.succ⟫_ℝ = -(5/4 * a k - (∑ i, a i) / 4) := by
    rw [← inner_comb u hu a k, ← hx, inner_neg_right, neg_neg]
  rw [h2, ← hx, inner_comb0 u hu a] at h1
  linarith

/-- **Cone lemma** (apex 0, cone of u₀): |x - y|² ≤ 5/3 (|x|² + |y|²). -/
theorem cone_sq (x y : E) (hx : ∀ j, ⟪x, u j⟫_ℝ ≤ ⟪x, u 0⟫_ℝ) (hy : ∀ j, ⟪y, u j⟫_ℝ ≤ ⟪y, u 0⟫_ℝ) :
    ‖x - y‖ ^ 2 ≤ 5/3 * (‖x‖ ^ 2 + ‖y‖ ^ 2) := by
  obtain ⟨a, ha⟩ := coords u hu x
  obtain ⟨b, hb⟩ := coords u hu y
  have pa := coord_nonneg u hu a x ha hx
  have pb := coord_nonneg u hu b y hb hy
  have hsub : x - y = ∑ k, (a k - b k) • (-u k.succ) := by
    simp only [sub_smul, Finset.sum_sub_distrib, ha, hb]
  rw [hsub, norm_comb u hu, ← ha, ← hb, norm_comb u hu, norm_comb u hu]
  simp only [Fin.sum_univ_four]
  have q0 := mul_nonneg (pa 0) (pb 0)
  have q1 := mul_nonneg (pa 1) (pb 1)
  have q2 := mul_nonneg (pa 2) (pb 2)
  have q3 := mul_nonneg (pa 3) (pb 3)
  linear_combination (5/6) * q0 + (5/6) * q1 + (5/6) * q2 + (5/6) * q3
    + (5/6) * sq_nonneg (a 0 + b 0 - (a 0 + a 1 + a 2 + a 3 + (b 0 + b 1 + b 2 + b 3)) / 4)
    + (5/6) * sq_nonneg (a 1 + b 1 - (a 0 + a 1 + a 2 + a 3 + (b 0 + b 1 + b 2 + b 3)) / 4)
    + (5/6) * sq_nonneg (a 2 + b 2 - (a 0 + a 1 + a 2 + a 3 + (b 0 + b 1 + b 2 + b 3)) / 4)
    + (5/6) * sq_nonneg (a 3 + b 3 - (a 0 + a 1 + a 2 + a 3 + (b 0 + b 1 + b 2 + b 3)) / 4)
    + (1/24) * sq_nonneg (a 0 + a 1 + a 2 + a 3 - (b 0 + b 1 + b 2 + b 3))

end Cone

/-- An explicit regular simplex inscribed in the unit sphere of ℝ⁴:
u₀ = -(1/2)(1,1,1,1), u_k = (√5/2) e_k + ((1 - √5)/8)(1,1,1,1). -/
noncomputable def simplexU : Fin 5 → E :=
  let b : ℝ := (1 - √5) / 8
  ![!₂[-1/2, -1/2, -1/2, -1/2], !₂[√5/2 + b, b, b, b], !₂[b, √5/2 + b, b, b], !₂[b, b, √5/2 + b, b],
    !₂[b, b, b, √5/2 + b]]

theorem simplexU_gram (i j : Fin 5) : ⟪simplexU i, simplexU j⟫_ℝ = if i = j then 1 else -1/4 := by
  have h5 : √5 * √5 = 5 := Real.mul_self_sqrt (by norm_num)
  rw [EuclideanSpace.inner_eq_star_dotProduct]
  fin_cases i <;> fin_cases j <;>
    simp [simplexU, dotProduct, Fin.sum_univ_four] <;>
    linarith [h5]

end BorsukCone

#print axioms BorsukCone.cone_sq
#print axioms BorsukCone.simplexU_gram

/-! ## Cones with apex c, all indices -/

namespace BorsukCone

/-- Cone with apex c around u_i: the points whose largest ⟪x - c, u_j⟫ is attained at j = i. -/
def cone (u : Fin 5 → E) (c : E) (i : Fin 5) : Set E := {x | ∀ j, ⟪x - c, u j⟫_ℝ ≤ ⟪x - c, u i⟫_ℝ}

theorem cone_cover (u : Fin 5 → E) (c x : E) : ∃ i, x ∈ cone u c i := by
  obtain ⟨i, hi⟩ := Finite.exists_max (fun j => ⟪x - c, u j⟫_ℝ)
  exact ⟨i, hi⟩

section General

variable (u : Fin 5 → E) (hu : ∀ i j, ⟪u i, u j⟫_ℝ = if i = j then 1 else -1/4)
include hu

theorem gram_swap (i : Fin 5) : ∀ a b, ⟪u (Equiv.swap 0 i a), u (Equiv.swap 0 i b)⟫_ℝ = if a = b then 1 else -1/4 :=
  fun a b => by rw [hu]; simp [(Equiv.swap 0 i).injective.eq_iff]

/-- **Cone lemma**, any apex and index: |x - y|² ≤ 5/3 (|x - c|² + |y - c|²). -/
theorem cone_dist_sq (c : E) (i : Fin 5) (x y : E) (hx : x ∈ cone u c i) (hy : y ∈ cone u c i) :
    dist x y ^ 2 ≤ 5/3 * (dist x c ^ 2 + dist y c ^ 2) := by
  have h := cone_sq (fun j => u (Equiv.swap 0 i j)) (gram_swap u hu i) (x - c) (y - c)
    (fun j => by simp only [Equiv.swap_apply_left]; exact hx _)
    (fun j => by simp only [Equiv.swap_apply_left]; exact hy _)
  rw [sub_sub_sub_cancel_right] at h
  rwa [dist_eq_norm, dist_eq_norm, dist_eq_norm]

/-- Cone ∩ ball has diameter ≤ ρ √(10/3). -/
theorem cone_ball_diam_le (c : E) (ρ : ℝ) (hρ : 0 ≤ ρ) (i : Fin 5) :
    Metric.diam (cone u c i ∩ Metric.closedBall c ρ) ≤ ρ * √(10/3) := by
  apply Metric.diam_le_of_forall_dist_le (by positivity)
  rintro x ⟨hx, hxb⟩ y ⟨hy, hyb⟩
  have h := cone_dist_sq u hu c i x y hx hy
  rw [Metric.mem_closedBall] at hxb hyb
  have hx2 : dist x c ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ dist_nonneg hxb 2
  have hy2 : dist y c ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ dist_nonneg hyb 2
  have hs : (ρ * √(10/3)) ^ 2 = 10/3 * ρ ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num)]; ring
  rw [← sq_le_sq₀ dist_nonneg (by positivity), hs]
  linarith

/-- Cone coordinates ≥ 0 give points of the cone (apex 0, index 0). -/
theorem mem_cone_of_coord (a : Fin 4 → ℝ) (ha : ∀ k, 0 ≤ a k) :
    ∀ j, ⟪∑ k, a k • (-u k.succ), u j⟫_ℝ ≤ ⟪∑ k, a k • (-u k.succ), u 0⟫_ℝ := by
  intro j
  rw [inner_comb0 u hu a]
  refine Fin.cases ?_ (fun k => ?_) j
  · rw [inner_comb0 u hu a]
  · have h2 : ⟪∑ k, a k • (-u k.succ), u k.succ⟫_ℝ = -(5/4 * a k - (∑ i, a i) / 4) := by
      rw [← inner_comb u hu a k, inner_neg_right, neg_neg]
    rw [h2]
    linarith [ha k]

/-- **Central-cone lemma (exact).** For ρ ≥ 0, cone ∩ ball has diameter exactly ρ √(10/3), attained by the
points c + ρ√(2/3)(f₀ + f₁), c + ρ√(2/3)(f₂ + f₃) (f_k = -u_{k+1} after relabelling). -/
theorem cone_ball_diam_eq (c : E) (ρ : ℝ) (hρ : 0 ≤ ρ) (i : Fin 5) :
    Metric.diam (cone u c i ∩ Metric.closedBall c ρ) = ρ * √(10/3) := by
  refine le_antisymm (cone_ball_diam_le u hu c ρ hρ i) ?_
  set v : Fin 5 → E := fun j => u (Equiv.swap 0 i j) with hv
  have hv' := gram_swap u hu i
  set s : ℝ := ρ * √(2/3) with hs
  have hs2 : s ^ 2 = 2/3 * ρ ^ 2 := by rw [hs, mul_pow, Real.sq_sqrt (by norm_num)]; ring
  let a : Fin 4 → ℝ := ![s, s, 0, 0]
  let b : Fin 4 → ℝ := ![0, 0, s, s]
  have hs0 : 0 ≤ s := by positivity
  have ha : ∀ k, 0 ≤ a k := fun k => by fin_cases k <;> simp [a, hs0]
  have hb : ∀ k, 0 ≤ b k := fun k => by fin_cases k <;> simp [b, hs0]
  set x : E := c + ∑ k, a k • (-v k.succ) with hx
  set y : E := c + ∑ k, b k • (-v k.succ) with hy
  have hmem : ∀ z : E, (∀ j, ⟪z - c, v j⟫_ℝ ≤ ⟪z - c, v 0⟫_ℝ) → z ∈ cone u c i := fun z hz j => by
    have := hz (Equiv.swap 0 i j)
    simpa [hv, Equiv.swap_apply_self, Equiv.swap_apply_left] using this
  have hxc : x ∈ cone u c i := hmem x (by
    rw [hx, add_sub_cancel_left]; exact mem_cone_of_coord v hv' a ha)
  have hyc : y ∈ cone u c i := hmem y (by
    rw [hy, add_sub_cancel_left]; exact mem_cone_of_coord v hv' b hb)
  have hxn : dist x c = ρ := by
    have h1 : dist x c ^ 2 = ρ ^ 2 := by
      rw [dist_eq_norm, hx, add_sub_cancel_left, norm_comb v hv' a]
      simp only [Fin.sum_univ_four, a]
      simp
      nlinarith [hs2]
    rwa [sq_eq_sq₀ dist_nonneg hρ] at h1
  have hyn : dist y c = ρ := by
    have h1 : dist y c ^ 2 = ρ ^ 2 := by
      rw [dist_eq_norm, hy, add_sub_cancel_left, norm_comb v hv' b]
      simp only [Fin.sum_univ_four, b]
      simp
      nlinarith [hs2]
    rwa [sq_eq_sq₀ dist_nonneg hρ] at h1
  have hxy : dist x y = ρ * √(10/3) := by
    have hsub : x - y = ∑ k, (a k - b k) • (-v k.succ) := by
      rw [hx, hy, add_sub_add_left_eq_sub]
      simp only [sub_smul, Finset.sum_sub_distrib]
    have h1 : dist x y ^ 2 = (ρ * √(10/3)) ^ 2 := by
      have hr : (ρ * √(10/3)) ^ 2 = 10/3 * ρ ^ 2 := by rw [mul_pow, Real.sq_sqrt (by norm_num)]; ring
      rw [hr, dist_eq_norm, hsub, norm_comb v hv']
      simp only [Fin.sum_univ_four, a, b]
      simp
      nlinarith [hs2]
    rwa [sq_eq_sq₀ dist_nonneg (by positivity)] at h1
  have hbdd : Bornology.IsBounded (cone u c i ∩ Metric.closedBall c ρ) :=
    Metric.isBounded_closedBall.subset Set.inter_subset_right
  rw [← hxy]
  exact Metric.dist_le_diam_of_mem hbdd ⟨hxc, Metric.mem_closedBall.mpr hxn.le⟩
    ⟨hyc, Metric.mem_closedBall.mpr hyn.le⟩

end General

/-- **Low regime (r < 3/10).** Every K ⊆ B(c, ρ) with ρ² < 3/10 splits into the 5 cones of an inscribed regular
simplex; each part has diameter ≤ ρ√(10/3) < 1. -/
theorem low_regime (K : Set E) (c : E) (ρ : ℝ) (hK : K ⊆ Metric.closedBall c ρ) (hρ : ρ ^ 2 < 3/10) :
    ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1 := by
  refine ⟨cone simplexU c, fun x _ => Set.mem_iUnion.mpr (cone_cover simplexU c x), fun i => ?_⟩
  have hK' : K ⊆ Metric.closedBall c |ρ| := hK.trans (Metric.closedBall_subset_closedBall (le_abs_self ρ))
  have h1 := cone_ball_diam_le simplexU simplexU_gram c |ρ| (abs_nonneg ρ) i
  have h2 : Metric.diam (cone simplexU c i ∩ K) ≤ Metric.diam (cone simplexU c i ∩ Metric.closedBall c |ρ|) :=
    Metric.diam_mono (Set.inter_subset_inter_right _ hK') (Metric.isBounded_closedBall.subset Set.inter_subset_right)
  have h3 : |ρ| * √(10/3) < 1 := by
    have hsq : (|ρ| * √(10/3)) ^ 2 < 1 ^ 2 := by
      rw [mul_pow, sq_abs, Real.sq_sqrt (by norm_num)]; nlinarith
    exact (pow_lt_pow_iff_left₀ (by positivity) zero_le_one two_ne_zero).mp hsq
  linarith

end BorsukCone

#print axioms BorsukCone.cone_ball_diam_eq
#print axioms BorsukCone.low_regime
