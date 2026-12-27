import Uniform
import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
import Mathlib.Tactic.Module

/-! Equality in the three-contact radius bound and its normal form. -/
noncomputable section
namespace Three
open scoped RealInnerProductSpace
open Submodule

def eq0 (r : ℝ) : E := !₂[r,0,0,0]
def eq1 (r : ℝ) : E := !₂[-r/2,1/2,0,0]
def eq2 (r : ℝ) : E := !₂[-r/2,-1/2,0,0]

lemma positions {r : ℝ} (hr : r^2 = 1/3) :
    ‖eq0 r‖^2 = 1/3 ∧ ‖eq1 r‖^2 = 1/3 ∧
    ‖eq0 r - eq1 r‖^2 = 1 ∧ eq0 r + eq1 r + eq2 r = 0 := by
  refine ⟨?_,?_,?_,?_⟩
  · simpa [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four, eq0] using hr
  · simp [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four, eq1]; linarith
  · simp [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four, eq0, eq1]; linarith
  ext i
  fin_cases i <;> simp [eq0,eq1,eq2] <;> ring

lemma translate_sum (p : Fin 3 → E) (w : Fin 3 → ℝ) (c : E)
    (hu : ∑ i, w i = 1) (hs : ∑ i, w i • p i = c) : ∑ i, w i • (p i - c) = 0 := by
  simp only [smul_sub, Finset.sum_sub_distrib, hs, ← Finset.sum_smul, hu, one_smul, sub_self]

lemma equal_weights {p : Fin 3 → E} {w : Fin 3 → ℝ}
    (hu : ∑ i, w i = 1) (hp : ∀ i, 0 < w i) (hs : ∑ i, w i • p i = 0)
    (hr : ∀ i, ‖p i‖^2 = 1/3) (hd : ∀ i j, ‖p i - p j‖^2 ≤ 1) :
    p 0 + p 1 + p 2 = 0 := by
  have hw (j : Fin 3) : w j ≤ 1/3 := by
    have h : ∑ i, w i * ‖p i - p j‖^2 = 2/3 := by
      have hh := congrArg (fun z : E => ⟪z,p j⟫) hs
      simp only [sum_inner, real_inner_smul_left, inner_zero_left] at hh
      simp only [norm_sub_sq_real, hr, Fin.sum_univ_three] at hh hu ⊢
      linarith
    have he : ∑ i, w i * ‖p i - p j‖^2 ≤ ∑ i, (w i - if j = i then w i else 0) := by
      apply Finset.sum_le_sum
      intro i _
      by_cases hj : j = i
      · simp [hj]
      rw [ite_eq_right hj, sub_zero]
      exact mul_le_of_le_one_right (hp i).le (hd i j)
    rw [Finset.sum_sub_distrib, hu] at he
    simp only [Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte] at he
    linarith
  rw [Fin.sum_univ_three] at hu hs
  have he (j : Fin 3) : w j = 1/3 := by
    have a := hw 0
    have b := hw 1
    have c := hw 2
    fin_cases j <;> simp <;> linarith
  rw [he 0, he 1, he 2, ← smul_add, ← smul_add] at hs
  exact (smul_eq_zero.mp hs).resolve_left (by norm_num)

lemma align {p q z : E} {r : ℝ} (hr : r^2 = 1/3)
    (hp : ‖p‖^2 = 1/3) (hq : ‖q‖^2 = 1/3) (hz : ‖z‖^2 = 1/3)
    (hs : p + q + z = 0) :
    ∃ f : E ≃ₗᵢ[ℝ] E, f p = eq0 r ∧ f q = eq1 r ∧ f z = eq2 r := by
  obtain ⟨h0,h1,h01,h2⟩ := positions hr
  have hm : ‖p + q‖^2 = 1/3 := by
    rw [eq_neg_of_add_eq_zero_left hs, norm_neg, hz]
  rw [norm_add_sq_real] at hm
  rw [norm_sub_sq_real] at h01
  let f := (ℝ ∙ (p - eq0 r))ᗮ.reflection
  have hfp : f p = eq0 r := reflection_sub
    ((sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (hp.trans h0.symm))
  let g := (ℝ ∙ (f q - eq1 r))ᗮ.reflection
  have hgq : g (f q) = eq1 r := reflection_sub
    ((sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by rw [f.norm_map,hq,h1]))
  have hgp : g (eq0 r) = eq0 r := by
    apply reflection_mem_subspace_eq_self
    rw [mem_orthogonal_singleton_iff_inner_left]
    have hi := f.inner_map_map p q
    rw [hfp] at hi
    rw [inner_sub_right]
    linarith
  have ht := congrArg (fun u => g (f u)) hs
  simp only [map_add, map_zero, hfp, hgp, hgq] at ht
  exact ⟨f.trans g, by change g (f p) = _; rw [hfp,hgp], hgq,
    add_left_cancel (ht.trans h2.symm)⟩

end Three

noncomputable section
namespace Three

def coord (r : ℝ) (x : E) : Pt :=
  ⟨2/3 - ‖x‖^2 + 2*r*x 0, 2/3 - ‖x‖^2 - r*x 0 + x 1, 2/3 - ‖x‖^2 - r*x 0 - x 1,
    1 - 3 * ‖x‖^2, ⟨Real.sqrt 3 * x 2, Real.sqrt 3 * x 3⟩⟩

lemma coord_slack {r : ℝ} (hr : r^2 = 1/3) (x y : E) :
    slack (coord r x) (coord r y) = 3 - 3 * dist x y ^ 2 := by
  have he : dist x y ^ 2 =
      ‖x‖^2 + ‖y‖^2 - 2 * (x 0*y 0 + x 1*y 1 + x 2*y 2 + x 3*y 3) := by
    simp [dist_eq_norm, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four]; ring
  rw [he]
  simp only [slack, coord, V.dot]
  have h3 := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  linarith only [congrArg (fun z => z*x 0*y 0) hr,
    congrArg (fun z => z*x 2*y 2) h3, congrArg (fun z => z*x 3*y 3) h3]

lemma coord_good {r : ℝ} (hr : r^2 = 1/3) (x : E) (hx : ‖x‖ ≤ r)
    (h0 : dist x (eq0 r) ≤ 1) (h1 : dist x (eq1 r) ≤ 1) (h2 : dist x (eq2 r) ≤ 1) :
    (coord r x).good := by
  have le (p : E) (h : dist x p ≤ 1) : ‖x - p‖^2 ≤ 1 := by
    rw [dist_eq_norm] at h; nlinarith [norm_nonneg (x-p)]
  have a := le _ h0
  have b := le _ h1
  have c := le _ h2
  have h : ‖x‖^2 ≤ 1/3 := by nlinarith [norm_nonneg x]
  refine ⟨?_,?_,?_,by simp only [coord]; linarith,
    by simp only [coord]; linarith [sq_nonneg ‖x‖],?_,?_⟩
  · simp [eq0, coord, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four] at a ⊢
    linarith only [hr,a]
  · simp [eq1, coord, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four] at b ⊢
    linarith only [hr,b]
  · simp [eq2, coord, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four] at c ⊢
    linarith only [hr,c]
  · simp only [coord]; ring
  rw [coord_slack hr,dist_self]; norm_num

theorem frames : Frames := by
  rintro K ⟨hk,hd,c,r,⟨hc,_⟩,hr,p,w,_,hp,hrp,hw,hu,hs⟩
  have unit (x : E) (hx : x ∈ K) (y : E) (hy : y ∈ K) : dist x y ≤ 1 :=
    (Metric.dist_le_diam_of_mem hk.isBounded hx hy).trans hd.le
  let q (i : Fin 3) := p i - c
  have rq (i : Fin 3) : ‖q i‖ ^ 2 = 1/3 := by unfold q; rw [← dist_eq_norm, hrp, hr]
  have dq (i j : Fin 3) : ‖q i - q j‖^2 ≤ 1 := by
    unfold q
    rw [sub_sub_sub_cancel_right, ← dist_eq_norm]
    nlinarith [unit _ (hp i) _ (hp j), dist_nonneg (x := p i) (y := p j)]
  have sum := equal_weights hu hw (translate_sum p w c hu hs) rq dq
  obtain ⟨f,h0,h1,h2⟩ := align hr (rq 0) (rq 1) (rq 2) sum
  let z (x : E) := f (x-c)
  have he (x y : E) : dist (z x) (z y) = dist x y := by unfold z; rw [f.dist_map, dist_sub_right]
  have hgood (x : E) (hx : x ∈ K) : (coord r (z x)).good := by
    apply coord_good hr
    · unfold z; rw [f.norm_map,← dist_eq_norm]; exact hc hx
    · rw [← h0]; exact (he _ _).le.trans (unit x hx _ (hp 0))
    · rw [← h1]; exact (he _ _).le.trans (unit x hx _ (hp 1))
    · rw [← h2]; exact (he _ _).le.trans (unit x hx _ (hp 2))
  have gap (x y : E) :
      slack (coord r (z x)) (coord r (z y)) = 3 - 3 * dist x y ^ 2 := by
    rw [coord_slack hr, he]
  refine ⟨fun x => coord r (z x), ⟨hk.image ?_, ?_, ?_⟩, fun x _ y _ => gap x y⟩
  · unfold coord z; fun_prop
  · rintro _ ⟨x,hx,rfl⟩; exact hgood x hx
  rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩
  rw [gap]
  nlinarith [unit x hx y hy, dist_nonneg (x := x) (y := y)]

theorem endpoint_of_paint (h : ∀ X, Model X → Paint X) : UniformEndpoint :=
  uniform_of_paint frames h

#print axioms endpoint_of_paint
end Three
