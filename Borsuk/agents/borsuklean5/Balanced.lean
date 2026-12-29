import Completion

/-! One completion, all planes. Only the support value needs continuity. -/
namespace Balanced
open Set Metric
open scoped RealInnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {D R : ℝ} {K X : Set E} {c : E}

lemma maxf (hc : c ∈ K) (hk : IsCompact K) (hR : 0 ≤ R) (hb : K ⊆ closedBall c R) :
    ∃ f : E → ℝ, Continuous f ∧ ∀ e, ∃ p ∈ K, f e = ⟪p-c,e⟫ ∧
      ∀ x ∈ K, ⟪x-c,e⟫ ≤ f e := by
  have aux (e : E) := hk.exists_isMaxOn (f := fun x => ⟪x-c,e⟫) ⟨c,hc⟩ (by fun_prop)
  choose p hp h using aux
  let f (e : E) := ⟪p e - c,e⟫
  have upper (e u : E) : f e - f u ≤ R * dist e u := by
    have hu : ⟪p e-c,u⟫ ≤ f u := h u (hp e)
    have h₁ : ‖p e-c‖ ≤ R := by rw [← dist_eq_norm];exact hb (hp e)
    have h₂ := (real_inner_le_norm (p e-c) (e-u)).trans (mul_le_mul_of_nonneg_right h₁ (norm_nonneg _))
    rw [inner_sub_right, ← dist_eq_norm] at h₂
    change ⟪p e-c,e⟫ - f u ≤ _
    linarith only [hu,h₂]
  refine ⟨f,?_,fun e => ⟨p e,hp e,rfl,fun _ hx => h e hx⟩⟩
  apply LipschitzWith.continuous (K := ⟨R,hR⟩)
  apply LipschitzWith.of_dist_le_mul
  intro e u
  rw [Real.dist_eq]
  have h' := upper u e
  rw [dist_comm] at h'
  exact abs_le.mpr ⟨by change -(R * dist e u) ≤ _;linarith,upper _ _⟩

lemma even_direction [FiniteDimensional ℝ E] (U : Submodule ℝ E)
    (hu : Module.finrank ℝ U = 2) {f : E → ℝ} (hf : Continuous f) :
    ∃ e ∈ U, ‖e‖ = 1 ∧ f e = f (-e) := by
  have hr : 1 < Module.rank ℝ U := by rw [← Module.finrank_eq_rank,hu];norm_num
  have hs := isPathConnected_sphere hr (0 : U) (show (0:ℝ) ≤ 1 by norm_num)
  let g (x : U) := f x
  have hg : Continuous g := hf.comp continuous_subtype_val
  obtain ⟨x,hx⟩ := hs.nonempty
  have hn : -x ∈ sphere (0 : U) 1 := by simpa [mem_sphere] using hx
  have sign : ∃ a ∈ sphere (0 : U) 1, g a ≤ g (-a) := by
    rcases le_total (g x) (g (-x)) with h|h
    · exact ⟨x,hx,h⟩
    exact ⟨-x,hn,by simpa using h⟩
  obtain ⟨a,ha,hle⟩ := sign
  have hn' : -a ∈ sphere (0 : U) 1 := by simpa [mem_sphere] using ha
  obtain ⟨e,he,eq⟩ := hs.isConnected.isPreconnected.intermediate_value₂ ha hn' hg.continuousOn
    (hg.comp continuous_neg).continuousOn hle (by simpa using hle)
  exact ⟨e,e.property,show ‖e‖ = 1 by simpa [mem_sphere] using he,eq⟩

def Pair (K : Set E) (c : E) (D R : ℝ) (e m : E) : Prop :=
  ‖e‖ = 1 ∧ ⟪m,e⟫ = 0 ∧ ‖m‖^2 ≤ R^2-D^2/4 ∧
    c+m+(D/2) • e ∈ K ∧ c+m-(D/2) • e ∈ K

lemma Full.pair [FiniteDimensional ℝ E] (h : Full D K) (hc : c ∈ K) (hk : IsCompact K)
    (hd : 0 < D) (hb : K ⊆ closedBall c R) (U : Submodule ℝ E)
    (hu : Module.finrank ℝ U = 2) : ∃ e ∈ U, ∃ m, Pair K c D R e m := by
  have hR : 0 ≤ R := (dist_nonneg (x := c) (y := c)).trans (hb hc)
  obtain ⟨f,hf,hs⟩ := maxf hc hk hR hb
  obtain ⟨e,hU,he,eq⟩ := even_direction U hu hf
  obtain ⟨p,hp,hf₁,h₁⟩ := hs e
  obtain ⟨q,hq,hf₂,h₂⟩ := hs (-e)
  have ho : p - D • e ∈ K := h.opposite hd he hp (by
    intro x hx
    have h' := h₁ x hx
    rw [hf₁, inner_sub_left, inner_sub_left] at h'
    linarith)
  have h₃ := h₂ _ ho
  rw [hf₂,inner_neg_right,inner_neg_right,inner_sub_left,inner_sub_left,inner_sub_left,
    real_inner_smul_left, real_inner_self_eq_norm_sq,he] at h₃
  have h₄ := real_inner_le_norm (p-q) e
  rw [inner_sub_left,he,← dist_eq_norm] at h₄
  rw [hf₁,hf₂,inner_neg_right,inner_sub_left,inner_sub_left] at eq
  have half : ⟪p-c,e⟫ = D/2 := by rw [inner_sub_left];linarith [h.bound _ hp _ hq]
  let m := p-c-(D/2) • e
  have plus : c+m+(D/2) • e = p := by unfold m;abel
  have minus : c+m-(D/2) • e = p-D • e := by unfold m;module
  refine ⟨e,hU,m,he,?_,?_,plus.symm ▸ hp,minus.symm ▸ ho⟩
  · unfold m
    rw [inner_sub_left,real_inner_smul_left,real_inner_self_eq_norm_sq,he,half]
    ring
  have hi := pow_le_pow_left₀ (dist_nonneg (x := p) (y := c)) (mem_closedBall.mp (hb hp)) 2
  rw [dist_eq_norm] at hi
  unfold m
  rw [norm_sub_sq_real,real_inner_smul_right,half,norm_smul,Real.norm_eq_abs,
    abs_of_pos (half_pos hd),he]
  linarith

theorem balanced [FiniteDimensional ℝ E] (hx : IsCompact X) (hd : diam X = D) (hD : 0 < D)
    (hc : X ⊆ closedBall c R) (hR : D/2 ≤ R) (hu : R ≤ D) :
    ∃ K : Set E, X ⊆ K ∧ IsCompact K ∧ diam K = D ∧ K ⊆ closedBall c R ∧
      ∀ U : Submodule ℝ E, Module.finrank ℝ U = 2 → ∃ e ∈ U, ∃ m, Pair K c D R e m := by
  obtain ⟨K,hx,hc,hk,hd,hb,h⟩ := completion hx hd hD hc hR hu
  exact ⟨K,hx,hk,hd,hb,h.pair hc hk hD hb⟩

#print axioms balanced
end Balanced
