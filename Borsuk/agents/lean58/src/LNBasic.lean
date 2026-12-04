import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Analysis.Convex.Caratheodory
import Mathlib.LinearAlgebra.AffineSpace.FiniteDimensional
import Mathlib.Analysis.Convex.StdSimplex
import Mathlib.Analysis.LocallyConvex.Separation
import Mathlib.Algebra.Order.Chebyshev
import Mathlib.Tactic.LinearCombination

/-! # Borsuk's conjecture in ℝⁿ: statement and reductions (agent lean58)

Dimension-generic versions of the n = 4 reductions of agents/lean4/Borsuk4Obligations.lean:
* scaling and closure (borsukN_of_norm, borsukN_iff_unit);
* smallest enclosing ball (exists_minBall), centre in the hull of the contacts (centerInHull);
* Jung identity and bound, contact normal form (m ≤ n + 1 affinely independent contacts, 2R² ≤ 1 - 1/m),
  Jung's theorem R² ≤ n/(2(n+1)) and its equality case (a unit regular simplex in K). -/

open scoped InnerProductSpace

namespace Borsuk58

/-- The ambient space ℝⁿ. -/
abbrev E (n : ℕ) := EuclideanSpace ℝ (Fin n)

/-- **Borsuk's conjecture in ℝⁿ**: every bounded K ⊂ ℝⁿ with diam K > 0 is covered by n + 1 sets whose traces on K
have diameter < diam K. -/
def BorsukN (n : ℕ) : Prop := ∀ K : Set (E n), Bornology.IsBounded K → 0 < Metric.diam K →
  ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < Metric.diam K

/-- K splits into n + 1 parts of diameter < 1. -/
def Splits (n : ℕ) (K : Set (E n)) : Prop :=
  ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1

/-- Normalised form: compact sets of diameter ≤ 1 split. -/
def NormN (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K ≤ 1 → Splits n K

/-- (c, R) is a smallest enclosing ball of K. -/
def IsMinBall {n : ℕ} (K : Set (E n)) (c : E n) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'

variable {n : ℕ}

/-! ## 1. Scaling and closure -/

/-- Borsuk(n) follows from its normalised form (compact, diameter ≤ 1). -/
theorem borsukN_of_norm (h : NormN n) : BorsukN n := by
  intro K hK hd
  set d := Metric.diam K with hd_def
  have hdist : ∀ x y : E n, dist (d⁻¹ • x) (d⁻¹ • y) = d⁻¹ * dist x y := fun x y => by
    rw [dist_smul₀, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hd)]
  set K' : Set (E n) := (fun x => d⁻¹ • x) '' closure K with hK'
  have hK'c : IsCompact K' := hK.isCompact_closure.image (continuous_const_smul _)
  have hcl : ∀ x ∈ closure K, ∀ y ∈ closure K, dist x y ≤ d := fun x hx y hy => by
    rw [hd_def, ← Metric.diam_closure]
    exact Metric.dist_le_diam_of_mem hK.closure hx hy
  have hK'd : Metric.diam K' ≤ 1 := by
    apply Metric.diam_le_of_forall_dist_le zero_le_one
    rintro _ ⟨x, hx, rfl⟩ _ ⟨y, hy, rfl⟩
    rw [hdist]
    calc d⁻¹ * dist x y ≤ d⁻¹ * d := mul_le_mul_of_nonneg_left (hcl x hx y hy) (inv_pos.mpr hd).le
      _ = 1 := inv_mul_cancel₀ hd.ne'
  obtain ⟨A', hcov, hdiam⟩ := h K' hK'c hK'd
  refine ⟨fun i => {x | d⁻¹ • x ∈ A' i}, fun x hx => ?_, fun i => ?_⟩
  · obtain ⟨i, hi⟩ := Set.mem_iUnion.mp (hcov ⟨x, subset_closure hx, rfl⟩)
    exact Set.mem_iUnion.mpr ⟨i, hi⟩
  · have hb : Bornology.IsBounded (A' i ∩ K') := hK'c.isBounded.subset Set.inter_subset_right
    have key : Metric.diam ({x | d⁻¹ • x ∈ A' i} ∩ K) ≤ d * Metric.diam (A' i ∩ K') := by
      apply Metric.diam_le_of_forall_dist_le (mul_nonneg hd.le Metric.diam_nonneg)
      rintro x ⟨hxA, hxK⟩ y ⟨hyA, hyK⟩
      have h1 := Metric.dist_le_diam_of_mem hb ⟨hxA, x, subset_closure hxK, rfl⟩
        ⟨hyA, y, subset_closure hyK, rfl⟩
      rw [hdist] at h1
      calc dist x y = d * (d⁻¹ * dist x y) := by field_simp
        _ ≤ d * Metric.diam (A' i ∩ K') := mul_le_mul_of_nonneg_left h1 hd.le
    calc _ ≤ d * Metric.diam (A' i ∩ K') := key
      _ < d * 1 := mul_lt_mul_of_pos_left (hdiam i) hd
      _ = d := mul_one d

/-- The unit-diameter form suffices for the normalised form. -/
theorem norm_of_unit (h : ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → Splits n K) : NormN n := by
  intro K hK hd
  rcases K.eq_empty_or_nonempty with rfl | _
  · exact ⟨fun _ => ∅, Set.empty_subset _, fun i => by simp⟩
  rcases hd.lt_or_eq with hlt | heq
  · exact ⟨fun _ => Set.univ, fun x _ => Set.mem_iUnion.mpr ⟨0, Set.mem_univ x⟩,
      fun i => by rw [Set.univ_inter]; exact hlt⟩
  · exact h K hK heq

/-- Borsuk(n) gives every compact set of diameter 1 a split. -/
theorem unit_of_borsukN (h : BorsukN n) : ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → Splits n K := by
  intro K hK hd
  obtain ⟨A, hA, hAd⟩ := h K hK.isBounded (by rw [hd]; exact one_pos)
  exact ⟨A, hA, fun i => by rw [← hd]; exact hAd i⟩

/-- **Reduction to compact sets of diameter 1.** -/
theorem borsukN_iff_unit : BorsukN n ↔ ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → Splits n K :=
  ⟨unit_of_borsukN, fun h => borsukN_of_norm (norm_of_unit h)⟩

/-! ## 2. Smallest enclosing ball -/

/-- Every nonempty compact K ⊂ ℝⁿ has a smallest enclosing ball. -/
theorem exists_minBall (K : Set (E n)) (hK : IsCompact K) (hne : K.Nonempty) : ∃ c R, IsMinBall K c R := by
  let g : E n → ℝ := fun c => sSup ((fun x => dist x c) '' K)
  have hbdd : ∀ c, BddAbove ((fun x => dist x c) '' K) := fun c =>
    (hK.image (continuous_id.dist continuous_const)).isBounded.bddAbove
  have hle : ∀ c, ∀ x ∈ K, dist x c ≤ g c := fun c x hx => le_csSup (hbdd c) (Set.mem_image_of_mem _ hx)
  have hge : ∀ c R, (∀ x ∈ K, dist x c ≤ R) → g c ≤ R := fun c R h =>
    csSup_le (hne.image _) (by rintro _ ⟨x, hx, rfl⟩; exact h x hx)
  have hlip : LipschitzWith 1 g := LipschitzWith.of_le_add fun c c' =>
    hge c _ fun x hx => by
      have h1 := dist_triangle x c' c
      have h2 := hle c' x hx
      rw [dist_comm c' c] at h1
      linarith
  obtain ⟨x₀, hx₀⟩ := hne
  have hS : IsCompact (Metric.closedBall x₀ (g x₀)) := isCompact_closedBall _ _
  have hx₀S : x₀ ∈ Metric.closedBall x₀ (g x₀) :=
    Metric.mem_closedBall_self ((dist_self x₀).symm.le.trans (hle x₀ x₀ hx₀))
  obtain ⟨c, -, hcmin⟩ := hS.exists_isMinOn ⟨x₀, hx₀S⟩ hlip.continuous.continuousOn
  have hglob : ∀ c', g c ≤ g c' := fun c' => by
    by_cases h : c' ∈ Metric.closedBall x₀ (g x₀)
    · exact isMinOn_iff.mp hcmin c' h
    · rw [Metric.mem_closedBall, not_le, dist_comm] at h
      have h1 := hle c' x₀ hx₀
      have h2 := isMinOn_iff.mp hcmin x₀ hx₀S
      linarith
  exact ⟨c, g c, fun x hx => Metric.mem_closedBall.mpr (hle c x hx),
    fun c' R' hsub => (hglob c').trans (hge c' R' fun x hx => Metric.mem_closedBall.mp (hsub hx))⟩

/-! ## 3. Centre in the hull of the contacts -/

/-- At most n + 1 affinely independent points in ℝⁿ. -/
theorem card_le_of_affineIndependent {ι : Type*} [Fintype ι] (z : ι → E n) (hai : AffineIndependent ℝ z) :
    Fintype.card ι ≤ n + 1 := by
  have h1 := AffineIndependent.card_le_finrank_succ (k := ℝ) (p := z) hai
  have h2 : Module.finrank ℝ (vectorSpan ℝ (Set.range z)) ≤ n := by
    have := Submodule.finrank_le (vectorSpan ℝ (Set.range z))
    simpa using this
  omega

/-- The convex hull of a compact set in ℝⁿ is compact (Carathéodory: ≤ n + 1 points suffice). -/
theorem isCompact_convexHull_of_isCompact (T : Set (E n)) (hT : IsCompact T) :
    IsCompact (convexHull ℝ T) := by
  classical
  let S : ℕ → Set (E n) := fun k => (fun q : (Fin k → ℝ) × (Fin k → E n) => ∑ i, q.1 i • q.2 i) ''
    (stdSimplex ℝ (Fin k) ×ˢ Set.univ.pi (fun _ => T))
  have hS : ∀ k, IsCompact (S k) := fun k =>
    ((isCompact_stdSimplex ℝ (Fin k)).prod (isCompact_univ_pi fun _ => hT)).image
      (continuous_finsetSum _ fun i _ =>
        ((continuous_apply i).comp continuous_fst).smul ((continuous_apply i).comp continuous_snd))
  have heq : convexHull ℝ T = ⋃ k ∈ Finset.range (n + 2), S k := by
    apply le_antisymm
    · intro x hx
      obtain ⟨ι, _, z, w, hz, hai, hw, hw1, hzx⟩ := eq_pos_convex_span_of_mem_convexHull hx
      have hcard := card_le_of_affineIndependent z hai
      let e := Fintype.equivFin ι
      refine Set.mem_iUnion₂.mpr ⟨Fintype.card ι, Finset.mem_range.mpr (by omega), ?_⟩
      refine ⟨(w ∘ e.symm, z ∘ e.symm), ⟨⟨fun i => (hw _).le, ?_⟩, fun i _ => hz ⟨_, rfl⟩⟩, ?_⟩
      · rw [← hw1]; exact Equiv.sum_comp e.symm w
      · rw [← hzx]; exact Equiv.sum_comp e.symm (fun a => w a • z a)
    · intro x hx
      obtain ⟨k, -, hxk⟩ := Set.mem_iUnion₂.mp hx
      obtain ⟨q, ⟨⟨hq0, hq1⟩, hqT⟩, rfl⟩ := hxk
      exact (convex_convexHull ℝ T).sum_mem (fun i _ => hq0 i) hq1
        (fun i _ => subset_convexHull ℝ T (hqT i (Set.mem_univ i)))
  rw [heq]
  exact (Finset.range (n + 2)).isCompact_biUnion fun k _ => hS k

/-- **Centre in hull.** The centre of a smallest enclosing ball of a nonempty compact K lies in the convex hull of
the contacts K ∩ S(c, R). -/
theorem centerInHull (K : Set (E n)) (hK : IsCompact K) (hne : K.Nonempty) (c : E n) (R : ℝ)
    (hmin : IsMinBall K c R) : c ∈ convexHull ℝ (K ∩ Metric.sphere c R) := by
  set T := K ∩ Metric.sphere c R with hT_def
  have hTc : IsCompact T := hK.inter_right Metric.isClosed_sphere
  by_contra hcT
  obtain ⟨x₀, hx₀⟩ := hne
  have hRpos : 0 < R := by
    have hR0 : 0 ≤ R := dist_nonneg.trans (Metric.mem_closedBall.mp (hmin.1 hx₀))
    rcases hR0.lt_or_eq with h | h
    · exact h
    · exfalso
      have hd : dist x₀ c = R := le_antisymm (Metric.mem_closedBall.mp (hmin.1 hx₀)) (h ▸ dist_nonneg)
      have hx₀c : x₀ = c := dist_eq_zero.mp (hd.trans h.symm)
      exact hcT (subset_convexHull ℝ T (hx₀c ▸ ⟨hx₀, Metric.mem_sphere.mpr hd⟩))
  obtain ⟨f, u, hfc, hfT⟩ := geometric_hahn_banach_point_closed (convex_convexHull ℝ T)
    (isCompact_convexHull_of_isCompact T hTc).isClosed hcT
  set nv : E n := (InnerProductSpace.toDual ℝ (E n)).symm f with hn
  have hnf : ∀ x, ⟪nv, x⟫_ℝ = f x := fun x => by rw [hn, InnerProductSpace.toDual_symm_apply]
  set δ := u - f c with hδ
  have hδpos : 0 < δ := by linarith
  have hTn : ∀ t ∈ T, δ < ⟪nv, t - c⟫_ℝ := fun t ht => by
    rw [inner_sub_right, hnf, hnf]
    linarith [hfT t (subset_convexHull ℝ T ht)]
  set KB := K ∩ {x | ⟪nv, x - c⟫_ℝ ≤ δ / 2} with hKB
  have hKBc : IsCompact KB :=
    hK.inter_right (isClosed_le ((continuous_const.inner (continuous_id.sub continuous_const)))
      continuous_const)
  obtain ⟨RB, hRB, hRBlt⟩ : ∃ RB, (∀ x ∈ KB, dist x c ≤ RB) ∧ RB < R := by
    rcases KB.eq_empty_or_nonempty with hemp | hKBne
    · refine ⟨R - 1, fun x hx => ?_, by linarith⟩
      rw [hemp] at hx
      exact absurd hx (Set.notMem_empty x)
    · obtain ⟨xB, hxB, hmax⟩ :=
        hKBc.exists_isMaxOn hKBne (continuous_id.dist continuous_const).continuousOn
      refine ⟨dist xB c, fun x hx => isMaxOn_iff.mp hmax x hx, ?_⟩
      have hle : dist xB c ≤ R := Metric.mem_closedBall.mp (hmin.1 hxB.1)
      refine lt_of_le_of_ne hle fun heq => ?_
      have h1 := hTn xB ⟨hxB.1, Metric.mem_sphere.mpr heq⟩
      have h2 : ⟪nv, xB - c⟫_ℝ ≤ δ / 2 := hxB.2
      linarith
  set N := ‖nv‖ with hN
  have hN0 : 0 ≤ N := norm_nonneg nv
  have hRB' : 0 < R - RB := by linarith
  set ε := min (δ / (2 * (N ^ 2 + 1))) ((R - RB) / (2 * (N + 1))) with hε
  have hεpos : 0 < ε := lt_min (by positivity) (by positivity)
  have hε1 : ε * N ^ 2 ≤ δ / 2 := by
    have h1 : ε ≤ δ / (2 * (N ^ 2 + 1)) := min_le_left _ _
    have h2 : ε * (2 * (N ^ 2 + 1)) ≤ δ := (le_div_iff₀ (by positivity)).mp h1
    nlinarith
  have hε2 : ε * N ≤ (R - RB) / 2 := by
    have h1 : ε ≤ (R - RB) / (2 * (N + 1)) := min_le_right _ _
    have h2 : ε * (2 * (N + 1)) ≤ R - RB := (le_div_iff₀ (by positivity)).mp h1
    nlinarith
  set c' : E n := c + ε • nv with hc'
  have hcc' : dist c' c = ε * N := by
    rw [hc', dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs, abs_of_pos hεpos]
  set R' := max (√(R ^ 2 - ε * δ / 2)) (RB + ε * N) with hR'
  have hR'lt : R' < R := by
    refine max_lt ((Real.sqrt_lt' hRpos).mpr (by nlinarith)) (by linarith)
  have hsub : K ⊆ Metric.closedBall c' R' := by
    intro x hx
    rw [Metric.mem_closedBall]
    by_cases hxB : ⟪nv, x - c⟫_ℝ ≤ δ / 2
    · have h1 := hRB x ⟨hx, hxB⟩
      have h2 := dist_triangle x c c'
      rw [dist_comm c c', hcc'] at h2
      exact (h2.trans (by linarith)).trans (le_max_right _ _)
    · rw [not_le] at hxB
      refine le_trans (Real.le_sqrt_of_sq_le ?_) (le_max_left _ _)
      have hxc : dist x c ≤ R := Metric.mem_closedBall.mp (hmin.1 hx)
      have hxc2 : dist x c ^ 2 ≤ R ^ 2 := pow_le_pow_left₀ dist_nonneg hxc 2
      have hexp : dist x c' ^ 2 = dist x c ^ 2 - 2 * ε * ⟪nv, x - c⟫_ℝ + ε ^ 2 * N ^ 2 := by
        rw [dist_eq_norm, dist_eq_norm, hc', show x - (c + ε • nv) = (x - c) - ε • nv by abel,
          norm_sub_sq_real, real_inner_smul_right, norm_smul, Real.norm_eq_abs, abs_of_pos hεpos,
          real_inner_comm]
        ring
      rw [hexp]
      nlinarith
  have := hmin.2 c' R' hsub
  linarith

/-! ## 4. Jung identity, contact normal form, Jung's theorem -/

/-- **Jung identity.** If c = Σ w_a p_a (Σ w = 1) and |p_a - c| = R, then Σ_b w_b Σ_a w_a |p_a - p_b|² = 2R². -/
theorem jung_identity {ι : Type*} [Fintype ι] (p : ι → E n) (w : ι → ℝ) (c : E n) (R : ℝ)
    (hw1 : ∑ a, w a = 1) (hc : ∑ a, w a • p a = c) (hR : ∀ a, dist (p a) c = R) :
    ∑ b, w b * ∑ a, w a * dist (p a) (p b) ^ 2 = 2 * R ^ 2 := by
  classical
  have h0 : ∑ a, w a • (p a - c) = 0 := by
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hc, sub_self]
  have key : ∀ q : E n, ∑ a, w a * dist (p a) q ^ 2 = R ^ 2 + dist c q ^ 2 := fun q => by
    have hsplit : ∀ a, dist (p a) q ^ 2 = R ^ 2 + 2 * ⟪p a - c, c - q⟫_ℝ + dist c q ^ 2 := fun a => by
      rw [dist_eq_norm, dist_eq_norm, show p a - q = (p a - c) + (c - q) by abel, norm_add_sq_real,
        ← dist_eq_norm, hR]
    have hinner : ∑ a, w a * ⟪p a - c, c - q⟫_ℝ = 0 := by
      have : ∑ a, w a * ⟪p a - c, c - q⟫_ℝ = ⟪∑ a, w a • (p a - c), c - q⟫_ℝ := by
        rw [sum_inner]
        exact Finset.sum_congr rfl fun a _ => (real_inner_smul_left _ _ _).symm
      rw [this, h0, inner_zero_left]
    simp only [hsplit, mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, hw1, one_mul]
    have : ∑ a, w a * (2 * ⟪p a - c, c - q⟫_ℝ) = 2 * ∑ a, w a * ⟪p a - c, c - q⟫_ℝ := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun a _ => by ring
    rw [this, hinner]
    ring
  simp only [key, dist_comm c, hR]
  rw [← Finset.sum_mul, hw1]; ring

/-- **Jung bound.** If c = Σ w_a p_a (w ≥ 0, Σ w = 1), |p_a - c| = R and |p_a - p_b| ≤ 1, then 2R² ≤ 1 - Σ w_a². -/
theorem jung_bound {ι : Type*} [Fintype ι] (p : ι → E n) (w : ι → ℝ) (c : E n) (R : ℝ)
    (hw : ∀ a, 0 ≤ w a) (hw1 : ∑ a, w a = 1) (hc : ∑ a, w a • p a = c)
    (hR : ∀ a, dist (p a) c = R) (hd : ∀ a b, dist (p a) (p b) ≤ 1) :
    2 * R ^ 2 ≤ 1 - ∑ a, w a ^ 2 := by
  classical
  have htot := jung_identity p w c R hw1 hc hR
  have hrow : ∀ b, ∑ a, w a * dist (p a) (p b) ^ 2 ≤ 1 - w b := fun b => by
    calc ∑ a, w a * dist (p a) (p b) ^ 2 ≤ ∑ a, (w a - if a = b then w a else 0) := by
          refine Finset.sum_le_sum fun a _ => ?_
          by_cases hab : a = b
          · subst hab; simp
          · simp only [hab, ite_false, sub_zero]
            have h1 := hd a b
            have h2 : dist (p a) (p b) ^ 2 ≤ 1 := pow_le_one₀ dist_nonneg h1
            nlinarith [hw a]
      _ = 1 - w b := by rw [Finset.sum_sub_distrib, hw1, Finset.sum_ite_eq']; simp
  have hle : ∑ b, w b * ∑ a, w a * dist (p a) (p b) ^ 2 ≤ ∑ b, w b * (1 - w b) :=
    Finset.sum_le_sum fun b _ => mul_le_mul_of_nonneg_left (hrow b) (hw b)
  have hsum : ∑ b, w b * (1 - w b) = 1 - ∑ b, w b ^ 2 := by
    simp only [mul_sub, mul_one, Finset.sum_sub_distrib, hw1, sq]
  linarith

/-- **Equality in the Jung bound.** With positive weights, 2R² ≥ 1 - Σ w² forces all distances |p_a - p_b| = 1
(a ≠ b). -/
theorem jung_eq_dist {ι : Type*} [Fintype ι] (p : ι → E n) (w : ι → ℝ) (c : E n) (R : ℝ)
    (hw : ∀ a, 0 < w a) (hw1 : ∑ a, w a = 1) (hc : ∑ a, w a • p a = c)
    (hR : ∀ a, dist (p a) c = R) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (heq : 1 - ∑ a, w a ^ 2 ≤ 2 * R ^ 2) :
    ∀ a b, a ≠ b → dist (p a) (p b) = 1 := by
  classical
  have htot := jung_identity p w c R hw1 hc hR
  let U : ι → ι → ℝ := fun b a => if a = b then 0 else w b * (w a * (1 - dist (p a) (p b) ^ 2))
  have hU0 : ∀ b a, 0 ≤ U b a := fun b a => by
    by_cases hab : a = b
    · simp [U, hab]
    · have h1 : dist (p a) (p b) ^ 2 ≤ 1 := pow_le_one₀ dist_nonneg (hd a b)
      simp only [U, hab, ite_false]
      exact mul_nonneg (hw b).le (mul_nonneg (hw a).le (by linarith))
  have hUe : ∀ b a, U b a = w b * (w a * (1 - dist (p a) (p b) ^ 2)) - if a = b then w b * w b else 0 := by
    intro b a
    by_cases hab : a = b
    · subst hab; simp [U]
    · simp [U, hab]
  have hrow : ∀ b, ∑ a, U b a = w b - w b * ∑ a, w a * dist (p a) (p b) ^ 2 - w b * w b := by
    intro b
    simp only [hUe, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    rw [← Finset.mul_sum]
    simp only [mul_sub, mul_one, Finset.sum_sub_distrib, hw1]
  have hsum : ∑ b, ∑ a, U b a = 1 - 2 * R ^ 2 - ∑ b, w b ^ 2 := by
    rw [Finset.sum_congr rfl (fun b _ => hrow b), Finset.sum_sub_distrib, Finset.sum_sub_distrib, hw1, htot]
    simp only [sq]
  have hge : 0 ≤ ∑ b, ∑ a, U b a := Finset.sum_nonneg fun b _ => Finset.sum_nonneg fun a _ => hU0 b a
  have hz : ∑ b, ∑ a, U b a = 0 := le_antisymm (by rw [hsum]; linarith) hge
  have hz2 := (Finset.sum_eq_zero_iff_of_nonneg (fun b _ => Finset.sum_nonneg fun a _ => hU0 b a)).mp hz
  intro a b hab
  have h3 := (Finset.sum_eq_zero_iff_of_nonneg (fun a _ => hU0 b a)).mp (hz2 b (Finset.mem_univ b)) a
    (Finset.mem_univ a)
  simp only [U, hab, ite_false] at h3
  have h4 : 1 - dist (p a) (p b) ^ 2 = 0 := by
    rcases mul_eq_zero.mp h3 with h | h
    · exact absurd h (hw b).ne'
    · rcases mul_eq_zero.mp h with h | h
      · exact absurd h (hw a).ne'
      · exact h
  have h5 : (dist (p a) (p b) - 1) * (dist (p a) (p b) + 1) = 0 := by ring_nf; linarith
  rcases mul_eq_zero.mp h5 with h | h
  · linarith
  · linarith [dist_nonneg (x := p a) (y := p b)]

/-- **Contact normal form.** For a nonempty compact K with diam K ≤ 1 and smallest enclosing ball (c, R), c is a
positive combination of m ≤ n + 1 affinely independent contacts and 2R² ≤ 1 - 1/m. -/
theorem contact_normal_form (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty)
    (c : E n) (R : ℝ) (hmin : IsMinBall K c R) :
    ∃ m : ℕ, 0 < m ∧ m ≤ n + 1 ∧ 2 * R ^ 2 ≤ 1 - 1 / (m : ℝ) ∧ ∃ (p : Fin m → E n) (w : Fin m → ℝ),
      AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧ (∀ a, 0 < w a) ∧
      ∑ a, w a = 1 ∧ ∑ a, w a • p a = c := by
  obtain ⟨ι, _, z, w, hz, hai, hw, hw1, hzc⟩ :=
    eq_pos_convex_span_of_mem_convexHull (centerInHull K hK hne c R hmin)
  have hcard := card_le_of_affineIndependent z hai
  have hzK : ∀ a, z a ∈ K := fun a => (hz ⟨a, rfl⟩).1
  have hzR : ∀ a, dist (z a) c = R := fun a => Metric.mem_sphere.mp (hz ⟨a, rfl⟩).2
  have hzd : ∀ a b, dist (z a) (z b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hzK a) (hzK b)).trans hd
  have hpos : 0 < Fintype.card ι := by
    rcases Nat.eq_zero_or_pos (Fintype.card ι) with h | h
    · exfalso
      rw [Fintype.card_eq_zero_iff] at h
      simp [Finset.univ_eq_empty] at hw1
    · exact h
  have hj := jung_bound z w c R (fun a => (hw a).le) hw1 hzc hzR hzd
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := w)
  rw [hw1, Finset.card_univ, one_pow] at hcs
  have hm : 1 / (Fintype.card ι : ℝ) ≤ ∑ a, w a ^ 2 := by
    rw [div_le_iff₀ (by exact_mod_cast hpos)]
    linarith
  let e : Fin (Fintype.card ι) ≃ ι := (Fintype.equivFin ι).symm
  refine ⟨Fintype.card ι, hpos, hcard, by linarith, z ∘ e, w ∘ e,
    hai.comp_embedding e.toEmbedding, fun a => hzK _, fun a => hzR _, fun a => hw _, ?_, ?_⟩
  · rw [← hw1]; exact Equiv.sum_comp e w
  · rw [← hzc]; exact Equiv.sum_comp e (fun a => w a • z a)

/-- **Jung's theorem in ℝⁿ.** A compact set of diameter ≤ 1 has smallest-enclosing-ball radius² ≤ n/(2(n+1)). -/
theorem jung (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty) (c : E n) (R : ℝ)
    (hmin : IsMinBall K c R) : R ^ 2 ≤ n / (2 * (n + 1)) := by
  obtain ⟨m, hm0, hmn, hj, -⟩ := contact_normal_form K hK hd hne c R hmin
  have h1 : 1 / ((n : ℝ) + 1) ≤ 1 / (m : ℝ) :=
    one_div_le_one_div_of_le (by exact_mod_cast hm0) (by exact_mod_cast hmn)
  have hN : (0 : ℝ) < n + 1 := by positivity
  rw [le_div_iff₀ (by positivity)]
  have h2 : 1 / ((n : ℝ) + 1) * (n + 1) = 1 := by field_simp
  nlinarith

/-- **Jung's equality case.** If R² ≥ n/(2(n+1)), then K contains n + 1 contacts pairwise at distance 1 (a unit
regular simplex inscribed in the sphere S(c, R)). -/
theorem jung_eq (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty)
    (c : E n) (R : ℝ) (hmin : IsMinBall K c R) (hR : (n : ℝ) / (2 * (n + 1)) ≤ R ^ 2) :
    ∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ (∀ i, dist (v i) c = R) ∧
      ∀ i j, i ≠ j → dist (v i) (v j) = 1 := by
  obtain ⟨ι, _, z, w, hz, hai, hw, hw1, hzc⟩ :=
    eq_pos_convex_span_of_mem_convexHull (centerInHull K hK hne c R hmin)
  have hcard := card_le_of_affineIndependent z hai
  have hzK : ∀ a, z a ∈ K := fun a => (hz ⟨a, rfl⟩).1
  have hzR : ∀ a, dist (z a) c = R := fun a => Metric.mem_sphere.mp (hz ⟨a, rfl⟩).2
  have hzd : ∀ a b, dist (z a) (z b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hzK a) (hzK b)).trans hd
  have hj := jung_bound z w c R (fun a => (hw a).le) hw1 hzc hzR hzd
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := w)
  rw [hw1, Finset.card_univ, one_pow] at hcs
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hR' : (n : ℝ) ≤ 2 * (n + 1) * R ^ 2 := by
    rw [div_le_iff₀ (by positivity)] at hR; linarith
  -- Σ w² ≤ 1/(n+1), and card · Σ w² ≥ 1
  have hS : (n + 1) * ∑ a, w a ^ 2 ≤ 1 := by nlinarith
  have hcR : (Fintype.card ι : ℝ) ≤ n + 1 := by exact_mod_cast hcard
  have hS0 : 0 ≤ ∑ a, w a ^ 2 := Finset.sum_nonneg fun a _ => sq_nonneg _
  have hcard2 : (n : ℝ) + 1 ≤ Fintype.card ι := by
    by_contra hlt
    push_neg at hlt
    nlinarith
  have hcard' : Fintype.card ι = n + 1 := by
    have : n + 1 ≤ Fintype.card ι := by exact_mod_cast hcard2
    omega
  have heq : 1 - ∑ a, w a ^ 2 ≤ 2 * R ^ 2 := by
    rw [hcard'] at hcs
    push_cast at hcs
    nlinarith
  have hdist := jung_eq_dist z w c R hw hw1 hzc hzR hzd heq
  let e : Fin (n + 1) ≃ ι := (Fintype.equivFinOfCardEq hcard').symm
  exact ⟨z ∘ e, fun i => hzK _, fun i => hzR _, fun i j hij => hdist _ _ (e.injective.ne hij)⟩

end Borsuk58

#print axioms Borsuk58.borsukN_iff_unit
#print axioms Borsuk58.exists_minBall
#print axioms Borsuk58.centerInHull
#print axioms Borsuk58.contact_normal_form
#print axioms Borsuk58.jung
#print axioms Borsuk58.jung_eq


