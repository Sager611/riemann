import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.AffineSpace.Independent
import Mathlib.Topology.MetricSpace.Bounded

/-! # Finite uniform-margin form of the open obligations (agent crux3)

The definitions E, Splits, IsMinBall, ContactRep, Open3, Open4, Open5 are verbatim copies of
Borsuk/agents/lean6/Route6.lean (namespace Settle4). This file proves that each compact obligation follows from a
finite statement with a uniform margin eta > 0: every finite set F of diameter at most 1 in the same contact regime has a
5-colouring whose monochromatic pairs are at distance at most 1 - eta (Open3Fin, Open4Fin, Open5Fin).
Proof: a finite (eta/3)-net of K plus the contacts is such an F (it keeps the smallest ball, the contact representation
and the absence of smaller ones); thicken its colour classes by eta/3. -/

namespace CruxFin

open Metric

abbrev E := EuclideanSpace ℝ (Fin 4)

/-- copied from Route6.lean -/
def Splits (K : Set E) : Prop := ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1

/-- copied from Route6.lean -/
def IsMinBall (K : Set E) (c : E) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'

/-- copied from Route6.lean -/
def ContactRep (K : Set E) (c : E) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧
    (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c

/-- copied from Route6.lean -/
def Open3 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 ≤ 1/3 → ContactRep K c R 3 → Splits K

/-- copied from Route6.lean -/
def Open4 (r₄ : ℝ) : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 < r₄ → ContactRep K c R 4 → ¬ ContactRep K c R 3 → Splits K

/-- copied from Route6.lean -/
def Open5 (r₅ : ℝ) : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 < r₅ → ContactRep K c R 5 → ¬ ContactRep K c R 3 → ¬ ContactRep K c R 4 → Splits K

/-- A 5-colouring of the finite set F with margin eta. -/
def MarginCol (F : Finset E) (η : ℝ) : Prop :=
  ∃ col : E → Fin 5, ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y ≤ 1 - η

/-- Finite uniform-margin obligations. -/
def Open3Fin (η : ℝ) : Prop := ∀ (F : Finset E) (c : E) (R : ℝ), Metric.diam (↑F : Set E) ≤ 1 →
  IsMinBall ↑F c R → 3/10 ≤ R ^ 2 → R ^ 2 ≤ 1/3 → ContactRep ↑F c R 3 → MarginCol F η

def Open4Fin (r₄ η : ℝ) : Prop := ∀ (F : Finset E) (c : E) (R : ℝ), Metric.diam (↑F : Set E) ≤ 1 →
  IsMinBall ↑F c R → 3/10 ≤ R ^ 2 → R ^ 2 < r₄ → ContactRep ↑F c R 4 → ¬ ContactRep ↑F c R 3 → MarginCol F η

def Open5Fin (r₅ η : ℝ) : Prop := ∀ (F : Finset E) (c : E) (R : ℝ), Metric.diam (↑F : Set E) ≤ 1 →
  IsMinBall ↑F c R → 3/10 ≤ R ^ 2 → R ^ 2 < r₅ → ContactRep ↑F c R 5 → ¬ ContactRep ↑F c R 3 →
  ¬ ContactRep ↑F c R 4 → MarginCol F η

theorem ContactRep.mono {S T : Set E} (hST : S ⊆ T) {c : E} {R : ℝ} {m : ℕ} (h : ContactRep S c R m) :
    ContactRep T c R m := by
  obtain ⟨p, w, h1, h2, h3, h4, h5, h6⟩ := h
  exact ⟨p, w, h1, fun a => hST (h2 a), h3, h4, h5, h6⟩

/-- Contacts on S(c, R) with c in their convex hull pin the smallest ball. -/
theorem isMinBall_of_contactRep {F : Set E} {c : E} {R : ℝ} {m : ℕ} (hm : 0 < m)
    (hF : F ⊆ closedBall c R) (h : ContactRep F c R m) : IsMinBall F c R := by
  refine ⟨hF, ?_⟩
  intro c' R' hF'
  obtain ⟨p, w, -, hpF, hpR, hw, hw1, hpc⟩ := h
  have hpn : ∀ a, ‖p a - c‖ = R := fun a => by rw [← dist_eq_norm]; exact hpR a
  have hle : ∀ a, ‖p a - c'‖ ^ 2 ≤ R' ^ 2 := by
    intro a
    have h1 : dist (p a) c' ≤ R' := mem_closedBall.1 (hF' (hpF a))
    rw [← dist_eq_norm]
    exact pow_le_pow_left₀ dist_nonneg h1 2
  have hsum0 : ∑ a, w a • (p a - c) = 0 := by
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hpc, sub_self]
  have hinner : ∑ a, w a * inner ℝ (p a - c) (c - c') = 0 := by
    have := congrArg (fun v => inner ℝ v (c - c')) hsum0
    simpa [sum_inner, real_inner_smul_left] using this
  have hexp : ∀ a, ‖p a - c'‖ ^ 2 = ‖p a - c‖ ^ 2 + 2 * inner ℝ (p a - c) (c - c') + ‖c - c'‖ ^ 2 := by
    intro a
    rw [← norm_add_sq_real]
    congr 2
    abel
  have key : ∑ a, w a * ‖p a - c'‖ ^ 2 = R ^ 2 + ‖c - c'‖ ^ 2 := by
    calc ∑ a, w a * ‖p a - c'‖ ^ 2
        = ∑ a, (w a * R ^ 2 + 2 * (w a * inner ℝ (p a - c) (c - c')) + w a * ‖c - c'‖ ^ 2) := by
          refine Finset.sum_congr rfl (fun a _ => ?_)
          rw [hexp a, hpn a]; ring
      _ = (∑ a, w a) * R ^ 2 + 2 * (∑ a, w a * inner ℝ (p a - c) (c - c')) + (∑ a, w a) * ‖c - c'‖ ^ 2 := by
          rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_mul, Finset.sum_mul]
      _ = R ^ 2 + ‖c - c'‖ ^ 2 := by rw [hw1, hinner]; ring
  have hbound : ∑ a, w a * ‖p a - c'‖ ^ 2 ≤ R' ^ 2 := by
    calc ∑ a, w a * ‖p a - c'‖ ^ 2 ≤ ∑ a, w a * R' ^ 2 :=
          Finset.sum_le_sum (fun a _ => mul_le_mul_of_nonneg_left (hle a) (hw a).le)
      _ = R' ^ 2 := by rw [← Finset.sum_mul, hw1, one_mul]
  have a0 : Fin m := ⟨0, hm⟩
  have hR : 0 ≤ R := by rw [← hpR a0]; exact dist_nonneg
  have hR' : 0 ≤ R' := le_trans dist_nonneg (mem_closedBall.1 (hF' (hpF a0)))
  have hsq : R ^ 2 ≤ R' ^ 2 := by nlinarith [norm_nonneg (c - c')]
  nlinarith

/-- Bridge. A compact set whose finite subsets all have eta-margin 5-colourings splits. -/
theorem splits_of_finite_margin (K : Set E) (hK : IsCompact K) (η : ℝ) (hη : 0 < η)
    (h : ∀ F : Finset E, (↑F : Set E) ⊆ K → MarginCol F η) : Splits K := by
  classical
  set ε : ℝ := min η 1 / 3 with hεdef
  have hmin0 : 0 < min η 1 := lt_min hη one_pos
  have hε0 : 0 < ε := by rw [hεdef]; positivity
  have hεη : 3 * ε ≤ η := by rw [hεdef]; have := min_le_left η 1; linarith
  have hε1 : 3 * ε ≤ 1 := by rw [hεdef]; have := min_le_right η 1; linarith
  obtain ⟨t, htK, htfin, hcov⟩ := finite_cover_balls_of_compact hK hε0
  obtain ⟨col, hcol⟩ := h htfin.toFinset (by simpa using htK)
  refine ⟨fun i => {y | ∃ x ∈ t, col x = i ∧ dist y x < ε}, ?_, ?_⟩
  · intro y hy
    have hy' := hcov hy
    simp only [Set.mem_iUnion, mem_ball] at hy'
    obtain ⟨x, hxt, hyx⟩ := hy'
    exact Set.mem_iUnion.2 ⟨col x, x, hxt, rfl, hyx⟩
  · intro i
    have hC : 0 ≤ 1 - ε := by linarith
    refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le hC ?_) (by linarith)
    rintro y ⟨⟨x, hxt, hxi, hyx⟩, -⟩ y' ⟨⟨x', hx't, hx'i, hy'x'⟩, -⟩
    have hxx' : dist x x' ≤ 1 - η :=
      hcol x (by simpa using hxt) x' (by simpa using hx't) (hxi.trans hx'i.symm)
    have h4 := dist_triangle4 y x x' y'
    rw [dist_comm x' y'] at h4
    linarith

theorem open3_of_fin (η : ℝ) (hη : 0 < η) (h : Open3Fin η) : Open3 := by
  classical
  intro K hK hd c R hmin h1 h2 h3
  obtain ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := h3
  refine splits_of_finite_margin K hK η hη (fun F hF => ?_)
  let G : Finset E := F ∪ Finset.univ.image p
  have hGK : (↑G : Set E) ⊆ K := by
    intro x hx
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
    · exact hF hx
    · obtain ⟨a, -, rfl⟩ := Finset.mem_image.1 hx; exact hpK a
  have hrep : ContactRep (↑G : Set E) c R 3 :=
    ⟨p, w, hai, fun a => by simp [G], hpR, hw, hw1, hpc⟩
  obtain ⟨col, hcol⟩ := h G c R (le_trans (Metric.diam_mono hGK hK.isBounded) hd.le)
    (isMinBall_of_contactRep (by norm_num) (hGK.trans hmin.1) hrep) h1 h2 hrep
  exact ⟨col, fun x hx y hy => hcol x (by simp [G, hx]) y (by simp [G, hy])⟩

theorem open4_of_fin (r₄ η : ℝ) (hη : 0 < η) (h : Open4Fin r₄ η) : Open4 r₄ := by
  classical
  intro K hK hd c R hmin h1 h2 h4 hn3
  obtain ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := h4
  refine splits_of_finite_margin K hK η hη (fun F hF => ?_)
  let G : Finset E := F ∪ Finset.univ.image p
  have hGK : (↑G : Set E) ⊆ K := by
    intro x hx
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
    · exact hF hx
    · obtain ⟨a, -, rfl⟩ := Finset.mem_image.1 hx; exact hpK a
  have hrep : ContactRep (↑G : Set E) c R 4 :=
    ⟨p, w, hai, fun a => by simp [G], hpR, hw, hw1, hpc⟩
  obtain ⟨col, hcol⟩ := h G c R (le_trans (Metric.diam_mono hGK hK.isBounded) hd.le)
    (isMinBall_of_contactRep (by norm_num) (hGK.trans hmin.1) hrep) h1 h2 hrep
    (fun h3 => hn3 (h3.mono hGK))
  exact ⟨col, fun x hx y hy => hcol x (by simp [G, hx]) y (by simp [G, hy])⟩

theorem open5_of_fin (r₅ η : ℝ) (hη : 0 < η) (h : Open5Fin r₅ η) : Open5 r₅ := by
  classical
  intro K hK hd c R hmin h1 h2 h5 hn3 hn4
  obtain ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := h5
  refine splits_of_finite_margin K hK η hη (fun F hF => ?_)
  let G : Finset E := F ∪ Finset.univ.image p
  have hGK : (↑G : Set E) ⊆ K := by
    intro x hx
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
    · exact hF hx
    · obtain ⟨a, -, rfl⟩ := Finset.mem_image.1 hx; exact hpK a
  have hrep : ContactRep (↑G : Set E) c R 5 :=
    ⟨p, w, hai, fun a => by simp [G], hpR, hw, hw1, hpc⟩
  obtain ⟨col, hcol⟩ := h G c R (le_trans (Metric.diam_mono hGK hK.isBounded) hd.le)
    (isMinBall_of_contactRep (by norm_num) (hGK.trans hmin.1) hrep) h1 h2 hrep
    (fun h3 => hn3 (h3.mono hGK)) (fun h4 => hn4 (h4.mono hGK))
  exact ⟨col, fun x hx y hy => hcol x (by simp [G, hx]) y (by simp [G, hy])⟩

end CruxFin
