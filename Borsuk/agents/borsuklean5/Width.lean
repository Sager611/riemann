import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Normed.Module.Connected
import Mathlib.Topology.MetricSpace.Bounded
import Mathlib.Order.Zorn
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Module
import Mathlib.Tactic.Positivity

/-! A direct proof of constant width for diameter-maximal sets.
Move towards a point witnessing failure of the opposite ball, then
parallel to the support direction. No regularity of the boundary is needed. -/

namespace Balanced
open Set Metric
open scoped RealInnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {D R : ℝ} {K X : Set E} {p q z c e : E}

def BoundedBy (D : ℝ) (K : Set E) : Prop := ∀ p ∈ K, ∀ q ∈ K, dist p q ≤ D

structure Full (D : ℝ) (K : Set E) : Prop where
  bound : BoundedBy D K
  add : ∀ p : E, (∀ q ∈ K, dist p q ≤ D) → p ∈ K

lemma move_bound (hD : 0 < D) (he : ‖e‖ = 1) (hp : dist p q ≤ D) (hz : dist z q ≤ D)
    {t a : ℝ} (ht : 0 < t) (ht' : t ≤ 1) (ha : 0 < a)
    (hg : 2*a*D ≤ (1-t) * ‖p-z‖^2) :
    dist (p - t • (p-z) + (t*a) • e) q ≤ D := by
  let v := (p-q) - t • (p-z)
  have heq : ‖v‖^2 =
      (1-t)*‖p-q‖^2 + t*‖z-q‖^2 - t*(1-t)*‖p-z‖^2 := by
    have hu := norm_sub_sq_real (p-q) (p-z)
    rw [show (p-q)-(p-z) = z-q by abel] at hu
    unfold v
    rw [norm_sub_sq_real,real_inner_smul_right,norm_smul,Real.norm_eq_abs,abs_of_pos ht]
    linarith only [congrArg (fun x : ℝ => t*x) hu]
  rw [dist_eq_norm] at hp hz ⊢
  have ht0 := sub_nonneg.mpr ht'
  have aux : ‖v‖^2 ≤ D^2 - 2*t*a*D := by
    linarith only [heq, mul_le_mul_of_nonneg_left hg ht.le,
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hp 2) ht0,
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hz 2) ht.le]
  have h0 := mul_pos ht ha
  have h₁ : t*a ≤ D := by
    apply le_of_mul_le_mul_left _ hD
    linarith only [aux,sq_nonneg ‖v‖,sq_nonneg D]
  have h₂ : ‖v‖ ≤ D-t*a :=
    le_of_sq_le_sq (by linarith only [aux,sq_nonneg (t*a)]) (sub_nonneg.mpr h₁)
  rw [show p - t • (p-z) + (t*a) • e - q = v + (t*a) • e by unfold v; abel]
  apply (norm_add_le _ _).trans
  rw [norm_smul,he,Real.norm_eq_abs,abs_of_pos h0]
  linarith

lemma Full.opposite (h : Full D K) (hD : 0 < D) (he : ‖e‖ = 1) (hp : p ∈ K)
    (hs : ∀ x ∈ K, ⟪x,e⟫ ≤ ⟪p,e⟫) : p - D • e ∈ K := by
  apply h.add
  intro z hz
  by_contra! hcon
  rw [dist_eq_norm, sub_right_comm] at hcon
  have hg := pow_lt_pow_left₀ hcon hD.le (by decide : (2:ℕ) ≠ 0)
  rw [norm_sub_sq_real,real_inner_smul_right,norm_smul,Real.norm_eq_abs,abs_of_pos hD,he] at hg
  have hi : 0 ≤ ⟪p-z,e⟫ := by rw [inner_sub_left];linarith [hs _ hz]
  have hq : ⟪p-z,e⟫ < ‖p-z‖^2/(2*D) := by
    rw [lt_div_iff₀ (by positivity)]; linarith only [hg]
  obtain ⟨a,hal,ha⟩ := exists_between hq
  have hp0 := hi.trans_lt hal
  rw [lt_div_iff₀ (by positivity)] at ha
  have hpos : 0 < ‖p-z‖^2 := (by positivity : 0 < a*(2*D)).trans ha
  let t := 1 - a*(2*D)/‖p-z‖^2
  have ht : 0 < t := sub_pos.mpr ((div_lt_one hpos).mpr ha)
  have ht' : t ≤ 1 := sub_le_self _ (by positivity)
  have heq : 2*a*D ≤ (1-t)*‖p-z‖^2 := by
    unfold t
    rw [sub_sub_cancel,div_mul_cancel₀ _ hpos.ne']
    linarith
  have hmem := h.add (p - t • (p-z) + (t*a) • e)
    (fun q hq => move_bound hD he (h.bound _ hp _ hq) (h.bound _ hz _ hq) ht ht' hp0 heq)
  have hm := hs _ hmem
  rw [inner_add_left,inner_sub_left,real_inner_smul_left,real_inner_smul_left,
    real_inner_self_eq_norm_sq,he] at hm
  linarith only [hm,mul_lt_mul_of_pos_left hal ht]

end Balanced
