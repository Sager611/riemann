import LNB8Phi

/-! # Theorem A(8), algebraic form with the equality case (agent lean58; simplex8 proof.md §2)

For λ, μ ∈ P (n = 8): |λ - μ|² ≤ 2, and equality forces the critical pair: λ₀ = μ₀ = 1/3 and for every k the
coordinates (λ_{k+1}, μ_{k+1}) are (1/3, -1/6) or (-1/6, 1/3) (λ = λ_S, μ = λ_T with S ∩ T = {0}). -/

namespace Borsuk58
namespace ThmA

/-- Distance identity from decomposition data: (n+1)|λ - μ|² = n(t - t')² + (n+1)|w - w'|². -/
theorem dec_dist {n : ℕ} {l m : Fin (n + 1) → ℝ} {t δ W t' δ' W' : ℝ} {w w' : Fin n → ℝ}
    (hl : Dec n l t δ W w) (hm : Dec n m t' δ' W' w') :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 = n * (t - t') ^ 2 + ((n : ℝ) + 1) * ∑ k, (w k - w' k) ^ 2 := by
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hsplit : ∑ i, (l i - m i) ^ 2 = (l 0 - m 0) ^ 2 + ∑ k : Fin n, (l k.succ - m k.succ) ^ 2 :=
    Fin.sum_univ_succ _
  have hk : ((n : ℝ) + 1) ^ 2 * ∑ k : Fin n, (l k.succ - m k.succ) ^ 2
      = n * (t - t') ^ 2 + ((n : ℝ) + 1) ^ 2 * ∑ k, (w k - w' k) ^ 2 := by
    have e : ∀ k : Fin n, ((n : ℝ) + 1) ^ 2 * (l k.succ - m k.succ) ^ 2
        = (t - t') ^ 2 + (-2 * (t - t') * ((n : ℝ) + 1)) * (w k - w' k)
          + ((n : ℝ) + 1) ^ 2 * (w k - w' k) ^ 2 := fun k => by
      have h1 := hl.lk k
      have h2 := hm.lk k
      have e2 : ((n : ℝ) + 1) ^ 2 * (l k.succ - m k.succ) ^ 2
          = (((n : ℝ) + 1) * l k.succ - ((n : ℝ) + 1) * m k.succ) ^ 2 := by ring
      rw [e2, h1, h2]; ring
    have hd : ∑ k, (w k - w' k) = 0 := by rw [Finset.sum_sub_distrib, hl.wsum, hm.wsum, sub_zero]
    rw [Finset.mul_sum, Finset.sum_congr rfl (fun k _ => e k), Finset.sum_add_distrib, Finset.sum_add_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, hd, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul]
    ring
  have h0 : ((n : ℝ) + 1) ^ 2 * (l 0 - m 0) ^ 2 = (n : ℝ) ^ 2 * (t - t') ^ 2 := by
    have e2 : ((n : ℝ) + 1) ^ 2 * (l 0 - m 0) ^ 2 = (((n : ℝ) + 1) * l 0 - ((n : ℝ) + 1) * m 0) ^ 2 := by ring
    rw [e2, hl.l0, hm.l0]; ring
  have htot : ((n : ℝ) + 1) * (((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2)
      = ((n : ℝ) + 1) * (n * (t - t') ^ 2 + ((n : ℝ) + 1) * ∑ k, (w k - w' k) ^ 2) := by
    rw [hsplit]
    nlinarith [hk, h0]
  exact mul_left_cancel₀ hN.ne' htot

/-- The critical pair (λ_S, λ_T) with S ∩ T = {0}. -/
def IsCritPair (l m : Fin 9 → ℝ) : Prop :=
  l 0 = 1/3 ∧ m 0 = 1/3 ∧
    ∀ k : Fin 8, (l k.succ = 1/3 ∧ m k.succ = -1/6) ∨ (l k.succ = -1/6 ∧ m k.succ = 1/3)

/-- **Theorem A(8)** (algebraic): |λ - μ|² ≤ 2 on P × P, with equality only for critical pairs. -/
theorem thmA8 {l m : Fin 9 → ℝ} (hl : InP 8 l) (hm : InP 8 m) :
    ∑ i, (l i - m i) ^ 2 ≤ 2 ∧ (∑ i, (l i - m i) ^ 2 = 2 → IsCritPair l m) := by
  by_cases hlp : ∀ i, 0 ≤ l i
  · have h := step0 (by norm_num) hl hm hlp
    norm_num at h
    refine ⟨by linarith, fun heq => ?_⟩
    rw [heq] at h; norm_num at h
  by_cases hmp : ∀ i, 0 ≤ m i
  · have h := step0 (by norm_num) hm hl hmp
    have e : ∑ i, (m i - l i) ^ 2 = ∑ i, (l i - m i) ^ 2 := Finset.sum_congr rfl fun i _ => by ring
    rw [e] at h
    norm_num at h
    refine ⟨by linarith, fun heq => ?_⟩
    rw [heq] at h; norm_num at h
  push_neg at hlp hmp
  obtain ⟨t, δ, W, w, hdl⟩ := exists_dec (by norm_num) hl hlp
  obtain ⟨t', δ', W', w', hdm⟩ := exists_dec (by norm_num) hm hmp
  have h1 := two_point hdl hdm
  have hP := phi8_nonpos hdl.dom hdm.dom
  norm_num at h1
  refine ⟨by linarith, fun heq => ?_⟩
  have hP0 : 0 ≤ Phi 8 t δ W t' δ' W' := by rw [heq] at h1; linarith
  obtain ⟨ht, hδ, ht', hδ'⟩ := phi8_star hdl.dom hdm.dom hP0
  have hdd := dec_dist hdl hdm
  rw [heq, ht, ht'] at hdd
  norm_num at hdd
  have hww : ∑ k, (w k - w' k) ^ 2 = 2 := by linarith
  have hwn := hdl.wnorm
  have hwn' := hdm.wnorm
  rw [ht, hδ] at hwn
  rw [ht', hδ'] at hwn'
  have hA : A 8 (1/4) = 1 := by unfold A; norm_num
  rw [hA] at hwn hwn'
  have hsum : ∑ k, (w k + w' k) ^ 2 = 2 * ∑ k, w k ^ 2 + 2 * ∑ k, w' k ^ 2 - ∑ k, (w k - w' k) ^ 2 := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  have hz : ∑ k, (w k + w' k) ^ 2 = 0 :=
    le_antisymm (by linarith) (Finset.sum_nonneg fun k _ => sq_nonneg _)
  have hneg : ∀ k, w' k = -w k := fun k => by
    have h' := (Finset.sum_eq_zero_iff_of_nonneg (fun k _ => sq_nonneg (w k + w' k))).mp hz k (Finset.mem_univ k)
    have := pow_eq_zero_iff (two_ne_zero) |>.mp h'
    linarith
  have hw2 : ∑ k, w k ^ 2 = 1/2 := by
    have e : ∑ k, (w k - w' k) ^ 2 = 4 * ∑ k, w k ^ 2 := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => by rw [hneg k]; ring
    linarith
  have hsq : ∀ k, w k ^ 2 ≤ 1/16 := fun k => by
    have a1 := hdl.wle k
    have a2 := hdm.wle k
    rw [ht] at a1
    rw [ht', hneg k] at a2
    nlinarith
  have hs : ∑ k, (1/16 - w k ^ 2) = 0 := by
    rw [Finset.sum_sub_distrib, hw2]; simp; norm_num
  have hsq' : ∀ k, w k ^ 2 = 1/16 := fun k => by
    have := (Finset.sum_eq_zero_iff_of_nonneg (fun k _ => by linarith [hsq k])).mp hs k (Finset.mem_univ k)
    linarith
  have hpm : ∀ k, w k = 1/4 ∨ w k = -1/4 := fun k => by
    have h' : (w k - 1/4) * (w k + 1/4) = 0 := by ring_nf; linarith [hsq' k]
    rcases mul_eq_zero.mp h' with h | h
    · left; linarith
    · right; linarith
  refine ⟨?_, ?_, fun k => ?_⟩
  · have := hdl.l0; rw [ht] at this; norm_num at this; linarith
  · have := hdm.l0; rw [ht'] at this; norm_num at this; linarith
  · have h1 := hdl.lk k
    have h2 := hdm.lk k
    rw [ht] at h1
    rw [ht', hneg k] at h2
    norm_num at h1 h2
    rcases hpm k with h | h
    · left; rw [h] at h1 h2; constructor <;> linarith
    · right; rw [h] at h1 h2; constructor <;> linarith

end ThmA
end Borsuk58

#print axioms Borsuk58.ThmA.thmA8
