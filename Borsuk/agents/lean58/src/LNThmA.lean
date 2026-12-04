import LNBasic

/-! # Theorem A(n), algebraic part (agent lean58; simplex8 proof.md §2)

Barycentric coordinates λ ∈ ℝ^{n+1} of the nearest-vertex cell of v₀ inside ⋂_j B(v_j, 1) for a unit regular
n-simplex: InP n λ (Σλ = 1, λ₀ = max λ, |λ|² ≤ 1 + 2λ_j ∀ j). Squared distance = |λ - μ|²/2.
* step0: if λ ≥ 0, then (n+1)|λ - μ|² ≤ 2n.
* exists_dec / two_point (Steps 1–5 of proof.md): otherwise, with t = ((n+1)λ₀ - 1)/n, w_k = λ_{k+1} - (1-t)/(n+1),
  δ = -min w, W = Σ w⁺, the data satisfy Dom n t δ W and (n+1)|λ - μ|² ≤ 2(n+1) + Φ_n(t, δ, W, t', δ', W').
* thmA: if Φ_n ≤ -η on Dom × Dom (0 ≤ η ≤ 2), then (n+1)|λ - μ|² ≤ 2(n+1) - η for all λ, μ ∈ P. -/

namespace Borsuk58
namespace ThmA

variable {n : ℕ}

/-- A(t) = (n + 2 - 2t - n t²)/(n + 1). -/
noncomputable def A (n : ℕ) (t : ℝ) : ℝ := ((n : ℝ) + 2 - 2 * t - n * t ^ 2) / ((n : ℝ) + 1)

theorem A_mul (n : ℕ) (t : ℝ) : ((n : ℝ) + 1) * A n t = n + 2 - 2 * t - n * t ^ 2 := by
  unfold A; field_simp

/-- The domain D_n of the reduction (proof.md Steps 2 and 4), with the W-bounds. -/
structure Dom (n : ℕ) (t δ W : ℝ) : Prop where
  t0 : 0 ≤ t
  t1 : t ≤ 1
  dlo : 1 - t ≤ ((n : ℝ) + 1) * δ
  dA : 2 * δ ≤ A n t
  W0 : 0 ≤ W
  W1 : 4 * W ^ 2 ≤ n * (A n t - 2 * δ)
  WI : W = 0 ∨ ∃ k : ℕ, 1 ≤ k ∧ k < n ∧ W ≤ k * t ∧ W ≤ ((n : ℝ) - k) * δ

/-- Φ_n of proof.md Step 5, with W, W' as variables. -/
noncomputable def Phi (n : ℕ) (t δ W t' δ' W' : ℝ) : ℝ :=
  2 * ((n : ℝ) + 1) * (min (t' * W) (δ * W') + min (t * W') (δ' * W)) + 2 - 2 * n * t * t' - 2 * (t + t')
    - 2 * ((n : ℝ) + 1) * (δ + δ')

/-- The cell P in barycentric coordinates. -/
structure InP (n : ℕ) (l : Fin (n + 1) → ℝ) : Prop where
  sum1 : ∑ i, l i = 1
  max0 : ∀ j, l j ≤ l 0
  ball : ∀ j, ∑ i, l i ^ 2 ≤ 1 + 2 * l j

theorem InP.l0_ge {l : Fin (n + 1) → ℝ} (hl : InP n l) : 1 ≤ ((n : ℝ) + 1) * l 0 := by
  have h := Finset.sum_le_sum (fun i (_ : i ∈ Finset.univ) => hl.max0 i)
  rw [hl.sum1, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h
  push_cast at h
  linarith

theorem sum_sq_sub (l m : Fin (n + 1) → ℝ) :
    ∑ i, (l i - m i) ^ 2 = ∑ i, l i ^ 2 + ∑ i, m i ^ 2 - 2 * ∑ i, l i * m i := by
  have e : ∀ i, (l i - m i) ^ 2 = l i ^ 2 + m i ^ 2 - 2 * (l i * m i) := fun i => by ring
  simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]

/-! ## Step 0 -/

/-- **Step 0.** If λ ≥ 0, then (n+1)|λ - μ|² ≤ 2n. -/
theorem step0 (hn : 0 < n) {l m : Fin (n + 1) → ℝ} (hl : InP n l) (hm : InP n m) (hpos : ∀ i, 0 ≤ l i) :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 ≤ 2 * n := by
  have hnr : (1 : ℝ) ≤ n := by exact_mod_cast hn
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hl2 : ∑ i, l i ^ 2 ≤ l 0 := by
    have h1 : ∀ i, l i ^ 2 ≤ l 0 * l i := fun i => by nlinarith [hl.max0 i, hpos i]
    calc ∑ i, l i ^ 2 ≤ ∑ i, l 0 * l i := Finset.sum_le_sum fun i _ => h1 i
      _ = l 0 := by rw [← Finset.mul_sum, hl.sum1, mul_one]
  have hl0 : l 0 ≤ 1 := by
    have := Finset.single_le_sum (fun i _ => hpos i) (Finset.mem_univ (0 : Fin (n + 1)))
    rw [hl.sum1] at this; exact this
  have hl00 : 0 ≤ l 0 := hpos 0
  obtain ⟨j₁, hj₁⟩ := Finite.exists_min m
  set bm := min (m j₁) 0 with hbm
  have hbm0 : bm ≤ 0 := min_le_right _ _
  have hmb : ∀ i, bm ≤ m i := fun i => (min_le_left _ _).trans (hj₁ i)
  have hm2 : ∑ i, m i ^ 2 ≤ 1 + 2 * bm := by
    by_cases hb : m j₁ ≤ 0
    · have : bm = m j₁ := min_eq_left hb
      rw [this]; exact hm.ball j₁
    · push_neg at hb
      have : bm = 0 := min_eq_right hb.le
      rw [this]
      have hmpos : ∀ i, 0 ≤ m i := fun i => hb.le.trans (hj₁ i)
      have h1 : ∀ i, m i ^ 2 ≤ m 0 * m i := fun i => by nlinarith [hm.max0 i, hmpos i]
      have h2 : ∑ i, m i ^ 2 ≤ m 0 := by
        calc ∑ i, m i ^ 2 ≤ ∑ i, m 0 * m i := Finset.sum_le_sum fun i _ => h1 i
          _ = m 0 := by rw [← Finset.mul_sum, hm.sum1, mul_one]
      have h3 : m 0 ≤ 1 := by
        have := Finset.single_le_sum (fun i _ => hmpos i) (Finset.mem_univ (0 : Fin (n + 1)))
        rw [hm.sum1] at this; exact this
      linarith
  have hlm : bm + l 0 * m 0 - l 0 * bm ≤ ∑ i, l i * m i := by
    have h1 : l 0 * (m 0 - bm) ≤ ∑ i, l i * (m i - bm) :=
      Finset.single_le_sum (f := fun i => l i * (m i - bm))
        (fun i _ => mul_nonneg (hpos i) (by linarith [hmb i])) (Finset.mem_univ 0)
    have h2 : ∑ i, l i * (m i - bm) = ∑ i, l i * m i - bm := by
      simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hl.sum1, one_mul]
    nlinarith
  have hm0 := hm.l0_ge
  rw [sum_sq_sub]
  have hp1 : 0 ≤ l 0 * (-bm) := mul_nonneg hl00 (by linarith)
  have key : ∑ i, l i ^ 2 + ∑ i, m i ^ 2 - 2 * ∑ i, l i * m i ≤ 1 + l 0 - 2 * (l 0 * m 0) := by nlinarith
  have hp2 : 0 ≤ l 0 * (((n : ℝ) + 1) * m 0 - 1) := mul_nonneg hl00 (by linarith)
  have hp3 : 0 ≤ (1 - l 0) * ((n : ℝ) - 1) := mul_nonneg (by linarith) (by linarith)
  have key2 : ((n : ℝ) + 1) * (1 + l 0 - 2 * (l 0 * m 0)) ≤ 2 * n := by nlinarith
  calc ((n : ℝ) + 1) * (∑ i, l i ^ 2 + ∑ i, m i ^ 2 - 2 * ∑ i, l i * m i)
      ≤ ((n : ℝ) + 1) * (1 + l 0 - 2 * (l 0 * m 0)) := mul_le_mul_of_nonneg_left key hN.le
    _ ≤ 2 * n := key2

/-! ## Steps 1–4: the decomposition -/

/-- Decomposition data of a point λ of P in the main case (some coordinate < 0). -/
structure Dec (n : ℕ) (l : Fin (n + 1) → ℝ) (t δ W : ℝ) (w : Fin n → ℝ) : Prop where
  l0 : ((n : ℝ) + 1) * l 0 = 1 + n * t
  lk : ∀ k : Fin n, ((n : ℝ) + 1) * l k.succ = 1 - t + ((n : ℝ) + 1) * w k
  wsum : ∑ k, w k = 0
  wle : ∀ k, w k ≤ t
  wge : ∀ k, -δ ≤ w k
  wnorm : ∑ k, w k ^ 2 ≤ A n t - 2 * δ
  Wdef : ∑ k, max (w k) 0 = W
  dom : Dom n t δ W

/-- Σ w⁻ = Σ w⁺ when Σ w = 0. -/
theorem sum_neg_part {w : Fin n → ℝ} (hw : ∑ k, w k = 0) : ∑ k, max (-w k) 0 = ∑ k, max (w k) 0 := by
  have h : ∀ k, max (w k) 0 - max (-w k) 0 = w k := fun k => max_zero_sub_eq_self (w k)
  have h2 : ∑ k, (max (w k) 0 - max (-w k) 0) = 0 := by rw [Finset.sum_congr rfl (fun k _ => h k), hw]
  rw [Finset.sum_sub_distrib] at h2
  linarith

/-- The W-bounds of Step 4. -/
theorem W_bounds {w : Fin n → ℝ} {t δ : ℝ} (hw : ∑ k, w k = 0) (ht : 0 ≤ t) (hδ : 0 ≤ δ)
    (hle : ∀ k, w k ≤ t) (hge : ∀ k, -δ ≤ w k) :
    4 * (∑ k, max (w k) 0) ^ 2 ≤ n * ∑ k, w k ^ 2 ∧
    ((∑ k, max (w k) 0) = 0 ∨ ∃ k : ℕ, 1 ≤ k ∧ k < n ∧ (∑ k, max (w k) 0) ≤ k * t ∧
      (∑ k, max (w k) 0) ≤ ((n : ℝ) - k) * δ) := by
  classical
  set W := ∑ k, max (w k) 0 with hWdef
  have hneg := sum_neg_part hw
  constructor
  · have habs : ∑ k, |w k| = 2 * W := by
      have : ∀ k, |w k| = max (w k) 0 + max (-w k) 0 := fun k => (max_zero_add_max_neg_zero_eq_abs_self (w k)).symm
      rw [Finset.sum_congr rfl (fun k _ => this k), Finset.sum_add_distrib, hneg]; ring
    have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := fun k => |w k|)
    rw [Finset.card_univ, Fintype.card_fin] at hcs
    simp only [sq_abs] at hcs
    rw [habs] at hcs
    nlinarith
  · let Pos := Finset.univ.filter (fun k => 0 < w k)
    let Neg := Finset.univ.filter (fun k => w k < 0)
    have hWpos : W = ∑ k ∈ Pos, w k := by
      rw [hWdef, Finset.sum_filter]
      refine Finset.sum_congr rfl fun k _ => ?_
      split_ifs with h
      · exact max_eq_left h.le
      · exact max_eq_right (not_lt.mp h)
    have hWneg : W = ∑ k ∈ Neg, (-w k) := by
      rw [hWdef, ← hneg, Finset.sum_filter]
      refine Finset.sum_congr rfl fun k _ => ?_
      split_ifs with h
      · exact max_eq_left (by linarith)
      · exact max_eq_right (by linarith [not_lt.mp h])
    have hWP : W ≤ Pos.card * t := by
      rw [hWpos]
      calc ∑ k ∈ Pos, w k ≤ ∑ k ∈ Pos, t := Finset.sum_le_sum fun k _ => hle k
        _ = Pos.card * t := by rw [Finset.sum_const, nsmul_eq_mul]
    have hWN : W ≤ Neg.card * δ := by
      rw [hWneg]
      calc ∑ k ∈ Neg, (-w k) ≤ ∑ k ∈ Neg, δ := Finset.sum_le_sum fun k _ => by linarith [hge k]
        _ = Neg.card * δ := by rw [Finset.sum_const, nsmul_eq_mul]
    have hcard : Pos.card + Neg.card ≤ n := by
      have h1 : Neg ⊆ Finset.univ.filter (fun k => ¬ 0 < w k) := by
        intro k hk
        simp only [Neg, Finset.mem_filter, Finset.mem_univ, true_and] at hk ⊢
        linarith
      have h2 := Finset.card_le_card h1
      have h3 : Pos.card + (Finset.univ.filter (fun k => ¬ 0 < w k)).card = n := by
        have := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (Fin n)))
          (p := fun k => 0 < w k)
        rw [Finset.card_univ, Fintype.card_fin] at this
        exact this
      omega
    have hW0 : 0 ≤ W := Finset.sum_nonneg fun k _ => le_max_right _ _
    rcases hW0.lt_or_eq with hWp | hWz
    · right
      have hP1 : 1 ≤ Pos.card := by
        by_contra h
        have h0 : Pos.card = 0 := by omega
        rw [h0] at hWP; push_cast at hWP; linarith
      have hN1 : 1 ≤ Neg.card := by
        by_contra h
        have h0 : Neg.card = 0 := by omega
        rw [h0] at hWN; push_cast at hWN; linarith
      refine ⟨Pos.card, hP1, by omega, hWP, ?_⟩
      have hc : (Neg.card : ℝ) + Pos.card ≤ n := by exact_mod_cast (by omega : Neg.card + Pos.card ≤ n)
      have : (Neg.card : ℝ) * δ ≤ ((n : ℝ) - Pos.card) * δ := mul_le_mul_of_nonneg_right (by linarith) hδ
      linarith
    · left; exact hWz.symm

/-- **Steps 1–4.** A point of P with a negative coordinate has decomposition data. -/
theorem exists_dec (hn : 0 < n) {l : Fin (n + 1) → ℝ} (hl : InP n l) (hneg : ∃ j, l j < 0) :
    ∃ t δ W w, Dec n l t δ W w := by
  classical
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  have hN : (0 : ℝ) < n + 1 := by positivity
  have : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  set t : ℝ := (((n : ℝ) + 1) * l 0 - 1) / n with htdef
  have hl0t : ((n : ℝ) + 1) * l 0 = 1 + n * t := by rw [htdef]; field_simp; ring
  set w : Fin n → ℝ := fun k => l k.succ - (1 - t) / ((n : ℝ) + 1) with hwdef
  have hlk : ∀ k : Fin n, ((n : ℝ) + 1) * l k.succ = 1 - t + ((n : ℝ) + 1) * w k := fun k => by
    simp only [hwdef]; field_simp; ring
  have hsum : ∑ k : Fin n, l k.succ = 1 - l 0 := by
    have := hl.sum1; rw [Fin.sum_univ_succ] at this; linarith
  have hwsum : ∑ k, w k = 0 := by
    have h1 : ((n : ℝ) + 1) * ∑ k, w k = 0 := by
      rw [Finset.mul_sum]
      have : ∀ k : Fin n, ((n : ℝ) + 1) * w k = ((n : ℝ) + 1) * l k.succ - (1 - t) := fun k => by linarith [hlk k]
      rw [Finset.sum_congr rfl (fun k _ => this k), Finset.sum_sub_distrib, ← Finset.mul_sum, hsum,
        Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      linarith
    rcases mul_eq_zero.mp h1 with h | h
    · linarith
    · exact h
  have hwle : ∀ k : Fin n, w k ≤ t := fun k => by
    have h1 := hl.max0 k.succ
    have h2 := hlk k
    have h3 : ((n : ℝ) + 1) * l k.succ ≤ ((n : ℝ) + 1) * l 0 := mul_le_mul_of_nonneg_left h1 hN.le
    nlinarith
  obtain ⟨j₀, hj₀⟩ := Finite.exists_min w
  set δ := -w j₀ with hδdef
  have hwge : ∀ k, -δ ≤ w k := fun k => by rw [hδdef, neg_neg]; exact hj₀ k
  have hl0ge := hl.l0_ge
  have ht0 : 0 ≤ t := by
    have : 0 ≤ (n : ℝ) * t := by linarith
    exact nonneg_of_mul_nonneg_right (by linarith) hnr
  -- the minimal coordinate is negative
  have hlj₀ : ((n : ℝ) + 1) * l j₀.succ < 0 := by
    obtain ⟨j, hj⟩ := hneg
    revert hj
    refine Fin.cases ?_ (fun k => ?_) j
    · intro hj
      exfalso
      have : ((n : ℝ) + 1) * l 0 < 0 := mul_neg_of_pos_of_neg hN hj
      linarith
    · intro hj
      have h1 : ((n : ℝ) + 1) * l k.succ < 0 := mul_neg_of_pos_of_neg hN hj
      have h2 := hlk k
      have h3 := hlk j₀
      have h4 : ((n : ℝ) + 1) * w j₀ ≤ ((n : ℝ) + 1) * w k := mul_le_mul_of_nonneg_left (hj₀ k) hN.le
      linarith
  have hdlo : 1 - t ≤ ((n : ℝ) + 1) * δ := by
    have := hlk j₀
    rw [hδdef]; linarith
  -- Σ λ² in terms of t and w
  have hsq : ((n : ℝ) + 1) * ∑ i, l i ^ 2 = 1 + n * t ^ 2 + ((n : ℝ) + 1) * ∑ k, w k ^ 2 := by
    have h1 : ((n : ℝ) + 1) ^ 2 * ∑ k : Fin n, l k.succ ^ 2 = n * (1 - t) ^ 2 + ((n : ℝ) + 1) ^ 2 * ∑ k, w k ^ 2 := by
      have e : ∀ k : Fin n, ((n : ℝ) + 1) ^ 2 * l k.succ ^ 2
          = (1 - t) ^ 2 + (2 * (1 - t) * ((n : ℝ) + 1)) * w k + ((n : ℝ) + 1) ^ 2 * w k ^ 2 := fun k => by
        have := hlk k
        have e2 : ((n : ℝ) + 1) ^ 2 * l k.succ ^ 2 = (((n : ℝ) + 1) * l k.succ) ^ 2 := by ring
        rw [e2, this]; ring
      rw [Finset.mul_sum, Finset.sum_congr rfl (fun k _ => e k), Finset.sum_add_distrib, Finset.sum_add_distrib,
        ← Finset.mul_sum, ← Finset.mul_sum, hwsum, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
        nsmul_eq_mul]
      ring
    have h2 : ((n : ℝ) + 1) ^ 2 * l 0 ^ 2 = (1 + n * t) ^ 2 := by rw [← hl0t]; ring
    have h3 : ∑ i, l i ^ 2 = l 0 ^ 2 + ∑ k : Fin n, l k.succ ^ 2 := Fin.sum_univ_succ _
    have h4 : ((n : ℝ) + 1) * (((n : ℝ) + 1) * ∑ i, l i ^ 2)
        = ((n : ℝ) + 1) * (1 + n * t ^ 2 + ((n : ℝ) + 1) * ∑ k, w k ^ 2) := by
      rw [h3]
      nlinarith [h1, h2]
    exact mul_left_cancel₀ hN.ne' h4
  have hball := hl.ball j₀.succ
  have hwn : ∑ k, w k ^ 2 ≤ A n t - 2 * δ := by
    have hA := A_mul n t
    have h1 : ((n : ℝ) + 1) * ∑ i, l i ^ 2 ≤ ((n : ℝ) + 1) * (1 + 2 * l j₀.succ) :=
      mul_le_mul_of_nonneg_left hball hN.le
    have h2 := hlk j₀
    have h3 : ((n : ℝ) + 1) * ∑ k, w k ^ 2 ≤ ((n : ℝ) + 1) * (A n t - 2 * δ) := by
      rw [hδdef]; nlinarith
    exact le_of_mul_le_mul_left h3 hN
  have ht1 : t ≤ 1 := by
    have h1 : l 0 ^ 2 ≤ ∑ i, l i ^ 2 :=
      Finset.single_le_sum (f := fun i => l i ^ 2) (fun i _ => sq_nonneg _) (Finset.mem_univ 0)
    have h2 : ((n : ℝ) + 1) * (1 + 2 * l j₀.succ) < ((n : ℝ) + 1) * 1 := by linarith
    have h3 : 1 + 2 * l j₀.succ < 1 := lt_of_mul_lt_mul_left h2 hN.le
    have h4 : l 0 ^ 2 < 1 := by linarith
    have h5 : 0 < l 0 := by
      by_contra h
      push_neg at h
      nlinarith
    have h6 : l 0 < 1 := by nlinarith
    have h7 : ((n : ℝ) + 1) * l 0 < (n : ℝ) + 1 := by nlinarith
    nlinarith
  have hδ0 : 0 ≤ δ := by
    have : 0 ≤ ((n : ℝ) + 1) * δ := by linarith
    exact nonneg_of_mul_nonneg_right (by linarith) hN
  have hdA : 2 * δ ≤ A n t := by
    have : 0 ≤ ∑ k, w k ^ 2 := Finset.sum_nonneg fun k _ => sq_nonneg _
    linarith
  obtain ⟨hW1, hWI⟩ := W_bounds hwsum ht0 hδ0 hwle hwge
  refine ⟨t, δ, ∑ k, max (w k) 0, w, hl0t, hlk, hwsum, hwle, hwge, hwn, rfl, ?_⟩
  refine ⟨ht0, ht1, hdlo, hdA, Finset.sum_nonneg fun k _ => le_max_right _ _, ?_, hWI⟩
  calc 4 * (∑ k, max (w k) 0) ^ 2 ≤ n * ∑ k, w k ^ 2 := hW1
    _ ≤ n * (A n t - 2 * δ) := mul_le_mul_of_nonneg_left hwn hnr.le

/-! ## Step 5: the two-point bound -/

/-- **Step 3 (transport).** -Σ w w' ≤ min(t'W, δW') + min(tW', δ'W). -/
theorem transport {w w' : Fin n → ℝ} {t δ W t' δ' W' : ℝ} (hw : ∑ k, w k = 0) (hw' : ∑ k, w' k = 0)
    (ht : 0 ≤ t) (ht' : 0 ≤ t') (hδ : 0 ≤ δ) (hδ' : 0 ≤ δ')
    (hle : ∀ k, w k ≤ t) (hge : ∀ k, -δ ≤ w k) (hle' : ∀ k, w' k ≤ t') (hge' : ∀ k, -δ' ≤ w' k)
    (hW : ∑ k, max (w k) 0 = W) (hW' : ∑ k, max (w' k) 0 = W') :
    -∑ k, w k * w' k ≤ min (t' * W) (δ * W') + min (t * W') (δ' * W) := by
  have hM : ∑ k, max (-w k) 0 = W := by rw [sum_neg_part hw, hW]
  have hM' : ∑ k, max (-w' k) 0 = W' := by rw [sum_neg_part hw', hW']
  have hpt : ∀ k, -(w k * w' k) ≤ max (w k) 0 * max (-w' k) 0 + max (-w k) 0 * max (w' k) 0 := by
    intro k
    have e1 := max_zero_sub_eq_self (w k)
    have e2 := max_zero_sub_eq_self (w' k)
    have p1 : 0 ≤ max (w k) 0 * max (w' k) 0 := mul_nonneg (le_max_right _ _) (le_max_right _ _)
    have p2 : 0 ≤ max (-w k) 0 * max (-w' k) 0 := mul_nonneg (le_max_right _ _) (le_max_right _ _)
    have hwk : w k * w' k = (max (w k) 0 - max (-w k) 0) * (max (w' k) 0 - max (-w' k) 0) := by rw [e1, e2]
    rw [hwk]; nlinarith
  have hsum : -∑ k, w k * w' k ≤ ∑ k, max (w k) 0 * max (-w' k) 0 + ∑ k, max (-w k) 0 * max (w' k) 0 := by
    rw [← Finset.sum_add_distrib, ← Finset.sum_neg_distrib]
    exact Finset.sum_le_sum fun k _ => hpt k
  have hPk : ∀ k, max (w k) 0 ≤ t := fun k => max_le (hle k) ht
  have hMk : ∀ k, max (-w k) 0 ≤ δ := fun k => max_le (by linarith [hge k]) hδ
  have hPk' : ∀ k, max (w' k) 0 ≤ t' := fun k => max_le (hle' k) ht'
  have hMk' : ∀ k, max (-w' k) 0 ≤ δ' := fun k => max_le (by linarith [hge' k]) hδ'
  have h1 : ∑ k, max (w k) 0 * max (-w' k) 0 ≤ min (t * W') (δ' * W) := by
    refine le_min ?_ ?_
    · calc ∑ k, max (w k) 0 * max (-w' k) 0 ≤ ∑ k, t * max (-w' k) 0 :=
            Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_right (hPk k) (le_max_right _ _)
        _ = t * W' := by rw [← Finset.mul_sum, hM']
    · calc ∑ k, max (w k) 0 * max (-w' k) 0 ≤ ∑ k, max (w k) 0 * δ' :=
            Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (hMk' k) (le_max_right _ _)
        _ = δ' * W := by rw [← Finset.sum_mul, hW, mul_comm]
  have h2 : ∑ k, max (-w k) 0 * max (w' k) 0 ≤ min (t' * W) (δ * W') := by
    refine le_min ?_ ?_
    · calc ∑ k, max (-w k) 0 * max (w' k) 0 ≤ ∑ k, max (-w k) 0 * t' :=
            Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (hPk' k) (le_max_right _ _)
        _ = t' * W := by rw [← Finset.sum_mul, hM, mul_comm]
    · calc ∑ k, max (-w k) 0 * max (w' k) 0 ≤ ∑ k, δ * max (w' k) 0 :=
            Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_right (hMk k) (le_max_right _ _)
        _ = δ * W' := by rw [← Finset.mul_sum, hW']
  linarith

/-- **Step 5.** (n+1)|λ - μ|² ≤ 2(n+1) + Φ_n for two decomposed points. -/
theorem two_point {l m : Fin (n + 1) → ℝ} {t δ W t' δ' W' : ℝ} {w w' : Fin n → ℝ}
    (hl : Dec n l t δ W w) (hm : Dec n m t' δ' W' w') :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 ≤ 2 * ((n : ℝ) + 1) + Phi n t δ W t' δ' W' := by
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hδ : 0 ≤ δ := by
    have := hl.dom.dlo; have := hl.dom.t1
    exact nonneg_of_mul_nonneg_right (by linarith) hN
  have hδ' : 0 ≤ δ' := by
    have := hm.dom.dlo; have := hm.dom.t1
    exact nonneg_of_mul_nonneg_right (by linarith) hN
  have htr := transport hl.wsum hm.wsum hl.dom.t0 hm.dom.t0 hδ hδ' hl.wle hl.wge hm.wle hm.wge hl.Wdef hm.Wdef
  -- squared distance in terms of t and w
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
  have hww : ∑ k, (w k - w' k) ^ 2 = ∑ k, w k ^ 2 + ∑ k, w' k ^ 2 - 2 * ∑ k, w k * w' k := by
    have e : ∀ k, (w k - w' k) ^ 2 = w k ^ 2 + w' k ^ 2 - 2 * (w k * w' k) := fun k => by ring
    simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  have hAt := A_mul n t
  have hAt' := A_mul n t'
  have hwn := hl.wnorm
  have hwn' := hm.wnorm
  -- N² Σ(l-m)² = n N (t-t')² + N² Σ(w-w')²
  have htot : ((n : ℝ) + 1) * (((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2)
      = ((n : ℝ) + 1) * (n * (t - t') ^ 2 + ((n : ℝ) + 1) * ∑ k, (w k - w' k) ^ 2) := by
    rw [hsplit]
    nlinarith [hk, h0]
  have hred : ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 = n * (t - t') ^ 2 + ((n : ℝ) + 1) * ∑ k, (w k - w' k) ^ 2 :=
    mul_left_cancel₀ hN.ne' htot
  rw [hred, hww]
  have hX : ((n : ℝ) + 1) * (∑ k, w k ^ 2 + ∑ k, w' k ^ 2 - 2 * ∑ k, w k * w' k)
      ≤ ((n : ℝ) + 1) * ((A n t - 2 * δ) + (A n t' - 2 * δ') +
        2 * (min (t' * W) (δ * W') + min (t * W') (δ' * W))) :=
    mul_le_mul_of_nonneg_left (by linarith) hN.le
  unfold Phi
  nlinarith [hX, hAt, hAt']

/-! ## Theorem A (algebraic) -/

/-- **Theorem A(n), algebraic form.** If Φ_n ≤ -η on Dom × Dom (0 ≤ η ≤ 2), then every λ, μ ∈ P satisfy
(n+1)|λ - μ|² ≤ 2(n+1) - η. -/
theorem thmA (hn : 0 < n) (η : ℝ) (hη2 : η ≤ 2)
    (hPhi : ∀ t δ W t' δ' W', Dom n t δ W → Dom n t' δ' W' → Phi n t δ W t' δ' W' ≤ -η)
    {l m : Fin (n + 1) → ℝ} (hl : InP n l) (hm : InP n m) :
    ((n : ℝ) + 1) * ∑ i, (l i - m i) ^ 2 ≤ 2 * ((n : ℝ) + 1) - η := by
  by_cases hlp : ∀ i, 0 ≤ l i
  · have := step0 hn hl hm hlp
    linarith
  by_cases hmp : ∀ i, 0 ≤ m i
  · have h := step0 hn hm hl hmp
    have e : ∑ i, (m i - l i) ^ 2 = ∑ i, (l i - m i) ^ 2 :=
      Finset.sum_congr rfl fun i _ => by ring
    rw [e] at h
    linarith
  push_neg at hlp hmp
  obtain ⟨t, δ, W, w, hdl⟩ := exists_dec hn hl hlp
  obtain ⟨t', δ', W', w', hdm⟩ := exists_dec hn hm hmp
  have h1 := two_point hdl hdm
  have h2 := hPhi t δ W t' δ' W' hdl.dom hdm.dom
  linarith

end ThmA
end Borsuk58

#print axioms Borsuk58.ThmA.step0
#print axioms Borsuk58.ThmA.exists_dec
#print axioms Borsuk58.ThmA.two_point
#print axioms Borsuk58.ThmA.thmA
