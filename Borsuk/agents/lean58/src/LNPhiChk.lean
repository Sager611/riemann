import LNThmA

/-! # Lemma Φ checker (agent lean58; simplex8 cert_phi.py in Lean)

Exact rational branch and bound on boxes in (t, δ, t', δ') ∈ [0,1]⁴: split the widest coordinate at its midpoint;
a box is accepted if no Dom point lies in it, or if the monotone upper bound of Φ_n on it is ≤ -η.
On a half-box [t0,t1] × [d0,d1] (t0 ≥ 0): δ ≥ d0e = max(d0, (1-t1)/(n+1)); A(t) ≤ A(t0); W ≤ Wh = min(W1, WI) with
W1² ≥ n(A(t0) - 2 d0e)/4 (checked) and WI = max_k min(k t1, (n-k) d1). Upper bound:
2(n+1)(min(s1 Wh, d1 Wh') + min(t1 Wh', e1 Wh)) + 2 - 2n t0 s0 - 2(t0 + s0) - 2(n+1)(d0e + e0e).
bb_sound / phi_bound: a successful run proves Φ_n ≤ -η on Dom × Dom. -/

namespace Borsuk58
namespace ThmA

/-- A box in (t, δ, t', δ')-space with rational endpoints. -/
structure Box where
  t0 : ℚ
  t1 : ℚ
  d0 : ℚ
  d1 : ℚ
  s0 : ℚ
  s1 : ℚ
  e0 : ℚ
  e1 : ℚ

def Box.Mem (b : Box) (t δ t' δ' : ℝ) : Prop :=
  (b.t0 : ℝ) ≤ t ∧ t ≤ b.t1 ∧ (b.d0 : ℝ) ≤ δ ∧ δ ≤ b.d1 ∧ (b.s0 : ℝ) ≤ t' ∧ t' ≤ b.s1 ∧ (b.e0 : ℝ) ≤ δ' ∧
    δ' ≤ b.e1

/-- A(t) over ℚ. -/
def Aq (n : ℕ) (t : ℚ) : ℚ := ((n : ℚ) + 2 - 2 * t - n * t ^ 2) / ((n : ℚ) + 1)

theorem Aq_cast (n : ℕ) (t : ℚ) : ((Aq n t : ℚ) : ℝ) = A n (t : ℝ) := by
  unfold Aq A; push_cast; ring

/-- Integer square root by bits (structural recursion, kernel-reducible): the largest r < 2^k with r² ≤ m when
started from r = 0. -/
def isqrtAux (m : ℕ) : ℕ → ℕ → ℕ
  | 0, r => r
  | k + 1, r => if (r + 2 ^ k) * (r + 2 ^ k) ≤ m then isqrtAux m k (r + 2 ^ k) else isqrtAux m k r

/-- An upper square root (correctness is checked at run time, not assumed). -/
def sqrtUp (q : ℚ) : ℚ :=
  if q ≤ 0 then 0 else ((isqrtAux (q.num.toNat * 4 ^ 30 / q.den) 40 0 + 1 : ℕ) : ℚ) / 2 ^ 30

/-- max over k = 1..m of min(k t1, (n - k) d1), and 0. -/
def WIq (n : ℕ) (t1 d1 : ℚ) : ℕ → ℚ
  | 0 => 0
  | k + 1 => max (WIq n t1 d1 k) (min (((k + 1 : ℕ) : ℚ) * t1) (((n : ℚ) - ((k + 1 : ℕ) : ℚ)) * d1))

theorem WIq_nonneg (n : ℕ) (t1 d1 : ℚ) : ∀ m, 0 ≤ WIq n t1 d1 m
  | 0 => le_refl _
  | m + 1 => le_trans (WIq_nonneg n t1 d1 m) (le_max_left _ _)

theorem WIq_ge (n : ℕ) (t1 d1 : ℚ) : ∀ m k : ℕ, 1 ≤ k → k ≤ m →
    min ((k : ℚ) * t1) (((n : ℚ) - k) * d1) ≤ WIq n t1 d1 m
  | 0, k, h1, h2 => by omega
  | m + 1, k, h1, h2 => by
    rcases Nat.lt_or_ge k (m + 1) with h | h
    · exact le_trans (WIq_ge n t1 d1 m k h1 (by omega)) (le_max_left _ _)
    · have hk : k = m + 1 := le_antisymm h2 h
      subst hk
      exact le_max_right _ _

def loq (n : ℕ) (t1 : ℚ) : ℚ := (1 - t1) / ((n : ℚ) + 1)
def d0eq (n : ℕ) (t1 d0 : ℚ) : ℚ := max d0 (loq n t1)
def a0q (n : ℕ) (t0 t1 d0 : ℚ) : ℚ := Aq n t0 - 2 * d0eq n t1 d0
def W1q (n : ℕ) (t0 t1 d0 : ℚ) : ℚ := sqrtUp ((n : ℚ) * a0q n t0 t1 d0 / 4)
def Whq (n : ℕ) (t0 t1 d0 d1 : ℚ) : ℚ :=
  if (n : ℚ) * a0q n t0 t1 d0 / 4 ≤ W1q n t0 t1 d0 ^ 2 ∧ 0 ≤ W1q n t0 t1 d0 then
    min (W1q n t0 t1 d0) (WIq n t1 d1 (n - 1))
  else WIq n t1 d1 (n - 1)

/-- One half of a box: none if it contains no Dom point, else (lower bound for δ, upper bound for W). -/
def half (n : ℕ) (t0 t1 d0 d1 : ℚ) : Option (ℚ × ℚ) :=
  if d1 < loq n t1 then none else if a0q n t0 t1 d0 < 0 then none else some (d0eq n t1 d0, Whq n t0 t1 d0 d1)

/-- The value of the box bound (none: no Dom point in the box). -/
def boxVal (n : ℕ) (b : Box) : Option ℚ :=
  match half n b.t0 b.t1 b.d0 b.d1, half n b.s0 b.s1 b.e0 b.e1 with
  | some (d0e, W), some (e0e, W2) =>
    some (2 * ((n : ℚ) + 1) * (min (b.s1 * W) (b.d1 * W2) + min (b.t1 * W2) (b.e1 * W)) + 2
      - 2 * n * b.t0 * b.s0 - 2 * (b.t0 + b.s0) - 2 * ((n : ℚ) + 1) * (d0e + e0e))
  | _, _ => none

def boxOK (n : ℕ) (η : ℚ) (b : Box) : Bool :=
  decide (0 ≤ b.t0) && decide (0 ≤ b.s0) &&
    (match boxVal n b with
     | none => true
     | some u => decide (u ≤ -η))

/-- Split the widest coordinate (first on ties) at its midpoint. -/
def Box.split (b : Box) : Box × Box :=
  if b.d1 - b.d0 ≤ b.t1 - b.t0 ∧ b.s1 - b.s0 ≤ b.t1 - b.t0 ∧ b.e1 - b.e0 ≤ b.t1 - b.t0 then
    ({ b with t1 := (b.t0 + b.t1) / 2 }, { b with t0 := (b.t0 + b.t1) / 2 })
  else if b.s1 - b.s0 ≤ b.d1 - b.d0 ∧ b.e1 - b.e0 ≤ b.d1 - b.d0 then
    ({ b with d1 := (b.d0 + b.d1) / 2 }, { b with d0 := (b.d0 + b.d1) / 2 })
  else if b.e1 - b.e0 ≤ b.s1 - b.s0 then
    ({ b with s1 := (b.s0 + b.s1) / 2 }, { b with s0 := (b.s0 + b.s1) / 2 })
  else
    ({ b with e1 := (b.e0 + b.e1) / 2 }, { b with e0 := (b.e0 + b.e1) / 2 })

/-- Branch and bound with depth limit. -/
def bb (n : ℕ) (η : ℚ) : ℕ → Box → Bool
  | 0, b => boxOK n η b
  | k + 1, b => boxOK n η b || (bb n η k b.split.1 && bb n η k b.split.2)

def root : Box := ⟨0, 1, 0, 1, 0, 1, 0, 1⟩

/-! ## Soundness -/

theorem Dom.delta_nonneg {n : ℕ} {t δ W : ℝ} (hD : Dom n t δ W) : 0 ≤ δ := by
  have hN : (0 : ℝ) < n + 1 := by positivity
  have := hD.dlo; have := hD.t1
  exact nonneg_of_mul_nonneg_right (by linarith) hN

theorem half_sound {n : ℕ} {t0 t1 d0 d1 : ℚ} {t δ W : ℝ} (hD : Dom n t δ W)
    (h0 : 0 ≤ t0) (ht0 : (t0 : ℝ) ≤ t) (ht1 : t ≤ t1) (hd0 : (d0 : ℝ) ≤ δ) (hd1 : δ ≤ d1) :
    ∃ d0e Wh : ℚ, half n t0 t1 d0 d1 = some (d0e, Wh) ∧ (d0e : ℝ) ≤ δ ∧ W ≤ Wh := by
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hδ0 := hD.delta_nonneg
  have hlo : ((loq n t1 : ℚ) : ℝ) ≤ δ := by
    unfold loq; push_cast
    rw [div_le_iff₀ hN]
    have := hD.dlo
    linarith
  have hne1 : ¬ (d1 < loq n t1) := by
    intro h
    have : ((d1 : ℚ) : ℝ) < ((loq n t1 : ℚ) : ℝ) := by exact_mod_cast h
    linarith
  have hd0e : ((d0eq n t1 d0 : ℚ) : ℝ) ≤ δ := by
    unfold d0eq; push_cast; exact max_le hd0 hlo
  have hAm : A n t ≤ A n t0 := by
    have hN' : (0 : ℝ) < (n : ℝ) + 1 := hN
    unfold A
    rw [div_le_div_iff_of_pos_right hN']
    have h00 : (0 : ℝ) ≤ t0 := by exact_mod_cast h0
    have hp : 0 ≤ (n : ℝ) * ((t - t0) * (t + t0)) :=
      mul_nonneg (Nat.cast_nonneg n) (mul_nonneg (sub_nonneg.2 ht0) (add_nonneg hD.t0 h00))
    nlinarith [hD.t0]
  have ha0 : A n t - 2 * δ ≤ ((a0q n t0 t1 d0 : ℚ) : ℝ) := by
    unfold a0q; push_cast; rw [Aq_cast]; linarith
  have hne2 : ¬ (a0q n t0 t1 d0 < 0) := by
    intro h
    have : ((a0q n t0 t1 d0 : ℚ) : ℝ) < 0 := by exact_mod_cast h
    have := hD.dA
    linarith
  refine ⟨d0eq n t1 d0, Whq n t0 t1 d0 d1, by rw [half, if_neg hne1, if_neg hne2], hd0e, ?_⟩
  -- W ≤ WI
  have hWI : W ≤ ((WIq n t1 d1 (n - 1) : ℚ) : ℝ) := by
    rcases hD.WI with hW | ⟨k, hk1, hkn, hWk, hWk'⟩
    · rw [hW]; exact_mod_cast WIq_nonneg n t1 d1 (n - 1)
    · have h1 := WIq_ge n t1 d1 (n - 1) k hk1 (by omega)
      have h1' : (((min ((k : ℚ) * t1) (((n : ℚ) - k) * d1)) : ℚ) : ℝ) ≤ ((WIq n t1 d1 (n - 1) : ℚ) : ℝ) := by
        exact_mod_cast h1
      push_cast at h1'
      have hk0 : (0 : ℝ) ≤ k := by positivity
      have hnk : (0 : ℝ) ≤ (n : ℝ) - k := by
        have : (k : ℝ) < n := by exact_mod_cast hkn
        linarith
      have e1 : W ≤ (k : ℝ) * t1 := le_trans hWk (mul_le_mul_of_nonneg_left ht1 hk0)
      have e2 : W ≤ ((n : ℝ) - k) * d1 := le_trans hWk' (mul_le_mul_of_nonneg_left hd1 hnk)
      exact le_trans (le_min e1 e2) h1'
  unfold Whq
  split_ifs with hc
  · push_cast
    refine le_min ?_ hWI
    have hq : (((n : ℚ) * a0q n t0 t1 d0 / 4 : ℚ) : ℝ) ≤ ((W1q n t0 t1 d0 : ℚ) : ℝ) ^ 2 := by exact_mod_cast hc.1
    have hW1 : (0 : ℝ) ≤ ((W1q n t0 t1 d0 : ℚ) : ℝ) := by exact_mod_cast hc.2
    push_cast at hq
    have h4 : 4 * W ^ 2 ≤ n * ((a0q n t0 t1 d0 : ℚ) : ℝ) :=
      le_trans hD.W1 (mul_le_mul_of_nonneg_left ha0 (by positivity))
    have h5 : W ^ 2 ≤ ((W1q n t0 t1 d0 : ℚ) : ℝ) ^ 2 := by linarith
    nlinarith [hD.W0, hW1, h5]
  · exact hWI

theorem boxOK_sound {n : ℕ} {η : ℚ} {b : Box} (hb : boxOK n η b = true) {t δ W t' δ' W' : ℝ}
    (hm : b.Mem t δ t' δ') (hD : Dom n t δ W) (hD' : Dom n t' δ' W') :
    Phi n t δ W t' δ' W' ≤ -(η : ℝ) := by
  obtain ⟨ht0, ht1, hd0, hd1, hs0, hs1, he0, he1⟩ := hm
  simp only [boxOK, Bool.and_eq_true, decide_eq_true_eq] at hb
  obtain ⟨⟨hb0, hbs0⟩, hval⟩ := hb
  obtain ⟨d0e, Wh, hh1, hd0e, hWh⟩ := half_sound hD hb0 ht0 ht1 hd0 hd1
  obtain ⟨e0e, Wh2, hh2, he0e, hWh2⟩ := half_sound hD' hbs0 hs0 hs1 he0 he1
  simp only [boxVal, hh1, hh2, decide_eq_true_eq] at hval
  have hu : ((2 * ((n : ℚ) + 1) * (min (b.s1 * Wh) (b.d1 * Wh2) + min (b.t1 * Wh2) (b.e1 * Wh)) + 2
      - 2 * n * b.t0 * b.s0 - 2 * (b.t0 + b.s0) - 2 * ((n : ℚ) + 1) * (d0e + e0e) : ℚ) : ℝ) ≤ -(η : ℝ) := by
    exact_mod_cast hval
  push_cast at hu
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hδ := hD.delta_nonneg
  have hδ' := hD'.delta_nonneg
  have ht := hD.t0
  have ht' := hD'.t0
  have hW := hD.W0
  have hW' := hD'.W0
  have hb0' : (0 : ℝ) ≤ b.t0 := by exact_mod_cast hb0
  have hbs0' : (0 : ℝ) ≤ b.s0 := by exact_mod_cast hbs0
  have m1 : t' * W ≤ (b.s1 : ℝ) * Wh := mul_le_mul hs1 hWh hW (by linarith)
  have m2 : δ * W' ≤ (b.d1 : ℝ) * Wh2 := mul_le_mul hd1 hWh2 hW' (by linarith)
  have m3 : t * W' ≤ (b.t1 : ℝ) * Wh2 := mul_le_mul ht1 hWh2 hW' (by linarith)
  have m4 : δ' * W ≤ (b.e1 : ℝ) * Wh := mul_le_mul he1 hWh hW (by linarith)
  have hX : min (t' * W) (δ * W') + min (t * W') (δ' * W)
      ≤ min ((b.s1 : ℝ) * Wh) ((b.d1 : ℝ) * Wh2) + min ((b.t1 : ℝ) * Wh2) ((b.e1 : ℝ) * Wh) :=
    add_le_add (min_le_min m1 m2) (min_le_min m3 m4)
  have htt : (b.t0 : ℝ) * b.s0 ≤ t * t' := mul_le_mul ht0 hs0 hbs0' (by linarith)
  unfold Phi
  have hX' := mul_le_mul_of_nonneg_left hX (by positivity : (0 : ℝ) ≤ 2 * ((n : ℝ) + 1))
  nlinarith

theorem Box.split_mem (b : Box) {t δ t' δ' : ℝ} (h : b.Mem t δ t' δ') :
    b.split.1.Mem t δ t' δ' ∨ b.split.2.Mem t δ t' δ' := by
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8⟩ := h
  unfold Box.split
  split_ifs
  · rcases le_total t (((b.t0 + b.t1) / 2 : ℚ) : ℝ) with h | h
    · exact Or.inl ⟨h1, h, h3, h4, h5, h6, h7, h8⟩
    · exact Or.inr ⟨h, h2, h3, h4, h5, h6, h7, h8⟩
  · rcases le_total δ (((b.d0 + b.d1) / 2 : ℚ) : ℝ) with h | h
    · exact Or.inl ⟨h1, h2, h3, h, h5, h6, h7, h8⟩
    · exact Or.inr ⟨h1, h2, h, h4, h5, h6, h7, h8⟩
  · rcases le_total t' (((b.s0 + b.s1) / 2 : ℚ) : ℝ) with h | h
    · exact Or.inl ⟨h1, h2, h3, h4, h5, h, h7, h8⟩
    · exact Or.inr ⟨h1, h2, h3, h4, h, h6, h7, h8⟩
  · rcases le_total δ' (((b.e0 + b.e1) / 2 : ℚ) : ℝ) with h | h
    · exact Or.inl ⟨h1, h2, h3, h4, h5, h6, h7, h⟩
    · exact Or.inr ⟨h1, h2, h3, h4, h5, h6, h, h8⟩

theorem bb_sound {n : ℕ} {η : ℚ} : ∀ (k : ℕ) (b : Box), bb n η k b = true → ∀ {t δ W t' δ' W' : ℝ},
    b.Mem t δ t' δ' → Dom n t δ W → Dom n t' δ' W' → Phi n t δ W t' δ' W' ≤ -(η : ℝ)
  | 0, b, h, _, _, _, _, _, _, hm, hD, hD' => boxOK_sound h hm hD hD'
  | k + 1, b, h, _, _, _, _, _, _, hm, hD, hD' => by
    simp only [bb, Bool.or_eq_true, Bool.and_eq_true] at h
    rcases h with h | ⟨hl, hr⟩
    · exact boxOK_sound h hm hD hD'
    · rcases Box.split_mem b hm with hm' | hm'
      · exact bb_sound k _ hl hm' hD hD'
      · exact bb_sound k _ hr hm' hD hD'

theorem Dom.mem_root {n : ℕ} {t δ W t' δ' W' : ℝ} (hD : Dom n t δ W) (hD' : Dom n t' δ' W') :
    root.Mem t δ t' δ' := by
  have hb : ∀ {t δ W : ℝ}, Dom n t δ W → δ ≤ 1 := by
    intro t δ W hD
    have hN : (0 : ℝ) < n + 1 := by positivity
    have h1 := hD.dA
    have h2 := A_mul n t
    have h3 := hD.t0
    have h4 : ((n : ℝ) + 1) * (2 * δ) ≤ ((n : ℝ) + 1) * A n t := mul_le_mul_of_nonneg_left h1 hN.le
    nlinarith
  simp only [Box.Mem, root, Rat.cast_zero, Rat.cast_one]
  exact ⟨hD.t0, hD.t1, hD.delta_nonneg, hb hD, hD'.t0, hD'.t1, hD'.delta_nonneg, hb hD'⟩

/-- **Lemma Φ from a successful branch-and-bound run.** -/
theorem phi_bound {n : ℕ} {η : ℚ} {k : ℕ} (h : bb n η k root = true) :
    ∀ t δ W t' δ' W', Dom n t δ W → Dom n t' δ' W' → Phi n t δ W t' δ' W' ≤ -(η : ℝ) :=
  fun _ _ _ _ _ _ hD hD' => bb_sound k root h (hD.mem_root hD') hD hD'

end ThmA
end Borsuk58

#print axioms Borsuk58.ThmA.phi_bound
