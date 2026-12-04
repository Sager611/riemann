import LNPhiChk

/-! # Lemma Φ(8) (agent lean58; simplex8 cert_phi.py n = 8 + cert_local8.py in Lean)

Φ₈ = 0 at p* = (1/4, 1/4, 1/4, 1/4), so Lemma Φ(8) has two parts:
* outside the box B* = [7/32, 9/32]⁴: branch and bound with local skip (bbo; one native_decide run, ≈ 37k boxes):
  Φ₈ ≤ -1/1000 (phi8_out);
* inside B*: W ≤ min(L₁, 4t, 4δ) with L₁ = 1 - (2/3)(t - 1/4) - 2(δ - 1/4) (tangent plane; W_local), so the min-terms of Φ₈
  have 6 + 6 affine-in-W upper bounds; on each face of the cube |d|_∞ = r a convex combination (found by linarith, as
  cert_local8.py's LP) gives Φ₈ ≤ -8r + 160r² ≤ -3r (phi8_local).
Hence Φ₈ ≤ 0 on Dom × Dom (phi8_nonpos) and Φ₈ ≥ 0 only at p* (phi8_star). -/

namespace Borsuk58
namespace ThmA

/-! ## Outside B*: branch and bound with local skip -/

def inLoc (b : Box) : Bool :=
  decide ((7 : ℚ) / 32 ≤ b.t0) && decide (b.t1 ≤ (9 : ℚ) / 32) && decide ((7 : ℚ) / 32 ≤ b.d0) &&
    decide (b.d1 ≤ (9 : ℚ) / 32) && decide ((7 : ℚ) / 32 ≤ b.s0) && decide (b.s1 ≤ (9 : ℚ) / 32) &&
    decide ((7 : ℚ) / 32 ≤ b.e0) && decide (b.e1 ≤ (9 : ℚ) / 32)

/-- The local box B* in (t, δ, t', δ'). -/
def InLocP (t δ t' δ' : ℝ) : Prop :=
  7/32 ≤ t ∧ t ≤ 9/32 ∧ 7/32 ≤ δ ∧ δ ≤ 9/32 ∧ 7/32 ≤ t' ∧ t' ≤ 9/32 ∧ 7/32 ≤ δ' ∧ δ' ≤ 9/32

/-- Branch and bound, boxes inside B* skipped. -/
def bbo (n : ℕ) (η : ℚ) : ℕ → Box → Bool
  | 0, b => inLoc b || boxOK n η b
  | k + 1, b => inLoc b || boxOK n η b || (bbo n η k b.split.1 && bbo n η k b.split.2)

theorem inLoc_sound {b : Box} (h : inLoc b = true) {t δ t' δ' : ℝ} (hm : b.Mem t δ t' δ') :
    InLocP t δ t' δ' := by
  simp only [inLoc, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨h1, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩, h7⟩, h8⟩ := h
  obtain ⟨m1, m2, m3, m4, m5, m6, m7, m8⟩ := hm
  have c1 : ((7 / 32 : ℚ) : ℝ) ≤ (b.t0 : ℝ) := by exact_mod_cast h1
  have c2 : (b.t1 : ℝ) ≤ ((9 / 32 : ℚ) : ℝ) := by exact_mod_cast h2
  have c3 : ((7 / 32 : ℚ) : ℝ) ≤ (b.d0 : ℝ) := by exact_mod_cast h3
  have c4 : (b.d1 : ℝ) ≤ ((9 / 32 : ℚ) : ℝ) := by exact_mod_cast h4
  have c5 : ((7 / 32 : ℚ) : ℝ) ≤ (b.s0 : ℝ) := by exact_mod_cast h5
  have c6 : (b.s1 : ℝ) ≤ ((9 / 32 : ℚ) : ℝ) := by exact_mod_cast h6
  have c7 : ((7 / 32 : ℚ) : ℝ) ≤ (b.e0 : ℝ) := by exact_mod_cast h7
  have c8 : (b.e1 : ℝ) ≤ ((9 / 32 : ℚ) : ℝ) := by exact_mod_cast h8
  push_cast at c1 c2 c3 c4 c5 c6 c7 c8
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem bbo_sound {n : ℕ} {η : ℚ} : ∀ (k : ℕ) (b : Box), bbo n η k b = true → ∀ {t δ W t' δ' W' : ℝ},
    b.Mem t δ t' δ' → ¬ InLocP t δ t' δ' → Dom n t δ W → Dom n t' δ' W' → Phi n t δ W t' δ' W' ≤ -(η : ℝ)
  | 0, b, h, _, _, _, _, _, _, hm, hloc, hD, hD' => by
    simp only [bbo, Bool.or_eq_true] at h
    rcases h with h | h
    · exact absurd (inLoc_sound h hm) hloc
    · exact boxOK_sound h hm hD hD'
  | k + 1, b, h, _, _, _, _, _, _, hm, hloc, hD, hD' => by
    simp only [bbo, Bool.or_eq_true, Bool.and_eq_true] at h
    rcases h with (h | h) | ⟨hl, hr⟩
    · exact absurd (inLoc_sound h hm) hloc
    · exact boxOK_sound h hm hD hD'
    · rcases Box.split_mem b hm with hm' | hm'
      · exact bbo_sound k _ hl hm' hloc hD hD'
      · exact bbo_sound k _ hr hm' hloc hD hD'

/-- The certificate run for n = 8 (native_decide). -/
theorem bbo8 : bbo 8 (1 / 1000) 40 root = true := by native_decide

/-- **Lemma Φ(8), outside B*.** -/
theorem phi8_out {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W') (hloc : ¬ InLocP t δ t' δ') :
    Phi 8 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) :=
  bbo_sound 40 root bbo8 (hD.mem_root hD') hloc hD hD'

/-! ## Inside B*: local certificate -/

/-- W-bounds near p*: the tangent plane L₁ of √(2(A - 2δ)) and the count bounds 4t, 4δ. -/
theorem W_local {t δ W : ℝ} (hD : Dom 8 t δ W) (h1 : 7/32 ≤ t) (h2 : t ≤ 9/32) (h3 : 7/32 ≤ δ) (h4 : δ ≤ 9/32) :
    W ≤ 1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4) ∧ W ≤ 4 * t ∧ W ≤ 4 * δ := by
  have hW0 := hD.W0
  have hW1 := hD.W1
  have hA : A 8 t = (10 - 2 * t - 8 * t ^ 2) / 9 := by unfold A; norm_num
  refine ⟨?_, ?_⟩
  · have hL : 0 ≤ 1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4) := by linarith
    have hpoly : 2 * (A 8 t - 2 * δ) ≤ (1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4)) ^ 2 := by
      rw [hA]
      nlinarith [sq_nonneg (t - 1/4), sq_nonneg (δ - 1/4 + (t - 1/4) / 3)]
    have hW2 : W ^ 2 ≤ (1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4)) ^ 2 := by
      have : (4 : ℝ) * W ^ 2 ≤ 8 * (A 8 t - 2 * δ) := by exact_mod_cast hW1
      linarith
    nlinarith
  · rcases hD.WI with hW | ⟨k, hk1, hk8, hWk, hWk'⟩
    · rw [hW]; constructor <;> linarith
    · have hk1' : (1 : ℝ) ≤ k := by exact_mod_cast hk1
      have hk7 : (k : ℝ) ≤ 7 := by exact_mod_cast (by omega : k ≤ 7)
      have hWk2 : W ≤ (8 - (k : ℝ)) * δ := by exact_mod_cast hWk'
      rcases Nat.lt_or_ge k 4 with hk | hk
      · have hk3 : (k : ℝ) ≤ 3 := by exact_mod_cast (by omega : k ≤ 3)
        have e : (k : ℝ) * t ≤ 3 * t := mul_le_mul_of_nonneg_right hk3 (by linarith)
        constructor <;> linarith
      · rcases Nat.eq_or_lt_of_le hk with hk' | hk'
        · have h4' : (k : ℝ) = 4 := by rw [← hk']; norm_num
          rw [h4'] at hWk hWk2
          constructor <;> linarith
        · have hk5 : (5 : ℝ) ≤ k := by exact_mod_cast (by omega : 5 ≤ k)
          have e : (8 - (k : ℝ)) * δ ≤ 3 * δ := mul_le_mul_of_nonneg_right (by linarith) (by linarith)
          constructor <;> linarith

/-- **Lemma Φ(8), inside B*.** With r = |d|_∞ attained on some face: Φ₈ ≤ -3r. -/
theorem phi8_local {t δ W t' δ' W' r : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W')
    (hr0 : 0 ≤ r) (hr : r ≤ 1/32)
    (ha : |t - 1/4| ≤ r) (hb : |δ - 1/4| ≤ r) (ha' : |t' - 1/4| ≤ r) (hb' : |δ' - 1/4| ≤ r)
    (hface : |t - 1/4| = r ∨ |δ - 1/4| = r ∨ |t' - 1/4| = r ∨ |δ' - 1/4| = r) :
    Phi 8 t δ W t' δ' W' ≤ -3 * r := by
  obtain ⟨a1, a2⟩ := abs_le.mp ha
  obtain ⟨b1, b2⟩ := abs_le.mp hb
  obtain ⟨a1', a2'⟩ := abs_le.mp ha'
  obtain ⟨b1', b2'⟩ := abs_le.mp hb'
  obtain ⟨hWL, hWt, hWd⟩ := W_local hD (by linarith) (by linarith) (by linarith) (by linarith)
  obtain ⟨hWL', hWt', hWd'⟩ := W_local hD' (by linarith) (by linarith) (by linarith) (by linarith)
  have ht0 : 0 ≤ t := by linarith
  have hd0 : 0 ≤ δ := by linarith
  have ht0' : 0 ≤ t' := by linarith
  have hd0' : 0 ≤ δ' := by linarith
  have hx1 : min (t' * W) (δ * W') ≤ t' * (1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4)) :=
    (min_le_left _ _).trans (mul_le_mul_of_nonneg_left hWL ht0')
  have hx2 : min (t' * W) (δ * W') ≤ t' * (4 * t) := (min_le_left _ _).trans (mul_le_mul_of_nonneg_left hWt ht0')
  have hx3 : min (t' * W) (δ * W') ≤ t' * (4 * δ) := (min_le_left _ _).trans (mul_le_mul_of_nonneg_left hWd ht0')
  have hx4 : min (t' * W) (δ * W') ≤ δ * (1 - 2/3 * (t' - 1/4) - 2 * (δ' - 1/4)) :=
    (min_le_right _ _).trans (mul_le_mul_of_nonneg_left hWL' hd0)
  have hx5 : min (t' * W) (δ * W') ≤ δ * (4 * t') := (min_le_right _ _).trans (mul_le_mul_of_nonneg_left hWt' hd0)
  have hx6 : min (t' * W) (δ * W') ≤ δ * (4 * δ') := (min_le_right _ _).trans (mul_le_mul_of_nonneg_left hWd' hd0)
  have hy1 : min (t * W') (δ' * W) ≤ t * (1 - 2/3 * (t' - 1/4) - 2 * (δ' - 1/4)) :=
    (min_le_left _ _).trans (mul_le_mul_of_nonneg_left hWL' ht0)
  have hy2 : min (t * W') (δ' * W) ≤ t * (4 * t') := (min_le_left _ _).trans (mul_le_mul_of_nonneg_left hWt' ht0)
  have hy3 : min (t * W') (δ' * W) ≤ t * (4 * δ') := (min_le_left _ _).trans (mul_le_mul_of_nonneg_left hWd' ht0)
  have hy4 : min (t * W') (δ' * W) ≤ δ' * (1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4)) :=
    (min_le_right _ _).trans (mul_le_mul_of_nonneg_left hWL hd0')
  have hy5 : min (t * W') (δ' * W) ≤ δ' * (4 * t) := (min_le_right _ _).trans (mul_le_mul_of_nonneg_left hWt hd0')
  have hy6 : min (t * W') (δ' * W) ≤ δ' * (4 * δ) := (min_le_right _ _).trans (mul_le_mul_of_nonneg_left hWd hd0')
  have mb : ∀ u v : ℝ, |u - 1/4| ≤ r → |v - 1/4| ≤ r → -r ^ 2 ≤ (u - 1/4) * (v - 1/4) ∧ (u - 1/4) * (v - 1/4) ≤ r ^ 2 := by
    intro u v hu hv
    have : |(u - 1/4) * (v - 1/4)| ≤ r ^ 2 := by
      rw [abs_mul, sq]; exact mul_le_mul hu hv (abs_nonneg _) hr0
    exact abs_le.mp this
  obtain ⟨q1, q2⟩ := mb t t' ha ha'
  obtain ⟨q3, q4⟩ := mb t δ' ha hb'
  obtain ⟨q5, q6⟩ := mb δ t' hb ha'
  obtain ⟨q7, q8⟩ := mb δ δ' hb hb'
  have hrr : r ^ 2 ≤ r / 32 := by nlinarith
  unfold Phi
  push_cast
  rcases hface with h | h | h | h <;> rcases (abs_eq hr0).mp h with h' | h' <;>
    linarith [hx1, hx2, hx3, hx4, hx5, hx6, hy1, hy2, hy3, hy4, hy5, hy6, q1, q2, q3, q4, q5, q6, q7, q8, hrr]

/-! ## Lemma Φ(8) -/

theorem phi8_le_neg_r {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W') (hloc : InLocP t δ t' δ') :
    Phi 8 t δ W t' δ' W' ≤ -3 * max (max |t - 1/4| |δ - 1/4|) (max |t' - 1/4| |δ' - 1/4|) := by
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8⟩ := hloc
  set r := max (max |t - 1/4| |δ - 1/4|) (max |t' - 1/4| |δ' - 1/4|) with hr
  have ha : |t - 1/4| ≤ r := le_trans (le_max_left _ _) (le_max_left _ _)
  have hb : |δ - 1/4| ≤ r := le_trans (le_max_right _ _) (le_max_left _ _)
  have ha' : |t' - 1/4| ≤ r := le_trans (le_max_left _ _) (le_max_right _ _)
  have hb' : |δ' - 1/4| ≤ r := le_trans (le_max_right _ _) (le_max_right _ _)
  have hr0 : 0 ≤ r := le_trans (abs_nonneg _) ha
  have hr1 : r ≤ 1/32 := by
    refine max_le (max_le ?_ ?_) (max_le ?_ ?_) <;> rw [abs_le] <;> constructor <;> linarith
  have hface : |t - 1/4| = r ∨ |δ - 1/4| = r ∨ |t' - 1/4| = r ∨ |δ' - 1/4| = r := by
    rcases max_choice (max |t - 1/4| |δ - 1/4|) (max |t' - 1/4| |δ' - 1/4|) with e | e <;> rw [hr, e]
    · rcases max_choice |t - 1/4| |δ - 1/4| with e' | e' <;> rw [e']
      · exact Or.inl rfl
      · exact Or.inr (Or.inl rfl)
    · rcases max_choice |t' - 1/4| |δ' - 1/4| with e' | e' <;> rw [e']
      · exact Or.inr (Or.inr (Or.inl rfl))
      · exact Or.inr (Or.inr (Or.inr rfl))
  exact phi8_local hD hD' hr0 hr1 ha hb ha' hb' hface

/-- **Lemma Φ(8)**: Φ₈ ≤ 0 on Dom × Dom. -/
theorem phi8_nonpos {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W') :
    Phi 8 t δ W t' δ' W' ≤ 0 := by
  by_cases hloc : InLocP t δ t' δ'
  · have h := phi8_le_neg_r hD hD' hloc
    have : 0 ≤ max (max |t - 1/4| |δ - 1/4|) (max |t' - 1/4| |δ' - 1/4|) :=
      le_trans (abs_nonneg _) (le_trans (le_max_left _ _) (le_max_left _ _))
    linarith
  · have h := phi8_out hD hD' hloc
    push_cast at h
    linarith

/-- **Lemma Φ(8), equality**: Φ₈ ≥ 0 only at p* = (1/4, 1/4, 1/4, 1/4). -/
theorem phi8_star {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W')
    (h0 : 0 ≤ Phi 8 t δ W t' δ' W') : t = 1/4 ∧ δ = 1/4 ∧ t' = 1/4 ∧ δ' = 1/4 := by
  by_cases hloc : InLocP t δ t' δ'
  · have h := phi8_le_neg_r hD hD' hloc
    set r := max (max |t - 1/4| |δ - 1/4|) (max |t' - 1/4| |δ' - 1/4|) with hr
    have hr0 : r ≤ 0 := by linarith
    have z : ∀ x : ℝ, |x - 1/4| ≤ r → x = 1/4 := fun x hx => by
      have := abs_nonneg (x - 1/4)
      have h' : |x - 1/4| = 0 := le_antisymm (hx.trans hr0) this
      have := abs_eq_zero.mp h'
      linarith
    exact ⟨z t (le_trans (le_max_left _ _) (le_max_left _ _)), z δ (le_trans (le_max_right _ _) (le_max_left _ _)),
      z t' (le_trans (le_max_left _ _) (le_max_right _ _)), z δ' (le_trans (le_max_right _ _) (le_max_right _ _))⟩
  · have h := phi8_out hD hD' hloc
    push_cast at h
    linarith

end ThmA
end Borsuk58

#print axioms Borsuk58.ThmA.phi8_local
#print axioms Borsuk58.ThmA.phi8_nonpos
#print axioms Borsuk58.ThmA.phi8_star
