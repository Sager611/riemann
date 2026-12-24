import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
Finite and algebraic parts of REDUCTION.md and CLOSED.md (three contacts at r = 1/3).
Checked here: coordinates on the edge sets, the polar form, turning a bound from one bearing to another,
the quotient bound of (T3), two steps of Lemma 8, the colouring rule from "no path", the arcs of a state,
and the combinatorial core of "no coexistence".
Not formalised: compactness, limits, and the certified inequality (OSI).
-/

noncomputable section

namespace HalfCircle

/-- REDUCTION, Lemma 2: on an edge set both coordinates exceed the depth, unless the point is a contact. -/
theorem coord_gt_depth (p q d : ℝ) (hd1 : d ≤ 1) (hs : p + q = 1 + d) (hp : 0 ≤ p)
    (hB : 0 ≤ 3 * p * q - 3 * d - d ^ 2) (hnc : ¬ (d = 0 ∧ p = 0)) : d < p := by
  by_contra h
  have hpd : p ≤ d := not_lt.mp h
  have hq : q = 1 + d - p := by linarith
  have h1 : 0 ≤ (d - p) * (1 - p) := mul_nonneg (by linarith) (by linarith)
  have h2 : d ^ 2 ≤ 0 := by
    rw [hq] at hB
    nlinarith [h1, hB]
  have h3 : d = 0 := pow_eq_zero_iff (two_ne_zero) |>.mp (le_antisymm h2 (sq_nonneg d))
  exact hnc ⟨h3, le_antisymm (by linarith) hp⟩

/-- REDUCTION, (Q). Here Z = 3p - d, m = d/Z, R = (3q - d)/Z and |b|^2 = 3pq - 3d - d^2. -/
theorem quadric (p q d : ℝ) (hs : p + q = 1 + d) (hZ : 3 * p - d ≠ 0) :
    (1 - 2 * (d / (3 * p - d))) * ((3 * q - d) / (3 * p - d)) =
      3 * ((3 * p * q - 3 * d - d ^ 2) / (3 * p - d) ^ 2) + 2 * (d / (3 * p - d))
        - (d / (3 * p - d)) ^ 2 := by
  have hq : q = 1 + d - p := by linarith
  subst hq
  field_simp
  ring

/-- REDUCTION, Lemma 3 (a): the pairing of two edge points in polar form. -/
theorem polar_form (p d b1 b2 p' d' b1' b2' : ℝ) (hZ : 3 * p - d ≠ 0) (hZ' : 3 * p' - d' ≠ 0) :
    3 * p * p' + 2 * (b1 * b1' + b2 * b2') - d * d' =
      (3 * p - d) * (3 * p' - d') *
        (2 * (b1 / (3 * p - d) * (b1' / (3 * p' - d')) + b2 / (3 * p - d) * (b2' / (3 * p' - d')))
          + (1 + d / (3 * p - d) + d' / (3 * p' - d')
              - 2 * (d / (3 * p - d)) * (d' / (3 * p' - d'))) / 3) := by
  field_simp
  ring

/-- REDUCTION, Lemma 5 (Y1) in coordinates: e(eta) is the first axis, sigma = eta + phi with cosine co and sine si,
c = (c1, c2), and t = (t1, t2) is behind c. -/
theorem turn_forward (c1 c2 t1 t2 K co si : ℝ) (hc : 0 < c1) (hsi : 0 ≤ si)
    (hbehind : t2 * c1 ≤ t1 * c2) (hpos : 0 ≤ c1 * co + c2 * si) (h : t1 ≤ K * c1) :
    t1 * co + t2 * si ≤ K * (c1 * co + c2 * si) := by
  have h1 : c1 * (t1 * co + t2 * si) ≤ t1 * (c1 * co + c2 * si) := by
    nlinarith [mul_le_mul_of_nonneg_right hbehind hsi]
  have h2 : t1 * (c1 * co + c2 * si) ≤ K * c1 * (c1 * co + c2 * si) :=
    mul_le_mul_of_nonneg_right h hpos
  have h3 : c1 * (t1 * co + t2 * si) ≤ c1 * (K * (c1 * co + c2 * si)) := by linarith
  exact le_of_mul_le_mul_left h3 hc

/-- REDUCTION, the claim in Lemma 7 (T3): m = m_b, k = m_t, r = r_t^2, S the scale. -/
theorem quotient_bound (S r m k : ℝ) (hS : 0 < S) (hk : 0 ≤ k) (hkm : k < m) (hm : m < 1 / 2)
    (hR : (S + 2 * m - m ^ 2) / (1 - 2 * m) ≤ (S * r + 2 * k - k ^ 2) / (1 - 2 * k)) :
    1 < r ∧ ((S + 2 * m - m ^ 2) / (1 - 2 * m) + m) / ((S * r + 2 * k - k ^ 2) / (1 - 2 * k) + k)
      ≤ (3 * r - 1) / (2 * r) := by
  have hA : 0 < 1 - 2 * m := by linarith
  have hA' : 0 < 1 - 2 * k := by linarith
  have hD : 0 < m - k := by linarith
  have hG : 0 < 2 - m - k + 2 * m * k := by nlinarith
  have hR' : (S + 2 * m - m ^ 2) * (1 - 2 * k) ≤ (S * r + 2 * k - k ^ 2) * (1 - 2 * m) :=
    (div_le_div_iff₀ hA hA').mp hR
  have hmain : (m - k) * (2 - m - k + 2 * m * k) ≤ S * (r * (1 - 2 * m) - (1 - 2 * k)) := by
    nlinarith [hR']
  have hrho : 0 < r * (1 - 2 * m) - (1 - 2 * k) := by
    by_contra hneg
    have : S * (r * (1 - 2 * m) - (1 - 2 * k)) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos hS.le (not_lt.mp hneg)
    nlinarith [mul_pos hD hG]
  have hr1 : 1 < r := by
    by_contra hle
    have : r * (1 - 2 * m) ≤ 1 * (1 - 2 * m) := mul_le_mul_of_nonneg_right (not_lt.mp hle) hA.le
    linarith
  refine ⟨hr1, ?_⟩
  obtain ⟨Rb, hRb⟩ : ∃ x, x = (S + 2 * m - m ^ 2) / (1 - 2 * m) := ⟨_, rfl⟩
  obtain ⟨Rt, hRt⟩ : ∃ x, x = (S * r + 2 * k - k ^ 2) / (1 - 2 * k) := ⟨_, rfl⟩
  rw [← hRb, ← hRt] at hR ⊢
  have hRbA : Rb * (1 - 2 * m) = S + 2 * m - m ^ 2 := by rw [hRb]; field_simp
  have hRbpos : 0 < Rb := by
    rw [hRb]; apply div_pos _ hA; nlinarith
  have hden : 0 < Rt + k := by linarith
  have hden' : 0 < Rb + k := by linarith
  have step1 : (Rb + m) / (Rt + k) ≤ (Rb + m) / (Rb + k) :=
    div_le_div_of_nonneg_left (by linarith) hden' (by linarith)
  refine le_trans step1 ?_
  rw [div_le_div_iff₀ hden' (by linarith)]
  have key : 2 * r * (m - k) ≤ (r - 1) * (Rb + k) := by
    obtain ⟨rho, hrhodef⟩ : ∃ x, x = r * (1 - 2 * m) - (1 - 2 * k) := ⟨_, rfl⟩
    obtain ⟨H, hH⟩ : ∃ x, x = 2 * m - m ^ 2 + k * (1 - 2 * m) := ⟨_, rfl⟩
    obtain ⟨G, hGd⟩ : ∃ x, x = 2 - m - k + 2 * m * k := ⟨_, rfl⟩
    rw [← hrhodef] at hmain hrho
    rw [← hGd] at hmain hG
    have e1 : r * (1 - 2 * m) = rho + (1 - 2 * k) := by rw [hrhodef]; ring
    have e2 : (r - 1) * (1 - 2 * m) = rho + 2 * (m - k) := by rw [hrhodef]; ring
    have e3 : (Rb + k) * (1 - 2 * m) = S + H := by rw [hH]; linarith [hRbA]
    have p1 : 0 ≤ H - 2 * (m - k) * (1 - 2 * m) := by
      have : H - 2 * (m - k) * (1 - 2 * m) = 3 * m ^ 2 + 3 * k * (1 - 2 * m) := by rw [hH]; ring
      rw [this]; positivity
    have p2 : 0 ≤ G + 2 * H - 2 * ((1 - 2 * m) * (1 - 2 * k)) := by
      have : G + 2 * H - 2 * ((1 - 2 * m) * (1 - 2 * k))
          = m * (7 - 2 * m) + 5 * k * (1 - 2 * m) := by rw [hH, hGd]; ring
      rw [this]
      have a1 : 0 ≤ m * (7 - 2 * m) := mul_nonneg (by linarith) (by linarith)
      have a2 : 0 ≤ 5 * k * (1 - 2 * m) := by positivity
      linarith
    have big : (rho + 2 * (m - k)) * (S + H) * rho
        - 2 * (rho + (1 - 2 * k)) * (m - k) * (1 - 2 * m) * rho
        = rho ^ 2 * (H - 2 * (m - k) * (1 - 2 * m))
          + (m - k) * rho * (G + 2 * H - 2 * ((1 - 2 * m) * (1 - 2 * k)))
          + (rho + 2 * (m - k)) * (S * rho - (m - k) * G) + 2 * (m - k) ^ 2 * G := by ring
    have q1 : 0 ≤ rho ^ 2 * (H - 2 * (m - k) * (1 - 2 * m)) := mul_nonneg (sq_nonneg _) p1
    have q2 : 0 ≤ (m - k) * rho * (G + 2 * H - 2 * ((1 - 2 * m) * (1 - 2 * k))) :=
      mul_nonneg (mul_nonneg hD.le hrho.le) p2
    have q3 : 0 ≤ (rho + 2 * (m - k)) * (S * rho - (m - k) * G) :=
      mul_nonneg (by linarith) (by linarith)
    have q4 : 0 ≤ 2 * (m - k) ^ 2 * G := by positivity
    have pos : 0 < (1 - 2 * m) * (1 - 2 * m) * rho := mul_pos (mul_pos hA hA) hrho
    refine le_of_mul_le_mul_right ?_ pos
    calc 2 * r * (m - k) * ((1 - 2 * m) * (1 - 2 * m) * rho)
        = 2 * (r * (1 - 2 * m)) * (m - k) * (1 - 2 * m) * rho := by ring
      _ = 2 * (rho + (1 - 2 * k)) * (m - k) * (1 - 2 * m) * rho := by rw [e1]
      _ ≤ (rho + 2 * (m - k)) * (S + H) * rho := by linarith
      _ = ((r - 1) * (1 - 2 * m)) * ((Rb + k) * (1 - 2 * m)) * rho := by rw [e2, e3]
      _ = (r - 1) * (Rb + k) * ((1 - 2 * m) * (1 - 2 * m) * rho) := by ring
  nlinarith [key]

/-- REDUCTION, Lemma 8: adding the larger of two increments to the numerator. -/
theorem add_quotient (S nt nc Et Ec : ℝ) (h1 : 0 < nt) (h2 : nt < nc) (hE : Ec ≤ Et) (hEt : 0 ≤ Et)
    (hpos : 0 < S * nc + Ec) : nt / nc ≤ (S * nt + Et) / (S * nc + Ec) := by
  have hnc : 0 < nc := h1.trans h2
  rw [div_le_div_iff₀ hnc hpos]
  have : nt * Ec ≤ Et * nc := by
    rcases le_total 0 Ec with h | h
    · calc nt * Ec ≤ nc * Ec := mul_le_mul_of_nonneg_right h2.le h
        _ ≤ nc * Et := mul_le_mul_of_nonneg_left hE hnc.le
        _ = Et * nc := by ring
    · exact (mul_nonpos_of_nonneg_of_nonpos h1.le h).trans (mul_nonneg hEt hnc.le)
  nlinarith

/-- REDUCTION, Lemma 8: the quotient (fU - 1)/(fV - 1) is least at f = 1. -/
theorem scale_quotient (f U V : ℝ) (hf : 1 ≤ f) (hU : 1 < U) (hV : U ≤ V) :
    (U - 1) / (V - 1) ≤ (f * U - 1) / (f * V - 1) := by
  have h1 : 0 < V - 1 := by linarith
  have h2 : 0 < f * V - 1 := by nlinarith
  rw [div_le_div_iff₀ h1 h2]
  nlinarith [mul_nonneg (sub_nonneg.mpr hf) (sub_nonneg.mpr hV)]

/-- REDUCTION, Lemma 1. The arcs A1, A2, A3, A4 are numbered 0, 1, 2, 3; colours 0, 1, 2 belong to the contacts i, k, j. -/
theorem rule {V : Type} (U : V → V → Prop) (hsymm : ∀ x y, U x y → U y x) (arc : V → Fin 4) (Ti Tk Tj : V → Prop)
    (harc : ∀ x y, U x y → arc x ≠ arc y) (hij : ∀ x, Ti x → ¬ Tj x) (hkj : ∀ x, Tk x → ¬ Tj x)
    (hno : ∀ w x y, arc w = 3 → arc x = 0 → arc y = 1 → Ti x → Tk y → U w x → U x y → False) :
    ∃ c : V → Fin 5, (∀ x y, U x y → c x ≠ c y) ∧ (∀ x, c x = 0 → ¬ Ti x) ∧ (∀ x, c x = 1 → ¬ Tk x)
      ∧ (∀ x, c x = 2 → ¬ Tj x) := by
  classical
  let B : V → Prop := fun x => Ti x ∧ ∃ y, arc y = 1 ∧ Tk y ∧ U x y
  let c : V → Fin 5 := fun x =>
    if arc x = 0 then (if Ti x then (if B x then 4 else 2) else 0)
    else if arc x = 1 then (if Tk x then 2 else 1)
    else if arc x = 2 then 3 else 4
  have h4 : ∀ x, arc x = 0 ∨ arc x = 1 ∨ arc x = 2 ∨ arc x = 3 := by
    intro x; generalize arc x = a; revert a; decide
  have c0 : ∀ x, arc x = 0 → c x = if Ti x then (if B x then 4 else 2) else 0 := by
    intro x h; simp only [c, h, ite_true]
  have c1 : ∀ x, arc x = 1 → c x = if Tk x then 2 else 1 := by
    intro x h; simp only [c, h]; rw [ite_eq_right (by decide)]; simp
  have c2 : ∀ x, arc x = 2 → c x = 3 := by
    intro x h; simp only [c, h]; rw [ite_eq_right (by decide), ite_eq_right (by decide)]; simp
  have c3 : ∀ x, arc x = 3 → c x = 4 := by
    intro x h; simp only [c, h]; rw [ite_eq_right (by decide), ite_eq_right (by decide), ite_eq_right (by decide)]
  have half : ∀ x y, U x y → c x = c y → arc x < arc y → False := by
    intro x y hxy hc hlt
    have hyx := hsymm x y hxy
    rcases h4 x with hx | hx | hx | hx <;> rcases h4 y with hy | hy | hy | hy <;>
      rw [hx, hy] at hlt <;> first | (exact absurd hlt (by decide)) | skip
    · rw [c0 x hx, c1 y hy] at hc
      by_cases t1 : Ti x <;> by_cases t2 : Tk y <;> by_cases t4 : B x <;> simp only [t1, t2, t4, ite_true, ite_false] at hc
      all_goals first
        | (exact absurd hc (by decide))
        | (exact t4 ⟨t1, y, hy, t2, hxy⟩)
    · rw [c0 x hx, c2 y hy] at hc
      by_cases t1 : Ti x <;> by_cases t4 : B x <;> simp only [t1, t4, ite_true, ite_false] at hc <;>
        exact absurd hc (by decide)
    · rw [c0 x hx, c3 y hy] at hc
      by_cases t1 : Ti x <;> by_cases t4 : B x <;> simp only [t1, t4, ite_true, ite_false] at hc
      all_goals first
        | (exact absurd hc (by decide))
        | (obtain ⟨_, z, hz, hzk, hxz⟩ := t4; exact hno y x z hy hx hz t1 hzk hyx hxz)
    · rw [c1 x hx, c2 y hy] at hc
      by_cases t1 : Tk x <;> simp only [t1, ite_true, ite_false] at hc <;> exact absurd hc (by decide)
    · rw [c1 x hx, c3 y hy] at hc
      by_cases t1 : Tk x <;> simp only [t1, ite_true, ite_false] at hc <;> exact absurd hc (by decide)
    · rw [c2 x hx, c3 y hy] at hc
      exact absurd hc (by decide)
  refine ⟨c, ?_, ?_, ?_, ?_⟩
  · intro x y hxy hc
    rcases lt_trichotomy (arc x) (arc y) with h | h | h
    · exact half x y hxy hc h
    · exact harc x y hxy h
    · exact half y x (hsymm x y hxy) hc.symm h
  · intro x hc hT
    rcases h4 x with hx | hx | hx | hx
    · rw [c0 x hx, ite_eq_left hT] at hc
      by_cases t4 : B x <;> simp only [t4, ite_true, ite_false] at hc <;> exact absurd hc (by decide)
    · rw [c1 x hx] at hc
      by_cases t3 : Tk x <;> simp only [t3, ite_true, ite_false] at hc <;> exact absurd hc (by decide)
    · rw [c2 x hx] at hc; exact absurd hc (by decide)
    · rw [c3 x hx] at hc; exact absurd hc (by decide)
  · intro x hc hT
    rcases h4 x with hx | hx | hx | hx
    · rw [c0 x hx] at hc
      by_cases t1 : Ti x <;> by_cases t4 : B x <;> simp only [t1, t4, ite_true, ite_false] at hc <;>
        exact absurd hc (by decide)
    · rw [c1 x hx, ite_eq_left hT] at hc; exact absurd hc (by decide)
    · rw [c2 x hx] at hc; exact absurd hc (by decide)
    · rw [c3 x hx] at hc; exact absurd hc (by decide)
  · intro x hc hT
    have n1 : ¬ Ti x := fun h => hij x h hT
    have n2 : ¬ Tk x := fun h => hkj x h hT
    rcases h4 x with hx | hx | hx | hx
    · rw [c0 x hx, ite_eq_right n1] at hc; exact absurd hc (by decide)
    · rw [c1 x hx, ite_eq_right n2] at hc; exact absurd hc (by decide)
    · rw [c2 x hx] at hc; exact absurd hc (by decide)
    · rw [c3 x hx] at hc; exact absurd hc (by decide)

/-- CLOSED, states: bearings from an arc [u, v] of B_i and the arc [v - 90, u + 90] of B_k differ by at most 90. -/
theorem state_angle (u v y x : ℝ) (h1 : u ≤ y) (h2 : y ≤ v) (h3 : v - 90 ≤ x) (h4 : x ≤ u + 90) : |y - x| ≤ 90 := by
  rw [abs_le]; constructor <;> linarith

/-- CLOSED, Lemma 2 (no coexistence), combinatorial core. s and s' are the scales along the two chains, L the gain,
n the first index of the first chain with s n ≥ rho; type (I) or (II) holds whenever n + m ≡ q (mod 4). -/
theorem no_coexistence (s s' : ℕ → ℝ) (L rho : ℝ) (n N' q : ℕ) (hL : 1 < L) (hq : q < 4) (hn : 3 ≤ n)
    (hs : ∀ k, 0 < s k) (hs' : ∀ k, 0 < s' k) (hlow : ∀ k, k < n → s k < rho) (hhigh : rho ≤ s n)
    (hlow' : ∀ m, m ≤ 4 → s' m < rho) (hhigh' : ∀ m, m ≤ N' → N' ≤ m + 3 → rho ≤ s' m) (hN : 4 ≤ N')
    (H : ∀ a m, a ≤ n → m ≤ N' → (a + m) % 4 = q →
      ((∀ k, k + 1 = a → L * s' m ≤ s k) ∧ (∀ k, k = a + 1 → k ≤ n → L * s' m ≤ s k)) ∨
      ((∀ k, k + 1 = m → L * s a ≤ s' k) ∧ (∀ k, k = m + 1 → k ≤ N' → L * s a ≤ s' k))) : False := by
  have grow : ∀ x : ℝ, 0 < x → x < L * x := fun x hx => by nlinarith
  have all : ∀ t m, m < 4 → (n + m) % 4 = q → m + 4 * t ≤ N' → L * s' (m + 4 * t) ≤ s (n - 1) := by
    intro t
    induction t with
    | zero =>
      intro m hm hr hle
      rcases H n (m + 4 * 0) le_rfl hle (by omega) with h | h
      · exact h.1 (n - 1) (by omega)
      · exfalso
        have h1 := h.2 (m + 1) (by omega) (by omega)
        have h2 := hlow' (m + 1) (by omega)
        linarith [grow (s n) (hs n)]
    | succ t ih =>
      intro m hm hr hle
      have I0 := ih m hm hr (by omega)
      rcases H n (m + 4 * (t + 1)) le_rfl hle (by omega) with h | h
      · exact h.1 (n - 1) (by omega)
      · exfalso
        obtain ⟨M, hM⟩ : ∃ M, M = m + 4 * t := ⟨_, rfl⟩
        rw [← hM] at I0
        have II : L * s n ≤ s' (M + 3) := h.1 (M + 3) (by omega)
        have I1 : L * s' (M + 1) ≤ s (n - 2) := by
          rcases H (n - 1) (M + 1) (by omega) (by omega) (by omega) with g | g
          · exact g.1 (n - 2) (by omega)
          · have := g.1 M rfl
            linarith [grow _ (hs' M), grow _ (hs (n - 1))]
        have I2 : L * s' (M + 2) ≤ s (n - 3) := by
          rcases H (n - 2) (M + 2) (by omega) (by omega) (by omega) with g | g
          · exact g.1 (n - 3) (by omega)
          · have := g.1 (M + 1) rfl
            linarith [grow _ (hs' (M + 1)), grow _ (hs (n - 2))]
        have I3 : L * s' (M + 3) ≤ s (n - 2) := by
          rcases H (n - 3) (M + 3) (by omega) (by omega) (by omega) with g | g
          · exact g.2 (n - 2) (by omega) (by omega)
          · have := g.1 (M + 2) rfl
            linarith [grow _ (hs' (M + 2)), grow _ (hs (n - 3))]
        have l1 := hlow (n - 2) (by omega)
        linarith [grow _ (hs' (M + 3)), grow _ (hs n)]
  obtain ⟨m, hm, hr⟩ : ∃ m, m < 4 ∧ (n + m) % 4 = q := ⟨(q + 3 * n) % 4, by omega, by omega⟩
  have hle : m + 4 * ((N' - m) / 4) ≤ N' := by omega
  have h1 := all ((N' - m) / 4) m hm hr hle
  have h2 := hhigh' (m + 4 * ((N' - m) / 4)) hle (by omega)
  have h3 := hlow (n - 1) (by omega)
  linarith [grow _ (hs' (m + 4 * ((N' - m) / 4)))]

end HalfCircle

end

#print axioms HalfCircle.coord_gt_depth
#print axioms HalfCircle.quadric
#print axioms HalfCircle.polar_form
#print axioms HalfCircle.turn_forward
#print axioms HalfCircle.quotient_bound
#print axioms HalfCircle.add_quotient
#print axioms HalfCircle.scale_quotient
#print axioms HalfCircle.rule
#print axioms HalfCircle.state_angle
#print axioms HalfCircle.no_coexistence
