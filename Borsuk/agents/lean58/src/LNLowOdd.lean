import LNCone

/-! # Copositivity behind the central-cone low regime, every n (agent lean58; rows58 LOW.md §2 Theorem LR, KKT proof)

Q(p, q) = ⟨p, q⟩ - (Σp)(Σq)/(n+1) on ℝⁿ, G_c(p, q) = c(Q(p,p) + Q(q,q)) + 2Q(p,q).
copos: if c ≥ 0 and k l ≤ c² (k+1)(l+1) whenever k, l ≥ 1, k + l ≤ n, then G_c ≥ 0 on ℝⁿ₊ × ℝⁿ₊.
Proof (LOW.md §2 in the α = 1 form): otherwise the maximiser z* of ψ = -2Q(p,q)/(Q(p,p) + Q(q,q)) on the compact set
{p, q ≥ 0, Σp + Σq = 1} has c* = ψ(z*) > c; G_{c*} ≥ 0 on the orthant with G_{c*}(z*) = 0 gives first-order conditions
(no empty coordinate; shared coordinates p_a = σ/N, q_a = σ'/N; private ones p_a = σ/N + σ'/(c*N)), whence
c*²(k+1)(l+1) = k l for the numbers k, l of private coordinates — contradiction.
Used in LNLowSharp (low_regime_c, low5_sharp, low7_sharp: sufficiency at LOW.md's optimal constants; optimality of
the constants is not formalised). -/

namespace Borsuk58
namespace LowOdd

open Finset

variable {n : ℕ}

/-- Q(p, q) = ⟨p, q⟩ - (Σp)(Σq)/(n+1). -/
noncomputable def Qf (n : ℕ) (p q : Fin n → ℝ) : ℝ :=
  ∑ a, p a * q a - (∑ a, p a) * (∑ a, q a) / ((n : ℝ) + 1)

/-- G_c(p, q) = c (Q(p,p) + Q(q,q)) + 2 Q(p,q). -/
noncomputable def G (n : ℕ) (c : ℝ) (p q : Fin n → ℝ) : ℝ := c * (Qf n p p + Qf n q q) + 2 * Qf n p q

theorem Qf_comm (p q : Fin n → ℝ) : Qf n p q = Qf n q p := by
  unfold Qf; rw [Finset.sum_congr rfl (fun a _ => mul_comm (p a) (q a)), mul_comm (∑ a, p a)]

/-- Q(p,p) ≥ |p|²/(n+1). -/
theorem Qf_self_ge (p : Fin n → ℝ) : (∑ a, p a ^ 2) / ((n : ℝ) + 1) ≤ Qf n p p := by
  have hN : (0 : ℝ) < n + 1 := by positivity
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := p)
  rw [Finset.card_univ, Fintype.card_fin] at hcs
  unfold Qf
  have e : ∑ a, p a * p a = ∑ a, p a ^ 2 := Finset.sum_congr rfl fun a _ => (sq (p a)).symm
  rw [e, ← sq]
  rw [div_le_iff₀ hN, sub_mul, div_mul_cancel₀ _ hN.ne']
  push_cast at hcs
  nlinarith

theorem Qf_self_pos (p : Fin n → ℝ) (hp : p ≠ 0) : 0 < Qf n p p := by
  have hN : (0 : ℝ) < n + 1 := by positivity
  obtain ⟨a, ha⟩ : ∃ a, p a ≠ 0 := by
    by_contra h; push_neg at h; exact hp (funext h)
  have h1 : 0 < ∑ b, p b ^ 2 :=
    lt_of_lt_of_le (by positivity) (Finset.single_le_sum (f := fun b => p b ^ 2) (fun b _ => sq_nonneg _)
      (Finset.mem_univ a))
  exact lt_of_lt_of_le (div_pos h1 hN) (Qf_self_ge p)

/-- The a-th coordinate vector. -/
noncomputable def ev (a : Fin n) : Fin n → ℝ := fun b => if b = a then 1 else 0

theorem ev_sum_mul (a : Fin n) (r : Fin n → ℝ) : ∑ b, ev a b * r b = r a := by
  simp [ev, ite_mul, Finset.sum_ite_eq']

theorem ev_sum (a : Fin n) : ∑ b, ev a b = 1 := by
  simp [ev, Finset.sum_ite_eq']

theorem ev_nonneg (a b : Fin n) : 0 ≤ ev a b := by
  unfold ev; split_ifs <;> norm_num

theorem ev_self (a : Fin n) : ev a a = 1 := by simp [ev]

theorem ev_ne {a b : Fin n} (h : b ≠ a) : ev a b = 0 := by simp [ev, h]

theorem sum_update (p : Fin n → ℝ) (a : Fin n) (ε : ℝ) : ∑ b, (p + ε • ev a) b = ∑ b, p b + ε := by
  have h : ∑ b, (p + ε • ev a) b = ∑ b, p b + ε * ∑ b, ev a b := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun b _ => by simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  rw [h, ev_sum, mul_one]

/-- First variation along a coordinate direction. -/
theorem Qf_update_left (p r : Fin n → ℝ) (a : Fin n) (ε : ℝ) :
    Qf n (p + ε • ev a) r = Qf n p r + ε * (r a - (∑ b, r b) / ((n : ℝ) + 1)) := by
  unfold Qf
  have h1 : ∑ b, (p + ε • ev a) b * r b = ∑ b, p b * r b + ε * ∑ b, ev a b * r b := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun b _ => by simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  rw [h1, ev_sum_mul, sum_update]; ring

theorem Qf_update_self (p : Fin n → ℝ) (a : Fin n) (ε : ℝ) :
    Qf n (p + ε • ev a) (p + ε • ev a)
      = Qf n p p + 2 * ε * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + ε ^ 2 * (1 - 1 / ((n : ℝ) + 1)) := by
  rw [Qf_update_left, Qf_comm p (p + ε • ev a), Qf_update_left, sum_update]
  have h3 : (p + ε • ev a) a = p a + ε := by
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, ev_self, mul_one]
  rw [h3]; ring

theorem G_update_left (c : ℝ) (p q : Fin n → ℝ) (a : Fin n) (ε : ℝ) :
    G n c (p + ε • ev a) q = G n c p q
      + 2 * ε * (c * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + (q a - (∑ b, q b) / ((n : ℝ) + 1)))
      + c * ε ^ 2 * (1 - 1 / ((n : ℝ) + 1)) := by
  unfold G; rw [Qf_update_self, Qf_update_left]; ring

theorem G_symm (c : ℝ) (p q : Fin n → ℝ) : G n c p q = G n c q p := by
  unfold G; rw [Qf_comm p q]; ring

/-- If g ≥ -C ε for all small ε > 0, then g ≥ 0. -/
theorem nonneg_of_eps {g C : ℝ} (hC : 0 ≤ C) (h : ∀ ε : ℝ, 0 < ε → ε ≤ 1 → -(C * ε) ≤ g) : 0 ≤ g := by
  by_contra hg
  push_neg at hg
  have hε : 0 < min (-g / (2 * (C + 1))) 1 := lt_min (by apply div_pos; linarith; linarith) one_pos
  have h1 := h _ hε (min_le_right _ _)
  have h2 : min (-g / (2 * (C + 1))) 1 ≤ -g / (2 * (C + 1)) := min_le_left _ _
  have h3 : C * min (-g / (2 * (C + 1))) 1 ≤ C * (-g / (2 * (C + 1))) := mul_le_mul_of_nonneg_left h2 hC
  have h4 : C * (-g / (2 * (C + 1))) < -g := by
    rw [mul_div_assoc']
    rw [div_lt_iff₀ (by positivity)]
    nlinarith
  linarith

/-- **First-order conditions** at a zero of G_c ≥ 0 on the orthant. -/
theorem kkt {c : ℝ} (hc : 0 ≤ c) (hG : ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n c p q)
    {p q : Fin n → ℝ} (hp : ∀ a, 0 ≤ p a) (hq : ∀ a, 0 ≤ q a) (h0 : G n c p q = 0) (a : Fin n) :
    0 ≤ c * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + (q a - (∑ b, q b) / ((n : ℝ) + 1)) ∧
    (0 < p a → c * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + (q a - (∑ b, q b) / ((n : ℝ) + 1)) = 0) := by
  set g := c * (p a - (∑ b, p b) / ((n : ℝ) + 1)) + (q a - (∑ b, q b) / ((n : ℝ) + 1)) with hg
  have hN : (0 : ℝ) < n + 1 := by positivity
  set C := c * (1 - 1 / ((n : ℝ) + 1)) with hC
  have hC0 : 0 ≤ C := by
    rw [hC]; apply mul_nonneg hc
    rw [sub_nonneg, div_le_one hN]; linarith
  have hplus : ∀ ε : ℝ, 0 < ε → ε ≤ 1 → -(C * ε) ≤ 2 * g := by
    intro ε hε _
    have h := hG (p + ε • ev a) q (fun b => by
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      exact add_nonneg (hp b) (mul_nonneg hε.le (ev_nonneg a b))) hq
    rw [G_update_left, h0] at h
    have : 0 ≤ ε * (2 * g + C * ε) := by nlinarith
    have := (mul_nonneg_iff_of_pos_left hε).mp this
    linarith
  have hge : 0 ≤ 2 * g := nonneg_of_eps hC0 hplus
  refine ⟨by linarith, fun hpa => ?_⟩
  have hminus : ∀ ε : ℝ, 0 < ε → ε ≤ 1 → -(C * ε) ≤ -(2 * g) := by
    intro ε hε hε1
    set δ := min ε (p a) with hδ
    have hδ0 : 0 < δ := lt_min hε hpa
    have hδe : δ ≤ ε := min_le_left _ _
    have hδp : δ ≤ p a := min_le_right _ _
    have h := hG (p + (-δ) • ev a) q (fun b => by
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      by_cases hb : b = a
      · subst hb; rw [ev_self]; linarith
      · rw [ev_ne hb]; linarith [hp b]) hq
    rw [G_update_left, h0] at h
    have h2 : 0 ≤ δ * (-(2 * g) + C * δ) := by nlinarith
    have h3 := (mul_nonneg_iff_of_pos_left hδ0).mp h2
    have h4 : C * δ ≤ C * ε := mul_le_mul_of_nonneg_left hδe hC0
    linarith
  have hle : 0 ≤ -(2 * g) := nonneg_of_eps hC0 hminus
  linarith

theorem sum_ind_fin (S : Finset (Fin n)) (x : ℝ) : ∑ a, (if a ∈ S then x else 0) = S.card * x := by
  rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]

/-- The counting identity at a zero of G_{c} (0 < c < 1, σ, σ' > 0): c²(k+1)(l+1) = k l, k + l ≤ n. -/
theorem count_identity {c : ℝ} (hc0 : 0 < c) (hc1 : c < 1)
    (hG : ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n c p q)
    {p q : Fin n → ℝ} (hp : ∀ a, 0 ≤ p a) (hq : ∀ a, 0 ≤ q a) (h0 : G n c p q = 0)
    (hσ : 0 < ∑ b, p b) (hσ' : 0 < ∑ b, q b) :
    ∃ k l : ℕ, k + l ≤ n ∧ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1) = k * l := by
  classical
  have hN : (0 : ℝ) < n + 1 := by positivity
  set σ := ∑ b, p b with hσdef
  set σ' := ∑ b, q b with hσ'def
  have K1 := fun a => kkt hc0.le hG hp hq h0 a
  have K2 := fun a => kkt hc0.le (fun p' q' hp' hq' => by rw [G_symm]; exact hG q' p' hq' hp') hq hp
    (by rw [G_symm]; exact h0) a
  have hne : ∀ a, 0 < p a ∨ 0 < q a := by
    intro a
    by_contra h
    push_neg at h
    have hpa : p a = 0 := le_antisymm h.1 (hp a)
    have hqa : q a = 0 := le_antisymm h.2 (hq a)
    have := (K1 a).1
    rw [hpa, hqa] at this
    have h1 : 0 < c * (σ / ((n : ℝ) + 1)) := mul_pos hc0 (div_pos hσ hN)
    have h2 : 0 < σ' / ((n : ℝ) + 1) := div_pos hσ' hN
    linarith
  have zp : ∀ a, ¬ 0 < p a → p a = 0 := fun a h => le_antisymm (not_lt.mp h) (hp a)
  have zq : ∀ a, ¬ 0 < q a → q a = 0 := fun a h => le_antisymm (not_lt.mp h) (hq a)
  have vS : ∀ a, 0 < p a → 0 < q a → p a = σ / ((n : ℝ) + 1) ∧ q a = σ' / ((n : ℝ) + 1) := by
    intro a h1 h2
    have e1 := (K1 a).2 h1
    have e2 := (K2 a).2 h2
    have h3 : (1 - c ^ 2) * (p a - σ / ((n : ℝ) + 1)) = 0 := by linear_combination e2 - c * e1
    have h4 : 1 - c ^ 2 ≠ 0 := by nlinarith
    have h5 := (mul_eq_zero.mp h3).resolve_left h4
    constructor
    · linarith
    · have : q a - σ' / ((n : ℝ) + 1) = 0 := by rw [h5] at e1; linarith
      linarith
  have vP : ∀ a, 0 < p a → ¬ 0 < q a → p a = σ / ((n : ℝ) + 1) + σ' / (c * ((n : ℝ) + 1)) := by
    intro a h1 h2
    have e1 := (K1 a).2 h1
    rw [zq a h2] at e1
    field_simp
    field_simp at e1
    linarith
  have vQ : ∀ a, ¬ 0 < p a → 0 < q a → q a = σ' / ((n : ℝ) + 1) + σ / (c * ((n : ℝ) + 1)) := by
    intro a h1 h2
    have e2 := (K2 a).2 h2
    rw [zp a h1] at e2
    field_simp
    field_simp at e2
    linarith
  set Sh := Finset.univ.filter (fun a => 0 < p a ∧ 0 < q a) with hSh
  set Pp := Finset.univ.filter (fun a => 0 < p a ∧ ¬ 0 < q a) with hPp
  set Pq := Finset.univ.filter (fun a => ¬ 0 < p a ∧ 0 < q a) with hPq
  have mSh : ∀ a, a ∈ Sh ↔ 0 < p a ∧ 0 < q a := fun a => by simp [hSh]
  have mPp : ∀ a, a ∈ Pp ↔ 0 < p a ∧ ¬ 0 < q a := fun a => by simp [hPp]
  have mPq : ∀ a, a ∈ Pq ↔ ¬ 0 < p a ∧ 0 < q a := fun a => by simp [hPq]
  have hpdec : ∀ a, p a = (if a ∈ Sh then σ / ((n : ℝ) + 1) else 0)
      + (if a ∈ Pp then σ / ((n : ℝ) + 1) + σ' / (c * ((n : ℝ) + 1)) else 0) := by
    intro a
    by_cases h1 : 0 < p a <;> by_cases h2 : 0 < q a
    · rw [if_pos ((mSh a).mpr ⟨h1, h2⟩), if_neg (fun h => ((mPp a).mp h).2 h2), add_zero]; exact (vS a h1 h2).1
    · rw [if_neg (fun h => h2 ((mSh a).mp h).2), if_pos ((mPp a).mpr ⟨h1, h2⟩), zero_add]; exact vP a h1 h2
    · rw [if_neg (fun h => h1 ((mSh a).mp h).1), if_neg (fun h => h1 ((mPp a).mp h).1), add_zero]; exact zp a h1
    · exact absurd (hne a) (by tauto)
  have hqdec : ∀ a, q a = (if a ∈ Sh then σ' / ((n : ℝ) + 1) else 0)
      + (if a ∈ Pq then σ' / ((n : ℝ) + 1) + σ / (c * ((n : ℝ) + 1)) else 0) := by
    intro a
    by_cases h1 : 0 < p a <;> by_cases h2 : 0 < q a
    · rw [if_pos ((mSh a).mpr ⟨h1, h2⟩), if_neg (fun h => ((mPq a).mp h).1 h1), add_zero]; exact (vS a h1 h2).2
    · rw [if_neg (fun h => h2 ((mSh a).mp h).2), if_neg (fun h => h2 ((mPq a).mp h).2), add_zero]; exact zq a h2
    · rw [if_neg (fun h => h1 ((mSh a).mp h).1), if_pos ((mPq a).mpr ⟨h1, h2⟩), zero_add]; exact vQ a h1 h2
    · exact absurd (hne a) (by tauto)
  have hone : ∀ a, (1 : ℝ) = (if a ∈ Sh then 1 else 0) + (if a ∈ Pp then 1 else 0) + (if a ∈ Pq then 1 else 0) := by
    intro a
    by_cases h1 : 0 < p a <;> by_cases h2 : 0 < q a
    · rw [if_pos ((mSh a).mpr ⟨h1, h2⟩), if_neg (fun h => ((mPp a).mp h).2 h2), if_neg (fun h => ((mPq a).mp h).1 h1)]
      norm_num
    · rw [if_neg (fun h => h2 ((mSh a).mp h).2), if_pos ((mPp a).mpr ⟨h1, h2⟩), if_neg (fun h => h2 ((mPq a).mp h).2)]
      norm_num
    · rw [if_neg (fun h => h1 ((mSh a).mp h).1), if_neg (fun h => h1 ((mPp a).mp h).1), if_pos ((mPq a).mpr ⟨h1, h2⟩)]
      norm_num
    · exact absurd (hne a) (by tauto)
  have hcard : (Sh.card : ℝ) + Pp.card + Pq.card = n := by
    have h := Finset.sum_congr rfl (fun a (_ : a ∈ Finset.univ) => hone a)
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one, Finset.sum_add_distrib,
      Finset.sum_add_distrib, sum_ind_fin, sum_ind_fin, sum_ind_fin] at h
    linarith
  have hσsum : σ = Sh.card * (σ / ((n : ℝ) + 1)) + Pp.card * (σ / ((n : ℝ) + 1) + σ' / (c * ((n : ℝ) + 1))) := by
    conv_lhs => rw [hσdef, Finset.sum_congr rfl (fun a _ => hpdec a)]
    rw [Finset.sum_add_distrib, sum_ind_fin, sum_ind_fin]
  have hσ'sum : σ' = Sh.card * (σ' / ((n : ℝ) + 1)) + Pq.card * (σ' / ((n : ℝ) + 1) + σ / (c * ((n : ℝ) + 1))) := by
    conv_lhs => rw [hσ'def, Finset.sum_congr rfl (fun a _ => hqdec a)]
    rw [Finset.sum_add_distrib, sum_ind_fin, sum_ind_fin]
  set s := (Sh.card : ℝ)
  set k := (Pp.card : ℝ)
  set l := (Pq.card : ℝ)
  have hcN : c * ((n : ℝ) + 1) ≠ 0 := by positivity
  have hx : σ / ((n : ℝ) + 1) * ((n : ℝ) + 1) = σ := div_mul_cancel₀ _ hN.ne'
  have hx' : σ' / ((n : ℝ) + 1) * ((n : ℝ) + 1) = σ' := div_mul_cancel₀ _ hN.ne'
  have hy : σ' / (c * ((n : ℝ) + 1)) * (c * ((n : ℝ) + 1)) = σ' := div_mul_cancel₀ _ hcN
  have hy' : σ / (c * ((n : ℝ) + 1)) * (c * ((n : ℝ) + 1)) = σ := div_mul_cancel₀ _ hcN
  have h1' : c * ((n : ℝ) + 1) * σ = c * s * σ + c * k * σ + k * σ' := by
    conv_lhs => rw [hσsum]
    linear_combination (c * s + c * k) * hx + k * hy
  have h2' : c * ((n : ℝ) + 1) * σ' = c * s * σ' + c * l * σ' + l * σ := by
    conv_lhs => rw [hσ'sum]
    linear_combination (c * s + c * l) * hx' + l * hy'
  have hNn : (n : ℝ) + 1 = s + k + l + 1 := by linarith
  have E1 : c * σ * (l + 1) = k * σ' := by linear_combination h1' - c * σ * hNn
  have E2 : c * σ' * (k + 1) = l * σ := by linear_combination h2' - c * σ' * hNn
  refine ⟨Pp.card, Pq.card, ?_, ?_⟩
  · have : (Pp.card : ℝ) + Pq.card ≤ n := by
      have : (0 : ℝ) ≤ Sh.card := Nat.cast_nonneg _
      linarith
    exact_mod_cast this
  · have h3 : (c ^ 2 * (k + 1) * (l + 1) - k * l) * (σ * σ') = 0 := by
      linear_combination (c * σ' * (k + 1)) * E1 + (k * σ') * E2
    have h4 : σ * σ' ≠ 0 := by positivity
    have := (mul_eq_zero.mp h3).resolve_right h4
    linarith

theorem Qf_zero_left (q : Fin n → ℝ) : Qf n 0 q = 0 := by simp [Qf]

theorem Qf_smul (s t : ℝ) (p q : Fin n → ℝ) : Qf n (s • p) (t • q) = s * t * Qf n p q := by
  unfold Qf
  simp only [Pi.smul_apply, smul_eq_mul]
  have e1 : ∑ a, s * p a * (t * q a) = s * t * ∑ a, p a * q a := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun a _ => by ring
  have e2 : ∑ a, s * p a = s * ∑ a, p a := by rw [Finset.mul_sum]
  have e3 : ∑ a, t * q a = t * ∑ a, q a := by rw [Finset.mul_sum]
  rw [e1, e2, e3]; ring

theorem Qf_add_self (p q : Fin n → ℝ) : Qf n (p + q) (p + q) = Qf n p p + Qf n q q + 2 * Qf n p q := by
  unfold Qf
  simp only [Pi.add_apply]
  have e1 : ∑ a, (p a + q a) * (p a + q a) = ∑ a, p a * p a + ∑ a, q a * q a + 2 * ∑ a, p a * q a := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun a _ => by ring
  have e2 : ∑ a, (p a + q a) = ∑ a, p a + ∑ a, q a := Finset.sum_add_distrib
  rw [e1, e2]; ring

/-- **Copositivity of G_c** (Theorem LR, α = 1 form). -/
theorem copos (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1)) :
    ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n c p q := by
  classical
  have hN : (0 : ℝ) < n + 1 := by positivity
  by_contra hbad
  push_neg at hbad
  obtain ⟨p₀, q₀, hp₀, hq₀, hG₀⟩ := hbad
  -- the compact set Z and the ratio ψ
  let D : (Fin n → ℝ) × (Fin n → ℝ) → ℝ := fun z => Qf n z.1 z.1 + Qf n z.2 z.2
  let ψ : (Fin n → ℝ) × (Fin n → ℝ) → ℝ := fun z => -2 * Qf n z.1 z.2 / D z
  let Z : Set ((Fin n → ℝ) × (Fin n → ℝ)) :=
    {z | (∀ a, 0 ≤ z.1 a) ∧ (∀ a, 0 ≤ z.2 a) ∧ ∑ a, z.1 a + ∑ a, z.2 a = 1}
  have hDpos : ∀ z ∈ Z, 0 < D z := by
    rintro ⟨p, q⟩ ⟨hp, hq, hs⟩
    have h1 : 0 ≤ Qf n p p := le_trans (by positivity) (Qf_self_ge p)
    have h2 : 0 ≤ Qf n q q := le_trans (by positivity) (Qf_self_ge q)
    by_cases hp0 : p = 0
    · have hq0 : q ≠ 0 := by
        rintro rfl; simp [hp0] at hs
      exact lt_of_lt_of_le (Qf_self_pos q hq0) (by simp only [D]; linarith)
    · exact lt_of_lt_of_le (Qf_self_pos p hp0) (by simp only [D]; linarith)
  have hQc : Continuous (fun z : (Fin n → ℝ) × (Fin n → ℝ) => Qf n z.1 z.2) := by
    unfold Qf; fun_prop
  have hQ1 : Continuous (fun z : (Fin n → ℝ) × (Fin n → ℝ) => Qf n z.1 z.1) := by
    unfold Qf; fun_prop
  have hQ2 : Continuous (fun z : (Fin n → ℝ) × (Fin n → ℝ) => Qf n z.2 z.2) := by
    unfold Qf; fun_prop
  have hψc : ContinuousOn ψ Z :=
    ContinuousOn.div (by fun_prop) (hQ1.add hQ2).continuousOn (fun z hz => (hDpos z hz).ne')
  have hZc : IsCompact Z := by
    have hbox : IsCompact ((Set.univ.pi fun _ : Fin n => Set.Icc (0 : ℝ) 1) ×ˢ
        (Set.univ.pi fun _ : Fin n => Set.Icc (0 : ℝ) 1)) :=
      (isCompact_univ_pi fun _ => isCompact_Icc).prod (isCompact_univ_pi fun _ => isCompact_Icc)
    refine hbox.of_isClosed_subset ?_ ?_
    · have c1 : IsClosed {z : (Fin n → ℝ) × (Fin n → ℝ) | ∀ a, 0 ≤ z.1 a} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun a => isClosed_le continuous_const (by fun_prop)
      have c2 : IsClosed {z : (Fin n → ℝ) × (Fin n → ℝ) | ∀ a, 0 ≤ z.2 a} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun a => isClosed_le continuous_const (by fun_prop)
      have c3 : IsClosed {z : (Fin n → ℝ) × (Fin n → ℝ) | ∑ a, z.1 a + ∑ a, z.2 a = 1} :=
        isClosed_eq (by fun_prop) continuous_const
      exact c1.inter (c2.inter c3)
    · rintro ⟨p, q⟩ ⟨hp, hq, hs⟩
      have hp1 : ∀ a, p a ≤ 1 := fun a => by
        have := Finset.single_le_sum (fun b _ => hp b) (Finset.mem_univ a)
        have := Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) => hq b)
        linarith
      have hq1 : ∀ a, q a ≤ 1 := fun a => by
        have := Finset.single_le_sum (fun b _ => hq b) (Finset.mem_univ a)
        have := Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) => hp b)
        linarith
      exact ⟨fun a _ => ⟨hp a, hp1 a⟩, fun a _ => ⟨hq a, hq1 a⟩⟩
  -- the bad point, normalised
  have hs₀ : 0 < ∑ a, p₀ a + ∑ a, q₀ a := by
    by_contra h
    push_neg at h
    have h1 : ∑ a, p₀ a = 0 := le_antisymm (by linarith [Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) => hq₀ b)])
      (Finset.sum_nonneg fun b _ => hp₀ b)
    have h2 : ∑ a, q₀ a = 0 := le_antisymm (by linarith [Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) => hp₀ b)])
      (Finset.sum_nonneg fun b _ => hq₀ b)
    have hp0 : p₀ = 0 := funext fun a => (Finset.sum_eq_zero_iff_of_nonneg fun b _ => hp₀ b).mp h1 a (Finset.mem_univ a)
    have hq0 : q₀ = 0 := funext fun a => (Finset.sum_eq_zero_iff_of_nonneg fun b _ => hq₀ b).mp h2 a (Finset.mem_univ a)
    subst hp0; subst hq0
    simp [G, Qf] at hG₀
  set s₀ := ∑ a, p₀ a + ∑ a, q₀ a with hs₀def
  set z₀ : (Fin n → ℝ) × (Fin n → ℝ) := (s₀⁻¹ • p₀, s₀⁻¹ • q₀) with hz₀
  have hz₀Z : z₀ ∈ Z := by
    refine ⟨fun a => ?_, fun a => ?_, ?_⟩
    · simp only [hz₀, Pi.smul_apply, smul_eq_mul]; exact mul_nonneg (inv_nonneg.mpr hs₀.le) (hp₀ a)
    · simp only [hz₀, Pi.smul_apply, smul_eq_mul]; exact mul_nonneg (inv_nonneg.mpr hs₀.le) (hq₀ a)
    · simp only [hz₀, Pi.smul_apply, smul_eq_mul, ← Finset.mul_sum]
      rw [← mul_add, inv_mul_cancel₀ hs₀.ne']
  obtain ⟨zs, hzsZ, hmax⟩ := hZc.exists_isMaxOn ⟨z₀, hz₀Z⟩ hψc
  set cs := ψ zs with hcs
  -- c < cs
  have hDz₀ := hDpos z₀ hz₀Z
  have hGz₀ : G n c z₀.1 z₀.2 < 0 := by
    have e : G n c z₀.1 z₀.2 = s₀⁻¹ * s₀⁻¹ * G n c p₀ q₀ := by
      simp only [hz₀, G, Qf_smul]; ring
    rw [e]
    exact mul_neg_of_pos_of_neg (by positivity) hG₀
  have hcψ : c < ψ z₀ := by
    simp only [ψ]
    rw [lt_div_iff₀ hDz₀]
    simp only [G, D] at hGz₀ ⊢
    linarith
  have hccs : c < cs := lt_of_lt_of_le hcψ (isMaxOn_iff.mp hmax z₀ hz₀Z)
  have hcs0 : 0 < cs := lt_of_le_of_lt hc hccs
  -- G_{cs} ≥ 0 on the orthant
  have hGcs : ∀ p q : Fin n → ℝ, (∀ a, 0 ≤ p a) → (∀ a, 0 ≤ q a) → 0 ≤ G n cs p q := by
    intro p q hp hq
    by_cases hs : ∑ a, p a + ∑ a, q a = 0
    · have h1 : ∑ a, p a = 0 := le_antisymm (by linarith [Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) => hq b)])
        (Finset.sum_nonneg fun b _ => hp b)
      have h2 : ∑ a, q a = 0 := le_antisymm (by linarith [Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) => hp b)])
        (Finset.sum_nonneg fun b _ => hq b)
      have hp0 : p = 0 := funext fun a => (Finset.sum_eq_zero_iff_of_nonneg fun b _ => hp b).mp h1 a (Finset.mem_univ a)
      have hq0 : q = 0 := funext fun a => (Finset.sum_eq_zero_iff_of_nonneg fun b _ => hq b).mp h2 a (Finset.mem_univ a)
      subst hp0; subst hq0
      simp [G, Qf]
    · have hs0 : 0 < ∑ a, p a + ∑ a, q a := lt_of_le_of_ne
        (add_nonneg (Finset.sum_nonneg fun b _ => hp b) (Finset.sum_nonneg fun b _ => hq b)) (Ne.symm hs)
      set t := ∑ a, p a + ∑ a, q a
      set z : (Fin n → ℝ) × (Fin n → ℝ) := (t⁻¹ • p, t⁻¹ • q) with hz
      have hzZ : z ∈ Z := by
        refine ⟨fun a => ?_, fun a => ?_, ?_⟩
        · simp only [hz, Pi.smul_apply, smul_eq_mul]; exact mul_nonneg (inv_nonneg.mpr hs0.le) (hp a)
        · simp only [hz, Pi.smul_apply, smul_eq_mul]; exact mul_nonneg (inv_nonneg.mpr hs0.le) (hq a)
        · simp only [hz, Pi.smul_apply, smul_eq_mul, ← Finset.mul_sum]
          rw [← mul_add, inv_mul_cancel₀ hs0.ne']
      have h1 : ψ z ≤ cs := isMaxOn_iff.mp hmax z hzZ
      have hDz := hDpos z hzZ
      simp only [ψ] at h1
      rw [div_le_iff₀ hDz] at h1
      have h2 : 0 ≤ G n cs z.1 z.2 := by simp only [G, D] at h1 ⊢; linarith
      have e : G n cs z.1 z.2 = t⁻¹ * t⁻¹ * G n cs p q := by simp only [hz, G, Qf_smul]; ring
      rw [e] at h2
      have ht : 0 < t⁻¹ * t⁻¹ := by positivity
      exact nonneg_of_mul_nonneg_right (by linarith) ht
  -- G_{cs}(zs) = 0
  obtain ⟨hzp, hzq, hzs⟩ := hzsZ
  have hDzs := hDpos zs ⟨hzp, hzq, hzs⟩
  have hG0 : G n cs zs.1 zs.2 = 0 := by
    have e : cs * D zs = -2 * Qf n zs.1 zs.2 := by
      simp only [hcs, ψ]; field_simp
    simp only [G, D] at e ⊢
    linarith
  -- cs < 1
  have hcs1 : cs < 1 := by
    by_contra h
    push_neg at h
    have h1 : 0 ≤ Qf n zs.1 zs.1 + Qf n zs.2 zs.2 := hDzs.le
    have h2 : 0 < Qf n (zs.1 + zs.2) (zs.1 + zs.2) := by
      apply Qf_self_pos
      intro h0
      have : ∑ a, (zs.1 + zs.2) a = 0 := by rw [h0]; simp
      simp only [Pi.add_apply, Finset.sum_add_distrib] at this
      linarith
    rw [Qf_add_self] at h2
    simp only [G] at hG0
    nlinarith
  -- σ, σ' > 0
  have hσ : 0 < ∑ a, zs.1 a := by
    rcases (Finset.sum_nonneg fun b (_ : b ∈ Finset.univ) => hzp b).lt_or_eq with h | h
    · exact h
    · exfalso
      have hp0 : zs.1 = 0 := funext fun a =>
        (Finset.sum_eq_zero_iff_of_nonneg fun b _ => hzp b).mp h.symm a (Finset.mem_univ a)
      have hq1 : ∑ a, zs.2 a = 1 := by rw [← hzs, ← h, zero_add]
      have hq0 : zs.2 ≠ 0 := by rintro h0; rw [h0] at hq1; simp at hq1
      have e : G n cs zs.1 zs.2 = cs * Qf n zs.2 zs.2 := by
        rw [hp0]; unfold G; simp only [Qf_zero_left]; ring
      rw [e] at hG0
      have := mul_pos hcs0 (Qf_self_pos zs.2 hq0)
      linarith
  have hσ' : 0 < ∑ a, zs.2 a := by
    rcases (Finset.sum_nonneg fun b (_ : b ∈ Finset.univ) => hzq b).lt_or_eq with h | h
    · exact h
    · exfalso
      have hq0 : zs.2 = 0 := funext fun a =>
        (Finset.sum_eq_zero_iff_of_nonneg fun b _ => hzq b).mp h.symm a (Finset.mem_univ a)
      have hp1 : ∑ a, zs.1 a = 1 := by rw [← hzs, ← h, add_zero]
      have hp0 : zs.1 ≠ 0 := by rintro h0; rw [h0] at hp1; simp at hp1
      have e : G n cs zs.1 zs.2 = cs * Qf n zs.1 zs.1 := by
        rw [hq0]; unfold G; rw [Qf_comm zs.1 0]; simp only [Qf_zero_left]; ring
      rw [e] at hG0
      have := mul_pos hcs0 (Qf_self_pos zs.1 hp0)
      linarith
  obtain ⟨k, l, hkl, hid⟩ := count_identity hcs0 hcs1 hGcs hzp hzq hG0 hσ hσ'
  have hb := hcn k l hkl
  have hk : (0 : ℝ) < ((k : ℝ) + 1) * ((l : ℝ) + 1) := by positivity
  have h1 : cs ^ 2 * (((k : ℝ) + 1) * ((l : ℝ) + 1)) ≤ c ^ 2 * (((k : ℝ) + 1) * ((l : ℝ) + 1)) := by nlinarith
  have h2 : cs ^ 2 ≤ c ^ 2 := le_of_mul_le_mul_right h1 hk
  nlinarith

end LowOdd
end Borsuk58

#print axioms Borsuk58.LowOdd.copos
