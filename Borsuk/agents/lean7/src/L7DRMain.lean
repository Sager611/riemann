import L7DRSound
import L7CovSound
import L7M5

/-! # DRObl from dr5's certificates (agent lean7): the real side

For a five-contact configuration in DRObl's region, relabelled so that the weights are ascending, the vector
y = (s, r) and the cover vector v = (s, r, λ, z) satisfy all relations used by dr5's certificates (METHOD.md §2):
V1, λ_a ≤ 1 - 2r, s ≤ 23/25, the η bounds V5, the PSD rows V6, the η cuts V7, McCormick (via z = λ_b s_ab). -/

open scoped InnerProductSpace

namespace DRC

/-! ## 1. Pair tables -/

theorem pIdx_pApB (k : Fin 10) : pIdx (pA k) (pB k) = k := by fin_cases k <;> rfl

theorem pApB_of_pIdx : ∀ a b : Fin 5, a ≠ b →
    (pA (pIdx a b) = a ∧ pB (pIdx a b) = b) ∨ (pA (pIdx a b) = b ∧ pB (pIdx a b) = a) := by decide

theorem pA_ne_pB (k : Fin 10) : pA k ≠ pB k := by fin_cases k <;> decide

theorem pkN_fin (a b : Fin 5) : pkN a.val b.val = (pIdx a b).val := by simp [pkN]

theorem pA_eq_pa (k : Fin 10) : pA k = P7Red.pa k := rfl
theorem pB_eq_pb (k : Fin 10) : pB k = P7Red.pb k := rfl
theorem pA_eq_pa5 (k : Fin 10) : pA k = Settle4.pa5 k := rfl
theorem pB_eq_pb5 (k : Fin 10) : pB k = Settle4.pb5 k := rfl

/-! ## 2. Geometry of a five-contact configuration -/

variable (p : Fin 5 → Settle4.E)

/-- Defect of pair k. -/
noncomputable def sv5 (k : Fin 10) : ℝ := 1 - dist (p (pA k)) (p (pB k)) ^ 2

theorem dist_pIdx (a b : Fin 5) (h : a ≠ b) : dist (p a) (p b) ^ 2 = 1 - sv5 p (pIdx a b) := by
  unfold sv5
  rcases pApB_of_pIdx a b h with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · rw [h1, h2]; ring
  · rw [h1, h2, dist_comm]; ring

/-- V1 (Jung): Σ_b w_b |p_a - p_b|² = 2r. -/
theorem v1_dist (w : Fin 5 → ℝ) (c : Settle4.E) (r : ℝ) (hr : ∀ a, dist (p a) c ^ 2 = r) (hw1 : ∑ a, w a = 1)
    (hpc : ∑ a, w a • p a = c) (a : Fin 5) : ∑ b, w b * dist (p a) (p b) ^ 2 = 2 * r := by
  have h0 := Settle4.L7M.wsum_zero p w c hw1 hpc
  have e : ∀ b, w b * dist (p a) (p b) ^ 2 = 2 * r * w b - 2 * (w b * ⟪p a - c, p b - c⟫_ℝ) := fun b => by
    rw [Settle4.L7M.dist_sq_via p c r hr a b]; ring
  simp only [e, Finset.sum_sub_distrib, ← Finset.mul_sum, hw1]
  have : ∑ b, w b * ⟪p a - c, p b - c⟫_ℝ = ⟪p a - c, ∑ b, w b • (p b - c)⟫_ℝ := by
    rw [inner_sum]; exact Finset.sum_congr rfl fun b _ => (real_inner_smul_right _ _ _).symm
  rw [this, h0, inner_zero_right]
  ring

/-- PSD identity (V6): ‖Σ ν_a (p_a - c)‖² = r (Σν)² - Σ_k ν_a ν_b |p_a - p_b|². -/
theorem psd_ident (c : Settle4.E) (r : ℝ) (hr : ∀ a, dist (p a) c ^ 2 = r) (ν : Fin 5 → ℝ) :
    ‖∑ a, ν a • (p a - c)‖ ^ 2
      = r * (∑ a, ν a) ^ 2 - ∑ k : Fin 10, ν (pA k) * ν (pB k) * dist (p (pA k)) (p (pB k)) ^ 2 := by
  rw [Settle4.L7M.norm_wsum_sq]
  have h1 : ∀ a b, ν a * ν b * ⟪p a - c, p b - c⟫_ℝ
      = r * (ν a * ν b) - ν a * ν b * dist (p a) (p b) ^ 2 / 2 := by
    intro a b; rw [Settle4.L7M.dist_sq_via p c r hr a b]; ring
  simp only [h1, Finset.sum_sub_distrib]
  have h2 : ∑ a, ∑ b, r * (ν a * ν b) = r * (∑ a, ν a) ^ 2 := by
    rw [sq, Finset.sum_mul_sum, Finset.mul_sum]
    exact Finset.sum_congr rfl fun a _ => by rw [Finset.mul_sum]
  have h3 := P7Red.L5.sum_pairs (fun a b => ν a * ν b * dist (p a) (p b) ^ 2)
    (fun a b => by rw [dist_comm]; ring) (fun a => by simp)
  have h4 : ∑ a, ∑ b, ν a * ν b * dist (p a) (p b) ^ 2 / 2
      = (∑ b, ∑ a, ν a * ν b * dist (p a) (p b) ^ 2) / 2 := by
    rw [Finset.sum_comm, Finset.sum_div]
    exact Finset.sum_congr rfl fun b _ => by rw [Finset.sum_div]
  rw [h2, h4, h3]
  simp only [pA_eq_pa, pB_eq_pb]
  ring

/-! ## 3. The configuration vectors -/

/-- y = (s_0..s_9, r) for the trees. -/
noncomputable def yOf (r : ℝ) : Fin 11 → ℝ := fun k => if h : k.val < 10 then sv5 p ⟨k.val, h⟩ else r

theorem sOf_yOf (r : ℝ) : sOf (yOf p r) = sv5 p := by
  funext k
  simp [sOf, yOf, k.isLt]

noncomputable def wN (w : Fin 5 → ℝ) (b : ℕ) : ℝ := if h : b < 5 then w ⟨b, h⟩ else 0
noncomputable def sN (k : ℕ) : ℝ := if h : k < 10 then sv5 p ⟨k, h⟩ else 0

/-- The cover vector v ∈ ℝ³⁶ (zero beyond): s, r, λ, z_ab = λ_b s_ab. -/
noncomputable def cvv (w : Fin 5 → ℝ) (r : ℝ) (k : ℕ) : ℝ :=
  if k < 10 then sN p k
  else if k = 10 then r
  else if k < 16 then wN w (k - 11)
  else if k < 36 then wN w (posB ((k - 16) / 4) ((k - 16) % 4)) * sN p (pkN ((k - 16) / 4) (posB ((k - 16) / 4) ((k - 16) % 4)))
  else 0

theorem cvv_s (w : Fin 5 → ℝ) (r : ℝ) (k : ℕ) (hk : k < 10) : cvv p w r k = sN p k := by
  simp [cvv, hk]
theorem cvv_r (w : Fin 5 → ℝ) (r : ℝ) : cvv p w r 10 = r := by simp [cvv]
theorem cvv_l (w : Fin 5 → ℝ) (r : ℝ) (a : ℕ) (ha : a < 5) : cvv p w r (11 + a) = w ⟨a, ha⟩ := by
  simp only [cvv, wN]
  rw [if_neg (by omega), if_neg (by omega), if_pos (by omega)]
  simp [show 11 + a - 11 = a by omega, ha]

theorem ziN_decode (a b : ℕ) (ha : a < 5) (hb : b < 5) (hab : a ≠ b) :
    (ziN a b - 16) / 4 = a ∧ posB a ((ziN a b - 16) % 4) = b ∧ 16 ≤ ziN a b ∧ ziN a b < 36 := by
  unfold ziN posB
  split_ifs <;> omega

theorem sN_pkN (a b : Fin 5) (h : a ≠ b) : sN p (pkN a.val b.val) = 1 - dist (p a) (p b) ^ 2 := by
  rw [pkN_fin, dist_pIdx p a b h]
  simp [sN, (pIdx a b).isLt]

theorem cvv_z (w : Fin 5 → ℝ) (r : ℝ) (a b : ℕ) (ha : a < 5) (hb : b < 5) (hab : a ≠ b) :
    cvv p w r (ziN a b) = cvv p w r (11 + b) * cvv p w r (pkN a b) := by
  obtain ⟨h1, h2, h3, h4⟩ := ziN_decode a b ha hb hab
  have hk := pkN_lt a b
  rw [cvv_l p w r b hb, cvv_s p w r _ hk]
  simp only [cvv]
  rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_pos h4, h1, h2]
  simp [wN, hb]

/-! ## 4. The configuration hypotheses (sorted labelling) and the relations -/

/-- A five-contact configuration of DRObl's region with ascending weights. -/
structure Conf (p : Fin 5 → Settle4.E) (w : Fin 5 → ℝ) (c : Settle4.E) (r : ℝ) : Prop where
  hr : ∀ a, dist (p a) c ^ 2 = r
  hd : ∀ a b, dist (p a) (p b) ≤ 1
  hw : ∀ a, 183/2000 < w a
  hw1 : ∑ a, w a = 1
  hpc : ∑ a, w a • p a = c
  heta : ∀ (m : Fin 5) (μ : Fin 5 → ℝ), (∀ b, 0 ≤ μ b) → μ m = 0 → ∑ b, μ b = 1 →
    1 < 256 * w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2
  hr0 : 3/8 ≤ r
  hr1 : r < 759/2000
  hT : 205/277 < Settle4.totDef5 p
  hsort : Monotone w

variable {p} {w : Fin 5 → ℝ} {c : Settle4.E} {r : ℝ}

theorem Conf.sq_le (h : Conf p w c r) (a b : Fin 5) : dist (p a) (p b) ^ 2 ≤ 1 := by
  have := h.hd a b
  have h0 := dist_nonneg (x := p a) (y := p b)
  nlinarith

theorem Conf.lam_le (h : Conf p w c r) (a : Fin 5) : w a ≤ 1 - 2 * r := by
  have hv := v1_dist p w c r h.hr h.hw1 h.hpc a
  have hle : ∀ b, w b * dist (p a) (p b) ^ 2 ≤ w b - (if b = a then w a else 0) := by
    intro b
    have hwb : 0 ≤ w b := le_trans (by norm_num) (h.hw b).le
    by_cases hb : b = a
    · subst hb; simp
    · rw [if_neg hb, sub_zero]
      exact mul_le_of_le_one_right hwb (h.sq_le a b)
  have hs := Finset.sum_le_sum fun b (_ : b ∈ Finset.univ) => hle b
  rw [Finset.sum_sub_distrib, h.hw1, Finset.sum_ite_eq'] at hs
  simp only [Finset.mem_univ, if_true] at hs
  linarith

theorem Conf.eta_pair (h : Conf p w c r) (a b : Fin 5) (hab : a ≠ b) : 1 < 256 * w a ^ 2 * dist (p a) (p b) ^ 2 := by
  have := h.heta a (fun x => if x = b then 1 else 0) (fun x => by split_ifs <;> norm_num)
    (by rw [if_neg hab]) (by simp)
  simpa [ite_smul] using this

/-- Σ_{c ≠ b} w_c s_bc = 1 - 2r - w_b, hence w_a s_ab + w_b ≤ 1 - 2r. -/
theorem Conf.ws_le (h : Conf p w c r) (a b : Fin 5) (hab : a ≠ b) :
    w a * (1 - dist (p a) (p b) ^ 2) + w b ≤ 1 - 2 * r := by
  have hv := v1_dist p w c r h.hr h.hw1 h.hpc b
  have hf : ∀ x, 0 ≤ w x * (1 - dist (p b) (p x) ^ 2) := fun x =>
    mul_nonneg (le_trans (by norm_num) (h.hw x).le) (by linarith [h.sq_le b x])
  have hsub := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ {a, b}) (fun x _ _ => hf x)
  rw [Finset.sum_pair hab] at hsub
  have htot : ∑ x, w x * (1 - dist (p b) (p x) ^ 2) = 1 - 2 * r := by
    simp only [mul_sub, mul_one, Finset.sum_sub_distrib, h.hw1, hv]
  rw [dist_comm (p b) (p a)] at hsub
  simp only [dist_self] at hsub
  linarith

/-- s ≤ 23/25 for every pair. -/
theorem Conf.s_le (h : Conf p w c r) (a b : Fin 5) (hab : a ≠ b) : 1 - dist (p a) (p b) ^ 2 ≤ 23/25 := by
  have h1 := h.ws_le a b hab
  have h2 := h.ws_le b a (Ne.symm hab)
  have e1 := h.eta_pair a b hab
  have e2 := h.eta_pair b a (Ne.symm hab)
  rw [dist_comm] at h2 e2
  have hwa := h.hw a
  have hwb := h.hw b
  have hr0 := h.hr0
  set s := 1 - dist (p a) (p b) ^ 2 with hs
  have hd2 : dist (p a) (p b) ^ 2 = 1 - s := by rw [hs]; ring
  rw [hd2] at e1 e2
  by_contra hcon
  push_neg at hcon
  rcases le_total (w a) (w b) with hle | hle
  · -- u = w a
    have hu : w a * (48/25) ≤ 1/4 := by nlinarith
    nlinarith
  · have hu : w b * (48/25) ≤ 1/4 := by nlinarith
    nlinarith

/-! ## 5. The cover relations (CovReal) -/

theorem rdot_map (l : List ℕ) (f : ℕ → ℚ) (v : ℕ → ℝ) :
    rdot (l.map fun k => (k, f k)) v = (l.map fun k => (f k : ℝ) * v k).sum := by
  simp [rdot, Function.comp_def]

theorem rdot_finRange10 (f : Fin 10 → ℚ) (v : ℕ → ℝ) :
    rdot ((List.finRange 10).map fun k => (k.val, f k)) v = ∑ k : Fin 10, (f k : ℝ) * v k.val := by
  rw [Fin.sum_univ_def]
  simp [rdot, Function.comp_def]

theorem sum_range10 (v : ℕ → ℝ) : ((List.range 10).map fun k => ((-1 : ℚ) : ℝ) * v k).sum = -∑ k : Fin 10, v k.val := by
  simp [List.range_succ, Fin.sum_univ_succ]
  ring

theorem totDef5_eq (p : Fin 5 → Settle4.E) : Settle4.totDef5 p = ∑ k : Fin 10, sv5 p k := rfl

theorem cvv_pair (h : Conf p w c r) (k : Fin 10) : cvv p w r k.val = sv5 p k := by
  rw [cvv_s p w r k.val k.isLt]
  simp [sN, k.isLt]

theorem Conf.v5 (h : Conf p w c r) (k : Fin 10) (ua ub : ℚ) (ha : cvv p w r (11 + (pA k).val) ≤ ua)
    (hb : cvv p w r (11 + (pB k).val) ≤ ub) : cvv p w r k.val ≤ (qmax 0 (1 - cH2 / (qmin ua ub) ^ 2) : ℚ) := by
  rw [cvv_l p w r _ (pA k).isLt] at ha
  rw [cvv_l p w r _ (pB k).isLt] at hb
  simp only [Fin.eta] at ha hb
  rw [cvv_pair h k, qmax_eq, qmin_eq]
  push_cast
  apply le_max_of_le_right
  have e1 := h.eta_pair (pA k) (pB k) (pA_ne_pB k)
  have e2 := h.eta_pair (pB k) (pA k) (Ne.symm (pA_ne_pB k))
  rw [dist_comm] at e2
  have hwa := h.hw (pA k)
  have hwb := h.hw (pB k)
  unfold sv5
  simp only [cH2]
  push_cast
  rcases min_cases (ua : ℝ) (ub : ℝ) with ⟨hm, _⟩ | ⟨hm, _⟩ <;> rw [hm]
  · have hpos : (0 : ℝ) < ua := by linarith
    have : (1 / 256 : ℝ) / (ua : ℝ) ^ 2 ≤ dist (p (pA k)) (p (pB k)) ^ 2 := by
      rw [div_le_iff₀ (by positivity)]
      have : w (pA k) ^ 2 ≤ (ua : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p (pA k)) (p (pB k)))]
    linarith
  · have hpos : (0 : ℝ) < ub := by linarith
    have : (1 / 256 : ℝ) / (ub : ℝ) ^ 2 ≤ dist (p (pA k)) (p (pB k)) ^ 2 := by
      rw [div_le_iff₀ (by positivity)]
      have : w (pB k) ^ 2 ≤ (ub : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p (pA k)) (p (pB k)))]
    linarith

theorem Conf.psd (h : Conf p w c r) (w' : Fin 5 → ℚ) : rdot (psdCut w').1 (cvv p w r) ≤ (psdCut w').2 := by
  simp only [psdCut]
  rw [rdot_append, rdot_cons, rdot_nil, rdot_finRange10, cvv_r]
  simp only [cvv_pair h]
  have hid := psd_ident p c r h.hr (fun a => (w' a : ℝ))
  have hnn := sq_nonneg ‖∑ a, (w' a : ℝ) • (p a - c)‖
  have e : ∑ k : Fin 10, ((-(w' (pA k) * w' (pB k)) : ℚ) : ℝ) * sv5 p k
      = -∑ k : Fin 10, ((w' (pA k) : ℝ) * w' (pB k)) + ∑ k : Fin 10, (w' (pA k) : ℝ) * w' (pB k)
          * dist (p (pA k)) (p (pB k)) ^ 2 := by
    rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by unfold sv5; push_cast; ring
  rw [e]
  have e2 : ((-(((List.finRange 10).map fun k => w' (pA k) * w' (pB k)).sum) : ℚ) : ℝ)
      = -∑ k : Fin 10, ((w' (pA k) : ℝ) * w' (pB k)) := by
    rw [← Fin.sum_univ_def]; push_cast; rfl
  rw [e2]
  have e3 : (((-((w' 0 + w' 1 + w' 2 + w' 3 + w' 4) ^ 2)) : ℚ) : ℝ) = -((∑ a, (w' a : ℝ)) ^ 2) := by
    rw [Fin.sum_univ_five]; push_cast; ring
  rw [e3]
  nlinarith

theorem cvv_zv (h : Conf p w c r) (a b : ℕ) (ha : a < 5) (hb : b < 5) (hab : a ≠ b) :
    cvv p w r (ziN a b) = w ⟨b, hb⟩ * (1 - dist (p ⟨a, ha⟩) (p ⟨b, hb⟩) ^ 2) := by
  rw [cvv_z p w r a b ha hb hab, cvv_l p w r b hb, cvv_s p w r _ (pkN_lt a b)]
  have := sN_pkN p ⟨a, ha⟩ ⟨b, hb⟩ (fun h' => hab (congrArg Fin.val h'))
  simp only at this
  rw [this]

theorem cvv_pk (h : Conf p w c r) (a b : ℕ) (ha : a < 5) (hb : b < 5) (hab : a ≠ b) :
    cvv p w r (pkN a b) = 1 - dist (p ⟨a, ha⟩) (p ⟨b, hb⟩) ^ 2 := by
  rw [cvv_s p w r _ (pkN_lt a b)]
  have := sN_pkN p ⟨a, ha⟩ ⟨b, hb⟩ (fun h' => hab (congrArg Fin.val h'))
  simp only at this
  rw [this]

theorem cvv_pk_swap (h : Conf p w c r) (a b : ℕ) (ha : a < 5) (hb : b < 5) (hab : a ≠ b) :
    cvv p w r (pkN a b) = 1 - dist (p ⟨b, hb⟩) (p ⟨a, ha⟩) ^ 2 := by
  rw [cvv_pk h a b ha hb hab, dist_comm]

theorem eta_ident (c : Settle4.E) (r : ℝ) (hr : ∀ a, dist (p a) c ^ 2 = r) (m : Fin 5) (μ' : Fin 5 → ℝ)
    (hm : μ' m = 0) (h1 : ∑ a, μ' a = 1) :
    dist (p m) (∑ b, μ' b • p b) ^ 2 = -∑ k : Fin 10, ((if pA k = m then 1 else 0) - μ' (pA k))
      * ((if pB k = m then 1 else 0) - μ' (pB k)) * dist (p (pA k)) (p (pB k)) ^ 2 := by
  set ν : Fin 5 → ℝ := fun a => (if a = m then 1 else 0) - μ' a with hν
  have hsum : ∑ a, ν a = 0 := by
    simp only [hν, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true, h1, sub_self]
  have hvec : ∑ a, ν a • (p a - c) = p m - ∑ b, μ' b • p b := by
    have e1 : ∑ a, ν a • (p a - c) = ∑ a, (if a = m then (1 : ℝ) else 0) • (p a - c) - ∑ a, μ' a • (p a - c) := by
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun a _ => by rw [hν, sub_smul]
    have e2 : ∑ a, (if a = m then (1 : ℝ) else 0) • (p a - c) = p m - c := by
      simp [ite_smul]
    have e3 : ∑ a, μ' a • (p a - c) = ∑ b, μ' b • p b - c := by
      simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, h1, one_smul]
    rw [e1, e2, e3]
    abel
  have hid := psd_ident p c r hr ν
  rw [hsum, hvec, ← dist_eq_norm] at hid
  rw [hid]
  simp only [hν]
  ring

theorem Conf.eqs (h : Conf p w c r) (i : ℕ) : rdot (eqRow i).1 (cvv p w r) = ((eqRow i).2 : ℝ) := by
  by_cases hi : i < 5
  · interval_cases i
    · -- i = 0
      have hv := v1_dist p w c r h.hr h.hw1 h.hpc (0 : Fin 5)
      have hw1 := h.hw1
      have hl : (eqRow 0).1 = [(ziN 0 1, 1), (ziN 0 2, 1), (ziN 0 3, 1), (ziN 0 4, 1), (10, 2), (11 + 0, 1)] := rfl
      have hr1 : (eqRow 0).2 = 1 := rfl
      rw [hl, hr1]
      simp only [rdot_cons, rdot_nil]
      rw [cvv_zv h 0 1 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 0 2 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 0 3 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 0 4 (by norm_num) (by norm_num) (by norm_num), cvv_r, cvv_l p w r 0 (by norm_num)]
      simp only [Fin.sum_univ_five, dist_self, Fin.reduceFinMk] at hv hw1 ⊢
      push_cast
      ring_nf at hv hw1 ⊢
      linarith
    · -- i = 1
      have hv := v1_dist p w c r h.hr h.hw1 h.hpc (1 : Fin 5)
      have hw1 := h.hw1
      have hl : (eqRow 1).1 = [(ziN 1 0, 1), (ziN 1 2, 1), (ziN 1 3, 1), (ziN 1 4, 1), (10, 2), (11 + 1, 1)] := rfl
      have hr1 : (eqRow 1).2 = 1 := rfl
      rw [hl, hr1]
      simp only [rdot_cons, rdot_nil]
      rw [cvv_zv h 1 0 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 1 2 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 1 3 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 1 4 (by norm_num) (by norm_num) (by norm_num), cvv_r, cvv_l p w r 1 (by norm_num)]
      simp only [Fin.sum_univ_five, dist_self, Fin.reduceFinMk] at hv hw1 ⊢
      push_cast
      ring_nf at hv hw1 ⊢
      linarith
    · -- i = 2
      have hv := v1_dist p w c r h.hr h.hw1 h.hpc (2 : Fin 5)
      have hw1 := h.hw1
      have hl : (eqRow 2).1 = [(ziN 2 0, 1), (ziN 2 1, 1), (ziN 2 3, 1), (ziN 2 4, 1), (10, 2), (11 + 2, 1)] := rfl
      have hr1 : (eqRow 2).2 = 1 := rfl
      rw [hl, hr1]
      simp only [rdot_cons, rdot_nil]
      rw [cvv_zv h 2 0 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 2 1 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 2 3 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 2 4 (by norm_num) (by norm_num) (by norm_num), cvv_r, cvv_l p w r 2 (by norm_num)]
      simp only [Fin.sum_univ_five, dist_self, Fin.reduceFinMk] at hv hw1 ⊢
      push_cast
      ring_nf at hv hw1 ⊢
      linarith
    · -- i = 3
      have hv := v1_dist p w c r h.hr h.hw1 h.hpc (3 : Fin 5)
      have hw1 := h.hw1
      have hl : (eqRow 3).1 = [(ziN 3 0, 1), (ziN 3 1, 1), (ziN 3 2, 1), (ziN 3 4, 1), (10, 2), (11 + 3, 1)] := rfl
      have hr1 : (eqRow 3).2 = 1 := rfl
      rw [hl, hr1]
      simp only [rdot_cons, rdot_nil]
      rw [cvv_zv h 3 0 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 3 1 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 3 2 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 3 4 (by norm_num) (by norm_num) (by norm_num), cvv_r, cvv_l p w r 3 (by norm_num)]
      simp only [Fin.sum_univ_five, dist_self, Fin.reduceFinMk] at hv hw1 ⊢
      push_cast
      ring_nf at hv hw1 ⊢
      linarith
    · -- i = 4
      have hv := v1_dist p w c r h.hr h.hw1 h.hpc (4 : Fin 5)
      have hw1 := h.hw1
      have hl : (eqRow 4).1 = [(ziN 4 0, 1), (ziN 4 1, 1), (ziN 4 2, 1), (ziN 4 3, 1), (10, 2), (11 + 4, 1)] := rfl
      have hr1 : (eqRow 4).2 = 1 := rfl
      rw [hl, hr1]
      simp only [rdot_cons, rdot_nil]
      rw [cvv_zv h 4 0 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 4 1 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 4 2 (by norm_num) (by norm_num) (by norm_num), cvv_zv h 4 3 (by norm_num) (by norm_num) (by norm_num), cvv_r, cvv_l p w r 4 (by norm_num)]
      simp only [Fin.sum_univ_five, dist_self, Fin.reduceFinMk] at hv hw1 ⊢
      push_cast
      ring_nf at hv hw1 ⊢
      linarith
  · by_cases h5 : i = 5
    · subst h5
      have hl : (eqRow 5).1 = [(11 + 0, 1), (11 + 1, 1), (11 + 2, 1), (11 + 3, 1), (11 + 4, 1)] := rfl
      have hr1 : (eqRow 5).2 = 1 := rfl
      rw [hl, hr1]
      simp only [rdot_cons, rdot_nil]
      rw [cvv_l p w r 0 (by norm_num), cvv_l p w r 1 (by norm_num), cvv_l p w r 2 (by norm_num),
        cvv_l p w r 3 (by norm_num), cvv_l p w r 4 (by norm_num)]
      have hw1 := h.hw1
      simp only [Fin.sum_univ_five, Fin.reduceFinMk] at hw1 ⊢
      push_cast
      linarith
    · have hl : eqRow i = ([], 0) := by
        unfold eqRow; rw [if_neg hi, if_neg h5]
      rw [hl]
      simp [rdot]

theorem Conf.eta (h : Conf p w c r) (m : ℕ) (hm : m < 5) (μ : Fin 4 → ℚ) (h0 : 0 ≤ μ 0) (h1 : 0 ≤ μ 1)
    (h2 : 0 ≤ μ 2) (h3 : 0 ≤ μ 3) (hs : μ 0 + μ 1 + μ 2 + μ 3 = 1) (ubm : ℚ) (hub : cvv p w r (11 + m) ≤ ubm) :
    rdot (etaCut m μ ubm).1 (cvv p w r) ≤ (etaCut m μ ubm).2 := by
  rw [cvv_l p w r m hm] at hub
  interval_cases m
  · -- m = 0
    have hl : (etaCut 0 μ ubm).1 = [(pkN 0 1, μ 0), (pkN 0 2, μ 1), (pkN 0 3, μ 2), (pkN 0 4, μ 3), (pkN 1 2, -(μ 0 * μ 1)), (pkN 1 3, -(μ 0 * μ 2)), (pkN 1 4, -(μ 0 * μ 3)), (pkN 2 3, -(μ 1 * μ 2)), (pkN 2 4, -(μ 1 * μ 3)), (pkN 3 4, -(μ 2 * μ 3))] := rfl
    have hr2 : (etaCut 0 μ ubm).2 = (μ 0 + μ 1 + μ 2 + μ 3) - (μ 0 * μ 1 + (μ 0 * μ 2 + (μ 0 * μ 3 + (μ 1 * μ 2 + (μ 1 * μ 3 + (μ 2 * μ 3 + 0)))))) - cH2 / ubm ^ 2 := rfl
    rw [hl, hr2]
    simp only [rdot_cons, rdot_nil]
    rw [cvv_pk h 0 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 3 4 (by norm_num) (by norm_num) (by norm_num)]
    set μ' : Fin 5 → ℝ := ![0, ((μ 0 : ℚ) : ℝ), ((μ 1 : ℚ) : ℝ), ((μ 2 : ℚ) : ℝ), ((μ 3 : ℚ) : ℝ)] with hμ'
    have hμ0 : ∀ b, 0 ≤ μ' b := by intro b; fin_cases b <;> simp [hμ', h0, h1, h2, h3]
    have hμm : μ' 0 = 0 := by simp [hμ']
    have hμ1 : ∑ b, μ' b = 1 := by
      simp only [Fin.sum_univ_five, hμ']
      simp
      exact_mod_cast hs
    have he := h.heta (0 : Fin 5) μ' hμ0 hμm hμ1
    have hid := eta_ident c r h.hr (0 : Fin 5) μ' hμm hμ1
    simp only [Fin.reduceFinMk] at hub ⊢
    have hwm := h.hw (0 : Fin 5)
    have hpos : (0 : ℝ) < ubm := by linarith
    have hlow : (1 / 256 : ℝ) / (ubm : ℝ) ^ 2 < dist (p 0) (∑ b, μ' b • p b) ^ 2 := by
      rw [div_lt_iff₀ (by positivity)]
      have hsq : w 0 ^ 2 ≤ (ubm : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p 0) (∑ b, μ' b • p b))]
    rw [hid] at hlow
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, hμ'] at hlow
    simp [pA, pB] at hlow
    simp only [cH2]
    push_cast
    ring_nf at hlow ⊢
    linarith
  · -- m = 1
    have hl : (etaCut 1 μ ubm).1 = [(pkN 1 0, μ 0), (pkN 1 2, μ 1), (pkN 1 3, μ 2), (pkN 1 4, μ 3), (pkN 0 2, -(μ 0 * μ 1)), (pkN 0 3, -(μ 0 * μ 2)), (pkN 0 4, -(μ 0 * μ 3)), (pkN 2 3, -(μ 1 * μ 2)), (pkN 2 4, -(μ 1 * μ 3)), (pkN 3 4, -(μ 2 * μ 3))] := rfl
    have hr2 : (etaCut 1 μ ubm).2 = (μ 0 + μ 1 + μ 2 + μ 3) - (μ 0 * μ 1 + (μ 0 * μ 2 + (μ 0 * μ 3 + (μ 1 * μ 2 + (μ 1 * μ 3 + (μ 2 * μ 3 + 0)))))) - cH2 / ubm ^ 2 := rfl
    rw [hl, hr2]
    simp only [rdot_cons, rdot_nil]
    rw [cvv_pk_swap h 1 0 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 3 4 (by norm_num) (by norm_num) (by norm_num)]
    set μ' : Fin 5 → ℝ := ![((μ 0 : ℚ) : ℝ), 0, ((μ 1 : ℚ) : ℝ), ((μ 2 : ℚ) : ℝ), ((μ 3 : ℚ) : ℝ)] with hμ'
    have hμ0 : ∀ b, 0 ≤ μ' b := by intro b; fin_cases b <;> simp [hμ', h0, h1, h2, h3]
    have hμm : μ' 1 = 0 := by simp [hμ']
    have hμ1 : ∑ b, μ' b = 1 := by
      simp only [Fin.sum_univ_five, hμ']
      simp
      exact_mod_cast hs
    have he := h.heta (1 : Fin 5) μ' hμ0 hμm hμ1
    have hid := eta_ident c r h.hr (1 : Fin 5) μ' hμm hμ1
    simp only [Fin.reduceFinMk] at hub ⊢
    have hwm := h.hw (1 : Fin 5)
    have hpos : (0 : ℝ) < ubm := by linarith
    have hlow : (1 / 256 : ℝ) / (ubm : ℝ) ^ 2 < dist (p 1) (∑ b, μ' b • p b) ^ 2 := by
      rw [div_lt_iff₀ (by positivity)]
      have hsq : w 1 ^ 2 ≤ (ubm : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p 1) (∑ b, μ' b • p b))]
    rw [hid] at hlow
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, hμ'] at hlow
    simp [pA, pB] at hlow
    simp only [cH2]
    push_cast
    ring_nf at hlow ⊢
    linarith
  · -- m = 2
    have hl : (etaCut 2 μ ubm).1 = [(pkN 2 0, μ 0), (pkN 2 1, μ 1), (pkN 2 3, μ 2), (pkN 2 4, μ 3), (pkN 0 1, -(μ 0 * μ 1)), (pkN 0 3, -(μ 0 * μ 2)), (pkN 0 4, -(μ 0 * μ 3)), (pkN 1 3, -(μ 1 * μ 2)), (pkN 1 4, -(μ 1 * μ 3)), (pkN 3 4, -(μ 2 * μ 3))] := rfl
    have hr2 : (etaCut 2 μ ubm).2 = (μ 0 + μ 1 + μ 2 + μ 3) - (μ 0 * μ 1 + (μ 0 * μ 2 + (μ 0 * μ 3 + (μ 1 * μ 2 + (μ 1 * μ 3 + (μ 2 * μ 3 + 0)))))) - cH2 / ubm ^ 2 := rfl
    rw [hl, hr2]
    simp only [rdot_cons, rdot_nil]
    rw [cvv_pk_swap h 2 0 (by norm_num) (by norm_num) (by norm_num), cvv_pk_swap h 2 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 3 4 (by norm_num) (by norm_num) (by norm_num)]
    set μ' : Fin 5 → ℝ := ![((μ 0 : ℚ) : ℝ), ((μ 1 : ℚ) : ℝ), 0, ((μ 2 : ℚ) : ℝ), ((μ 3 : ℚ) : ℝ)] with hμ'
    have hμ0 : ∀ b, 0 ≤ μ' b := by intro b; fin_cases b <;> simp [hμ', h0, h1, h2, h3]
    have hμm : μ' 2 = 0 := by simp [hμ']
    have hμ1 : ∑ b, μ' b = 1 := by
      simp only [Fin.sum_univ_five, hμ']
      simp
      exact_mod_cast hs
    have he := h.heta (2 : Fin 5) μ' hμ0 hμm hμ1
    have hid := eta_ident c r h.hr (2 : Fin 5) μ' hμm hμ1
    simp only [Fin.reduceFinMk] at hub ⊢
    have hwm := h.hw (2 : Fin 5)
    have hpos : (0 : ℝ) < ubm := by linarith
    have hlow : (1 / 256 : ℝ) / (ubm : ℝ) ^ 2 < dist (p 2) (∑ b, μ' b • p b) ^ 2 := by
      rw [div_lt_iff₀ (by positivity)]
      have hsq : w 2 ^ 2 ≤ (ubm : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p 2) (∑ b, μ' b • p b))]
    rw [hid] at hlow
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, hμ'] at hlow
    simp [pA, pB] at hlow
    simp only [cH2]
    push_cast
    ring_nf at hlow ⊢
    linarith
  · -- m = 3
    have hl : (etaCut 3 μ ubm).1 = [(pkN 3 0, μ 0), (pkN 3 1, μ 1), (pkN 3 2, μ 2), (pkN 3 4, μ 3), (pkN 0 1, -(μ 0 * μ 1)), (pkN 0 2, -(μ 0 * μ 2)), (pkN 0 4, -(μ 0 * μ 3)), (pkN 1 2, -(μ 1 * μ 2)), (pkN 1 4, -(μ 1 * μ 3)), (pkN 2 4, -(μ 2 * μ 3))] := rfl
    have hr2 : (etaCut 3 μ ubm).2 = (μ 0 + μ 1 + μ 2 + μ 3) - (μ 0 * μ 1 + (μ 0 * μ 2 + (μ 0 * μ 3 + (μ 1 * μ 2 + (μ 1 * μ 3 + (μ 2 * μ 3 + 0)))))) - cH2 / ubm ^ 2 := rfl
    rw [hl, hr2]
    simp only [rdot_cons, rdot_nil]
    rw [cvv_pk_swap h 3 0 (by norm_num) (by norm_num) (by norm_num), cvv_pk_swap h 3 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk_swap h 3 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 3 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 4 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 4 (by norm_num) (by norm_num) (by norm_num)]
    set μ' : Fin 5 → ℝ := ![((μ 0 : ℚ) : ℝ), ((μ 1 : ℚ) : ℝ), ((μ 2 : ℚ) : ℝ), 0, ((μ 3 : ℚ) : ℝ)] with hμ'
    have hμ0 : ∀ b, 0 ≤ μ' b := by intro b; fin_cases b <;> simp [hμ', h0, h1, h2, h3]
    have hμm : μ' 3 = 0 := by simp [hμ']
    have hμ1 : ∑ b, μ' b = 1 := by
      simp only [Fin.sum_univ_five, hμ']
      simp
      exact_mod_cast hs
    have he := h.heta (3 : Fin 5) μ' hμ0 hμm hμ1
    have hid := eta_ident c r h.hr (3 : Fin 5) μ' hμm hμ1
    simp only [Fin.reduceFinMk] at hub ⊢
    have hwm := h.hw (3 : Fin 5)
    have hpos : (0 : ℝ) < ubm := by linarith
    have hlow : (1 / 256 : ℝ) / (ubm : ℝ) ^ 2 < dist (p 3) (∑ b, μ' b • p b) ^ 2 := by
      rw [div_lt_iff₀ (by positivity)]
      have hsq : w 3 ^ 2 ≤ (ubm : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p 3) (∑ b, μ' b • p b))]
    rw [hid] at hlow
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, hμ'] at hlow
    simp [pA, pB] at hlow
    simp only [cH2]
    push_cast
    ring_nf at hlow ⊢
    linarith
  · -- m = 4
    have hl : (etaCut 4 μ ubm).1 = [(pkN 4 0, μ 0), (pkN 4 1, μ 1), (pkN 4 2, μ 2), (pkN 4 3, μ 3), (pkN 0 1, -(μ 0 * μ 1)), (pkN 0 2, -(μ 0 * μ 2)), (pkN 0 3, -(μ 0 * μ 3)), (pkN 1 2, -(μ 1 * μ 2)), (pkN 1 3, -(μ 1 * μ 3)), (pkN 2 3, -(μ 2 * μ 3))] := rfl
    have hr2 : (etaCut 4 μ ubm).2 = (μ 0 + μ 1 + μ 2 + μ 3) - (μ 0 * μ 1 + (μ 0 * μ 2 + (μ 0 * μ 3 + (μ 1 * μ 2 + (μ 1 * μ 3 + (μ 2 * μ 3 + 0)))))) - cH2 / ubm ^ 2 := rfl
    rw [hl, hr2]
    simp only [rdot_cons, rdot_nil]
    rw [cvv_pk_swap h 4 0 (by norm_num) (by norm_num) (by norm_num), cvv_pk_swap h 4 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk_swap h 4 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk_swap h 4 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 1 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 0 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 2 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 1 3 (by norm_num) (by norm_num) (by norm_num), cvv_pk h 2 3 (by norm_num) (by norm_num) (by norm_num)]
    set μ' : Fin 5 → ℝ := ![((μ 0 : ℚ) : ℝ), ((μ 1 : ℚ) : ℝ), ((μ 2 : ℚ) : ℝ), ((μ 3 : ℚ) : ℝ), 0] with hμ'
    have hμ0 : ∀ b, 0 ≤ μ' b := by intro b; fin_cases b <;> simp [hμ', h0, h1, h2, h3]
    have hμm : μ' 4 = 0 := by simp [hμ']
    have hμ1 : ∑ b, μ' b = 1 := by
      simp only [Fin.sum_univ_five, hμ']
      simp
      exact_mod_cast hs
    have he := h.heta (4 : Fin 5) μ' hμ0 hμm hμ1
    have hid := eta_ident c r h.hr (4 : Fin 5) μ' hμm hμ1
    simp only [Fin.reduceFinMk] at hub ⊢
    have hwm := h.hw (4 : Fin 5)
    have hpos : (0 : ℝ) < ubm := by linarith
    have hlow : (1 / 256 : ℝ) / (ubm : ℝ) ^ 2 < dist (p 4) (∑ b, μ' b • p b) ^ 2 := by
      rw [div_lt_iff₀ (by positivity)]
      have hsq : w 4 ^ 2 ≤ (ubm : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (dist (p 4) (∑ b, μ' b • p b))]
    rw [hid] at hlow
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, hμ'] at hlow
    simp [pA, pB] at hlow
    simp only [cH2]
    push_cast
    ring_nf at hlow ⊢
    linarith

/-- **The cover relations hold** for the configuration vector (s_01 in [t0, t1], D ≤ 205/277). -/
theorem Conf.covReal (h : Conf p w c r) (t0 t1 D : ℚ) (ht0 : (t0 : ℝ) ≤ sv5 p 0) (ht1 : sv5 p 0 ≤ t1)
    (hD : (D : ℝ) ≤ 205/277) : CovReal t0 t1 D (cvv p w r) where
  zero36 k hk := by
    simp only [cvv]
    rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_neg (by omega)]
  s_lo k hk := by
    rw [cvv_s p w r k hk]
    simp only [sN, hk, dite_true, sv5]
    linarith [h.sq_le (pA ⟨k, hk⟩) (pB ⟨k, hk⟩)]
  s_hi k hk := by
    rw [cvv_s p w r k hk]
    simp only [sN, hk, dite_true, sv5, cSMAX]
    push_cast
    exact h.s_le _ _ (pA_ne_pB _)
  s0_lo := by
    rw [cvv_s p w r 0 (by norm_num)]
    simp only [sN]
    simpa using ht0
  s0_hi := by
    rw [cvv_s p w r 0 (by norm_num)]
    simp only [sN]
    simpa using ht1
  r_lo := by rw [cvv_r]; simp only [cRLO]; push_cast; exact h.hr0
  r_hi := by rw [cvv_r]; simp only [cRHI]; push_cast; exact h.hr1.le
  lam_lo a ha := by rw [cvv_l p w r a ha]; simp only [cLMIN]; push_cast; exact (h.hw _).le
  lam_hi a ha := by
    rw [cvv_l p w r a ha]
    simp only [cLMAX]
    push_cast
    linarith [h.lam_le ⟨a, ha⟩, h.hr0]
  sorted a ha := by
    rw [cvv_l p w r a (by omega), show 12 + a = 11 + (a + 1) by omega, cvv_l p w r (a + 1) (by omega)]
    exact h.hsort (Fin.mk_le_mk.mpr (by omega))
  zdef a ha b hb hab := cvv_z p w r a b ha hb hab
  eqs := h.eqs
  dsum := by
    rw [rdot_map, sum_range10]
    simp only [cvv_pair h]
    rw [← totDef5_eq]
    linarith [h.hT]
  v5 := h.v5
  psd := h.psd
  eta m hm μ h0 h1 h2 h3 hs ubm hub := h.eta m hm μ h0 h1 h2 h3 hs ubm hub

/-! ## 6. The tree side: rows, Gram matrices, linear independence -/

theorem sum11_split (f : Fin 11 → ℝ) : ∑ k, f k = ∑ k : Fin 10, f k.castSucc + f (Fin.last 10) :=
  Fin.sum_univ_castSucc f

theorem yOf_cast (r : ℝ) (k : Fin 10) : yOf p r k.castSucc = sv5 p k := by
  simp [yOf, k.isLt]

theorem yOf_last (r : ℝ) : yOf p r (Fin.last 10) = r := by
  simp [yOf]

/-- PSD rows of the tree files hold (V6). -/
theorem Conf.psdRow (h : Conf p w c r) (v' : Fin 5 → ℚ) :
    ∑ k, ((psdRowF v').1 k : ℝ) * yOf p r k ≤ (psdRowF v').2 := by
  rw [sum11_split]
  simp only [psdRowF, yOf_cast, yOf_last, Fin.val_castSucc, Fin.val_last, Fin.is_lt, dite_true,
    lt_irrefl, dite_false]
  have hid := psd_ident p c r h.hr (fun a => (v' a : ℝ))
  have hnn := sq_nonneg ‖∑ a, (v' a : ℝ) • (p a - c)‖
  have e : ∑ k : Fin 10, ((-(v' (pA ⟨k.val, k.isLt⟩) * v' (pB ⟨k.val, k.isLt⟩)) : ℚ) : ℝ) * sv5 p k
      = -∑ k : Fin 10, ((v' (pA k) : ℝ) * v' (pB k)) + ∑ k : Fin 10, (v' (pA k) : ℝ) * v' (pB k)
          * dist (p (pA k)) (p (pB k)) ^ 2 := by
    rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by unfold sv5; push_cast; ring
  rw [e]
  have e2 : ∑ k : Fin 10, ((v' (pA k) : ℝ) * v' (pB k)) = (v' 0 * v' 1 + v' 0 * v' 2 + v' 0 * v' 3 + v' 0 * v' 4
      + v' 1 * v' 2 + v' 1 * v' 3 + v' 1 * v' 4 + v' 2 * v' 3 + v' 2 * v' 4 + v' 3 * v' 4 : ℚ) := by
    simp [Fin.sum_univ_succ, pA, pB]
    ring
  rw [e2]
  simp only [Fin.sum_univ_five] at hid hnn ⊢
  push_cast
  nlinarith

theorem cellPerm_zero (i : Fin 5) : cellPerm i 0 = i := rfl
theorem cellPerm_succ (i : Fin 5) (j : Fin 4) : cellPerm i j.succ = i.succAbove j := rfl

theorem cellPerm_inj (i : Fin 5) : Function.Injective (cellPerm i) := by
  unfold cellPerm
  rw [Fin.cons_injective_iff]
  exact ⟨fun ⟨j, hj⟩ => Fin.succAbove_ne i j hj, Fin.succAbove_right_injective⟩

/-- E(y) of cell i is the Gram matrix of the cell frame. -/
theorem gram_cell (i : Fin 5) (r : ℝ) :
    Egram i (sOf (yOf p r)) = P7Red.L5.Gm (fun a => p (cellPerm i a)) := by
  rw [sOf_yOf]
  funext j l
  rw [P7Red.L5.Gm_eq_gramOf]
  have key : ∀ a b : Fin 5, a ≠ b → 1 - sv5 p (pIdx a b) = dist (p a) (p b) ^ 2 := fun a b hab => by
    rw [dist_pIdx p a b hab]
  have n0 : ∀ j : Fin 4, cellPerm i 0 ≠ cellPerm i j.succ := fun j he => by
    have := cellPerm_inj i he; exact Fin.succ_ne_zero j this.symm
  have n1 : ∀ j l : Fin 4, j ≠ l → cellPerm i j.succ ≠ cellPerm i l.succ := fun j l hjl he => by
    exact hjl (Fin.succ_injective _ (cellPerm_inj i he))
  unfold Egram P7Red.gramOf
  split_ifs with hjl
  · rw [key _ _ (n0 j)]
  · rw [key _ _ (n0 j), key _ _ (n0 l), key _ _ (n1 j l hjl)]

theorem linIndep_cell (hai : AffineIndependent ℝ p) (i : Fin 5) :
    LinearIndependent ℝ (P7Red.L5.ev (fun a => p (cellPerm i a))) := by
  have h2 : AffineIndependent ℝ (fun a => p (cellPerm i a)) := hai.comp_embedding ⟨cellPerm i, cellPerm_inj i⟩
  rw [affineIndependent_iff_linearIndependent_vsub ℝ _ (0 : Fin 5)] at h2
  have h3 := h2.comp (fun j : Fin 4 => (⟨j.succ, Fin.succ_ne_zero j⟩ : {x : Fin 5 // x ≠ 0}))
    (fun a b hab => by simpa using hab)
  convert h3 using 1
  funext j
  simp [P7Red.L5.ev, vsub_eq_sub]

end DRC
