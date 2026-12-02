import L7CovChk
import L7DRSound

/-! # Soundness of the DR5COVER checker (agent lean7)

coverOK Q j txt = true ⇒ every real configuration vector v (s, r, λ, z ∈ ℝ³⁶ with the valid relations of dr5's
METHOD.md §2, sorted λ, s_01 in slice j) satisfies the 65 facet inequalities of Q_j and r ≤ ρ_j. -/

namespace DRC

/-! ## 1. Arrays and sparse rows -/

theorem getD_modify' (e : Array ℚ) (i k : ℕ) (f : ℚ → ℚ) :
    (e.modify i f).getD k 0 = if i = k ∧ k < e.size then f (e.getD k 0) else e.getD k 0 := by
  simp only [Array.getD_eq_getD_getElem?, Array.getElem?_modify]
  by_cases hik : i = k
  · subst hik
    by_cases hk : i < e.size
    · simp [hk]
    · simp [hk]
  · simp [hik]

theorem getD_set' (e : Array ℚ) (i k : ℕ) (x : ℚ) :
    (e.set! i x).getD k 0 = if i = k ∧ k < e.size then x else e.getD k 0 := by
  simp only [Array.set!_eq_setIfInBounds, Array.getD_eq_getD_getElem?, Array.getElem?_setIfInBounds]
  by_cases hik : i = k
  · subst hik
    by_cases hk : i < e.size
    · simp [hk]
    · simp [hk]
  · simp [hik]

theorem getD_push' {α : Type} (e : Array α) (x d : α) (k : ℕ) :
    (e.push x).getD k d = if k = e.size then x else e.getD k d := by
  simp only [Array.getD, Array.size_push]
  by_cases h1 : k < e.size
  · have : k ≠ e.size := by omega
    simp [h1, this, Array.getElem_push_lt, show k < e.size + 1 by omega]
  · by_cases h2 : k = e.size
    · subst h2; simp [Array.getElem_push_eq]
    · have : ¬ k < e.size + 1 := by omega
      simp [h1, h2, this]

theorem getD_ofFn16 (f : Fin 16 → ℚ) (k : ℕ) (hk : k < 16) : (Array.ofFn f).getD k 0 = f ⟨k, hk⟩ := by
  simp [Array.getD, hk]

/-- Sparse row dot product. -/
noncomputable def rdot (row : List (ℕ × ℚ)) (v : ℕ → ℝ) : ℝ := (row.map fun p => (p.2 : ℝ) * v p.1).sum

theorem rdot_nil (v : ℕ → ℝ) : rdot [] v = 0 := by simp [rdot]
theorem rdot_cons (p : ℕ × ℚ) (l : List (ℕ × ℚ)) (v : ℕ → ℝ) : rdot (p :: l) v = (p.2 : ℝ) * v p.1 + rdot l v := by
  simp [rdot]
theorem rdot_append (l1 l2 : List (ℕ × ℚ)) (v : ℕ → ℝ) : rdot (l1 ++ l2) v = rdot l1 v + rdot l2 v := by
  simp [rdot]

theorem rdot_scale (u : ℚ) (row : List (ℕ × ℚ)) (v : ℕ → ℝ) : rdot (scaleRow u row) v = -(u : ℝ) * rdot row v := by
  induction row with
  | nil => simp [rdot, scaleRow]
  | cons p l ih =>
    have e : scaleRow u (p :: l) = (p.1, -(u * p.2)) :: scaleRow u l := rfl
    rw [e, rdot_cons, rdot_cons, ih]
    push_cast
    ring

/-- Σ_{k<36} e_k v_k. -/
noncomputable def asum (e : Array ℚ) (v : ℕ → ℝ) : ℝ := ∑ k : Fin 36, (e.getD k.val 0 : ℝ) * v k.val

theorem sum_fin36_ite (a : ℕ) (g : ℕ → ℝ) (hg : 36 ≤ a → g a = 0) :
    ∑ k : Fin 36, (if a = k.val then g k.val else 0) = g a := by
  by_cases ha : a < 36
  · rw [Finset.sum_eq_single ⟨a, ha⟩]
    · simp
    · intro b _ hb
      rw [if_neg]
      intro h
      apply hb
      exact Fin.ext h.symm
    · simp
  · rw [hg (by omega)]
    apply Finset.sum_eq_zero
    intro k _
    rw [if_neg]
    omega

theorem accum_size (e : Array ℚ) (l : List (ℕ × ℚ)) : (accum e l).size = e.size := by
  induction l generalizing e with
  | nil => rfl
  | cons p l ih => simp [accum, ih]

theorem accum_asum (v : ℕ → ℝ) (hv : ∀ k, 36 ≤ k → v k = 0) (l : List (ℕ × ℚ)) :
    ∀ e : Array ℚ, e.size = 36 → asum (accum e l) v = asum e v + rdot l v := by
  induction l with
  | nil => intro e _; simp [accum, rdot]
  | cons p l ih =>
    intro e he
    have hs : (e.modify p.1 (· + p.2)).size = 36 := by simp [he]
    show asum (accum (e.modify p.1 (· + p.2)) l) v = _
    rw [ih _ hs, rdot_cons]
    have h1 : asum (e.modify p.1 (· + p.2)) v = asum e v + (p.2 : ℝ) * v p.1 := by
      unfold asum
      have e1 : ∀ k : Fin 36, (((e.modify p.1 (· + p.2)).getD k.val 0 : ℚ) : ℝ) * v k.val
          = (e.getD k.val 0 : ℝ) * v k.val + (if p.1 = k.val then (p.2 : ℝ) * v k.val else 0) := by
        intro k
        rw [getD_modify']
        have hk : k.val < e.size := by rw [he]; exact k.isLt
        by_cases hpk : p.1 = k.val
        · simp only [hpk, hk, and_self, if_true]; push_cast; ring
        · simp [hpk]
      rw [Finset.sum_congr rfl fun k _ => e1 k, Finset.sum_add_distrib,
        sum_fin36_ite p.1 (fun a => (p.2 : ℝ) * v a) (fun h => by simp [hv _ h])]
    rw [h1]
    ring

theorem asum_replicate (v : ℕ → ℝ) : asum (Array.replicate 36 0) v = 0 := by
  unfold asum
  apply Finset.sum_eq_zero
  intro k _
  simp [Array.getD]

theorem foldl_accum (v : ℕ → ℝ) (hv : ∀ k, 36 ≤ k → v k = 0) (g : ℕ → List (ℕ × ℚ)) (L : List (ℕ × ℚ)) :
    ∀ e : Array ℚ, e.size = 36 →
      (L.foldl (fun e p => accum e (scaleRow p.2 (g p.1))) e).size = 36 ∧
      asum (L.foldl (fun e p => accum e (scaleRow p.2 (g p.1))) e) v
        = asum e v - (L.map fun p => (p.2 : ℝ) * rdot (g p.1) v).sum := by
  induction L with
  | nil => intro e he; simp [he]
  | cons p l ih =>
    intro e he
    have hs : (accum e (scaleRow p.2 (g p.1))).size = 36 := by rw [accum_size, he]
    obtain ⟨h1, h2⟩ := ih _ hs
    refine ⟨h1, ?_⟩
    simp only [List.foldl_cons, List.map_cons, List.sum_cons]
    rw [h2, accum_asum v hv _ e he, rdot_scale]
    ring

/-! ## 2. Bound certificates of the cover -/

theorem list_sumU (R : ℕ → List (ℕ × ℚ)) (Hh : ℕ → ℚ) (v : ℕ → ℝ) (U : List (ℕ × ℚ))
    (hpos : ∀ p ∈ U, 0 < p.2) (hrows : ∀ p ∈ U, rdot (R p.1) v ≤ Hh p.1) :
    (U.map fun p => (p.2 : ℝ) * rdot (R p.1) v).sum ≤ (((U.map fun p => p.2 * Hh p.1).sum : ℚ) : ℝ) := by
  induction U with
  | nil => simp
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons, Rat.cast_add, Rat.cast_mul]
    have h1 := ih (fun p hp => hpos p (by simp [hp])) (fun p hp => hrows p (by simp [hp]))
    have h2 := hrows a (by simp)
    have h3 : (0 : ℝ) < a.2 := by exact_mod_cast hpos a (by simp)
    nlinarith

theorem list_sumE (R : ℕ → List (ℕ × ℚ)) (Hh : ℕ → ℚ) (v : ℕ → ℝ) (L : List (ℕ × ℚ))
    (heq : ∀ p ∈ L, rdot (R p.1) v = Hh p.1) :
    (L.map fun p => (p.2 : ℝ) * rdot (R p.1) v).sum = (((L.map fun p => p.2 * Hh p.1).sum : ℚ) : ℝ) := by
  induction L with
  | nil => simp
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons, Rat.cast_add, Rat.cast_mul]
    rw [ih (fun p hp => heq p (by simp [hp])), heq a (by simp)]

theorem allPos_iff (U : List (ℕ × ℚ)) : allPos U = true ↔ ∀ p ∈ U, 0 < p.2 := by
  simp [allPos]

theorem cvalC_sound (H : CovH) (st : CSt) (c U Eq : List (ℕ × ℚ)) (v : ℕ → ℝ) (hv : ∀ k, 36 ≤ k → v k = 0)
    (hpos : allPos U = true) (hrows : ∀ p ∈ U, rdot (rowC H st p.1).1 v ≤ (rowC H st p.1).2)
    (heq : ∀ p ∈ Eq, rdot (eqRow p.1).1 v = (eqRow p.1).2)
    (hbox : ∀ k : Fin 36, (boxLo st k.val : ℝ) ≤ v k.val ∧ v k.val ≤ boxHi st k.val) :
    rdot c v ≤ cvalC H st c U Eq := by
  rw [allPos_iff] at hpos
  have hc0 : (accum (Array.replicate 36 0) c).size = 36 := by rw [accum_size]; simp
  have hA := accum_asum v hv c (Array.replicate 36 0) (by simp)
  rw [asum_replicate, zero_add] at hA
  obtain ⟨hs1, hU⟩ := foldl_accum v hv (fun i => (rowC H st i).1) U _ hc0
  obtain ⟨_, hE⟩ := foldl_accum v hv (fun i => (eqRow i).1) Eq _ hs1
  set e := eArr H st c U Eq with he
  have hae : asum e v = rdot c v - (U.map fun p => (p.2 : ℝ) * rdot (rowC H st p.1).1 v).sum
      - (Eq.map fun p => (p.2 : ℝ) * rdot (eqRow p.1).1 v).sum := by
    rw [he]
    unfold eArr
    rw [hE, hU, hA]
  have hsU := list_sumU (fun i => (rowC H st i).1) (fun i => (rowC H st i).2) v U hpos hrows
  have hsE := list_sumE (fun i => (eqRow i).1) (fun i => (eqRow i).2) v Eq heq
  have hmax : asum e v ≤ ∑ k : Fin 36, max ((e.getD k.val 0 : ℝ) * boxLo st k.val) ((e.getD k.val 0 : ℝ) * boxHi st k.val) :=
    Finset.sum_le_sum fun k _ => max_term _ _ _ _ (hbox k).1 (hbox k).2
  have hcv : ((cvalC H st c U Eq : ℚ) : ℝ) = (((U.map fun p => p.2 * (rowC H st p.1).2).sum : ℚ) : ℝ)
      + (((Eq.map fun p => p.2 * (eqRow p.1).2).sum : ℚ) : ℝ)
      + ∑ k : Fin 36, max ((e.getD k.val 0 : ℝ) * boxLo st k.val) ((e.getD k.val 0 : ℝ) * boxHi st k.val) := by
    simp only [cvalC, ← he, ← Fin.sum_univ_def, qmax_eq]
    push_cast
    rfl
  rw [hcv]
  linarith

/-! ## 3. The real configuration and the validity of the rows -/

/-- dr5's valid relations for a configuration vector v (METHOD.md §2), slice ends t0, t1, total defect bound D. -/
structure CovReal (t0 t1 D : ℚ) (v : ℕ → ℝ) : Prop where
  zero36 : ∀ k, 36 ≤ k → v k = 0
  s_lo : ∀ k < 10, 0 ≤ v k
  s_hi : ∀ k < 10, v k ≤ (cSMAX : ℝ)
  s0_lo : (t0 : ℝ) ≤ v 0
  s0_hi : v 0 ≤ (t1 : ℝ)
  r_lo : (cRLO : ℝ) ≤ v 10
  r_hi : v 10 ≤ (cRHI : ℝ)
  lam_lo : ∀ a < 5, (cLMIN : ℝ) ≤ v (11 + a)
  lam_hi : ∀ a < 5, v (11 + a) ≤ (cLMAX : ℝ)
  sorted : ∀ a < 4, v (11 + a) ≤ v (12 + a)
  zdef : ∀ a < 5, ∀ b < 5, a ≠ b → v (ziN a b) = v (11 + b) * v (pkN a b)
  eqs : ∀ i, rdot (eqRow i).1 v = (eqRow i).2
  dsum : rdot ((List.range 10).map fun k => (k, -1)) v ≤ -(D : ℝ)
  v5 : ∀ k : Fin 10, ∀ ua ub : ℚ, v (11 + (pA k).val) ≤ ua → v (11 + (pB k).val) ≤ ub →
    v k.val ≤ (qmax 0 (1 - cH2 / (qmin ua ub) ^ 2) : ℚ)
  psd : ∀ w : Fin 5 → ℚ, rdot (psdCut w).1 v ≤ (psdCut w).2
  eta : ∀ m < 5, ∀ μ : Fin 4 → ℚ, 0 ≤ μ 0 → 0 ≤ μ 1 → 0 ≤ μ 2 → 0 ≤ μ 3 → μ 0 + μ 1 + μ 2 + μ 3 = 1 →
    ∀ ubm : ℚ, v (11 + m) ≤ ubm → rdot (etaCut m μ ubm).1 v ≤ (etaCut m μ ubm).2

/-- Validity of a state: sizes, the box of the 16 primary variables, the cuts. -/
structure StOK (st : CSt) (v : ℕ → ℝ) : Prop where
  szl : st.lb.size = 16
  szu : st.ub.size = 16
  box : ∀ k < 16, (st.lo k : ℝ) ≤ v k ∧ v k ≤ st.hi k
  cuts : ∀ i, rdot (st.cuts.getD i ([], 0)).1 v ≤ (st.cuts.getD i ([], 0)).2

theorem posB_lt (a jj : ℕ) (ha : a < 5) (hj : jj < 4) : posB a jj < 5 := by
  unfold posB; split_ifs <;> omega

theorem posB_ne (a jj : ℕ) : posB a jj ≠ a := by
  unfold posB; split_ifs <;> omega

theorem ziN_posB (a jj : ℕ) : ziN a (posB a jj) = 16 + 4 * a + jj := by
  unfold ziN posB; split_ifs <;> omega

theorem pkN_lt (a b : ℕ) : pkN a b < 10 := by
  unfold pkN; split_ifs
  · exact Fin.isLt _
  · omega

theorem mcRow_valid (t0 t1 D : ℚ) (st : CSt) (v : ℕ → ℝ) (hr : CovReal t0 t1 D v) (hs : StOK st v) (i : ℕ)
    (hi : i < 80) : rdot (mcRow st i).1 v ≤ (mcRow st i).2 := by
  have ha : i / 16 < 5 := by omega
  have hj : i / 4 % 4 < 4 := Nat.mod_lt _ (by norm_num)
  have hb := posB_lt (i / 16) (i / 4 % 4) ha hj
  have hne := posB_ne (i / 16) (i / 4 % 4)
  have hz := hr.zdef (i / 16) ha (posB (i / 16) (i / 4 % 4)) hb (Ne.symm hne)
  rw [ziN_posB] at hz
  have hk := pkN_lt (i / 16) (posB (i / 16) (i / 4 % 4))
  obtain ⟨hs1, hs2⟩ := hs.box (pkN (i / 16) (posB (i / 16) (i / 4 % 4))) (by omega)
  obtain ⟨hl1, hl2⟩ := hs.box (11 + posB (i / 16) (i / 4 % 4)) (by omega)
  set s := v (pkN (i / 16) (posB (i / 16) (i / 4 % 4)))
  set la := v (11 + posB (i / 16) (i / 4 % 4))
  have hp1 := mul_nonneg (sub_nonneg.mpr hl1) (sub_nonneg.mpr hs1)
  have hp2 := mul_nonneg (sub_nonneg.mpr hl2) (sub_nonneg.mpr hs2)
  have hp3 := mul_nonneg (sub_nonneg.mpr hl2) (sub_nonneg.mpr hs1)
  have hp4 := mul_nonneg (sub_nonneg.mpr hl1) (sub_nonneg.mpr hs2)
  unfold mcRow
  simp only []
  split_ifs <;> simp only [rdot_cons, rdot_nil] <;> push_cast <;> rw [hz] <;> nlinarith

theorem rowC_valid (H : CovH) (st : CSt) (v : ℕ → ℝ) (hr : CovReal H.t0 H.t1 H.D v) (hs : StOK st v) (i : ℕ) :
    rdot (rowC H st i).1 v ≤ (rowC H st i).2 := by
  unfold rowC
  split_ifs with h1 h2 h3
  · exact mcRow_valid _ _ _ st v hr hs i h1
  · show rdot ((List.range 10).map fun k => (k, -1)) v ≤ ((-H.D : ℚ) : ℝ)
    push_cast
    exact hr.dsum
  · have h4 : i - 81 < 4 := by omega
    have := hr.sorted (i - 81) h4
    simp only [rdot_cons, rdot_nil]
    have e : 12 + (i - 81) = 11 + (i - 81) + 1 := by omega
    push_cast
    have e2 : v (12 + (i - 81)) = v (12 + (i - 81)) := rfl
    linarith
  · exact hs.cuts (i - 85)

theorem prod_lo (x y a1 b1 a2 b2 : ℝ) (hx1 : a1 ≤ x) (hx2 : x ≤ b1) (hy1 : a2 ≤ y) (hy2 : y ≤ b2) :
    min (min (a1 * a2) (a1 * b2)) (min (b1 * a2) (b1 * b2)) ≤ x * y := by
  have h1 : min (y * a1) (y * b1) ≤ y * x := min_term y a1 b1 x hx1 hx2
  have h2 : min (a1 * a2) (a1 * b2) ≤ a1 * y := min_term a1 a2 b2 y hy1 hy2
  have h3 : min (b1 * a2) (b1 * b2) ≤ b1 * y := min_term b1 a2 b2 y hy1 hy2
  rcases min_choice (y * a1) (y * b1) with h | h <;> rw [h] at h1
  · have := min_le_left (min (a1 * a2) (a1 * b2)) (min (b1 * a2) (b1 * b2)); nlinarith
  · have := min_le_right (min (a1 * a2) (a1 * b2)) (min (b1 * a2) (b1 * b2)); nlinarith

theorem prod_hi (x y a1 b1 a2 b2 : ℝ) (hx1 : a1 ≤ x) (hx2 : x ≤ b1) (hy1 : a2 ≤ y) (hy2 : y ≤ b2) :
    x * y ≤ max (max (a1 * a2) (a1 * b2)) (max (b1 * a2) (b1 * b2)) := by
  have h1 : y * x ≤ max (y * a1) (y * b1) := max_term y a1 b1 x hx1 hx2
  have h2 : a1 * y ≤ max (a1 * a2) (a1 * b2) := max_term a1 a2 b2 y hy1 hy2
  have h3 : b1 * y ≤ max (b1 * a2) (b1 * b2) := max_term b1 a2 b2 y hy1 hy2
  rcases max_choice (y * a1) (y * b1) with h | h <;> rw [h] at h1
  · have := le_max_left (max (a1 * a2) (a1 * b2)) (max (b1 * a2) (b1 * b2)); nlinarith
  · have := le_max_right (max (a1 * a2) (a1 * b2)) (max (b1 * a2) (b1 * b2)); nlinarith

theorem box_valid (t0 t1 D : ℚ) (st : CSt) (v : ℕ → ℝ) (hr : CovReal t0 t1 D v) (hs : StOK st v) (k : Fin 36) :
    (boxLo st k.val : ℝ) ≤ v k.val ∧ v k.val ≤ boxHi st k.val := by
  by_cases hk : k.val < 16
  · simp only [boxLo, boxHi, hk, if_true]
    exact hs.box k.val hk
  · simp only [boxLo, boxHi, hk, if_false, qmin_eq, qmax_eq]
    have ha : (k.val - 16) / 4 < 5 := by omega
    have hj : (k.val - 16) % 4 < 4 := Nat.mod_lt _ (by norm_num)
    have hb := posB_lt _ _ ha hj
    have hne := posB_ne ((k.val - 16) / 4) ((k.val - 16) % 4)
    have hz := hr.zdef _ ha _ hb (Ne.symm hne)
    rw [ziN_posB] at hz
    have hkv : 16 + 4 * ((k.val - 16) / 4) + (k.val - 16) % 4 = k.val := by omega
    rw [hkv] at hz
    have hpk := pkN_lt ((k.val - 16) / 4) (posB ((k.val - 16) / 4) ((k.val - 16) % 4))
    obtain ⟨hs1, hs2⟩ := hs.box (pkN ((k.val - 16) / 4) (posB ((k.val - 16) / 4) ((k.val - 16) % 4))) (by omega)
    obtain ⟨hl1, hl2⟩ := hs.box (11 + posB ((k.val - 16) / 4) ((k.val - 16) % 4)) (by omega)
    rw [hz]
    push_cast
    rw [mul_comm (v (11 + _))]
    exact ⟨prod_lo _ _ _ _ _ _ hs1 hs2 hl1 hl2, prod_hi _ _ _ _ _ _ hs1 hs2 hl1 hl2⟩

/-! ## 4. Blocks -/

/-- The conclusion of a non-empty block: the 65 facets of Q_j and r ≤ ρ_j. -/
def CovGoal (H : CovH) (v : ℕ → ℝ) : Prop :=
  (∀ c < 65, rdot (H.dirs.getD c []) v ≤ H.beta.getD c 0) ∧ v 10 ≤ H.rho

theorem rdot_single (k : ℕ) (x : ℚ) (v : ℕ → ℝ) : rdot [(k, x)] v = (x : ℝ) * v k := by
  simp [rdot]

theorem stOK_push (st : CSt) (v : ℕ → ℝ) (hs : StOK st v) (c : List (ℕ × ℚ) × ℚ) (hc : rdot c.1 v ≤ c.2) :
    StOK { st with cuts := st.cuts.push c } v := by
  refine ⟨hs.szl, hs.szu, hs.box, fun i => ?_⟩
  simp only
  rw [getD_push']
  split_ifs
  · exact hc
  · exact hs.cuts i

theorem checkItems_sound (H : CovH) (v : ℕ → ℝ) (hr : CovReal H.t0 H.t1 H.D v) :
    ∀ (fuel : ℕ) (st : CSt) (nf : ℕ) (ts r : List String), checkItems H fuel st nf ts = some r → StOK st v →
      (∀ c < nf, rdot (H.dirs.getD c []) v ≤ H.beta.getD c 0) → CovGoal H v := by
  intro fuel
  induction fuel with
  | zero => intro st nf ts r h; simp [checkItems] at h
  | succ fuel ih =>
    intro st nf ts r h hs hf
    cases ts with
    | nil => simp [checkItems] at h
    | cons t rest =>
      simp only [checkItems] at h
      split_ifs at h with hC hV hF hQ hZ
      · -- cuts
        split at h
        · split_ifs at h with hP hH hcond
          · refine ih _ nf _ r h (stOK_push st v hs _ (hr.psd _)) hf
          · obtain ⟨hm, h0, h1, h2, h3, h4⟩ := hcond
            refine ih _ nf _ r h (stOK_push st v hs _ ?_) hf
            exact hr.eta _ hm _ h0 h1 h2 h3 h4 _ (hs.box _ (by omega)).2
        · simp at h
      · -- bound update
        split at h
        · rename_i k g val r' 
          split at h
          · simp at h
          · rename_i U E r'' hUE
            split_ifs at h with hk hg1 hc1 hemp hg2 hc2 hemp2
            · exfalso
              -- new upper bound below the lower bound
              have hb := cvalC_sound H st [(tokN k, 1)] U E v hr.zero36 hk.2 (fun p _ => rowC_valid H st v hr hs p.1)
                (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
              rw [rdot_single] at hb
              have hv1 : v (tokN k) ≤ (tokI val : ℝ) / sc30 := by
                have : ((cvalC H st [(tokN k, 1)] U E : ℚ) : ℝ) ≤ (((tokI val : ℚ) / sc30 : ℚ) : ℝ) := by exact_mod_cast hc1
                push_cast at hb this ⊢
                linarith
              obtain ⟨hl, hh⟩ := hs.box (tokN k) hk.1
              simp only [CSt.hi, CSt.lo] at hemp hl hh
              rw [getD_set', if_pos ⟨rfl, by rw [hs.szu]; exact hk.1⟩, qmin_eq] at hemp
              have : ((min (st.ub.getD (tokN k) 0) ((tokI val : ℚ) / sc30) : ℚ) : ℝ) < st.lb.getD (tokN k) 0 := by
                exact_mod_cast hemp
              push_cast at this
              have : v (tokN k) ≤ min ((st.ub.getD (tokN k) 0 : ℚ) : ℝ) ((tokI val : ℝ) / sc30) := le_min hh hv1
              linarith
            · have hb := cvalC_sound H st [(tokN k, 1)] U E v hr.zero36 hk.2 (fun p _ => rowC_valid H st v hr hs p.1)
                (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
              rw [rdot_single] at hb
              have hv1 : v (tokN k) ≤ (tokI val : ℝ) / sc30 := by
                have : ((cvalC H st [(tokN k, 1)] U E : ℚ) : ℝ) ≤ (((tokI val : ℚ) / sc30 : ℚ) : ℝ) := by exact_mod_cast hc1
                push_cast at hb this ⊢
                linarith
              refine ih _ nf _ r h ⟨by simp [hs.szl], by simp [hs.szu], fun q hq => ?_, hs.cuts⟩ hf
              obtain ⟨hl, hh⟩ := hs.box q hq
              refine ⟨hl, ?_⟩
              simp only [CSt.hi] at hh ⊢
              rw [getD_set']
              split_ifs with hqk
              · obtain ⟨rfl, _⟩ := hqk
                rw [qmin_eq]; push_cast
                exact le_min hh hv1
              · exact hh
            · exfalso
              have hb := cvalC_sound H st [(tokN k, -1)] U E v hr.zero36 hk.2 (fun p _ => rowC_valid H st v hr hs p.1)
                (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
              rw [rdot_single] at hb
              have hv1 : (tokI val : ℝ) / sc30 ≤ v (tokN k) := by
                have : ((cvalC H st [(tokN k, -1)] U E : ℚ) : ℝ) ≤ ((-((tokI val : ℚ) / sc30) : ℚ) : ℝ) := by
                  exact_mod_cast hc2
                push_cast at hb this ⊢
                linarith
              obtain ⟨hl, hh⟩ := hs.box (tokN k) hk.1
              simp only [CSt.hi, CSt.lo] at hemp2 hl hh
              rw [getD_set', if_pos ⟨rfl, by rw [hs.szl]; exact hk.1⟩, qmax_eq] at hemp2
              have : ((st.ub.getD (tokN k) 0 : ℚ) : ℝ) < ((max (st.lb.getD (tokN k) 0) ((tokI val : ℚ) / sc30) : ℚ) : ℝ) := by
                exact_mod_cast hemp2
              push_cast at this
              have : max ((st.lb.getD (tokN k) 0 : ℚ) : ℝ) ((tokI val : ℝ) / sc30) ≤ v (tokN k) := max_le hl hv1
              linarith
            · have hb := cvalC_sound H st [(tokN k, -1)] U E v hr.zero36 hk.2 (fun p _ => rowC_valid H st v hr hs p.1)
                (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
              rw [rdot_single] at hb
              have hv1 : (tokI val : ℝ) / sc30 ≤ v (tokN k) := by
                have : ((cvalC H st [(tokN k, -1)] U E : ℚ) : ℝ) ≤ ((-((tokI val : ℚ) / sc30) : ℚ) : ℝ) := by
                  exact_mod_cast hc2
                push_cast at hb this ⊢
                linarith
              refine ih _ nf _ r h ⟨by simp [hs.szl], by simp [hs.szu], fun q hq => ?_, hs.cuts⟩ hf
              obtain ⟨hl, hh⟩ := hs.box q hq
              refine ⟨?_, hh⟩
              simp only [CSt.lo] at hl ⊢
              rw [getD_set']
              split_ifs with hqk
              · obtain ⟨rfl, _⟩ := hqk
                rw [qmax_eq]; push_cast
                exact max_le hl hv1
              · exact hl
        · simp at h
      · -- facet
        split at h
        · simp at h
        · rename_i U E r' hUE
          split_ifs at h with hcond
          obtain ⟨hnf, hp, hc⟩ := hcond
          have hb := cvalC_sound H st (H.dirs.getD nf []) U E v hr.zero36 hp (fun p _ => rowC_valid H st v hr hs p.1)
            (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
          refine ih st (nf + 1) _ r h hs fun c hc' => ?_
          rcases Nat.lt_succ_iff_lt_or_eq.mp hc' with hlt | heq
          · exact hf c hlt
          · subst heq
            have : ((cvalC H st (H.dirs.getD c []) U E : ℚ) : ℝ) ≤ ((H.beta.getD c 0 : ℚ) : ℝ) := by exact_mod_cast hc
            linarith
      · -- inside
        split at h
        · simp at h
        · rename_i U E r' hUE
          split_ifs at h with hcond
          obtain ⟨hnf, hp, hc⟩ := hcond
          have hb := cvalC_sound H st [(10, 1)] U E v hr.zero36 hp (fun p _ => rowC_valid H st v hr hs p.1)
            (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
          rw [rdot_single] at hb
          refine ⟨fun c hc' => hf c (by omega), ?_⟩
          have : ((cvalC H st [(10, 1)] U E : ℚ) : ℝ) ≤ ((H.rho : ℚ) : ℝ) := by exact_mod_cast hc
          push_cast at hb
          linarith
      · -- empty (phase 1)
        exfalso
        split at h
        · simp at h
        · rename_i U r1 hU
          split at h
          · simp at h
          · rename_i Ep r2 hEp
            split at h
            · simp at h
            · rename_i En r3 hEn
              split_ifs at h with hcond
              obtain ⟨hp, _, _, hc⟩ := hcond
              have hb := cvalC_sound H st [] U (Ep ++ En.map fun p => (p.1, -p.2)) v hr.zero36 hp
                (fun p _ => rowC_valid H st v hr hs p.1) (fun p _ => hr.eqs p.1) (box_valid _ _ _ st v hr hs)
              rw [rdot_nil] at hb
              rw [qmax_eq] at hc
              have h0 : (0 : ℚ) ≤ max 0 (10 * (-1 + (U.map Prod.snd).sum + (Ep.map Prod.snd).sum
                + (En.map Prod.snd).sum)) := le_max_left _ _
              have : cvalC H st [] U (Ep ++ En.map fun p => (p.1, -p.2)) < 0 := by linarith
              have : ((cvalC H st [] U (Ep ++ En.map fun p => (p.1, -p.2)) : ℚ) : ℝ) < 0 := by exact_mod_cast this
              linarith

/-! ## 5. Initial state, blocks, tuples, the file -/

theorem initSt_ok (H : CovH) (blo bhi : Array ℚ) (v : ℕ → ℝ) (hr : CovReal H.t0 H.t1 H.D v)
    (hbox : ∀ a < 5, (blo.getD a 0 : ℝ) ≤ v (11 + a) ∧ v (11 + a) ≤ bhi.getD a 0) :
    StOK (initSt H blo bhi) v := by
  refine ⟨by simp [initSt], by simp [initSt], fun k hk => ?_, fun i => by simp [initSt, rdot]⟩
  simp only [CSt.lo, CSt.hi, initSt, getD_ofFn16 _ k hk]
  by_cases h0 : k = 0
  · subst h0
    have hv5 := hr.v5 ⟨0, by norm_num⟩ (bhi.getD (pA ⟨0, by norm_num⟩).val 0) (bhi.getD (pB ⟨0, by norm_num⟩).val 0)
      (hbox _ (Fin.isLt _)).2 (hbox _ (Fin.isLt _)).2
    rw [qmax_eq, qmin_eq] at hv5
    simp only [if_true, show (0 : ℕ) < 10 from by norm_num, dite_true, qmax_eq, qmin_eq]
    push_cast at hv5 ⊢
    exact ⟨max_le (hr.s_lo 0 (by norm_num)) hr.s0_lo, le_min (le_min (hr.s_hi 0 (by norm_num)) hr.s0_hi) hv5⟩
  · by_cases h10 : k < 10
    · have hv5 := hr.v5 ⟨k, h10⟩ (bhi.getD (pA ⟨k, h10⟩).val 0) (bhi.getD (pB ⟨k, h10⟩).val 0)
        (hbox _ (Fin.isLt _)).2 (hbox _ (Fin.isLt _)).2
      rw [qmax_eq, qmin_eq] at hv5
      simp only [h0, h10, if_false, if_true, dite_true, qmax_eq, qmin_eq]
      push_cast at hv5 ⊢
      exact ⟨hr.s_lo k h10, le_min (hr.s_hi k h10) hv5⟩
    · by_cases h11 : k = 10
      · subst h11
        simp
        exact ⟨hr.r_lo, hr.r_hi⟩
      · simp only [h0, h10, h11, if_false, dite_false]
        have := hbox (k - 11) (by omega)
        rw [show 11 + (k - 11) = k by omega] at this
        exact this

theorem checkBlock_sound (H : CovH) (fuel : ℕ) (blo bhi : Array ℚ) (ts r : List String)
    (h : checkBlock H fuel blo bhi ts = some r) (v : ℕ → ℝ) (hr : CovReal H.t0 H.t1 H.D v)
    (hbox : ∀ a < 5, (blo.getD a 0 : ℝ) ≤ v (11 + a) ∧ v (11 + a) ≤ bhi.getD a 0) : CovGoal H v := by
  have hs := initSt_ok H blo bhi v hr hbox
  unfold checkBlock at h
  simp only at h
  split_ifs at h with he
  · exfalso
    simp only [emptySt, List.any_eq_true, List.mem_range, decide_eq_true_eq] at he
    obtain ⟨k, hk, hlt⟩ := he
    obtain ⟨h1, h2⟩ := hs.box k hk
    have : ((initSt H blo bhi).hi k : ℝ) < (initSt H blo bhi).lo k := by exact_mod_cast hlt
    linarith
  · exact checkItems_sound H v hr fuel _ 0 ts r h hs fun c hc => absurd hc (Nat.not_lt_zero c)

theorem mem_tuples (k0 k1 k2 k3 : ℕ) (h0 : 11 ≤ k0) (h1 : k0 ≤ k1) (h2 : k1 ≤ k2) (h3 : k2 ≤ k3) (h4 : k3 ≤ 32) :
    (k0, k1, k2, k3) ∈ tuples := by
  simp only [tuples, List.mem_flatMap, List.mem_map, List.mem_range]
  refine ⟨k0 - 11, by omega, k1 - k0, by omega, k2 - k1, by omega, k3 - k2, by omega, ?_⟩
  simp only [Prod.mk.injEq]
  omega

theorem checkTuples_sound (H : CovH) (fuel : ℕ) (v : ℕ → ℝ) (hr : CovReal H.t0 H.t1 H.D v) :
    ∀ (L : List (ℕ × ℕ × ℕ × ℕ)) (ts r : List String), checkTuples H fuel L ts = some r →
      ∀ t ∈ L, ∀ blo bhi, lamBox t.1 t.2.1 t.2.2.1 t.2.2.2 = some (blo, bhi) →
        (∀ a < 5, (blo.getD a 0 : ℝ) ≤ v (11 + a) ∧ v (11 + a) ≤ bhi.getD a 0) → CovGoal H v := by
  intro L
  induction L with
  | nil => intro ts r _ t ht; simp at ht
  | cons hd l ih =>
    intro ts r h t ht blo bhi hlam hbox
    obtain ⟨k0, k1, k2, k3⟩ := hd
    simp only [checkTuples] at h
    split at h
    · rename_i hnone
      rcases List.mem_cons.mp ht with rfl | ht'
      · simp only at hlam
        rw [hlam] at hnone
        simp at hnone
      · exact ih ts r h t ht' blo bhi hlam hbox
    · rename_i blo' bhi' hsome
      split at h
      · rename_i t0 a b c d rest
        split_ifs at h with hB
        split at h
        · rename_i r' hblk
          rcases List.mem_cons.mp ht with rfl | ht'
          · simp only at hlam
            rw [hlam] at hsome
            simp only [Option.some.injEq, Prod.mk.injEq] at hsome
            obtain ⟨rfl, rfl⟩ := hsome
            exact checkBlock_sound H fuel blo bhi rest r' hblk v hr hbox
          · exact ih r' r h t ht' blo bhi hlam hbox
        · simp at h
      · simp at h

/-- The real λ lies in the box of its tuple ⌊128 λ_a⌋. -/
theorem lamBox_real (v : ℕ → ℝ) (hlo : ∀ a < 5, ((183 / 2000 : ℚ) : ℝ) ≤ v (11 + a))
    (hhi : ∀ a < 5, v (11 + a) ≤ ((1 / 4 : ℚ) : ℝ)) (hsort : ∀ a < 4, v (11 + a) ≤ v (12 + a))
    (hsum : v 11 + v 12 + v 13 + v 14 + v 15 = 1) :
    ∃ blo bhi, lamBox ⌊128 * v 11⌋₊ ⌊128 * v 12⌋₊ ⌊128 * v 13⌋₊ ⌊128 * v 14⌋₊ = some (blo, bhi) ∧
      ∀ a < 5, (blo.getD a 0 : ℝ) ≤ v (11 + a) ∧ v (11 + a) ≤ bhi.getD a 0 := by
  have hl : ∀ a < 5, (0 : ℝ) ≤ 128 * v (11 + a) := fun a ha => by
    have := hlo a ha; push_cast at this; linarith
  have fl : ∀ a < 5, ((⌊128 * v (11 + a)⌋₊ : ℕ) : ℝ) / 128 ≤ v (11 + a) := fun a ha => by
    have := Nat.floor_le (hl a ha); linarith
  have fu : ∀ a < 5, v (11 + a) < (((⌊128 * v (11 + a)⌋₊ : ℕ) : ℝ) + 1) / 128 := fun a ha => by
    have := Nat.lt_floor_add_one (128 * v (11 + a)); linarith
  set lo : Fin 4 → ℚ := fun a => qmax (((![⌊128 * v 11⌋₊, ⌊128 * v 12⌋₊, ⌊128 * v 13⌋₊, ⌊128 * v 14⌋₊] a : ℕ) : ℚ) / 128)
    cLMIN with hlo_def
  set hi : Fin 4 → ℚ := fun a => qmin ((((![⌊128 * v 11⌋₊, ⌊128 * v 12⌋₊, ⌊128 * v 13⌋₊, ⌊128 * v 14⌋₊] a : ℕ) : ℚ) + 1) / 128)
    cLMAX with hhi_def
  have hin : ∀ a : Fin 4, (lo a : ℝ) ≤ v (11 + a.val) ∧ v (11 + a.val) ≤ hi a := by
    intro a
    have ha : a.val < 5 := by omega
    have e : (![⌊128 * v 11⌋₊, ⌊128 * v 12⌋₊, ⌊128 * v 13⌋₊, ⌊128 * v 14⌋₊] a : ℕ) = ⌊128 * v (11 + a.val)⌋₊ := by
      fin_cases a <;> rfl
    simp only [hlo_def, hhi_def, e, qmax_eq, qmin_eq]
    push_cast
    refine ⟨max_le (fl a.val ha) ?_, le_min (fu a.val ha).le ?_⟩
    · have := hlo a.val ha; push_cast at this; simpa [cLMIN] using this
    · have := hhi a.val ha; push_cast at this; simpa [cLMAX] using this
  have h4lo : ((qmax (qmax (1 - (hi 0 + hi 1 + hi 2 + hi 3)) (lo 3)) cLMIN : ℚ) : ℝ) ≤ v 15 := by
    rw [qmax_eq, qmax_eq]
    push_cast
    have e3 := hin 3
    have e0 := hin 0
    have e1 := hin 1
    have e2 := hin 2
    simp only [Fin.val_zero, Fin.val_one, Fin.val_two] at e0 e1 e2 e3
    refine max_le (max_le ?_ ?_) ?_
    · have : v 15 = 1 - (v 11 + v 12 + v 13 + v 14) := by linarith
      rw [this]
      have h3' : v (11 + 3) ≤ (hi 3 : ℝ) := e3.2
      norm_num at e0 e1 e2 h3' ⊢
      linarith [e0.2, e1.2, e2.2]
    · have h3' : (lo 3 : ℝ) ≤ v (11 + 3) := e3.1
      have := hsort 3 (by norm_num)
      norm_num at h3' this ⊢
      linarith
    · have := hlo 4 (by norm_num); push_cast at this; simpa [cLMIN] using this
  have h4hi : v 15 ≤ ((qmin (1 - (lo 0 + lo 1 + lo 2 + lo 3)) cLMAX : ℚ) : ℝ) := by
    rw [qmin_eq]
    push_cast
    have e3 := hin 3
    have e0 := hin 0
    have e1 := hin 1
    have e2 := hin 2
    simp only [Fin.val_zero, Fin.val_one, Fin.val_two] at e0 e1 e2 e3
    refine le_min ?_ ?_
    · have : v 15 = 1 - (v 11 + v 12 + v 13 + v 14) := by linarith
      rw [this]
      have h3' : (lo 3 : ℝ) ≤ v (11 + 3) := e3.1
      norm_num at e0 e1 e2 h3' ⊢
      linarith [e0.1, e1.1, e2.1]
    · have := hhi 4 (by norm_num); push_cast at this; simpa [cLMAX] using this
  have hnot : ¬ (hi 0 < lo 0 ∨ hi 1 < lo 1 ∨ hi 2 < lo 2 ∨ hi 3 < lo 3) := by
    intro hc
    have q : ∀ a : Fin 4, ¬ hi a < lo a := fun a hlt => by
      have h1 : ((hi a : ℚ) : ℝ) < lo a := by exact_mod_cast hlt
      linarith [(hin a).1, (hin a).2]
    rcases hc with hc | hc | hc | hc
    · exact q 0 hc
    · exact q 1 hc
    · exact q 2 hc
    · exact q 3 hc
  have hnot4 : ¬ (qmin (1 - (lo 0 + lo 1 + lo 2 + lo 3)) cLMAX < qmax (qmax (1 - (hi 0 + hi 1 + hi 2 + hi 3)) (lo 3)) cLMIN) := by
    intro hlt
    have : ((qmin (1 - (lo 0 + lo 1 + lo 2 + lo 3)) cLMAX : ℚ) : ℝ)
        < ((qmax (qmax (1 - (hi 0 + hi 1 + hi 2 + hi 3)) (lo 3)) cLMIN : ℚ) : ℝ) := by exact_mod_cast hlt
    linarith
  refine ⟨#[lo 0, lo 1, lo 2, lo 3, qmax (qmax (1 - (hi 0 + hi 1 + hi 2 + hi 3)) (lo 3)) cLMIN],
    #[hi 0, hi 1, hi 2, hi 3, qmin (1 - (lo 0 + lo 1 + lo 2 + lo 3)) cLMAX], ?_, ?_⟩
  · unfold lamBox
    simp only [← hlo_def, ← hhi_def]
    rw [if_neg hnot, if_neg hnot4]
  · intro a ha
    interval_cases a
    · simpa using hin 0
    · simpa using hin 1
    · simpa using hin 2
    · simpa using hin 3
    · simpa using ⟨h4lo, h4hi⟩

theorem covH_dirs (Q : QData) (j ms c : ℕ) (hc : c < Q.dirs.length) :
    (covH Q j ms).dirs.getD c [] = (List.finRange 10).map fun k => (k.val, (Q.dirs.getD c (fun _ => 0)) k) := by
  simp [covH, hc]

theorem covH_beta (Q : QData) (j ms c : ℕ) :
    (covH Q j ms).beta.getD c 0 = (Q.slices.getD j slice0).beta.getD c 0 := by
  simp [covH]

/-- **Soundness of the DR5COVER file check**: every real configuration (CovReal) with s_01 in slice j satisfies the
65 facets of Q_j and r ≤ ρ_j. -/
theorem coverOK_sound (Q : QData) (j : ℕ) (txt : String) (h : coverOK Q j txt = true) (v : ℕ → ℝ)
    (hr : CovReal (Q.slices.getD j slice0).t0 (Q.slices.getD j slice0).t1 Q.D v) :
    (∀ c < 65, rdot ((List.finRange 10).map fun k => (k.val, (Q.dirs.getD c (fun _ => 0)) k)) v
        ≤ (((Q.slices.getD j slice0).beta.getD c 0 : ℚ) : ℝ)) ∧
      v 10 ≤ (((Q.slices.getD j slice0).bhi 10 : ℚ) : ℝ) := by
  unfold coverOK at h
  split at h
  · simp at h
  · rename_i j' ms r hhd
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨_, hd65⟩, _⟩, hct⟩ := h
    split at hct
    · rename_i hchk
      have hr' : CovReal (covH Q j ms).t0 (covH Q j ms).t1 (covH Q j ms).D v := hr
      have hsum : v 11 + v 12 + v 13 + v 14 + v 15 = 1 := by
        have := hr.eqs 5
        simp [eqRow, rdot, List.range_succ] at this
        linarith
      obtain ⟨blo, bhi, hlam, hbox⟩ := lamBox_real v (fun a ha => hr.lam_lo a ha) (fun a ha => hr.lam_hi a ha)
        hr.sorted hsum
      have hfl : ∀ a < 5, 11 ≤ ⌊128 * v (11 + a)⌋₊ ∧ ⌊128 * v (11 + a)⌋₊ ≤ 32 := by
        intro a ha
        have h1 := hr.lam_lo a ha
        have h2 := hr.lam_hi a ha
        simp only [cLMIN, cLMAX] at h1 h2
        push_cast at h1 h2
        constructor
        · apply Nat.le_floor
          push_cast
          linarith
        · have : ⌊128 * v (11 + a)⌋₊ ≤ ⌊(32 : ℝ)⌋₊ := Nat.floor_le_floor (by linarith)
          simpa using this
      have m01 : ⌊128 * v 11⌋₊ ≤ ⌊128 * v 12⌋₊ := Nat.floor_le_floor (by linarith [hr.sorted 0 (by norm_num)])
      have m12 : ⌊128 * v 12⌋₊ ≤ ⌊128 * v 13⌋₊ := Nat.floor_le_floor (by linarith [hr.sorted 1 (by norm_num)])
      have m23 : ⌊128 * v 13⌋₊ ≤ ⌊128 * v 14⌋₊ := Nat.floor_le_floor (by linarith [hr.sorted 2 (by norm_num)])
      have hmem := mem_tuples _ _ _ _ (hfl 0 (by norm_num)).1 m01 m12 m23 (hfl 3 (by norm_num)).2
      have hg := checkTuples_sound (covH Q j ms) (r.length + 1) v hr' tuples r ["END"] hchk _ hmem blo bhi hlam hbox
      obtain ⟨hf, hrho⟩ := hg
      refine ⟨fun c hc => ?_, hrho⟩
      have := hf c hc
      rwa [covH_dirs Q j ms c (by omega), covH_beta] at this
    · simp at hct

end DRC

#print axioms DRC.coverOK_sound
