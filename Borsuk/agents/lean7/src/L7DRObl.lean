import L7DRMain
import L7Delta
import Mathlib.Data.Fin.Tuple.Sort

/-! # DRObl from the certificate facts (agent lean7)

DRObl (L7M5) follows from: the DR5Q data Q (slices, bounds, D ≤ 205/277), a passing DR5COVER file for every slice and
a passing DR5TREE file for every (slice, cell). The certificate facts are hypotheses here; L7DRFinal discharges them
with dr5's files (native_decide modules). -/

open scoped InnerProductSpace

namespace DRC

/-! ## 1. Checks on the DR5Q data -/

/-- The slices [t0_j, t1_j] (j < 15) are consecutive and cover [0, 231/256]. -/
def slicesOK (Q : QData) : Bool :=
  decide ((Q.slices.getD 0 slice0).t0 ≤ 0) && decide (231/256 ≤ (Q.slices.getD 14 slice0).t1) &&
  (List.range 14).all fun j => decide ((Q.slices.getD j slice0).t1 = (Q.slices.getD (j + 1) slice0).t0)

/-- BOUNDS of slice j contain s_01 ∈ [t0, t1], s_k ∈ [0, 23/25] (k ≥ 1), r ≥ 3/8. -/
def boundsOK (Q : QData) (j : ℕ) : Bool :=
  (List.finRange 11).all fun k =>
    if k.val = 0 then decide ((Q.slices.getD j slice0).blo k ≤ (Q.slices.getD j slice0).t0) &&
      decide ((Q.slices.getD j slice0).t1 ≤ (Q.slices.getD j slice0).bhi k)
    else if k.val < 10 then decide ((Q.slices.getD j slice0).blo k ≤ 0) &&
      decide ((23/25 : ℚ) ≤ (Q.slices.getD j slice0).bhi k)
    else decide ((Q.slices.getD j slice0).blo k ≤ 3/8)

theorem slice_find (Q : QData) (h : slicesOK Q = true) (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 231/256) :
    ∃ j < 15, (((Q.slices.getD j slice0).t0 : ℚ) : ℝ) ≤ x ∧ x ≤ (((Q.slices.getD j slice0).t1 : ℚ) : ℝ) := by
  classical
  simp only [slicesOK, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_range] at h
  obtain ⟨⟨h0, h14⟩, hc⟩ := h
  have hP0 : (((Q.slices.getD 0 slice0).t0 : ℚ) : ℝ) ≤ x := le_trans (by exact_mod_cast h0) hx0
  set j := Nat.findGreatest (fun j : ℕ => (((Q.slices.getD j slice0).t0 : ℚ) : ℝ) ≤ x) 14 with hj
  have hjP : (((Q.slices.getD j slice0).t0 : ℚ) : ℝ) ≤ x :=
    Nat.findGreatest_spec (P := fun j : ℕ => (((Q.slices.getD j slice0).t0 : ℚ) : ℝ) ≤ x) (Nat.zero_le _) hP0
  have hj14 : j ≤ 14 := Nat.findGreatest_le 14
  refine ⟨j, by omega, hjP, ?_⟩
  by_cases hlt : j < 14
  · have hn := Nat.findGreatest_is_greatest (P := fun j : ℕ => (((Q.slices.getD j slice0).t0 : ℚ) : ℝ) ≤ x)
      (Nat.lt_succ_self j) (by omega)
    simp only [not_le] at hn
    have he := hc j hlt
    rw [he]
    exact hn.le
  · have : j = 14 := by omega
    rw [this]
    have h14' : (((231/256 : ℚ)) : ℝ) ≤ (((Q.slices.getD 14 slice0).t1 : ℚ) : ℝ) := by exact_mod_cast h14
    push_cast at h14'
    linarith

theorem boundsOK_box (Q : QData) (j : ℕ) (h : boundsOK Q j = true) (y : Fin 11 → ℝ)
    (h0 : (((Q.slices.getD j slice0).t0 : ℚ) : ℝ) ≤ y 0) (h1 : y 0 ≤ (((Q.slices.getD j slice0).t1 : ℚ) : ℝ))
    (hs0 : ∀ k : Fin 11, k.val < 10 → 0 ≤ y k) (hs1 : ∀ k : Fin 11, k.val < 10 → y k ≤ 23/25)
    (hr0 : 3/8 ≤ y 10) (hr1 : y 10 ≤ (((Q.slices.getD j slice0).bhi 10 : ℚ) : ℝ)) :
    ∀ k, (((Q.slices.getD j slice0).blo k : ℚ) : ℝ) ≤ y k ∧ y k ≤ (((Q.slices.getD j slice0).bhi k : ℚ) : ℝ) := by
  intro k
  simp only [boundsOK, List.all_eq_true, List.mem_finRange, true_implies] at h
  have hk := h k
  by_cases hk0 : k.val = 0
  · have e : k = 0 := Fin.ext hk0
    subst e
    simp only [Fin.val_zero, if_true, Bool.and_eq_true, decide_eq_true_eq] at hk
    obtain ⟨a, b⟩ := hk
    exact ⟨le_trans (by exact_mod_cast a) h0, le_trans h1 (by exact_mod_cast b)⟩
  · by_cases hk10 : k.val < 10
    · simp only [hk0, if_false, hk10, if_true, Bool.and_eq_true, decide_eq_true_eq] at hk
      obtain ⟨a, b⟩ := hk
      refine ⟨le_trans (by exact_mod_cast a) (hs0 k hk10), le_trans (hs1 k hk10) ?_⟩
      have : ((23/25 : ℚ) : ℝ) ≤ (((Q.slices.getD j slice0).bhi k : ℚ) : ℝ) := by exact_mod_cast b
      push_cast at this
      exact this
    · have e : k = 10 := Fin.ext (by have := k.isLt; show k.val = 10; omega)
      subst e
      simp only [show ((10 : Fin 11).val = 0) = False by decide, show ((10 : Fin 11).val < 10) = False by decide,
        if_false, decide_eq_true_eq] at hk
      refine ⟨le_trans ?_ hr0, hr1⟩
      have : (((Q.slices.getD j slice0).blo 10 : ℚ) : ℝ) ≤ ((3/8 : ℚ) : ℝ) := by exact_mod_cast hk
      push_cast at this
      exact this

/-! ## 2. Rows of the tree files -/

theorem treeFileOK_slice (Q : QData) (j : ℕ) (i : Fin 5) (F : TreeFile) (h : treeFileOK Q j i F = true) :
    F.slice = j := by
  simp only [treeFileOK, Bool.and_eq_true, decide_eq_true_eq] at h
  exact h.1.1.1.1

theorem qrows_ok (Q : QData) (j : ℕ) (hlen : Q.dirs.length = 65) (hbl : (Q.slices.getD j slice0).beta.length = 65)
    (y : Fin 11 → ℝ) (v : ℕ → ℝ) (hyv : ∀ k : Fin 10, y k.castSucc = v k.val)
    (hfac : ∀ c < 65, rdot ((List.finRange 10).map fun k => (k.val, (Q.dirs.getD c (fun _ => 0)) k)) v
        ≤ (((Q.slices.getD j slice0).beta.getD c 0 : ℚ) : ℝ))
    (hsum : (Q.D : ℝ) ≤ ∑ k : Fin 10, v k.val) :
    ∀ row ∈ qRowsF Q j, ∑ k, ((row.1 k : ℚ) : ℝ) * y k ≤ row.2 := by
  intro row hrow
  simp only [qRowsF, List.mem_append, List.mem_singleton] at hrow
  rcases hrow with hz | hs
  · obtain ⟨i, hi, rfl⟩ := List.mem_iff_getElem.mp hz
    rw [List.getElem_zipWith]
    have hi' : i < 65 := by
      rw [List.length_zipWith, hlen, hbl] at hi; simpa using hi
    have hf := hfac i hi'
    rw [rdot_finRange10] at hf
    rw [sum11_split]
    simp only [Fin.val_castSucc, Fin.is_lt, dite_true, Fin.val_last, lt_irrefl, dite_false, Rat.cast_zero, zero_mul,
      add_zero, hyv]
    have e1 : Q.dirs.getD i (fun _ => 0) = Q.dirs[i]'(by omega) := by
      rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem (by omega)]; rfl
    have e2 : (Q.slices.getD j slice0).beta.getD i 0 = (Q.slices.getD j slice0).beta[i]'(by omega) := by
      rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem (by omega)]; rfl
    rw [e1, e2] at hf
    exact hf
  · subst hs
    rw [sum11_split]
    simp only [Fin.val_castSucc, Fin.is_lt, if_true, Fin.val_last, lt_irrefl, if_false, Rat.cast_zero, zero_mul,
      add_zero, hyv]
    push_cast
    simp only [neg_mul, one_mul, Finset.sum_neg_distrib]
    linarith

/-! ## 3. Cells and the split -/

variable {p : Fin 5 → Settle4.E} {w : Fin 5 → ℝ} {c : Settle4.E} {r : ℝ}

theorem cells_lt (h : Conf p w c r) (hai : AffineIndependent ℝ p) (Q : QData) (j : ℕ)
    (hrowsQ : ∀ row ∈ qRowsF Q j, ∑ k, ((row.1 k : ℚ) : ℝ) * yOf p r k ≤ row.2)
    (hbox : ∀ k, (((Q.slices.getD j slice0).blo k : ℚ) : ℝ) ≤ yOf p r k ∧
      yOf p r k ≤ (((Q.slices.getD j slice0).bhi k : ℚ) : ℝ))
    (htree : ∀ i : Fin 5, ∃ F, treeFileOK Q j i F = true) (i : Fin 5) :
    Metric.diam (P7Red.DRT.powerCellW (WR (Q.slices.getD j slice0).rule (yOf p r)) p i) < 1 := by
  obtain ⟨F, hF⟩ := htree i
  have hsl := treeFileOK_slice Q j i F hF
  have hrows : ∀ row ∈ F.rowsF Q, ∑ k, ((row.1 k : ℚ) : ℝ) * yOf p r k ≤ row.2 := by
    intro row hrow
    simp only [TreeFile.rowsF, List.mem_append, List.mem_map] at hrow
    rcases hrow with hq | ⟨v', _, rfl⟩
    · rw [hsl] at hq; exact hrowsQ row hq
    · exact h.psdRow v'
  have hpsd : ∀ v, 0 ≤ P7Red.qf (Egram i (sOf (yOf p r))) v v := fun v => by
    rw [gram_cell]; exact P7Red.DRT.Gm_psd _ v
  have hdir := treeFile_dirGood Q j i F hF (yOf p r) hrows hbox hpsd
  rw [gram_cell] at hdir
  have hcell := P7Red.DRT.wcell0_diam_lt _ _ (linIndep_cell hai i) hdir
  have hsub := P7Red.DRT.wcell_sub_perm (WR (Q.slices.getD j slice0).rule (yOf p r)) p (cellPerm i) i
    (cellPerm_zero i)
  exact lt_of_le_of_lt (Metric.diam_mono hsub (P7Red.DRT.wcell_isCompact _ _ 0).isBounded) hcell

theorem splits_of_cells (K : Set Settle4.E) (hK : IsCompact K) (hd : Metric.diam K = 1) (q : Fin 5 → Settle4.E)
    (hqK : ∀ a, q a ∈ K) (W : Fin 5 → ℝ) (hcell : ∀ i, Metric.diam (P7Red.DRT.powerCellW W q i) < 1) :
    Settle4.Splits K := by
  have hpd : ∀ x ∈ K, ∀ j, dist x (q j) ≤ 1 := fun x hx j =>
    (Metric.dist_le_diam_of_mem hK.isBounded hx (hqK j)).trans hd.le
  refine ⟨fun i => {x | ∀ j, dist x (q i) ^ 2 - W i ≤ dist x (q j) ^ 2 - W j}, fun x _ => ?_, fun i => ?_⟩
  · obtain ⟨i, hi⟩ := Finite.exists_min (fun i => dist x (q i) ^ 2 - W i)
    exact Set.mem_iUnion.mpr ⟨i, hi⟩
  · refine lt_of_le_of_lt (Metric.diam_mono ?_ (P7Red.DRT.wcell_isCompact W q i).isBounded) (hcell i)
    rintro x ⟨hxA, hxK⟩ j
    exact ⟨hxA j, hpd x hxK j⟩

/-! ## 4. DRObl -/

/-- **DRObl from the certificate facts.** -/
theorem drObl_of (Q : QData) (hD : (Q.D : ℝ) ≤ 205/277) (hdl : Q.dirs.length = 65) (hsl : slicesOK Q = true)
    (hb : ∀ j < 15, boundsOK Q j = true) (hbl : ∀ j < 15, (Q.slices.getD j slice0).beta.length = 65)
    (hcov : ∀ j < 15, ∃ txt, coverOK Q j txt = true)
    (htree : ∀ j < 15, ∀ i : Fin 5, ∃ F, treeFileOK Q j i F = true) : Settle4.DRObl := by
  intro K hK hd c R hmin h38 h3795 p w hai hpK hpR hw hw1 hpc heta hT
  set σ := Tuple.sort w with hσ
  set p' : Fin 5 → Settle4.E := fun a => p (σ a) with hp'
  set w' : Fin 5 → ℝ := fun a => w (σ a) with hw'
  have hpd : ∀ a b, dist (p a) (p b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hpK a) (hpK b)).trans hd.le
  have hconf : Conf p' w' c (R ^ 2) := by
    refine ⟨fun a => by simp [hp', hpR], fun a b => hpd _ _, fun a => hw _, ?_, ?_, ?_, h38, h3795, ?_,
      Tuple.monotone_sort w⟩
    · rw [← hw1]; exact Equiv.sum_comp σ w
    · rw [← hpc]; exact Equiv.sum_comp σ (fun a => w a • p a)
    · intro m μ hμ0 hμm hμ1
      have := heta (σ m) (fun b => μ (σ.symm b)) (fun b => hμ0 _) (by simp [hμm])
        (by rw [Equiv.sum_comp σ.symm μ]; exact hμ1)
      have e : ∑ b, μ (σ.symm b) • p b = ∑ b, μ b • p' b := by
        rw [← Equiv.sum_comp σ (fun b => μ (σ.symm b) • p b)]
        simp [hp']
      rw [e] at this
      exact this
    · have e1 : Settle4.totDef5 p' = ∑ k, P7Red.L5.sv (fun a => p (σ a)) k := rfl
      have e2 : Settle4.totDef5 p = ∑ k, P7Red.L5.sv p k := rfl
      rw [e1, P7Red.L7D.sv_sum_perm5, ← e2]
      exact hT
  -- the slice of s_01
  have hx0 : 0 ≤ sv5 p' 0 := by unfold sv5; linarith [hconf.sq_le (pA 0) (pB 0)]
  have hx1 : sv5 p' 0 ≤ 231/256 := by
    have hmin : ∀ a, w' 0 ≤ w' a := fun a => hconf.hsort (Fin.zero_le a)
    have h5 : w' 0 ≤ 1/5 := by
      have := hconf.hw1
      rw [Fin.sum_univ_five] at this
      linarith [hmin 1, hmin 2, hmin 3, hmin 4]
    have hw0 := hconf.hw 0
    have he := hconf.eta_pair 0 1 (by decide)
    have hpa : pA 0 = 0 := rfl
    have hpb : pB 0 = 1 := rfl
    unfold sv5
    rw [hpa, hpb]
    nlinarith
  obtain ⟨j, hj, ht0, ht1⟩ := slice_find Q hsl (sv5 p' 0) hx0 hx1
  -- cover
  obtain ⟨txt, htxt⟩ := hcov j hj
  have hcr := hconf.covReal (Q.slices.getD j slice0).t0 (Q.slices.getD j slice0).t1 Q.D ht0 ht1 hD
  obtain ⟨hfac, hrho⟩ := coverOK_sound Q j txt htxt _ hcr
  rw [cvv_r] at hrho
  have hyv : ∀ k : Fin 10, yOf p' (R ^ 2) k.castSucc = cvv p' w' (R ^ 2) k.val := fun k => by
    rw [yOf_cast, cvv_pair hconf]
  have hsum : (Q.D : ℝ) ≤ ∑ k : Fin 10, cvv p' w' (R ^ 2) k.val := by
    simp only [cvv_pair hconf]
    rw [← totDef5_eq]
    linarith [hconf.hT]
  have hrowsQ := qrows_ok Q j hdl (hbl j hj) (yOf p' (R ^ 2)) (cvv p' w' (R ^ 2)) hyv hfac hsum
  have hy0 : yOf p' (R ^ 2) 0 = sv5 p' 0 := by simp [yOf]
  have hy10 : yOf p' (R ^ 2) 10 = R ^ 2 := by simp [yOf]
  have hbox := boundsOK_box Q j (hb j hj) (yOf p' (R ^ 2)) (by rw [hy0]; exact ht0) (by rw [hy0]; exact ht1)
    (fun k hk => by
      simp only [yOf, hk, dite_true]
      unfold sv5
      linarith [hconf.sq_le (pA ⟨k.val, hk⟩) (pB ⟨k.val, hk⟩)])
    (fun k hk => by
      simp only [yOf, hk, dite_true]
      unfold sv5
      have := hconf.s_le _ _ (pA_ne_pB ⟨k.val, hk⟩)
      linarith)
    (by rw [hy10]; exact h38) (by rw [hy10]; exact hrho)
  have hai' : AffineIndependent ℝ p' := hai.comp_embedding σ.toEmbedding
  have hcells := fun i => cells_lt hconf hai' Q j hrowsQ hbox (htree j hj) i
  exact splits_of_cells K hK hd p' (fun a => hpK _) _ hcells

end DRC
