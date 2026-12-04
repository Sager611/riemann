import LNBasic

/-! # Borsuk's conjecture in ℝⁿ: the rows by contact number and the bridges (agent lean58)

* ContactRep K c R m: c is a positive combination of m affinely independent contacts of K on S(c, R).
* RowOn n m S: compact K of diameter 1 with smallest enclosing ball B(c, R), R² ∈ S and minimal contact number m
  splits into n + 1 parts of diameter < 1 (the open obligations); RuleOn n m S: the same without minimality
  (what a certified rule proves).
* borsukN_iff_rows_of_low: given a low regime LowRegime n r₀ with r₀ > 1/4, Borsuk(n) ⟺ the rows m = 3..n+1 on
  [r₀, (m-1)/(2m)]; borsukN_iff_rowsB_of_low: with Theorem B (RegSplit n) the top row loses the Jung point.
* Bridges: finite uniform margin ⇒ row (rowOn_of_fin, sufficient direction only); a finite set splits ⟺ its graph of
  pairs at distance ≥ 1 is (n+1)-colourable (splits_finset_iff; = the diameter graph when diam F = 1); disproof forms
  (not_borsukN_of_finset, not_borsukN_of_no_partition).
* Plug-in rules: contact cells for m = n + 1 (rule_of_contactCell), deep cap + n contact cylinders for m = n
  (rule_of_capCyl), the n-dimensional forms of the n = 4 rules P7Cell and T4Cell. -/

open scoped InnerProductSpace

namespace Borsuk58

variable {n : ℕ}

/-! ## 1. Contact representations and rows -/

/-- K admits an m-contact representation of the centre c of the ball B(c, R): m affinely independent points of K
on the sphere S(c, R) with positive barycentric weights for c. -/
def ContactRep (K : Set (E n)) (c : E n) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E n) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧
    (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c

theorem ContactRep.mono {S T : Set (E n)} (hST : S ⊆ T) {c : E n} {R : ℝ} {m : ℕ} (h : ContactRep S c R m) :
    ContactRep T c R m := by
  obtain ⟨p, w, h1, h2, h3, h4, h5, h6⟩ := h
  exact ⟨p, w, h1, fun a => hST (h2 a), h3, h4, h5, h6⟩

theorem ContactRep.pos {K : Set (E n)} {c : E n} {R : ℝ} {m : ℕ} (h : ContactRep K c R m) : 0 < m := by
  obtain ⟨p, w, -, -, -, -, hw1, -⟩ := h
  rcases Nat.eq_zero_or_pos m with h0 | h0
  · subst h0; simp at hw1
  · exact h0

/-- Top of row m: (m - 1)/(2m), the largest R² with an m-contact representation (Jung bound). -/
noncomputable def rowTop (m : ℕ) : ℝ := ((m : ℝ) - 1) / (2 * m)

theorem rowTop_succ (n : ℕ) : rowTop (n + 1) = (n : ℝ) / (2 * (n + 1)) := by
  unfold rowTop; push_cast; ring

/-- Jung bound for a representation: R² ≤ (m-1)/(2m). -/
theorem rep_bound (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (c : E n) (R : ℝ) (m : ℕ)
    (h : ContactRep K c R m) : 0 < m ∧ R ^ 2 ≤ rowTop m := by
  have hpos := h.pos
  obtain ⟨p, w, -, hpK, hpR, hw, hw1, hpc⟩ := h
  have hpd : ∀ a b, dist (p a) (p b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hpK a) (hpK b)).trans hd
  refine ⟨hpos, ?_⟩
  have hj := jung_bound p w c R (fun a => (hw a).le) hw1 hpc hpR hpd
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := w)
  rw [hw1, Finset.card_univ, Fintype.card_fin, one_pow] at hcs
  have hm : (0 : ℝ) < m := by exact_mod_cast hpos
  unfold rowTop
  rw [le_div_iff₀ (by positivity)]
  nlinarith

/-- **Rule** (what a certified partition rule proves): every compact K of diameter 1 whose smallest enclosing ball
B(c, R) has R² ∈ S and an m-contact representation splits. -/
def RuleOn (n m : ℕ) (S : Set ℝ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → ∀ c R,
  IsMinBall K c R → R ^ 2 ∈ S → ContactRep K c R m → Splits n K

/-- **Row m on the band S** (an open obligation): as RuleOn, for K whose minimal contact number is m. -/
def RowOn (n m : ℕ) (S : Set ℝ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → ∀ c R,
  IsMinBall K c R → R ^ 2 ∈ S → ContactRep K c R m → (∀ m', m' < m → ¬ ContactRep K c R m') → Splits n K

theorem RowOn.of_rule {m : ℕ} {S : Set ℝ} (h : RuleOn n m S) : RowOn n m S :=
  fun K hK hd c R hmin hS hrep _ => h K hK hd c R hmin hS hrep

theorem RowOn.mono {m : ℕ} {S T : Set ℝ} (hST : S ⊆ T) (h : RowOn n m T) : RowOn n m S :=
  fun K hK hd c R hmin hS hrep hmn => h K hK hd c R hmin (hST hS) hrep hmn

theorem RowOn.union {m : ℕ} {S T : Set ℝ} (h1 : RowOn n m S) (h2 : RowOn n m T) : RowOn n m (S ∪ T) := by
  intro K hK hd c R hmin hST hrep hmn
  rcases hST with h | h
  · exact h1 K hK hd c R hmin h hrep hmn
  · exact h2 K hK hd c R hmin h hrep hmn

theorem RuleOn.mono {m : ℕ} {S T : Set ℝ} (hST : S ⊆ T) (h : RuleOn n m T) : RuleOn n m S :=
  fun K hK hd c R hmin hS hrep => h K hK hd c R hmin (hST hS) hrep

theorem RuleOn.union {m : ℕ} {S T : Set ℝ} (h1 : RuleOn n m S) (h2 : RuleOn n m T) : RuleOn n m (S ∪ T) := by
  intro K hK hd c R hmin hST hrep
  rcases hST with h | h
  · exact h1 K hK hd c R hmin h hrep
  · exact h2 K hK hd c R hmin h hrep

/-- **Low regime**: every set in a ball of radius² < r₀ splits. -/
def LowRegime (n : ℕ) (r₀ : ℝ) : Prop :=
  ∀ (K : Set (E n)) (c : E n) (ρ : ℝ), K ⊆ Metric.closedBall c ρ → ρ ^ 2 < r₀ → Splits n K

/-- **Theorem B** (as a statement): compact sets of diameter 1 containing a unit regular simplex split. -/
def RegSplit (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 →
  (∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K

/-- **The rows of dimension n above r₀**: m = 3..n+1, each on [r₀, (m-1)/(2m)]. -/
def Rows (n : ℕ) (r₀ : ℝ) : Prop := ∀ m, 3 ≤ m → m ≤ n + 1 → RowOn n m (Set.Icc r₀ (rowTop m))

/-- **The rows with Theorem B**: the top row m = n + 1 on [r₀, n/(2(n+1))) (Jung point removed). -/
def RowsB (n : ℕ) (r₀ : ℝ) : Prop :=
  (∀ m, 3 ≤ m → m ≤ n → RowOn n m (Set.Icc r₀ (rowTop m))) ∧ RowOn n (n + 1) (Set.Ico r₀ (rowTop (n + 1)))

/-! ## 2. The decomposition -/

/-- The minimal contact number of a compact K (diam ≤ 1, nonempty) lies in [1, n + 1]. -/
theorem exists_minRep (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (hne : K.Nonempty)
    (c : E n) (R : ℝ) (hmin : IsMinBall K c R) :
    ∃ k, k ≤ n + 1 ∧ ContactRep K c R k ∧ ∀ k', k' < k → ¬ ContactRep K c R k' := by
  classical
  obtain ⟨m, -, hmn, -, p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := contact_normal_form K hK hd hne c R hmin
  have hex : ∃ k, ContactRep K c R k := ⟨m, p, w, hai, hpK, hpR, hw, hw1, hpc⟩
  refine ⟨Nat.find hex, (Nat.find_min' hex ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩).trans hmn, Nat.find_spec hex,
    fun k' hk' => Nat.find_min hex hk'⟩

theorem three_le_of_quarter {m : ℕ} (hm : 0 < m) {r₀ R : ℝ} (h14 : 1/4 < r₀) (hR : r₀ ≤ R ^ 2)
    (hb : R ^ 2 ≤ rowTop m) : 3 ≤ m := by
  by_contra hlt
  have h2 : m ≤ 2 := by omega
  have hq : rowTop m ≤ 1/4 := by
    interval_cases m <;> norm_num [rowTop]
  linarith

/-- **Decomposition.** Given a low regime below r₀ > 1/4, the rows m = 3..n+1 on [r₀, (m-1)/(2m)] give Borsuk(n). -/
theorem unit_of_rows (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) (hrows : Rows n r₀) :
    ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → Splits n K := by
  intro K hK hd
  have hne : K.Nonempty := by
    rcases K.eq_empty_or_nonempty with h | h
    · rw [h, Metric.diam_empty] at hd; exact absurd hd zero_ne_one
    · exact h
  obtain ⟨c, R, hmin⟩ := exists_minBall K hK hne
  by_cases hlowR : R ^ 2 < r₀
  · exact hlow K c R hmin.1 hlowR
  rw [not_lt] at hlowR
  obtain ⟨k, hkn, hk, hkmin⟩ := exists_minRep K hK hd.le hne c R hmin
  obtain ⟨hk0, hkb⟩ := rep_bound K hK hd.le c R k hk
  exact hrows k (three_le_of_quarter hk0 h14 hlowR hkb) hkn K hK hd c R hmin ⟨hlowR, hkb⟩ hk hkmin

/-- **Borsuk(n) ⟺ rows**, given a low regime below r₀ > 1/4. -/
theorem borsukN_iff_rows_of_low (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) :
    BorsukN n ↔ Rows n r₀ := by
  constructor
  · intro h m _ _ K hK hd _ _ _ _ _ _
    exact unit_of_borsukN h K hK hd
  · intro h
    exact borsukN_iff_unit.mpr (unit_of_rows r₀ h14 hlow h)

/-- **Decomposition with Theorem B.** -/
theorem unit_of_rowsB (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) (hB : RegSplit n)
    (hrows : RowsB n r₀) : ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → Splits n K := by
  intro K hK hd
  have hne : K.Nonempty := by
    rcases K.eq_empty_or_nonempty with h | h
    · rw [h, Metric.diam_empty] at hd; exact absurd hd zero_ne_one
    · exact h
  obtain ⟨c, R, hmin⟩ := exists_minBall K hK hne
  by_cases hlowR : R ^ 2 < r₀
  · exact hlow K c R hmin.1 hlowR
  rw [not_lt] at hlowR
  by_cases hJ : (n : ℝ) / (2 * (n + 1)) ≤ R ^ 2
  · obtain ⟨v, hvK, -, hv⟩ := jung_eq K hK hd.le hne c R hmin hJ
    exact hB K hK hd ⟨v, hvK, hv⟩
  rw [not_le, ← rowTop_succ] at hJ
  obtain ⟨k, hkn, hk, hkmin⟩ := exists_minRep K hK hd.le hne c R hmin
  obtain ⟨hk0, hkb⟩ := rep_bound K hK hd.le c R k hk
  have hk3 := three_le_of_quarter hk0 h14 hlowR hkb
  rcases Nat.lt_or_ge k (n + 1) with hlt | hge
  · exact hrows.1 k hk3 (by omega) K hK hd c R hmin ⟨hlowR, hkb⟩ hk hkmin
  · have hkeq : k = n + 1 := le_antisymm hkn hge
    subst hkeq
    exact hrows.2 K hK hd c R hmin ⟨hlowR, hJ⟩ hk hkmin

/-- **Borsuk(n) ⟺ rows, top row without the Jung point**, given a low regime and Theorem B. -/
theorem borsukN_iff_rowsB_of_low (r₀ : ℝ) (h14 : 1/4 < r₀) (hlow : LowRegime n r₀) (hB : RegSplit n) :
    BorsukN n ↔ RowsB n r₀ := by
  constructor
  · intro h
    exact ⟨fun m _ _ K hK hd _ _ _ _ _ _ => unit_of_borsukN h K hK hd,
      fun K hK hd _ _ _ _ _ _ => unit_of_borsukN h K hK hd⟩
  · intro h
    exact borsukN_iff_unit.mpr (unit_of_rowsB r₀ h14 hlow hB h)

/-! ## 3. Finite uniform-margin bridge (generalises agents/crux3/lean/FiniteMargin.lean) -/

/-- An (n+1)-colouring of the finite set F with margin η. -/
def MarginCol (n : ℕ) (F : Finset (E n)) (η : ℝ) : Prop :=
  ∃ col : E n → Fin (n + 1), ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y ≤ 1 - η

/-- **Finite row with uniform margin η.** -/
def RowFinOn (n m : ℕ) (S : Set ℝ) (η : ℝ) : Prop := ∀ (F : Finset (E n)) (c : E n) (R : ℝ),
  Metric.diam (↑F : Set (E n)) ≤ 1 → IsMinBall (↑F : Set (E n)) c R → R ^ 2 ∈ S →
  ContactRep (↑F : Set (E n)) c R m → (∀ m', m' < m → ¬ ContactRep (↑F : Set (E n)) c R m') → MarginCol n F η

/-- Contacts on S(c, R) with c in their convex hull pin the smallest ball. -/
theorem isMinBall_of_contactRep {F : Set (E n)} {c : E n} {R : ℝ} {m : ℕ}
    (hF : F ⊆ Metric.closedBall c R) (h : ContactRep F c R m) : IsMinBall F c R := by
  have hm := h.pos
  refine ⟨hF, ?_⟩
  intro c' R' hF'
  obtain ⟨p, w, -, hpF, hpR, hw, hw1, hpc⟩ := h
  have hpn : ∀ a, ‖p a - c‖ = R := fun a => by rw [← dist_eq_norm]; exact hpR a
  have hle : ∀ a, ‖p a - c'‖ ^ 2 ≤ R' ^ 2 := by
    intro a
    have h1 : dist (p a) c' ≤ R' := Metric.mem_closedBall.1 (hF' (hpF a))
    rw [← dist_eq_norm]
    exact pow_le_pow_left₀ dist_nonneg h1 2
  have hsum0 : ∑ a, w a • (p a - c) = 0 := by
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hpc, sub_self]
  have hinner : ∑ a, w a * inner ℝ (p a - c) (c - c') = 0 := by
    have := congrArg (fun v => inner ℝ v (c - c')) hsum0
    simpa [sum_inner, real_inner_smul_left] using this
  have hexp : ∀ a, ‖p a - c'‖ ^ 2 = ‖p a - c‖ ^ 2 + 2 * inner ℝ (p a - c) (c - c') + ‖c - c'‖ ^ 2 := by
    intro a
    rw [← norm_add_sq_real]
    congr 2
    abel
  have key : ∑ a, w a * ‖p a - c'‖ ^ 2 = R ^ 2 + ‖c - c'‖ ^ 2 := by
    calc ∑ a, w a * ‖p a - c'‖ ^ 2
        = ∑ a, (w a * R ^ 2 + 2 * (w a * inner ℝ (p a - c) (c - c')) + w a * ‖c - c'‖ ^ 2) := by
          refine Finset.sum_congr rfl (fun a _ => ?_)
          rw [hexp a, hpn a]; ring
      _ = (∑ a, w a) * R ^ 2 + 2 * (∑ a, w a * inner ℝ (p a - c) (c - c')) + (∑ a, w a) * ‖c - c'‖ ^ 2 := by
          rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_mul, Finset.sum_mul]
      _ = R ^ 2 + ‖c - c'‖ ^ 2 := by rw [hw1, hinner]; ring
  have hbound : ∑ a, w a * ‖p a - c'‖ ^ 2 ≤ R' ^ 2 := by
    calc ∑ a, w a * ‖p a - c'‖ ^ 2 ≤ ∑ a, w a * R' ^ 2 :=
          Finset.sum_le_sum (fun a _ => mul_le_mul_of_nonneg_left (hle a) (hw a).le)
      _ = R' ^ 2 := by rw [← Finset.sum_mul, hw1, one_mul]
  have a0 : Fin m := ⟨0, hm⟩
  have hR : 0 ≤ R := by rw [← hpR a0]; exact dist_nonneg
  have hR' : 0 ≤ R' := le_trans dist_nonneg (Metric.mem_closedBall.1 (hF' (hpF a0)))
  have hsq : R ^ 2 ≤ R' ^ 2 := by nlinarith [norm_nonneg (c - c')]
  nlinarith

/-- **Bridge.** A compact set whose finite subsets all have η-margin (n+1)-colourings splits. -/
theorem splits_of_finite_margin (K : Set (E n)) (hK : IsCompact K) (η : ℝ) (hη : 0 < η)
    (h : ∀ F : Finset (E n), (↑F : Set (E n)) ⊆ K → MarginCol n F η) : Splits n K := by
  classical
  set ε : ℝ := min η 1 / 3 with hεdef
  have hmin0 : 0 < min η 1 := lt_min hη one_pos
  have hε0 : 0 < ε := by rw [hεdef]; positivity
  have hεη : 3 * ε ≤ η := by rw [hεdef]; have := min_le_left η 1; linarith
  obtain ⟨t, htK, htfin, hcov⟩ := finite_cover_balls_of_compact hK hε0
  obtain ⟨col, hcol⟩ := h htfin.toFinset (by simpa using htK)
  refine ⟨fun i => {y | ∃ x ∈ t, col x = i ∧ dist y x < ε}, ?_, ?_⟩
  · intro y hy
    have hy' := hcov hy
    simp only [Set.mem_iUnion, Metric.mem_ball] at hy'
    obtain ⟨x, hxt, hyx⟩ := hy'
    exact Set.mem_iUnion.2 ⟨col x, x, hxt, rfl, hyx⟩
  · intro i
    have hC : 0 ≤ 1 - ε := by have := min_le_right η 1; linarith
    refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le hC ?_) (by linarith)
    rintro y ⟨⟨x, hxt, hxi, hyx⟩, -⟩ y' ⟨⟨x', hx't, hx'i, hy'x'⟩, -⟩
    have hxx' : dist x x' ≤ 1 - η :=
      hcol x (by simpa using hxt) x' (by simpa using hx't) (hxi.trans hx'i.symm)
    have h4 := dist_triangle4 y x x' y'
    rw [dist_comm x' y'] at h4
    linarith

/-- **Each row follows from its finite statement with a uniform margin** (compactness principle, sufficient
direction). -/
theorem rowOn_of_fin (m : ℕ) (S : Set ℝ) (η : ℝ) (hη : 0 < η) (h : RowFinOn n m S η) : RowOn n m S := by
  classical
  intro K hK hd c R hmin hS hrep hmn
  have hrep' := hrep
  obtain ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := hrep'
  refine splits_of_finite_margin K hK η hη (fun F hF => ?_)
  let G : Finset (E n) := F ∪ Finset.univ.image p
  have hGK : (↑G : Set (E n)) ⊆ K := by
    intro x hx
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
    · exact hF hx
    · obtain ⟨a, -, rfl⟩ := Finset.mem_image.1 hx; exact hpK a
  have hrepG : ContactRep (↑G : Set (E n)) c R m :=
    ⟨p, w, hai, fun a => by simp [G], hpR, hw, hw1, hpc⟩
  obtain ⟨col, hcol⟩ := h G c R (le_trans (Metric.diam_mono hGK hK.isBounded) hd.le)
    (isMinBall_of_contactRep (hGK.trans hmin.1) hrepG) hS hrepG
    (fun m' hm' hr => hmn m' hm' (hr.mono hGK))
  exact ⟨col, fun x hx y hy => hcol x (by simp [G, hx]) y (by simp [G, hy])⟩

/-- The same for rules. -/
def RuleFinOn (n m : ℕ) (S : Set ℝ) (η : ℝ) : Prop := ∀ (F : Finset (E n)) (c : E n) (R : ℝ),
  Metric.diam (↑F : Set (E n)) ≤ 1 → IsMinBall (↑F : Set (E n)) c R → R ^ 2 ∈ S →
  ContactRep (↑F : Set (E n)) c R m → MarginCol n F η

theorem ruleOn_of_fin (m : ℕ) (S : Set ℝ) (η : ℝ) (hη : 0 < η) (h : RuleFinOn n m S η) : RuleOn n m S := by
  classical
  intro K hK hd c R hmin hS hrep
  obtain ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := hrep
  refine splits_of_finite_margin K hK η hη (fun F hF => ?_)
  let G : Finset (E n) := F ∪ Finset.univ.image p
  have hGK : (↑G : Set (E n)) ⊆ K := by
    intro x hx
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
    · exact hF hx
    · obtain ⟨a, -, rfl⟩ := Finset.mem_image.1 hx; exact hpK a
  have hrepG : ContactRep (↑G : Set (E n)) c R m :=
    ⟨p, w, hai, fun a => by simp [G], hpR, hw, hw1, hpc⟩
  obtain ⟨col, hcol⟩ := h G c R (le_trans (Metric.diam_mono hGK hK.isBounded) hd.le)
    (isMinBall_of_contactRep (hGK.trans hmin.1) hrepG) hS hrepG
  exact ⟨col, fun x hx y hy => hcol x (by simp [G, hx]) y (by simp [G, hy])⟩

/-! ## 4. Finite sets: splitting ⟺ colouring the unit-distance graph; disproof form -/

/-- **A finite set splits iff it has an (n+1)-colouring whose monochromatic pairs are at distance < 1**, i.e. iff the
graph of pairs at distance ≥ 1 is (n+1)-colourable (for diam F = 1 this is the diameter graph). -/
theorem splits_finset_iff (F : Finset (E n)) :
    Splits n ↑F ↔ ∃ col : E n → Fin (n + 1), ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y < 1 := by
  classical
  constructor
  · rintro ⟨A, hA, hAd⟩
    have hex : ∀ x : E n, ∃ i : Fin (n + 1), x ∈ (↑F : Set (E n)) → x ∈ A i := by
      intro x
      by_cases hx : x ∈ (↑F : Set (E n))
      · obtain ⟨i, hi⟩ := Set.mem_iUnion.mp (hA hx)
        exact ⟨i, fun _ => hi⟩
      · exact ⟨0, fun h => absurd h hx⟩
    choose col hcol using hex
    refine ⟨col, fun x hx y hy hxy => ?_⟩
    have hb : Bornology.IsBounded (A (col x) ∩ ↑F) := F.finite_toSet.isBounded.subset Set.inter_subset_right
    have h1 : x ∈ A (col x) ∩ ↑F := ⟨hcol x (Finset.mem_coe.2 hx), Finset.mem_coe.2 hx⟩
    have h2 : y ∈ A (col x) ∩ ↑F := ⟨hxy ▸ hcol y (Finset.mem_coe.2 hy), Finset.mem_coe.2 hy⟩
    exact lt_of_le_of_lt (Metric.dist_le_diam_of_mem hb h1 h2) (hAd _)
  · rintro ⟨col, hcol⟩
    refine ⟨fun i => {x | col x = i}, fun x _ => Set.mem_iUnion.mpr ⟨col x, rfl⟩, fun i => ?_⟩
    let G : Finset (E n) := F.filter (fun x => col x = i)
    rcases (G ×ˢ G).eq_empty_or_nonempty with hG | hG
    · have : ({x | col x = i} ∩ (↑F : Set (E n))) = ∅ := by
        ext x
        simp only [Set.mem_inter_iff, Set.mem_setOf_eq, Finset.mem_coe, Set.mem_empty_iff_false, iff_false,
          not_and]
        intro hx hxF
        have : (x, x) ∈ G ×ˢ G := Finset.mem_product.2 ⟨Finset.mem_filter.2 ⟨hxF, hx⟩,
          Finset.mem_filter.2 ⟨hxF, hx⟩⟩
        rw [hG] at this
        exact absurd this (Finset.notMem_empty _)
      rw [this, Metric.diam_empty]; exact one_pos
    · obtain ⟨q, hq, hqmax⟩ := Finset.exists_max_image (G ×ˢ G) (fun q => dist q.1 q.2) hG
      obtain ⟨hq1, hq2⟩ := Finset.mem_product.1 hq
      have hq1' := Finset.mem_filter.1 hq1
      have hq2' := Finset.mem_filter.1 hq2
      have hlt : dist q.1 q.2 < 1 := hcol _ hq1'.1 _ hq2'.1 (hq1'.2.trans hq2'.2.symm)
      refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le dist_nonneg ?_) hlt
      rintro x ⟨hx, hxF⟩ y ⟨hy, hyF⟩
      exact hqmax (x, y) (Finset.mem_product.2 ⟨Finset.mem_filter.2 ⟨hxF, hx⟩, Finset.mem_filter.2 ⟨hyF, hy⟩⟩)

/-- **Disproof form.** A finite set of diameter 1 all of whose (n+1)-colourings have a monochromatic pair at distance
≥ 1 refutes Borsuk(n). -/
theorem not_borsukN_of_finset (F : Finset (E n)) (hd : Metric.diam (↑F : Set (E n)) = 1)
    (h : ∀ col : E n → Fin (n + 1), ∃ x ∈ F, ∃ y ∈ F, col x = col y ∧ 1 ≤ dist x y) : ¬ BorsukN n := by
  intro hB
  obtain ⟨col, hcol⟩ := (splits_finset_iff F).1 (unit_of_borsukN hB _ F.finite_toSet.isCompact hd)
  obtain ⟨x, hx, y, hy, hxy, h1⟩ := h col
  exact absurd (hcol x hx y hy hxy) (not_lt.mpr h1)

/-- **Disproof form for the generated certificates** (Borsuk/code/lean_cert.py --mathlib, K = n + 1 parts). -/
theorem not_borsukN_of_no_partition (S : Set (E n)) (hb : Bornology.IsBounded S) (hpos : 0 < Metric.diam S)
    (h : ¬ ∃ A : Fin (n + 1) → Set (E n), (S ⊆ ⋃ k, A k) ∧ ∀ k, Metric.diam (A k ∩ S) < Metric.diam S) :
    ¬ BorsukN n :=
  fun hB => h (hB S hb hpos)

/-! ## 5. Plug-in rules: contact cells (m = n + 1) and deep cap + contact cylinders (m = n) -/

/-- Nearest-contact cell of p i inside the ball B(o, √r) and the unit balls around all contacts. -/
def contactCell (p : Fin (n + 1) → E n) (o : E n) (r : ℝ) (i : Fin (n + 1)) : Set (E n) :=
  {x | dist x o ^ 2 ≤ r ∧ ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}

/-- **Contact cells of dimension n at threshold r₀** (the n-dimensional P7Cell): for n + 1 affinely independent
points at pairwise distance ≤ 1 on a sphere S(o, √r), r ≥ r₀, whose centre o has positive barycentric weights, every
contact cell has diameter < 1. Interface only, no instance is claimed. Affine independence excludes repeated contacts
(reviewer R1); near-degenerate configurations (contacts clustering on ≤ n points, e.g. a unit triangle with one vertex
split into a tiny simplex, r = 1/3) still refute it for r₀ ≤ 1/3 (reviewer R1b), and such clusters reach r up to
(n-1)/(2n), so certificates should target r₀ > (n-1)/(2n) = rowTop n (as for n = 4: P7Cell (0.38302) > 3/8). -/
def ContactCellN (n : ℕ) (r₀ : ℝ) : Prop := ∀ (p : Fin (n + 1) → E n) (w : Fin (n + 1) → ℝ) (o : E n) (r : ℝ),
  AffineIndependent ℝ p → (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (contactCell p o r i) < 1

theorem contactCell_bounded (p : Fin (n + 1) → E n) (o : E n) (r : ℝ) (i : Fin (n + 1)) :
    Bornology.IsBounded (contactCell p o r i) :=
  Metric.isBounded_closedBall.subset fun _ hx => Metric.mem_closedBall.mpr (hx.2 i).2

/-- **Rule from contact cells**: the top row m = n + 1 on r ≥ r₀. -/
theorem rule_of_contactCell (r₀ : ℝ) (hP : ContactCellN n r₀) : RuleOn n (n + 1) (Set.Ici r₀) := by
  rintro K hK hd c R hmin hR ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩
  have hpd : ∀ x ∈ K, ∀ j, dist x (p j) ≤ 1 := fun x hx j =>
    (Metric.dist_le_diam_of_mem hK.isBounded hx (hpK j)).trans hd.le
  have hcell := hP p w c (R ^ 2) hai (fun a => by rw [hpR a]) (fun a b => hpd _ (hpK a) b) hw hw1 hpc hR
  have hxK : ∀ x ∈ K, dist x c ^ 2 ≤ R ^ 2 := fun x hx =>
    pow_le_pow_left₀ dist_nonneg (Metric.mem_closedBall.mp (hmin.1 hx)) 2
  refine ⟨fun i => {x | ∀ j, dist x (p i) ≤ dist x (p j)}, fun x _ => ?_, fun i => ?_⟩
  · obtain ⟨i, hi⟩ := Finite.exists_min (fun i => dist x (p i))
    exact Set.mem_iUnion.mpr ⟨i, hi⟩
  · refine lt_of_le_of_lt (Metric.diam_mono ?_ (contactCell_bounded p c (R ^ 2) i)) (hcell i)
    rintro x ⟨hxA, hxK'⟩
    exact ⟨hxK x hxK', fun j => ⟨hxA j, hpd x hxK' j⟩⟩

/-- Deep cap of an n-contact configuration (centre o, squared radius r, unit normal ν, depth C). -/
def capBody (p : Fin n → E n) (o ν : E n) (r C : ℝ) : Set (E n) :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ ⟪x - o, ν⟫_ℝ ≤ C}

/-- Contact cylinder of p i: the Voronoi cell of p i among the contacts, between the heights C and 1/2. -/
def cylBody (p : Fin n → E n) (o ν : E n) (r C : ℝ) (i : Fin n) : Set (E n) :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ C ≤ ⟪x - o, ν⟫_ℝ ∧ ⟪x - o, ν⟫_ℝ ≤ 1/2 ∧
    ∀ j, 0 ≤ ⟪x - o, p i - p j⟫_ℝ}

/-- **Deep cap + n contact cylinders at threshold r₀, depth C** (the n-dimensional T4Cell; n affinely independent
contacts). Interface only, no instance is claimed; false for every C when r₀ ≤ 1/3 (near-degenerate contacts, reviewer
R1b); certificates should target r₀ > (n-2)/(2(n-1)) = rowTop (n-1) (as for n = 4: T4Cell (0.369) > 1/3). -/
def CapCylN (n : ℕ) (r₀ C : ℝ) : Prop := ∀ (p : Fin n → E n) (w : Fin n → ℝ) (o ν : E n) (r : ℝ),
  AffineIndependent ℝ p → (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ‖ν‖ = 1 → (∀ a, ⟪p a - o, ν⟫_ℝ = 0) →
  Metric.diam (capBody p o ν r C) < 1 ∧ ∀ i, Metric.diam (cylBody p o ν r C i) < 1

theorem capBody_bounded (p : Fin n → E n) (o ν : E n) (r C : ℝ) : Bornology.IsBounded (capBody p o ν r C) :=
  Metric.isBounded_closedBall.subset fun _ hx => Metric.mem_closedBall.mpr (Real.le_sqrt_of_sq_le hx.1)

theorem cylBody_bounded (p : Fin n → E n) (o ν : E n) (r C : ℝ) (i : Fin n) :
    Bornology.IsBounded (cylBody p o ν r C i) :=
  Metric.isBounded_closedBall.subset fun _ hx => Metric.mem_closedBall.mpr (Real.le_sqrt_of_sq_le hx.1)

/-- n vectors of ℝⁿ with a nontrivial linear relation have a common unit normal. -/
theorem exists_unit_normal (u : Fin n → E n) (w : Fin n → ℝ) (a₀ : Fin n) (hw0 : w a₀ ≠ 0)
    (hsum : ∑ a, w a • u a = 0) : ∃ ν : E n, ‖ν‖ = 1 ∧ ∀ a, ⟪u a, ν⟫_ℝ = 0 := by
  set V : Submodule ℝ (E n) := Submodule.span ℝ (Set.range u) with hV
  have hdep : ¬ LinearIndependent ℝ u := by
    intro hli
    have := (Fintype.linearIndependent_iff.mp hli) w hsum a₀
    exact hw0 this
  have hlt : Module.finrank ℝ V < n := by
    have h1 := finrank_range_le_card (R := ℝ) u
    rw [Fintype.card_fin] at h1
    have h2 : Module.finrank ℝ V ≠ n := by
      intro heq
      apply hdep
      rw [linearIndependent_iff_card_eq_finrank_span, Fintype.card_fin]
      exact heq.symm
    exact lt_of_le_of_ne h1 h2
  have hVt : V ≠ ⊤ := by
    intro htop
    have : Module.finrank ℝ V = n := by rw [htop, finrank_top, finrank_euclideanSpace_fin]
    omega
  have hperp : Vᗮ ≠ ⊥ := fun h => hVt ((Submodule.orthogonal_eq_bot_iff).mp h)
  obtain ⟨v, hvV, hv0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hperp
  refine ⟨‖v‖⁻¹ • v, ?_, fun a => ?_⟩
  · rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.mpr hv0)]
  · have hua : u a ∈ V := Submodule.subset_span (Set.mem_range_self a)
    rw [inner_smul_right, Submodule.inner_right_of_mem_orthogonal hua hvV, mul_zero]

/-- One of ±ν bounds K from above by 1/2 (the width of K is at most diam K ≤ 1). -/
theorem orient (K : Set (E n)) (hK : Bornology.IsBounded K) (hd : Metric.diam K ≤ 1) (o ν : E n) (hν : ‖ν‖ = 1) :
    ∃ ν' : E n, ‖ν'‖ = 1 ∧ (∀ v, ⟪v, ν⟫_ℝ = 0 → ⟪v, ν'⟫_ℝ = 0) ∧ ∀ x ∈ K, ⟪x - o, ν'⟫_ℝ ≤ 1/2 := by
  by_cases h : ∀ x ∈ K, ⟪x - o, ν⟫_ℝ ≤ 1/2
  · exact ⟨ν, hν, fun v hv => hv, h⟩
  · push_neg at h
    obtain ⟨x₀, hx₀, hx₀n⟩ := h
    refine ⟨-ν, by rw [norm_neg, hν], fun v hv => by rw [inner_neg_right, hv, neg_zero], fun y hy => ?_⟩
    rw [inner_neg_right]
    have e : ⟪x₀ - o, ν⟫_ℝ - ⟪y - o, ν⟫_ℝ = ⟪x₀ - y, ν⟫_ℝ := by
      rw [← inner_sub_left]
      congr 1
      abel
    have h1 : ⟪x₀ - y, ν⟫_ℝ ≤ 1 :=
      calc ⟪x₀ - y, ν⟫_ℝ ≤ ‖x₀ - y‖ * ‖ν‖ := real_inner_le_norm _ _
        _ = dist x₀ y := by rw [hν, mul_one, dist_eq_norm]
        _ ≤ 1 := (Metric.dist_le_diam_of_mem hK hx₀ hy).trans hd
    linarith

/-- **Rule from the deep cap + n contact cylinders**: the row m = n on r ≥ r₀. -/
theorem rule_of_capCyl (r₀ C : ℝ) (hT : CapCylN n r₀ C) : RuleOn n n (Set.Ici r₀) := by
  rintro K hK hd c R hmin hR hrep
  have hn := hrep.pos
  haveI : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  obtain ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩ := hrep
  have hsum : ∑ a, w a • (p a - c) = 0 := by
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hpc, sub_self]
  obtain ⟨ν₀, hν₀, hν₀p⟩ := exists_unit_normal (fun a => p a - c) w ⟨0, hn⟩ (hw _).ne' hsum
  obtain ⟨ν, hν, hνp, hKν⟩ := orient K hK.isBounded hd.le c ν₀ hν₀
  have hpν : ∀ a, ⟪p a - c, ν⟫_ℝ = 0 := fun a => hνp _ (hν₀p a)
  have hpd : ∀ x ∈ K, ∀ a, dist x (p a) ≤ 1 := fun x hx a =>
    (Metric.dist_le_diam_of_mem hK.isBounded hx (hpK a)).trans hd.le
  have hcell := hT p w c ν (R ^ 2) hai (fun a => by rw [hpR a]) (fun a b => hpd _ (hpK a) b) hw hw1 hpc hR hν hpν
  have hxK : ∀ x ∈ K, dist x c ^ 2 ≤ R ^ 2 := fun x hx =>
    pow_le_pow_left₀ dist_nonneg (Metric.mem_closedBall.mp (hmin.1 hx)) 2
  refine ⟨Fin.cons {x | ⟪x - c, ν⟫_ℝ ≤ C} (fun i => {x | C ≤ ⟪x - c, ν⟫_ℝ ∧ ∀ j, 0 ≤ ⟪x - c, p i - p j⟫_ℝ}),
    fun x _ => ?_, fun i => ?_⟩
  · by_cases hz : ⟪x - c, ν⟫_ℝ ≤ C
    · exact Set.mem_iUnion.mpr ⟨0, by simpa using hz⟩
    · obtain ⟨i, hi⟩ := Finite.exists_max (fun i => ⟪x - c, p i⟫_ℝ)
      refine Set.mem_iUnion.mpr ⟨i.succ, ?_⟩
      simp only [Fin.cons_succ, Set.mem_setOf_eq]
      exact ⟨(not_le.mp hz).le, fun j => by rw [inner_sub_right]; linarith [hi j]⟩
  · refine Fin.cases ?_ (fun k => ?_) i
    · refine lt_of_le_of_lt (Metric.diam_mono ?_ (capBody_bounded p c ν (R ^ 2) C)) hcell.1
      rintro x ⟨hxA, hxK'⟩
      exact ⟨hxK x hxK', hpd x hxK', by simpa using hxA⟩
    · refine lt_of_le_of_lt (Metric.diam_mono ?_ (cylBody_bounded p c ν (R ^ 2) C k)) (hcell.2 k)
      rintro x ⟨hxA, hxK'⟩
      simp only [Fin.cons_succ, Set.mem_setOf_eq] at hxA
      exact ⟨hxK x hxK', hpd x hxK', hxA.1, hKν x hxK', hxA.2⟩

end Borsuk58

#print axioms Borsuk58.borsukN_iff_rows_of_low
#print axioms Borsuk58.borsukN_iff_rowsB_of_low
#print axioms Borsuk58.rowOn_of_fin
#print axioms Borsuk58.ruleOn_of_fin
#print axioms Borsuk58.splits_finset_iff
#print axioms Borsuk58.not_borsukN_of_finset
#print axioms Borsuk58.rule_of_contactCell
#print axioms Borsuk58.rule_of_capCyl
